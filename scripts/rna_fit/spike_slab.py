"""Two-phase sVAE+ fit with the manuscript's fixed binary mask threshold of 0.5."""

import anndata as ad
import numpy as np
import scvi
import torch
from scvi._constants import REGISTRY_KEYS
from svae import SpikeSlabVAE

from common import CONTROL, cell_embedding


def fit(method, counts, settings, work, threads):
    torch.manual_seed(settings["seed"])
    np.random.seed(settings["seed"])
    scvi.settings.dl_num_workers = min(32, threads)
    scvi.settings.dl_pin_memory_gpu_training = torch.cuda.is_available()
    adata = ad.read_h5ad(counts)
    if "chem" not in adata.obs:
        labels = adata.obs["Perturbation"].astype(str)
        adata.obs["chem"] = labels.replace({CONTROL: "control"}).astype("category")
    setup = dict(labels_key="chem", batch_key="Batch", categorical_covariate_keys=["phase"])
    architecture = dict(n_latent=settings["latent"], n_hidden=settings["hidden"], n_layers=settings["layers"])
    train = dict(check_val_every_n_epoch=1, early_stopping=True, train_size=0.9)
    SpikeSlabVAE.setup_anndata(adata, **setup)
    model = SpikeSlabVAE(adata, **architecture, dropout_rate=settings["dropout"])
    module = model.module
    module.use_chem_prior = True
    module.sparse_mask_penalty = settings["mask_penalty"]
    module.beta, module.use_global_kl, module.warmup = 1.0, True, True
    model.train(max_epochs=settings["phase1_epochs"], batch_size=settings["phase1_batch"],
                plan_kwargs={"n_epochs_kl_warmup": settings["kl_warmup"]}, **train)
    # The production run evaluated both ELBOs before reinitializing the trainer.
    model.get_elbo(adata, agg=True)
    model.get_elbo(adata, indices=model.validation_indices, agg=True)

    SpikeSlabVAE.setup_anndata(adata, **setup)
    model = SpikeSlabVAE(adata, **architecture)
    model.module = module
    module.gumbel_action.threshold()
    module.use_global_kl, module.warmup = False, False
    model.train(max_epochs=settings["phase2_epochs"], batch_size=settings["phase2_batch"],
                plan_kwargs={"n_epochs_kl_warmup": 1}, **train)

    names = model.adata_manager.get_state_registry(REGISTRY_KEYS.LABELS_KEY)["categorical_mapping"]
    mapping = adata.obs[["chem", "Perturbation"]].astype(str).drop_duplicates().set_index("chem")
    perts = mapping.loc[names, "Perturbation"].to_numpy(dtype=str)
    mask = module.gumbel_action.get_proba().detach().cpu().numpy()
    effects = module.action_prior_mean.detach().cpu().numpy() * mask
    cells = model.get_latent_representation(adata)
    guide_means = cell_embedding(cells, adata.obs, float32_guides=True)
    learned = dict(guide_means, pert_matrix=effects.astype(np.float64),
                   pert_names=perts, pert_matrix_kind="model_parameter")
    return {"svaeplus": learned, "svaeplus_guide_latents": guide_means}
