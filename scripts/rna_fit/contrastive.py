"""Fit the selected ContrastiveVI or ContrastiveVI+ model and extract salient coordinates."""

import anndata as ad
import numpy as np
import scvi
import torch

from common import CONTROL, cell_embedding


def fit(method, counts, settings, work, threads):
    scvi.settings.seed = settings["seed"]
    adata = ad.read_h5ad(counts)
    architecture = dict(n_salient_latent=settings["salient"], n_background_latent=settings["background"],
                        n_hidden=settings["hidden"], n_layers=settings["layers"])
    controls = np.asarray(adata.obs["Perturbation"], dtype=str) == CONTROL
    train = dict(background_indices=np.flatnonzero(controls), target_indices=np.flatnonzero(~controls),
                 max_epochs=settings["epochs"], batch_size=settings["batch_size"], early_stopping=False,
                 check_val_every_n_epoch=1, enable_progress_bar=False)
    if method == "contrastivevi":
        torch.set_float32_matmul_precision("high")
        cls = scvi.external.ContrastiveVI
        cls.setup_anndata(adata, batch_key="Batch")
        model = cls(adata, **architecture, dropout_rate=0.1, use_observed_lib_size=False)
    else:
        from models.contrastive_vi_plus import ContrastiveVIPlusModel
        for key in ("Batch", "Perturbation", "phase", "sgRNA"):
            adata.obs[key] = adata.obs[key].astype(str).astype("category")
        ContrastiveVIPlusModel.setup_anndata(adata, batch_key="Batch", labels_key="Perturbation")
        model = ContrastiveVIPlusModel(adata, **architecture, learn_basal_mean=True,
                                      n_classifier_layers=3, mmd_penalty=1000.0, inference_strategy="marginalize")
        train["use_gpu"] = torch.cuda.is_available()
    model.train(**train)
    salient = model.get_latent_representation(adata, representation_kind="salient", batch_size=8192)
    return {method: cell_embedding(salient, adata.obs)}
