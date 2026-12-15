"""Fit the two cNMF variants at the ranks and replicate seeds used for the comparison."""

from pathlib import Path

import anndata as ad
from cnmf import cNMF
from cnmf.cnmf import load_df_from_npz, save_df_to_npz
import numpy as np
import pandas as pd
from scipy import sparse
from sklearn.decomposition import non_negative_factorization
import yaml

from common import CONTROL, cell_embedding, sum_counts


def fold_changes(counts, threads):
    from pydeseq2.dds import DeseqDataSet
    from pydeseq2.default_inference import DefaultInference
    from pydeseq2.ds import DeseqStats

    cells = ad.read_h5ad(counts)
    obs = cells.obs[["sgRNA", "Batch", "Perturbation"]].astype(str)
    # Pool the non-targeting cells within each batch and the targeted cells by guide and batch.
    prefix = np.where(obs["Perturbation"] == CONTROL, "NTCpool", obs["sgRNA"])
    sample = pd.Series(prefix, index=obs.index) + "|" + obs["Batch"]
    matrix, meta = sum_counts(cells, sample)
    genes = cells.var_names.copy()
    del cells
    matrix = pd.DataFrame(matrix.round().astype(np.int32), index=meta.index, columns=genes)
    meta = meta[["Perturbation", "Batch"]].astype(str)
    controls = meta.Perturbation == CONTROL
    effects = {}
    inference = DefaultInference(n_cpus=threads)
    for pert in sorted(set(meta.Perturbation) - {CONTROL}):
        keep = controls | (meta.Perturbation == pert)
        design = "~Perturbation+Batch" if meta.loc[keep, "Batch"].nunique() > 1 else "~Perturbation"
        dds = DeseqDataSet(counts=matrix.loc[keep], metadata=meta.loc[keep], design=design,
                           refit_cooks=True, inference=inference, quiet=True)
        dds.deseq2()
        stats = DeseqStats(dds, contrast=["Perturbation", pert, CONTROL], inference=inference, quiet=True)
        stats.summary()
        effects[pert] = stats.results_df["log2FoldChange"].reindex(genes)

    lfc = pd.DataFrame(effects).T.replace([np.inf, -np.inf], np.nan).fillna(0)
    positive = lfc.clip(lower=0).add_suffix("_pos")
    negative = (-lfc).clip(lower=0).add_suffix("_neg")
    signed = pd.concat([positive, negative], axis=1)
    return signed.loc[:, signed.std(ddof=0) > 0]


def fit(method, counts, settings, work, threads):
    single_cell = method == "cnmf_single_cell"
    model = cNMF(output_dir=str(work), name=method)
    tpm = None
    if single_cell:
        with_metadata = ad.read_h5ad(counts, backed="r")
        obs, genes = with_metadata.obs.copy(), with_metadata.var_names.copy()
        with_metadata.file.close()
        nmf_input = str(counts)
    else:
        signed = fold_changes(counts, threads)
        genes = signed.columns
        obs = pd.DataFrame(index=signed.index)
        # Counts and TPM are the identical positive/negative log2FC profiles.
        nmf_input = tpm = str(work / "fold_changes.npz")
        save_df_to_npz(signed, nmf_input)
        del signed

    gene_file = work / "genes.txt"
    gene_file.write_text("\n".join(genes))
    k = settings["k"]
    grid = settings["original_k_grid"]
    if k not in grid:
        raise ValueError(f"Selected rank {k} is absent from the original seed grid")
    # cNMF draws seeds across the whole original K grid. Fit only the selected K's replicates.
    model.prepare(counts_fn=nmf_input, tpm_fn=tpm, components=grid,
                  genes_file=str(gene_file), n_iter=settings["replicates"],
                  seed=settings["seed"], densify=not single_cell)
    params = load_df_from_npz(model.paths["nmf_replicate_parameters"])
    kwargs = yaml.safe_load(Path(model.paths["nmf_run_parameters"]).read_text())
    norm = ad.read_h5ad(model.paths["normalized_counts"])
    # Single-cell replicates use dense float32 BLAS. The consensus refit needs
    # float64 normalized counts to match the saved replicate spectra.
    if single_cell:
        data = norm.X.astype(np.float32)
        data = data.toarray() if sparse.issparse(data) else data
    else:
        data = norm.X
    for p in params[params.n_components == k].itertuples():
        _, spectra, _ = non_negative_factorization(data, **kwargs, random_state=int(p.nmf_seed), n_components=k)
        table = pd.DataFrame(spectra.astype(np.float64), index=np.arange(1, k + 1), columns=norm.var_names)
        save_df_to_npz(table, model.paths["iter_spectra"] % (k, p.iter))
    del data
    model.combine(components=k)
    if single_cell:
        # Use the dense BLAS path for the full-data consensus refit, as in the original run.
        matrix = norm.X.astype(np.float64, copy=False)
        norm.X = matrix.toarray() if sparse.issparse(matrix) else matrix
        del matrix
        tpm_path = model.paths["tpm"]
        data = ad.read_h5ad(tpm_path)
        if sparse.issparse(data.X):
            dense = ad.AnnData(data.X.toarray(), obs=data.obs, var=data.var)
            del data
            dense.write_h5ad(tpm_path)
            del dense
    threshold = settings["density"]
    model.consensus(k=k, density_threshold=threshold, show_clustering=False, close_clustergram_fig=True,
                    build_ref=False, norm_counts=norm)
    path = model.paths["consensus_usages__txt"] % (k, str(threshold).replace(".", "_"))
    usage = pd.read_csv(path, sep="\t", index_col=0)
    if not usage.index.equals(obs.index):
        raise ValueError("cNMF usage rows do not match the input sample order")
    usage = usage.div(usage.sum(axis=1), axis=0).fillna(0)
    if single_cell:
        return {method: cell_embedding(usage.to_numpy(), obs)}
    return {method: dict(pert_matrix=usage.to_numpy(), pert_names=usage.index.to_numpy(dtype=str),
                         pert_matrix_kind="no_guide_level")}
