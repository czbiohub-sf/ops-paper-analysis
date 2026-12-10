"""Fit the selected PCA and pseudobulk baselines from the unnormalized count matrix."""

import anndata as ad
import numpy as np
import scanpy as sc

from common import CONTROL, cell_embedding, guide_embedding, sum_counts


def fit(method, counts, settings, work, threads):
    adata = ad.read_h5ad(counts)
    if method == "pca_cell":
        adata.obs["total_counts"] = np.asarray(adata.X.sum(axis=1)).ravel()
        sc.pp.normalize_total(adata, target_sum=1e4)
        sc.pp.log1p(adata)
        sc.pp.regress_out(adata, ["total_counts"], n_jobs=threads)
        sc.pp.scale(adata)
        sc.pp.pca(adata, n_comps=settings["components"], svd_solver="arpack", random_state=settings["seed"])
        return {"pca_cell": cell_embedding(adata.obsm["X_pca"], adata.obs)}

    sums, obs = sum_counts(adata, adata.obs["sgRNA"])
    pb = ad.AnnData(sums.astype(np.float64), obs=obs, var=adata.var[[]].copy())
    del sums, adata
    sc.pp.normalize_total(pb, target_sum=1e4)
    sc.pp.log1p(pb)
    labels = np.asarray(pb.obs["Perturbation"], dtype=str)
    controls = labels == CONTROL
    if controls.sum() < 2:
        raise ValueError("Pseudobulk profiles require at least two non-targeting guides")
    keep = pb.X[controls].std(axis=0, ddof=1) > 0
    sc.pp.scale(pb)
    sc.pp.pca(pb, n_comps=settings["components"], svd_solver="arpack", random_state=settings["seed"])
    profiles = guide_embedding(pb.X[:, keep], labels, pb.obs_names)
    profiles["feature_names"] = pb.var_names[keep].to_numpy(dtype=str)
    pcs = guide_embedding(pb.obsm["X_pca"].astype(np.float64), labels, pb.obs_names)
    return {"pca_pseudobulk": pcs, "pseudobulk": profiles}
