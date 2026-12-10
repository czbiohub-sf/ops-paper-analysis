"""Shared transformations from cell coordinates to the scoring NPZ format."""

import numpy as np
import pandas as pd
from scipy import sparse


CONTROL = "Nontargeting"


def guide_embedding(vectors, labels, guides):
    labels = np.asarray(labels, dtype=str)
    genes = pd.DataFrame(np.asarray(vectors, dtype=np.float64)).groupby(labels).mean()
    return dict(guide_latents=vectors, guide_perts=labels, guide_sgrna=np.asarray(guides, dtype=str),
                pert_matrix=genes.to_numpy(), pert_names=genes.index.to_numpy(dtype=str),
                pert_matrix_kind="mean_of_guides")


def cell_embedding(vectors, obs, *, float32_guides=False):
    # The sVAE+ export averaged float32 encoder means. The other methods averaged in float64.
    frame = pd.DataFrame(np.asarray(vectors, dtype=np.float32 if float32_guides else np.float64))
    guides = np.asarray(obs["sgRNA"], dtype=str)
    perts = np.asarray(obs["Perturbation"], dtype=str)
    means = frame.groupby([guides, perts], sort=True).mean()
    return guide_embedding(means.to_numpy(), means.index.get_level_values(1),
                           means.index.get_level_values(0))


def sum_counts(adata, samples):
    codes, names = pd.factorize(np.asarray(samples, dtype=str), sort=True)
    mapping = sparse.csr_matrix((np.ones(len(codes), dtype=np.float32),
                                 (codes, np.arange(len(codes)))), shape=(len(names), len(codes)))
    summed = mapping @ adata.X
    first = pd.Series(np.arange(len(codes))).groupby(codes).first().to_numpy()
    obs = adata.obs.iloc[first].copy()
    obs.index = pd.Index(names)
    return summed.toarray() if sparse.issparse(summed) else np.asarray(summed), obs
