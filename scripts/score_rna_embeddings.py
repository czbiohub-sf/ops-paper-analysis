"""Compute the observed gene KO and protein complex mAP distributions from RNA embeddings."""

from pathlib import Path

import numpy as np
import pandas as pd
import yaml


# Candidate order breaks ties in mean mAP within a display item.
VARIANTS = {
    "sVAE+": ("svaeplus", "svaeplus_guide_latents"),
    "Cell-avg PCA": ("pca_cell",),
    "Pseudobulk PCA": ("pca_pseudobulk",),
    "ContrastiveVI": ("contrastivevi",),
    "ContrastiveVI+": ("contrastivevi_plus",),
    "cNMF": ("cnmf", "cnmf_single_cell"),
    "Pseudobulk": ("pseudobulk",),
}
CONTROL = "Nontargeting"
COMPLEX_FILE = "EBI_complexes_v1_old_gene_names.yaml"
FIGURE_STEMS = {"raw": "mAP_no_zscoring", "zscore_ntc": "mAP_zscoring"}


def group_map(vectors, groups):
    """Average precision over leave-one-out queries for each group of row indices.

    Every other row is a candidate. The other members of the query's group
    are its positives. A row can belong to more than one protein complex.
    """
    if not np.isfinite(vectors).all():
        raise ValueError("Embedding contains non-finite values")
    # The original guide scorer takes the norm at the stored precision, then
    # computes similarities in float64. This matters for the raw sVAE+ latents.
    norms = np.linalg.norm(vectors, axis=1, keepdims=True).astype(np.float64)
    norms[norms == 0] = 1
    unit = vectors.astype(np.float64, copy=False) / norms
    distances = unit @ unit.T
    np.negative(distances, out=distances)  # ascending order gives highest cosine first
    np.fill_diagonal(distances, np.inf)
    neighbors = np.argsort(distances, axis=1)
    ranks = np.empty(neighbors.shape, dtype=np.int32)
    positions = np.arange(1, len(vectors) + 1, dtype=np.int32)
    np.put_along_axis(ranks, neighbors, positions[None, :], axis=1)

    scores = {}
    for label, members in groups.items():
        if len(members) < 2:
            continue
        # Self ranks last. Of the remaining members, the kth hit has precision k/rank.
        hit_ranks = np.sort(ranks[np.ix_(members, members)], axis=1)[:, :-1]
        precisions = np.arange(1, len(members)) / hit_ranks
        scores[label] = precisions.mean(axis=1).mean()
    return pd.Series(scores, name="mean_average_precision", dtype=float)


def score_variant(path, complexes, normalization):
    """Return one mAP per perturbation and one per matched EBI complex."""
    with np.load(path, allow_pickle=False) as archive:
        gene_vectors = archive["pert_matrix"]
        gene_names = pd.Index(archive["pert_names"])
        guides = archive["guide_latents"] if "guide_latents" in archive else None
        labels = archive["guide_perts"] if guides is not None else None
        if "pert_matrix_kind" in archive:
            kind = str(archive["pert_matrix_kind"].item())
        else:
            # The pseudobulk archive predates the pert_matrix_kind field.
            kind = "mean_of_guides" if guides is not None else "no_guide_level"

    if (kind == "no_guide_level") != (guides is None):
        raise ValueError(f"Inconsistent guide data for matrix kind {kind!r} in {path.name}")
    if len(gene_names) != len(gene_vectors) or not gene_names.is_unique:
        raise ValueError(f"{path.name} needs one distinct perturbation name per gene-level vector")
    if guides is not None and len(labels) != len(guides):
        raise ValueError(f"{path.name} needs one perturbation label per guide vector")

    scores = {}
    if normalization == "zscore_ntc":
        if guides is None:
            return scores  # Fold-change cNMF has only a per-gene matrix.
        controls = guides[labels == CONTROL].astype(np.float64)
        if len(controls) < 2:
            raise ValueError(f"{path.name} needs at least two {CONTROL} guides for z-scoring")
        center = controls.mean(axis=0)
        scale = controls.std(axis=0, ddof=1)
        scale[scale == 0] = 1
        guides = (guides.astype(np.float64, copy=False) - center) / scale
        if kind == "model_parameter":
            # sVAE+ W is a learned gene matrix in the guide latent space.
            gene_vectors = (gene_vectors - center) / scale
        elif kind == "mean_of_guides":
            gene_vectors = pd.DataFrame(guides).groupby(labels).mean().loc[gene_names].to_numpy()
        else:
            raise ValueError(f"Unknown per-gene matrix kind {kind!r} in {path.name}")
        # The mean of the z-scored control guides is the origin.
        keep = gene_names != CONTROL
        gene_vectors, gene_names = gene_vectors[keep], gene_names[keep]

    if guides is not None:
        guide_groups = pd.Series(labels).groupby(labels, sort=False).indices
        scores["geneKO"] = group_map(guides, guide_groups)
    complex_groups = {}
    for entry in complexes.values():
        indices = gene_names.get_indexer(entry["genes"])
        complex_groups[entry["name"]] = indices[indices >= 0]
    active = np.flatnonzero(np.any(gene_vectors != 0, axis=0))
    if len(active):
        gene_vectors = gene_vectors[:, active]
    scores["complex"] = group_map(gene_vectors, complex_groups)
    return scores


def score_embeddings(data_dir, normalization):
    """Score every candidate variant for a single normalization, directly from NPZ files."""
    if normalization not in FIGURE_STEMS:
        raise ValueError(f"Unknown normalization {normalization!r}")
    data_dir = Path(data_dir)
    with (data_dir / COMPLEX_FILE).open() as handle:
        complexes = yaml.safe_load(handle)

    tables = []
    for embedding, variants in VARIANTS.items():
        for variant in variants:
            path = data_dir / "embeddings" / f"{variant}.npz"
            for metric, values in score_variant(path, complexes, normalization).items():
                table = values.rename_axis("perturbation").reset_index()
                tables.append(table.assign(normalization=normalization, metric=metric,
                                           embedding=embedding, variant=variant))
    columns = ["normalization", "metric", "embedding", "variant", "perturbation", "mean_average_precision"]
    return pd.concat(tables, ignore_index=True)[columns]


def displayed_variants(scores):
    """Select each embedding's highest mean mAP variant separately for each metric."""
    keys = ["normalization", "metric", "embedding"]
    summary = (
        scores.groupby([*keys, "variant"], sort=False)["mean_average_precision"]
        .agg(n="size", mean_mAP="mean", median_mAP="median")
        .reset_index()
    )
    # score_embeddings emits candidate variants in manuscript order. idxmax
    # keeps the first on a tie (the two sVAE+ variants share guide latents).
    winners = summary.groupby(keys, sort=False)["mean_mAP"].idxmax()
    return summary.loc[winners].reset_index(drop=True)
