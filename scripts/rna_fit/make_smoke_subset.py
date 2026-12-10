"""Create a small, stratified real-count dataset and reduced settings for an end-to-end test."""

import argparse
import json
from pathlib import Path

import anndata as ad
import numpy as np
import yaml


def make_subset(counts, complexes, destination):
    source = ad.read_h5ad(counts, backed="r")
    perts = source.obs["Perturbation"].astype(str)
    observed = set(perts)
    groups = [list(dict.fromkeys(g for g in c["genes"] if g in observed))
              for c in yaml.safe_load(complexes.read_text()).values()]
    targets = set()
    for group in groups:
        if len(group) >= 2:
            targets.update(group[:3])
        if len(targets) >= 12:
            break
    obs = source.obs.reset_index(drop=True)
    rng = np.random.default_rng(42)
    cells = []
    for _, rows in obs.loc[perts.isin(targets).to_numpy()].groupby(["sgRNA", "Batch"], observed=True):
        cells.extend(rng.choice(rows.index, min(6, len(rows)), replace=False))
    controls = np.flatnonzero(perts.to_numpy() == "Nontargeting")
    cells.extend(rng.choice(controls, min(len(controls), 320), replace=False))
    subset = source[np.sort(cells)].to_memory()
    source.file.close()
    totals = np.asarray(subset.X.sum(axis=0)).ravel()
    features = np.sort(np.argsort(totals)[-256:])
    subset = subset[:, features].copy()
    destination.mkdir(parents=True, exist_ok=True)
    subset.write_h5ad(destination / "counts.h5ad")
    settings = json.loads(Path(__file__).with_name("paper_settings.json").read_text())
    for method in ("pca_cell", "pseudobulk"):
        settings[method]["components"] = 5
    settings["svaeplus"].update(latent=5, hidden=32, phase1_epochs=2, phase2_epochs=2,
                                phase1_batch=64, phase2_batch=64, kl_warmup=1)
    for method in ("contrastivevi", "contrastivevi_plus"):
        settings[method].update(salient=5, background=3, hidden=32, epochs=2, batch_size=64)
    for method in ("cnmf", "cnmf_single_cell"):
        settings[method].update(k=3, original_k_grid=[2, 3], replicates=8, density=2.0)
    (destination / "settings.json").write_text(json.dumps(settings, indent=2) + "\n")
    print(f"{subset.n_obs} cells, {subset.n_vars} features, {subset.obs['sgRNA'].nunique()} guides")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("counts", type=Path)
    parser.add_argument("complexes", type=Path)
    parser.add_argument("destination", type=Path)
    args = parser.parse_args()
    make_subset(args.counts, args.complexes, args.destination)
