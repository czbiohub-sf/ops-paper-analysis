"""Compare observed mAP from saved or regenerated embeddings with the paper's per-target tables."""

import argparse
from pathlib import Path
import sys

import numpy as np
import pandas as pd
import yaml

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from score_rna_embeddings import COMPLEX_FILE, FIGURE_STEMS, VARIANTS, score_variant


def check(data_dir, reference_dir, variants, atol):
    complexes = yaml.safe_load((data_dir / COMPLEX_FILE).read_text())
    total, largest = 0, 0.0
    for variant in variants:
        path = data_dir / "embeddings" / f"{variant}.npz"
        for mode in FIGURE_STEMS:
            for metric, actual in score_variant(path, complexes, mode).items():
                table = reference_dir / f"{variant}__{metric}_{mode}.csv"
                expected = pd.read_csv(table, index_col="perturbation")["mean_average_precision"]
                if not actual.index.sort_values().equals(expected.index.sort_values()):
                    raise ValueError(f"Target labels differ in {table.name}")
                observed = actual.loc[expected.index].to_numpy()
                np.testing.assert_allclose(observed, expected, rtol=0, atol=atol, err_msg=table.name)
                error = np.abs(observed - expected).max()
                largest = max(largest, error)
                total += len(expected)
                print(f"{table.stem}: {len(expected)} targets, max |delta| = {error:.3g}")
    print(f"Verified {total:,} per-target scores. Largest absolute difference = {largest:.3g}")


if __name__ == "__main__":
    choices = [v for group in VARIANTS.values() for v in group]
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-dir", type=Path, required=True)
    parser.add_argument("--reference-dir", type=Path, required=True)
    parser.add_argument("--variants", nargs="+", choices=choices, default=choices)
    parser.add_argument("--atol", type=float, default=1e-12)
    args = parser.parse_args()
    check(args.data_dir, args.reference_dir, args.variants, args.atol)
