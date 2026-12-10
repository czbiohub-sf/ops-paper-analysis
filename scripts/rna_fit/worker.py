"""Run one fit in its method-specific Python environment."""

import argparse
from importlib import import_module
import json
import os
from pathlib import Path

import numpy as np


MODULES = {"pca_cell": "baselines", "pseudobulk": "baselines", "contrastivevi": "contrastive",
           "contrastivevi_plus": "contrastive", "svaeplus": "spike_slab",
           "cnmf": "factorization", "cnmf_single_cell": "factorization"}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("method", choices=MODULES)
    parser.add_argument("--counts", type=Path, required=True)
    parser.add_argument("--settings", type=Path, required=True)
    parser.add_argument("--stage", type=Path, required=True)
    parser.add_argument("--threads", type=int, required=True)
    args = parser.parse_args()
    os.chdir(args.stage)
    config = json.loads(args.settings.read_text())[args.method]
    fit = import_module(MODULES[args.method]).fit
    results = fit(args.method, args.counts, config, args.stage, args.threads)
    for name, embedding in results.items():
        np.savez_compressed(args.stage / (name + ".npz"), **embedding)
