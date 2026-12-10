"""Compute the RNA mAP figures from saved embeddings or fit them from raw counts."""

import argparse
from contextlib import contextmanager
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory
import time


SCRIPTS = Path(__file__).resolve().parent
ROOT = SCRIPTS.parent
FIT = SCRIPTS / "rna_fit"
INPUT = ROOT / "data/figures/SI/RNA_embeddings_comparison"
OUTPUT = ROOT / "output/SI/RNA_embeddings_comparison"
YAML = "EBI_complexes_v1_old_gene_names.yaml"
# Training happens once per method. Two methods each produce two representations.
METHODS = {
    "pseudobulk": ("cpu", "baselines", ("pca_pseudobulk", "pseudobulk")),
    "pca_cell": ("cpu", "baselines", ("pca_cell",)),
    "contrastivevi": ("contrastivevi", "contrastive", ("contrastivevi",)),
    "contrastivevi_plus": ("contrastivevi_plus", "contrastive", ("contrastivevi_plus",)),
    "svaeplus": ("svaeplus", "spike_slab", ("svaeplus", "svaeplus_guide_latents")),
    "cnmf": ("cpu", "factorization", ("cnmf",)),
    "cnmf_single_cell": ("cpu", "factorization", ("cnmf_single_cell",)),
}


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


@contextmanager
def locked(path):
    import fcntl

    with path.open("a") as stream:
        fcntl.flock(stream, fcntl.LOCK_EX)
        yield


def record(path, data):
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(data, indent=2) + "\n")
    tmp.replace(path)


def prepare_run(counts, complexes, settings, run):
    run.mkdir(parents=True, exist_ok=True)
    with locked(run / ".inputs.lock"):
        # Rehash on first use or when the file changes. A rerun cannot mix
        # embeddings from different counts, annotations, or fit settings.
        manifest = run / "inputs.json"
        old = json.loads(manifest.read_text()) if manifest.exists() else {}
        if not old and any((run / "embeddings").glob("*.npz")):
            raise ValueError(f"{run} already contains embeddings. Use --from-embeddings or choose a new --run-dir.")
        st = counts.stat()
        signature = [str(counts), st.st_size, st.st_mtime_ns, st.st_ctime_ns]
        if old.get("counts_stat") == signature:
            count_hash = old["counts_sha256"]
        else:
            validate_counts(counts)
            count_hash = digest(counts)
        identity = dict(counts_sha256=count_hash, complexes_sha256=digest(complexes), settings=settings)
        if old and any(old[k] != v for k, v in identity.items()):
            raise ValueError(f"Inputs or settings differ from {manifest}. Choose a new --run-dir.")
        shutil.copyfile(complexes, run / (YAML + ".tmp"))
        (run / (YAML + ".tmp")).replace(run / YAML)
        record(run / "settings.json", settings)
        record(manifest, dict(identity, counts_stat=signature))
        (run / "embeddings").mkdir(exist_ok=True)


def validate_counts(path):
    """Check metadata and stream X so an accidentally normalized matrix fails before fitting."""
    import anndata as ad
    import h5py
    import numpy as np

    data = ad.read_h5ad(path, backed="r")
    try:
        columns = ["sgRNA", "Perturbation", "Batch", "phase"]
        obs = data.obs[columns]
        if obs.isna().any().any() or not data.obs_names.is_unique or not data.var_names.is_unique:
            raise ValueError("Counts need unique cell and gene names and complete sgRNA, Perturbation, Batch and phase.")
        if obs.groupby("sgRNA", observed=True)["Perturbation"].nunique().max() != 1:
            raise ValueError("Each guide must map to a single perturbation.")
        if obs.loc[obs["Perturbation"] == "Nontargeting", "sgRNA"].nunique() < 2:
            raise ValueError("The comparison needs at least two Nontargeting guides for z-scoring.")
    finally:
        data.file.close()
    with h5py.File(path, "r") as handle:
        matrix = handle["X"]
        values = matrix["data"] if isinstance(matrix, h5py.Group) else matrix
        rows = max(1, 2**20 // (values.shape[1] if values.ndim == 2 else 1))
        for first in range(0, len(values), rows):
            block = values[first:first + rows]
            if not np.isfinite(block).all() or (block < 0).any() or not np.equal(block, np.floor(block)).all():
                raise ValueError("Expected nonnegative integer raw counts in H5AD.X.")


def fit_method(method, args):
    env_name, module, stems = METHODS[method]
    run = args.run_dir
    with locked(run / ("." + method + ".lock")):
        marker = run / (method + ".json")
        files = ["common.py", "worker.py", module + ".py", f"requirements/{env_name}.txt"]
        sources = {name: digest(FIT / name) for name in files}
        if marker.exists():
            saved = json.loads(marker.read_text())
            same_pca_threads = method != "pca_cell" or saved.get("threads") == args.threads
            if (saved["source_sha256"] == sources and same_pca_threads and
                all((run / "embeddings" / (s + ".npz")).is_file() and
                    digest(run / "embeddings" / (s + ".npz")) == saved["outputs"][s] for s in stems)):
                print("Reusing verified fit:", method, flush=True)
                return
        python = args.env_root / env_name / "bin/python"
        if not python.is_file():
            raise FileNotFoundError(f"Missing {python}. Run scripts/rna_fit/setup_envs.sh or pass --env-root.")
        env = dict(os.environ, PYTHONHASHSEED="0", PYTHONNOUSERSITE="1", MPLBACKEND="Agg",
                   OPENBLAS_NUM_THREADS=str(args.threads), OMP_NUM_THREADS=str(args.threads),
                   MKL_NUM_THREADS=str(args.threads), NUMBA_NUM_THREADS=str(args.threads))
        # Keep the incompatible scvi stacks and their model imports confined to this process.
        env.pop("PYTHONPATH", None)
        if method == "contrastivevi_plus":
            env["PYTHONPATH"] = str(args.env_root / "cvi-plus-source")
        if method == "svaeplus":
            env["PYTHONPATH"] = os.pathsep.join(str(args.env_root / directory)
                                                for directory in ("svae-source", "svae-extra"))
        print("Fitting from counts:", method, flush=True)
        started = time.monotonic()
        with TemporaryDirectory(prefix=method + "-", dir=run) as temp:
            stage = Path(temp)
            subprocess.run([python, FIT / "worker.py", method, "--counts", args.counts, "--stage", stage,
                            "--settings", run / "settings.json", "--threads", str(args.threads)], env=env, check=True)
            hashes = {s: digest(stage / (s + ".npz")) for s in stems}
            for s in stems:
                (stage / (s + ".npz")).replace(run / "embeddings" / (s + ".npz"))
            record(marker, dict(source_sha256=sources, outputs=hashes, threads=args.threads,
                                seconds=round(time.monotonic() - started, 1)))


def plot(data, output):
    subprocess.run([sys.executable, SCRIPTS / "plot_rna_embedding_violins.py",
                    "--data-dir", data, "--output-dir", output], check=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    start = parser.add_mutually_exclusive_group()
    start.add_argument("--counts", type=Path, help="Fit from this raw cell-by-gene H5AD")
    start.add_argument("--from-embeddings", type=Path, metavar="DATA_DIR",
                       help="Score embeddings/ and EBI annotations directly (default: saved manuscript input directory)")
    parser.add_argument("--complexes", type=Path, default=INPUT / YAML)
    parser.add_argument("--env-root", type=Path, default=Path(os.environ.get("RNA_FIT_ENV_ROOT", ROOT / ".rna-fit-envs")))
    parser.add_argument("--settings", type=Path, default=Path(os.environ.get("RNA_EMBEDDING_SETTINGS", FIT / "paper_settings.json")))
    parser.add_argument("--run-dir", type=Path, default=OUTPUT / "from_raw_counts")
    parser.add_argument("--output-dir", type=Path, help="PDFs and score CSVs (default: figures/ under the raw run, or the usual SI output for saved embeddings)")
    parser.add_argument("--methods", nargs="+", choices=METHODS, help="Fit only the named methods, then stop before plotting")
    parser.add_argument("--fit-only", action="store_true", help="Build all embeddings and stop before scoring")
    parser.add_argument("--threads", type=int, help="Threads per fit (default: up to 32 allocated CPUs)")
    args = parser.parse_args()
    if args.counts is None:
        if args.methods or args.fit_only:
            parser.error("Fitting requires --counts PATH")
        plot(args.from_embeddings or INPUT, args.output_dir or OUTPUT)
        return
    if args.threads is None:
        available = int(os.environ.get("SLURM_CPUS_PER_TASK", len(os.sched_getaffinity(0))))
        args.threads = min(32, available)
    if args.threads < 1:
        parser.error("--threads must be positive")
    args.counts = args.counts.resolve()
    args.run_dir, args.env_root = args.run_dir.resolve(), args.env_root.resolve()
    settings = json.loads(args.settings.read_text())
    prepare_run(args.counts, args.complexes, settings, args.run_dir)
    for method in args.methods or METHODS:
        fit_method(method, args)
    if args.methods is None and not args.fit_only:
        plot(args.run_dir, args.output_dir or args.run_dir / "figures")


if __name__ == "__main__":
    main()
