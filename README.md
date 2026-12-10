# A multimodal perturbation atlas defines the phenotypic resolution of cellular morphology
This repository contains scripts to reproduce key figures in the paper: [A multimodal perturbation atlas defines the phenotypic resolution of cellular morphology](https://doi.org/10.64898/2026.06.01.728087)



## Setup

This project uses [uv](https://docs.astral.sh/uv/) for dependency management.

```bash
# One-time: install uv if you don't have it
curl -LsSf https://astral.sh/uv/install.sh | sh

# Clone the repository and move to it
git clone https://github.com/czbiohub-sf/ops-paper-analysis.git
cd ops-paper-analysis

# Install dependencies (creates .venv/, reads uv.lock)
uv sync

# Download the dataset (~57 MB) and extract it into data/
# (archived on Zenodo: https://doi.org/10.5281/zenodo.20495191 )
mkdir -p data
curl -L -o altair_v2.zip "https://zenodo.org/records/21970895/files/altair_v2.zip?download=1"
unzip -q altair_v2.zip -d data && rm altair_v2.zip

# Launch JupyterLab
uv run jupyter lab
```

## Usage

Notebooks under `notebooks/` can be run interactively in JupyterLab,
or executed end-to-end from the command line with the helper script:

```bash
# Re-run every notebook in the repo
scripts/run_notebooks.sh

# Re-run only one group (a figure, or target_gene_selection)
scripts/run_notebooks.sh figure_5
scripts/run_notebooks.sh target_gene_selection
```

### Supplementary RNA embedding comparison

The two figure notebooks compute gene KO and EBI protein complex mAP for seven CROP-seq representations. One plots the original coordinates and the other z-scores each feature against the non-targeting guides. Users can reproduce the manuscript from saved embeddings on CPU or fit the embeddings from raw counts. Run the examples below from the repository root.

#### Start from saved embeddings (default)

This route needs only the locked plotting environment and `RNA_embeddings_comparison_inputs.zip` (254 MB with the reference score tables). The preparation notebook skips every fit by default.

```bash
uv sync --locked
inputs=data/figures/SI/RNA_embeddings_comparison
unzip -oq data/RNA_embeddings_comparison_inputs.zip -d data
(cd "$inputs" && sha256sum -c SHA256SUMS)
scripts/run_notebooks.sh SI/RNA_embeddings_comparison
```

You can also generate both PDFs and their underlying CSVs from the command line.

```bash
uv run --locked python scripts/run_rna_from_counts.py --from-embeddings "$inputs"
```

Point `--from-embeddings` to any directory containing `embeddings/` and `EBI_complexes_v1_old_gene_names.yaml`, including a completed raw-count run. The notebooks accept the same path through `RNA_EMBEDDING_DATA_DIR`. By default the figures and per-target tables are written to `output/SI/RNA_embeddings_comparison/`. Use `--output-dir` on the command line or `RNA_EMBEDDING_OUTPUT_DIR` for the notebooks to choose a different destination.

The nine NPZ filenames use the stems `svaeplus`, `svaeplus_guide_latents`, `pca_cell`, `pca_pseudobulk`, `contrastivevi`, `contrastivevi_plus`, `cnmf`, `cnmf_single_cell` and `pseudobulk`. Each file contains one row per perturbation in `pert_matrix`, labelled by `pert_names`. Guide-level methods also supply `guide_latents` and their perturbation labels in `guide_perts`. The `pert_matrix_kind` field identifies a mean of guide vectors (`mean_of_guides`), the learned sVAE+ matrix (`model_parameter`) or a perturbation-only matrix (`no_guide_level`).

On an HPC checkout with a shared `data/` symlink, you can extract the ZIP into project-local storage and point the analysis at the extracted directory. For raw-count fits outside the default data layout, pass both `--counts` and `--complexes` to the command-line runner.

#### Start from raw counts

The raw input bundle contains the 561,951-cell × 6,526-gene count matrix (8.79 GB uncompressed) and the same EBI YAML. `raw_counts.h5ad` has nonnegative integer counts in `X`, unique cell and gene names, and observation columns `sgRNA`, `Perturbation`, `Batch`, and `phase`. Non-targeting guides have the perturbation label `Nontargeting`. These are the cells and genes retained for the comparison.

```bash
uv sync --locked
inputs=data/figures/SI/RNA_embeddings_comparison
unzip -oq data/RNA_embeddings_comparison_raw_inputs.zip -d data
(cd "$inputs" && sha256sum -c SHA256SUMS.raw)
scripts/rna_fit/setup_envs.sh
uv run --locked python scripts/run_rna_from_counts.py --counts "$inputs/raw_counts.h5ad" --threads 32
```

The installer uses uv and Git to build four isolated Linux x86-64 environments. The CPU environment contains Scanpy, PyDESeq2 and cNMF. The neural methods use separate scvi-tools versions for ContrastiveVI (1.2.0), ContrastiveVI+ (0.20.3) and sVAE+ (0.18.0). The installer checks the pinned versions and imports each model. You can install individual environments with `scripts/rna_fit/setup_envs.sh cpu` or supply their names after the command. `RNA_FIT_ENV_ROOT` sets the environment location for installation and fitting. The two external model implementations are pinned to the versions used by the comparison. [ContrastiveVI+ source](https://github.com/insitro/contrastive_vi_plus/tree/cf6805e0617072e4c515be7b3fe02bb88a320c76) · [sVAE+ source](https://github.com/Genentech/sVAE/tree/48685f6ded5432b01e951fef569f1fc535f5fd7b)

The production settings fit the selected configurations directly. sVAE+ yields a learned perturbation matrix and guide latents. The two contrastive models yield salient latents. cNMF fits single-cell programs at rank 50 and signed perturbation-versus-control log fold changes at rank 40. Cell-averaged PCA, pseudobulk PCA and pseudobulk expression profiles supply the three baselines. The figure notebooks evaluate all nine candidates and select the highest mean mAP within each displayed method and metric. Fold-change cNMF supplies only raw complex mAP because it has one vector per perturbation. [Fit settings](scripts/rna_fit/paper_settings.json)

For the full dataset, use a high-memory compute node and a CUDA-capable GPU for the neural fits. The full cell PCA verification used 32 CPU threads and a 200 GB allocation. Thread count affects near-tied PCA rankings. The single-cell cNMF consensus also materializes dense matrices. You can split the work across compatible nodes by passing `--methods` with individual method names and the same `--run-dir`. Each finished method saves its NPZs in `embeddings/`. The runner verifies cached files against their checksums before reuse and records inputs and settings in `inputs.json`. Use a new run directory for a different dataset or configuration.

The default raw run is `output/SI/RNA_embeddings_comparison/from_raw_counts/`, with both PDFs and the score tables in `figures/`. Use `--fit-only` to stop after generating the embeddings. To use the notebook entry point for the same workflow, set `RNA_EMBEDDING_COUNTS` before starting Jupyter or the notebook runner. `RNA_EMBEDDING_RUN_DIR` and `RNA_EMBEDDING_SETTINGS` can override the run directory and settings file. Relative paths are resolved from the repo root.

```bash
RNA_EMBEDDING_COUNTS="$inputs/raw_counts.h5ad" scripts/run_notebooks.sh SI/RNA_embeddings_comparison
```

#### Verify a run

This exercises every fit, scoring mode and figure on a stratified subset of the real counts with reduced epochs, ranks and replicate counts. The subset and its settings are kept in their own directory.

```bash
check=output/SI/RNA_embeddings_comparison/verification
uv run --locked python scripts/rna_fit/make_smoke_subset.py \
    "$inputs/raw_counts.h5ad" "$inputs/EBI_complexes_v1_old_gene_names.yaml" "$check"
uv run --locked python scripts/run_rna_from_counts.py \
    --counts "$check/counts.h5ad" --settings "$check/settings.json" --run-dir "$check/run"
```

To check the manuscript scores for saved embeddings, compare every per-target mAP to the optional reference tables. For a full-count baseline refit, point `--data-dir` at the raw run and add `--variants pca_cell pca_pseudobulk pseudobulk`. Both comparisons use an absolute tolerance of `1e-12` by default.

```bash
uv run --locked python scripts/rna_fit/check_reference_scores.py \
    --data-dir "$inputs" --reference-dir "$inputs/reference"
```

The saved manuscript inputs reproduced all 17,682 reference scores. Refitting the three baselines on all 561,951 cells with 32 threads reproduced all 6,594 baseline scores. The largest absolute difference in either check was `1.11e-16`.

#### Package data for release

The two ZIPs are independent release files. Each includes its own SHA-256 manifest and extracts into the same `data/` layout. To stage them for a new version of the paper's data deposit, use the following commands. The optional reference tables are used for verification. Both plotting notebooks always compute their scores from the NPZs.

| Bundle | Bytes | Archive SHA-256 |
| --- | ---: | --- |
| Saved embeddings with reference tables | 254,284,180 | `78f0988688b3ff95ffbb933f5c39a42bde7458e6ffa24716e3291512ad00125b` |
| Raw counts and EBI annotations | 1,932,648,391 | `28598ec9aa96f645fa1a8a0a32fbaee058a9c4e6ff3ea76b4683ebeebdf24ac3` |

```bash
uv run --locked python scripts/package_rna_embedding_inputs.py \
    --embeddings "$inputs/embeddings" --complexes "$inputs/EBI_complexes_v1_old_gene_names.yaml" \
    --reference-tables "$inputs/reference" --output data/RNA_embeddings_comparison_inputs.zip
uv run --locked python scripts/package_rna_embedding_inputs.py \
    --counts "$inputs/raw_counts.h5ad" --complexes "$inputs/EBI_complexes_v1_old_gene_names.yaml" \
    --output data/RNA_embeddings_comparison_raw_inputs.zip
```

## Organization
The structure of this repo is illustrated below.
```
├── notebooks/
│   ├── figure_1/
│   │   ├── experiment_correlations.ipynb
│   │   └── iss_correlation_heatmap.ipynb
│   ├── figure_2/
│   │   └── model_comparison.ipynb
│   ├── figure_3/                   # one folder per panel
│   │   ├── panel_A_schematic/
│   │   │   └── atlas_construction_schematic.py
│   │   ├── panel_B_accuracy/
│   │   │   └── eval_accuracy_curves.ipynb
│   │   ├── panel_C_scaling/
│   │   │   └── training_data_scaling.ipynb
│   │   ├── panel_D_embedding_map/
│   │   │   └── embedding_map_violin.ipynb
│   │   └── panel_L-N_traversals/
│   │       └── counterfactual_traversal_violins.ipynb
│   ├── figure_4/
│   │   ├── combined_reporter_titration.ipynb
│   │   ├── marker_similarity_clustermap.ipynb
│   │   ├── reporter_mAP_histogram.ipynb
│   │   ├── reporters_vs_essentiallity.ipynb
│   │   └── reporter_titration_plots.ipynb
│   ├── figure_5/
│   │   ├── joint_heatmap.ipynb
│   │   ├── mAP_complex_KO_scatter.ipynb
│   │   ├── rna_image_confusion_matrix.ipynb
│   │   └── rna_ops_metrics.ipynb
│   ├── SI/
│   │   └── RNA_embeddings_comparison/   # optional raw fits and two mAP violin figures
│   └── target_gene_selection/   # gene-panel selection (no figure output)
│       └── gene_panel_selection.ipynb
├── scripts/
│   ├── analysis.sh
│   ├── rna_fit/                 # per-method code and training environments
│   ├── run_rna_from_counts.py
│   └── run_notebooks.sh
├── data/                # folder where input data is downloaded (gitignored)
├── output/              # generated outputs (figures + tables), one subdir per notebook group (gitignored)
├── pyproject.toml
├── uv.lock
├── .python-version
├── LICENSE
├── DEVELOPMENT.md
└── README.md
```

## Authors

This repository is created and maintained by the [Leonetti Group](https://biohub.org/leonetti/) at the [Biohub in San Francisco](https://www.czbiohub.org/sf/).

To get in touch please use the [GihHub issues](https://github.com/czbiohub-sf/grassp/issues) page.
