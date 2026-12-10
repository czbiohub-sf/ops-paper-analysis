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

The two notebooks in `notebooks/SI/RNA_embeddings_comparison/` start from saved CROP-seq embeddings and compute gene KO and EBI protein complex mAP. One uses the original vectors and the other z-scores embedding features to non-targeting guides. Both run on CPU in the repository's locked Python environment.

This revision uses a supplemental input bundle, `RNA_embeddings_comparison_inputs.zip`. To run from a fresh checkout, put the bundle in `data/` and run these commands from the repository root.

```bash
uv sync --locked
unzip -q data/RNA_embeddings_comparison_inputs.zip -d data
(cd data/figures/SI/RNA_embeddings_comparison && sha256sum -c SHA256SUMS)
scripts/run_notebooks.sh SI/RNA_embeddings_comparison
```

The bundle contains `EBI_complexes_v1_old_gene_names.yaml` and nine NPZ files under `embeddings/`. The variants are `svaeplus`, `svaeplus_guide_latents`, `pca_cell`, `pca_pseudobulk`, `contrastivevi`, `contrastivevi_plus`, `cnmf`, `cnmf_single_cell`, and `pseudobulk`. Each NPZ supplies the gene-level matrix and labels in `pert_matrix` and `pert_names`. The guide-level variants also supply `guide_latents` and `guide_perts`. The fold-change cNMF variant contributes only to raw protein complex mAP.

You can also build the bundle from those inputs.

```bash
uv run python scripts/package_rna_embedding_inputs.py \
    --embeddings /path/to/embeddings \
    --complexes /path/to/EBI_complexes_v1_old_gene_names.yaml \
    --output data/RNA_embeddings_comparison_inputs.zip
```

The packager accepts `--reference-tables /path/to/tables` to include the original score tables for comparison. The revision bundle with those tables has SHA-256 `78f0988688b3ff95ffbb933f5c39a42bde7458e6ffa24716e3291512ad00125b`. Both notebooks compute their scores directly from the NPZ files.

For a command-line run, use `uv run python scripts/plot_rna_embedding_violins.py`. It also accepts `--data-dir` and `--output-dir`. Both entry points write the PDFs, per-target scores for all candidates, and tables identifying the variants displayed in `output/SI/RNA_embeddings_comparison/`. Each violin shows observed mAP with a bar at the median.

For HPC checkouts with a shared `data/` symlink, you can extract the bundle into project-local storage and point `--data-dir` (or `DATA_DIR` in the notebook) to the extracted `figures/SI/RNA_embeddings_comparison/` directory.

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
│   └── target_gene_selection/   # gene-panel selection (no figure output)
│       └── gene_panel_selection.ipynb
├── scripts/
│   ├── analysis.sh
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
