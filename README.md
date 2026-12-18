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

Supp. Figure 13E reads saved CROP-seq embeddings from `RNA_embeddings_comparison_inputs_v2.zip` (252 MB, SHA-256 `de52137ea12374c4034705c97b30dc5730188445da6bb8d28acc0b94898864d5`). Put it in `data/`, then run:

```bash
unzip -oq data/RNA_embeddings_comparison_inputs_v2.zip -d data
(cd data/figures/SI/RNA_embeddings_comparison && sha256sum -c SHA256SUMS)
scripts/run_notebooks.sh SI/RNA_embeddings_comparison
```

To refit the embeddings from raw counts instead (optional), use `RNA_embeddings_comparison_raw_inputs.zip` (1.8 GB: the 561,951-cell × 6,526-gene count matrix and the EBI YAML). `setup_envs.sh` builds four pinned Linux x86-64 environments (CPU: Scanpy, PyDESeq2, cNMF; ContrastiveVI 1.2.0; ContrastiveVI+ 0.20.3; sVAE+ 0.18.0). Fit settings are in `scripts/rna_fit/paper_settings.json`.

```bash
unzip -oq data/RNA_embeddings_comparison_raw_inputs.zip -d data
(cd data/figures/SI/RNA_embeddings_comparison && sha256sum -c SHA256SUMS.raw)
scripts/rna_fit/setup_envs.sh
uv run --locked python scripts/run_rna_from_counts.py --counts data/figures/SI/RNA_embeddings_comparison/raw_counts.h5ad --threads 32
```

## Organization
The structure of this repo is illustrated below.
```
├── notebooks/                  # <figure><panel>_<name>, in panel order (submitted figure numbering)
│   ├── figure_1/
│   │   └── 1EFGH_volcano_plots.ipynb
│   ├── figure_2/
│   │   └── 2D_model_comparison.ipynb
│   ├── figure_3/
│   │   ├── 3A_schematic/
│   │   │   └── 3A_atlas_construction_schematic.py
│   │   ├── 3B_accuracy_fov_split/
│   │   │   └── 3B_eval_accuracy_curves_fov_split.ipynb
│   │   ├── 3C_scaling_fov_split/
│   │   │   └── 3C_training_data_scaling_fov_split.ipynb
│   │   └── 3G_lipid_droplets/
│   │       └── 3G_lipid_droplets.ipynb   # + per-cell CSV
│   ├── figure_4/
│   │   └── 4BCD_traversals/
│   │       └── 4BCD_counterfactual_traversal_violins.ipynb
│   ├── figure_5/
│   │   ├── 5A_gene_x_marker.ipynb
│   │   ├── 5B_fitness_correlations.ipynb
│   │   ├── 5C_marker_similarity_clustermap.ipynb
│   │   ├── 5EF_reporter_titration_plots.ipynb
│   │   └── 5HI_live_vs_fixed.ipynb
│   ├── figure_6/
│   │   ├── 6B_rna_ops_metrics.ipynb
│   │   ├── 6C_mAP_complex_KO_scatter.ipynb
│   │   ├── 6D_joint_heatmap.ipynb
│   │   └── 6F_npm3_circularity.ipynb   # + CSV
│   ├── SI/
│   │   ├── 1A_go_coverage.ipynb   # + CSV
│   │   ├── 1C_cells_per_gene_histogram.ipynb   # + CSVs
│   │   ├── 1D_fitness_correlation_heatmap.ipynb
│   │   ├── 1F_size_correlation.ipynb
│   │   ├── 7D_pca_threshold_sweep.ipynb   # + CSVs
│   │   ├── 7E_phase_map_over_time.ipynb   # + CSV
│   │   ├── 7F_phase_map_plate_pair.ipynb   # + CSV
│   │   ├── 8A_ntc_pseudogene_accuracy.ipynb   # + CSV
│   │   ├── 8B_rank_agreement_spearman.ipynb   # + CSV
│   │   ├── 8C_heldout_fov_violin.ipynb   # + CSV
│   │   ├── 8D_phase_reporter_pairs.ipynb   # + crops folder
│   │   ├── 8D_phase_reporter_pairs_earlier/   # earlier 5-KO version
│   │   │   └── 8D_phase_reporter_pairs_earlier.ipynb
│   │   ├── 8F_protein_depletion.ipynb   # + CSV
│   │   ├── 8G_phase_vs_reporter_map.ipynb   # + CSV
│   │   ├── 8G_phase_only_vs_reporter_earlier/   # earlier version
│   │   │   └── 8G_phase_only_vs_reporter_earlier.ipynb
│   │   ├── 9AB_traversal_validation/   # + CSVs
│   │   │   ├── 9A_rank_vs_real_ko.ipynb
│   │   │   ├── 9B_phase_pixel_stability.ipynb
│   │   │   └── rebuttal_distance_and_negative_phi.ipynb   # rebuttal only
│   │   ├── 9CDE_traversal_seeds/
│   │   │   ├── 9CDE_traversal_seeds.ipynb   # + seed tiles (npz)
│   │   │   └── 9CDE_supp_seeds_combined_earlier.ipynb   # earlier version
│   │   ├── 10ABCD_ribosome_40s_60s/
│   │   │   └── 10ABCD_ribosome_40s_60s_phase_panel.ipynb
│   │   ├── 11A_reporters_vs_essentiallity.ipynb
│   │   ├── 11B_penetrance_vs_marker_count.ipynb   # + CSV
│   │   ├── 11C_aggregation_methods.ipynb   # + CSV
│   │   ├── 11D_single_cell_feature_histograms.ipynb   # + CSV
│   │   ├── 12C_combination_marker_selection.ipynb
│   │   ├── RNA_embeddings_comparison/   # 13E; folder name used by its data paths
│   │   │   └── mAP_zscoring_violins.ipynb   # 13E (six embeddings, z-scored to NTC)
│   │   ├── 14D_pairwise_correlation_boxplots.ipynb
│   │   ├── 15A_rna_image_confusion_matrix.ipynb
│   │   ├── 15B_rna_image_ari_max_stat_permutation.ipynb
│   │   ├── 16A_cct_npm1.ipynb   # + CSV, image tiles
│   │   └── 16B_protein_depletion.ipynb   # + CSV
│   ├── unassigned/              # analyses not matched to a figure legend
│   │   ├── co_culture_growth_qc.ipynb
│   │   └── experiment_correlations.ipynb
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
