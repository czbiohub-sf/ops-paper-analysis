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

## Organization
The structure of this repo is illustrated below.
```
├── notebooks/
│   ├── figure_1/
│   │   └── experiment_correlations.ipynb
│   ├── figure_2/
│   │   └── model_comparison.ipynb
│   ├── figure_3/                   # one folder per panel
│   │   ├── panel_A_schematic/
│   │   │   └── atlas_construction_schematic.py
│   │   ├── panel_B_accuracy_fov_split/
│   │   │   └── eval_accuracy_curves_fov_split.ipynb
│   │   ├── panel_G_lipid_droplets/
│   │   │   └── lipid_droplets.ipynb   # + per-cell CSV
│   │   ├── panel_C_scaling_fov_split/
│   │   │   └── training_data_scaling_fov_split.ipynb
│   │   ├── panel_phase_only_vs_reporter/
│   │   │   └── phase_only_vs_reporter.ipynb
│   │   └── panel_phase_reporter_pairs/
│   │       └── phase_reporter_pairs.ipynb
│   ├── figure_4/
│   │   └── BCD_traversals/
│   │       ├── counterfactual_traversal_violins.ipynb
│   │       └── supp_seeds_combined.ipynb
│   ├── figure_5/
│   │   ├── 5B_fitness_correlations.ipynb
│   │   ├── 5HI_live_vs_fixed.ipynb
│   │   ├── A_gene_x_marker.ipynb
│   │   ├── C_marker_similarity_clustermap.ipynb
│   │   ├── EF_reporter_titration_plots.ipynb
│   │   └── nucleoli_circularity_violin.ipynb
│   ├── figure_6/
│   │   ├── 6B_rna_ops_metrics.ipynb
│   │   ├── 6C_mAP_complex_KO_scatter.ipynb
│   │   ├── 6D_joint_heatmap.ipynb
│   │   └── 6F_npm3_circularity.ipynb   # + circularity CSV
│   ├── SI/
│   │   ├── 1D_fitness_correlation_heatmap.ipynb
│   │   ├── 1F_size_correlation.ipynb
│   │   ├── 7D_pca_threshold_sweep.ipynb   # + 7D_pca_sweep_{first,second}_pca.csv
│   │   ├── 7E_phase_map_over_time.ipynb   # + CSV
│   │   ├── 7F_phase_map_plate_pair.ipynb   # + CSV
│   │   ├── 8A_ntc_pseudogene_accuracy.ipynb   # + 8A_ntc_pseudogene_accuracy_summary.csv
│   │   ├── 8B_rank_agreement_spearman.ipynb   # + 8B_rank_agreement_spearman_per_gene.csv
│   │   ├── 8C_heldout_fov_violin.ipynb   # + 8C_heldout_fov_map.csv
│   │   ├── 8D_phase_reporter_pairs.ipynb   # + 8D_phase_reporter_pairs/ (crops, index.csv)
│   │   ├── 8F_protein_depletion.ipynb   # + CSV (MALE061 target intensities)
│   │   ├── 8G_phase_vs_reporter_map.ipynb   # + 8G_phase_vs_reporter_map.csv
│   │   ├── 9AB_traversal_validation/   # + small input CSVs
│   │   │   ├── rank_vs_real_ko.ipynb   # 9A, rank among all real cells
│   │   │   ├── phase_pixel_stability.ipynb   # 9B, TAF1B, nucleoli removed
│   │   │   └── distance_and_negative_phi.ipynb
│   │   ├── 9CDE_traversal_seeds/   # notebook + seed tiles (npz)
│   │   ├── 10ABCD_ribosome_40s_60s/
│   │   │   └── 10ABCD_ribosome_40s_60s_phase_panel.ipynb
│   │   ├── 11A_reporters_vs_essentiallity.ipynb
│   │   ├── 11B_penetrance_vs_marker_count.ipynb   # + CSV
│   │   ├── 11C_aggregation_methods.ipynb   # + CSV
│   │   ├── 11D_single_cell_feature_histograms.ipynb   # + CSV (binned counts)
│   │   ├── 12C_combination_marker_selection.ipynb
│   │   ├── 14D.ipynb
│   │   ├── 15A_rna_image_confusion_matrix.ipynb
│   │   ├── 15B_rna_image_ari_max_stat_permutation.ipynb
│   │   ├── 16A_cct_npm1.ipynb   # + circularity CSV, image tiles
│   │   ├── 16B_protein_depletion.ipynb   # + CSV (MALE059 target intensities)
│   │   ├── analysis_plots_co_cultureQC.ipynb
│   │   ├── 1C_cells_per_gene_histogram.ipynb   # + 1C_*.csv
│   │   ├── 1A_go_coverage.ipynb   # + CSV
│   │   └── RNA_embeddings_comparison/
│   │       ├── 00_prepare_embeddings.ipynb
│   │       ├── mAP_no_zscoring_violins.ipynb
│   │       └── mAP_zscoring_violins.ipynb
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
