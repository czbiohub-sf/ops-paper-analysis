# Supp. Figure 13E: RNA embedding comparison

`mAP_zscoring_violins.ipynb` computes gene KO and EBI protein complex mAP for six CROP-seq representations, with each feature z-scored against the non-targeting guides. Each panel orders the methods by median mAP. Run the examples below from the repository root.

## Start from saved embeddings (default)

This route needs the locked plotting environment and `RNA_embeddings_comparison_inputs_v2.zip` (251,872,737 bytes, SHA-256 `de52137ea12374c4034705c97b30dc5730188445da6bb8d28acc0b94898864d5`).

```bash
uv sync --locked
inputs=data/figures/SI/RNA_embeddings_comparison
unzip -oq data/RNA_embeddings_comparison_inputs_v2.zip -d data
(cd "$inputs" && sha256sum -c SHA256SUMS)
scripts/run_notebooks.sh SI/RNA_embeddings_comparison
```

The same PDF and its score tables can be made from the command line.

```bash
uv run --locked python scripts/run_rna_from_counts.py --from-embeddings "$inputs"
```

`--from-embeddings` accepts any directory containing `embeddings/` and `EBI_complexes_v1_old_gene_names.yaml`, including a finished raw-count run. The notebook reads the same path from `RNA_EMBEDDING_DATA_DIR`. Outputs go to `output/SI/RNA_embeddings_comparison/`; change this with `--output-dir` or `RNA_EMBEDDING_OUTPUT_DIR`.

The bundle holds eight NPZ files: `svaeplus`, `svaeplus_guide_latents`, `pca_pseudobulk`, `contrastivevi`, `contrastivevi_plus`, `cnmf`, `cnmf_single_cell` and `pseudobulk`. Each has one row per perturbation in `pert_matrix`, labelled by `pert_names`. Guide-level methods also supply `guide_latents` and `guide_perts`. Where a method has two candidates, the notebook shows the one with the higher mean mAP for each metric.

## Refit from raw counts (optional)

`RNA_embeddings_comparison_raw_inputs.zip` (1,932,648,391 bytes, SHA-256 `28598ec9aa96f645fa1a8a0a32fbaee058a9c4e6ff3ea76b4683ebeebdf24ac3`) holds the 561,951-cell × 6,526-gene count matrix and the same EBI YAML. `raw_counts.h5ad` has integer counts in `X` and observation columns `sgRNA`, `Perturbation`, `Batch` and `phase`. Non-targeting guides are labelled `Nontargeting`.

```bash
unzip -oq data/RNA_embeddings_comparison_raw_inputs.zip -d data
(cd "$inputs" && sha256sum -c SHA256SUMS.raw)
scripts/rna_fit/setup_envs.sh
uv run --locked python scripts/run_rna_from_counts.py --counts "$inputs/raw_counts.h5ad" --threads 32
```

`setup_envs.sh` builds four Linux x86-64 environments: CPU (Scanpy, PyDESeq2, cNMF), ContrastiveVI 1.2.0, ContrastiveVI+ 0.20.3 and sVAE+ 0.18.0. The two external models are pinned to the commits used for the paper: [ContrastiveVI+](https://github.com/insitro/contrastive_vi_plus/tree/cf6805e0617072e4c515be7b3fe02bb88a320c76), [sVAE+](https://github.com/Genentech/sVAE/tree/48685f6ded5432b01e951fef569f1fc535f5fd7b). `RNA_FIT_ENV_ROOT` sets where they are installed.

Fit settings are in [paper_settings.json](../../../scripts/rna_fit/paper_settings.json). sVAE+ gives a learned perturbation matrix and guide latents. The contrastive models give salient latents. cNMF fits single-cell programs at rank 50 and perturbation-versus-control log fold changes at rank 40. Pseudobulk PCA and pseudobulk expression profiles are the baselines.

Use a high-memory node and a CUDA GPU for the neural fits. To split the work across nodes, pass `--methods` with one method each and the same `--run-dir`. Finished methods are checksum-verified before reuse. `--fit-only` stops after the embeddings. The default run directory is `output/SI/RNA_embeddings_comparison/from_raw_counts/`.
