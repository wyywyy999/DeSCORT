# 08 — Compound, CRISPR, and ORF Cross-Modality Analysis

## Pipeline Overview

This tutorial prepares three perturbation types for DeSCORT fine-tuning, extracts embeddings, compares them with original morphology, and retrieves representative microscopy fields.

```text
Normalized morphology + label/feature vocabularies
                       │
                 01_process_data
                       │
               02_combined_dataset
                       │
                  03_finetune
                       │
                   04_run_emb
                       │
                   05_umap
          Aggregate profiles, cosine, UMAP
                       │ profile bundles
                   06_compare ◄── temporal mAP manifests / target sets
          Pooled + temporal MRR/Hit, stable A/B candidates
                       │ manually chosen queries
                  07_get_image
             Five-channel microscopy fields
```

UMAP is a visualization, not the space used for retrieval scores. The comparison workflow calculates cosine distances in the configured representation. Image queries are explicitly chosen in the image launcher's arrays; Step 7 does not automatically select candidates from Step 6.

## Before You Start

Follow the [installation guide](../../docs/installation.md), activate the environment, and enter this directory:

```bash
conda activate DeSCORT
cd /absolute/path/tutorials/08_three_type
export PYTHON_BIN="$(command -v python)"
```

Prepare normalized Parquet files and vocabulary pickles following [data preprocessing](../01_preprocess_data/README.md). Configure the data, checkpoint, and output paths in each launcher. In `01_process_data.sh`, `02_combined_dataset.sh`, `04_run_emb.sh`, and `07_get_image.sh`, replace the machine-specific Python script path with the matching script in this checkout. The launchers accept additional command-line overrides.

### Supplied launcher presets

| Scripts | Current preset |
|---|---|
| 01 | U2OS Orf input and processed-dataset output |
| 02 | Merge processed modalities under U2OS |
| 03 | A549 training data; up to 300 epochs with training-loss early stopping |
| 04 | U2OS Orf extraction using an existing U2OS 300-epoch checkpoint |
| 05–06 | A549, 150 epochs; Original and DeSCORT representations |
| 07 | A549 CRISPR query `HSP90AB1`, 96 h, batch `2020_11_04_CPJUMP1`; at most 100 sites |

These are separate example configurations. For one end-to-end experiment, align the cell line, checkpoint, perturbation directories, epoch labels, metadata manifests, and output paths across the launchers. An epoch argument identifies existing model outputs; it does not generate a new model version.

Steps 3–4 use GPU resources. Steps 5–7 operate on existing profiles or images without loading a DeSCORT checkpoint. Analysis code is implemented in [`descort.multimodality`](../../src/descort/multimodality); tutorial Python entries retain the main workflow and import its helpers.

## Step 1 — Prepare Arrow Datasets

Run [01_process_data.sh](01_process_data.sh) separately for each intended modality. Use the same label mapping, feature vocabulary, and selected feature list for datasets that will be combined. The supplied launcher processes U2OS Orf.

### Key arguments

| Argument | Description |
|---|---|
| `--source_data_paths` | Normalized Parquet directory or directories |
| `--key_gene_column` | Perturbation label column, set to `Metadata_Treatment` in the launcher |
| `--gene2index_pkl` | Label-to-ID mapping shared across modalities |
| `--feature2index_pkl` / `--need_feature_list_pkl` | Feature vocabulary and selected feature list |
| `--train_output_dir` / `--train_save_dir` | Per-file dataset shards and merged modality dataset |

### Example

```bash
bash 01_process_data.sh
```

Repeat with the source and output paths for each modality. See [Step 1 of the pretraining tutorial](../02_pretrain/README.md#step-1--prepare-arrow-datasets) for the data preparation arguments.

### Output

Each modality has a merged Arrow dataset under its own `train_merged_data/` directory.

## Step 2 — Combine Prepared Datasets

Use [02_combined_dataset.sh](02_combined_dataset.sh) to concatenate the prepared datasets. Check that the root contains all intended modalities before running.

### Key arguments

| Argument | Description |
|---|---|
| `--base_dir` | Parent directory containing the prepared modality directories |
| `--subdir_name` | Dataset subdirectory to load, usually `train_merged_data` |
| `--exclude` | Directory names to skip, including `all_data` in the supplied launcher |
| `--save_path` | Combined Arrow dataset directory |

### Example

```bash
bash 02_combined_dataset.sh \
  --base_dir /absolute/path/processed/A549 \
  --save_path /absolute/path/processed/A549/all_data
```

### Output

The launcher writes the combined dataset to `all_data/` in this example. Use that directory as the training input for Step 3.

## Step 3 — Fine-Tune the Pretrained Model

Use [03_finetune.sh](03_finetune.sh) with the combined Arrow dataset and an existing representation checkpoint. See the [fine-tuning tutorial](../03_finetune/README.md#step-2--fine-tune-the-pretrained-model) for model and training settings.

### Key arguments and presets

| Argument | Description |
|---|---|
| `--train_dataset_path` | Combined Arrow dataset from Step 2 |
| `--pretrianed_model_path` | Input checkpoint directory. Use the spelling shown here for this entry point. |
| `--output_dir` | Training output directory |
| `--num_train_epochs` | Maximum of 300 in the supplied A549 preset, with training-loss early stopping enabled |

### Example

Set the DeepSpeed configuration path and GPU selection in the launcher to match your environment.

```bash
bash 03_finetune.sh
```

### Output

The final checkpoint is saved to `<output_dir>/models/`.

## Step 4 — Extract Fine-Tuned CLS Embeddings

Use [04_run_emb.sh](04_run_emb.sh) to extract embeddings from normalized Parquet profiles. See [Step 3 of the fine-tuning tutorial](../03_finetune/README.md#step-3--extract-fine-tuned-cls-embeddings) for the extraction arguments.

### Key arguments

| Argument | Description |
|---|---|
| `--pretrained_model_path` | Fine-tuned checkpoint directory |
| `--source_data_paths` | Normalized Parquet directories for the modalities to analyze |
| `--gene2index_pkl` / `--feature2index_pkl` / `--need_feature_list_pkl` | Vocabulary and feature selection for the experiment |
| `--save_path` | Embedding output root |
| `--device` | Inference device. The launcher uses `cuda:1`. |

### Example

Configure the inputs, checkpoint, device, and log path. The supplied launcher selects U2OS Orf and an existing U2OS checkpoint.

```bash
bash 04_run_emb.sh
```

### Output

Extract all three modalities for the paired analysis in Step 5. The embedding Parquets preserve `Metadata_Treatment`, compound names/IDs, CRISPR guide/sample IDs, and plate/well metadata.

```text
embedding_root/
├── Compound/<batch>/<plate>.parquet
├── Crispr/<batch>/<plate>.parquet
└── Orf/<batch>/<plate>.parquet
```

## Step 5 — UMAP and Cross-Modality Similarity

[05_umap.py](05_umap.py) uses helpers in [multimodality/umap.py](../../src/descort/multimodality/umap.py). It supports model-only, Original-only, and paired analysis.

### Inputs and aggregation

| Input | Requirements |
|---|---|
| Model input | Compound/Crispr/Orf subdirectories containing consistent numerical `emb_N` columns |
| Original input | Three independently configured modality directories with normalized morphology Parquets |
| Labels | `Metadata_Treatment` |
| Compound metadata | `Metadata_Pert_IName` |
| CRISPR metadata | `Metadata_Target_Sequence` and `Metadata_Broad_Sample` |
| Original feature list | Candidate feature pickle; only numerical non-metadata features common to all input files are retained |

All selected plates, batches, and times are pooled within each modality. Compound profiles are well means per Treatment/name. CRISPR profiles are well means per Treatment/guide followed by a median across guide means. ORF profiles are well means per Treatment.

PCA is fitted independently for model and Original profiles. Cosine distances and rankings are calculated in PCA or native feature space, before UMAP. Independently fitted UMAP coordinates cannot be compared as a shared coordinate system.

### Key arguments and presets

| Setting | Default |
|---|---|
| `input_mode` | `both`; alternatives: `model`, `original` |
| `UMAP_INPUT_MODE` | Environment variable corresponding to `input_mode`; accepts `both`, `model`, or `original` |
| `representation` | `pca95`; `native` skips PCA |
| `pca_variance` | 0.95 |
| `top_n` | 20 highlighted targets |
| `n_neighbors` | 15 |
| `min_dist` | 0.5 |
| `umap_metric` | `cosine` |
| `seed` | 0 |
| `threads` | 4 |
| `figure_formats` | `png pdf`; also supports `svg` and `tiff` |
| `dpi` | 450 |
| `output_dir` | `result/05_umap/A549_150epochs/` |

### Example

```bash
bash 05_umap.sh --dry-run
bash 05_umap.sh
UMAP_INPUT_MODE=model bash 05_umap.sh
UMAP_INPUT_MODE=original bash 05_umap.sh
bash 05_umap.sh --figure-formats png pdf svg tiff
```

The dry-run checks schemas and metadata; full numerical validation occurs during analysis. The script records excluded features and repaired CRISPR DMSO annotations. It does not silently impute invalid measurement values.

### Output

| Relative to the output root | Content |
|---|---|
| `{model,original}/results/perturbation_profiles.parquet` | Aggregated profiles with input counts |
| `{model,original}/results/source_file_manifest.csv` | Source files and metadata-repair counts |
| `{model,original}/results/selected_feature_columns.csv` | Features actually used |
| `{model,original}/results/gene_pairwise_similarity_pca95.csv` | Per-gene similarities and rankings |
| `{model,original}/results/umap_coordinates_pca95.csv` | Profile identities and UMAP coordinates |
| `{model,original}/figures/` | Four figure families per input, in the selected formats |
| `comparison/` | Profile/pair membership audits and paired similarity tables |
| `run_parameters.csv` | Actual run settings |

The four figures cover closest Compound–CRISPR targets in UMAP, pairwise cosine distances, the three modality-pair similarity distributions, and the Compound–ORF-ranked UMAP. The per-gene Compound–ORF similarity ranking is retained as a CSV rather than a separate ranking figure. The mean-three-pair-ranked UMAP is no longer generated. Figure-check JSON/log files use temporary storage; dependency-bearing profile summaries are retained; other configuration snapshots are recorded as CSV.

## Step 6 — Compare Representations and Calculate MRR / Hit

[06_compare.py](06_compare.py) uses [multimodality/comparison.py](../../src/descort/multimodality/comparison.py) and [multimodality/temporal_retrieval.py](../../src/descort/multimodality/temporal_retrieval.py). Temporal retrieval is built into the package; no external `05_MRR_hit.py` is required.

### Stages and inputs

| Stage | Input and analysis |
|---|---|
| `comparison` | Model embedding Parquets or an existing model profile bundle, plus an aggregated Original bundle; compares distances, complete mismatched-target backgrounds, retrieval, rankings, and cosine signs |
| `temporal` | Original/model `selected_plates.csv` manifests, embedding root, feature list/vocabulary, and reference target sets; computes drug→gene ranks separately by time combination |

`model_profiles_dir` takes precedence over raw model aggregation. The current launcher reads both profile bundles from Step 5: `result/05_umap/A549_150epochs/model/` and `result/05_umap/A549_150epochs/original/`. Run Step 5 first. Compatible legacy bundles must contain the expected profile and feature-list tables.

Temporal manifests come from the corresponding mAP result roots. The reference seed's `ap_scores_dict.pickle` supplies target gene sets, not the AP scores used to calculate MRR. Original and model well identities are checked before retrieval.

### Key arguments and presets

| Setting | Default |
|---|---|
| `stages` | `comparison temporal` |
| `cell_line` | A549 |
| `model_epochs` | 150 |
| `pca_variance` | 0.95 |
| `top_k` | `20 50` |
| `bootstraps` | 5000 |
| `seed` | 20261012 |
| `threads` | 4 |
| `target_modalities` | `crispr orf` |
| `batch_scope` | `primary` |
| `temporal_representation` | `pca95` |
| `reference_seed` | 42 |
| `descort_top_k` | 5 |
| `original_worse_than` | 20, exclusive: Original rank must be > 20 |
| `minimum_rank_gain` | 20 |
| `minimum_time_combinations` | 3 of 4 time comparisons per modality/compound ID/gene |
| `time_count_mode` | `at-least`; use `exact` for exactly the configured count |
| `figure_formats` | `png pdf`; also supports `svg` and `tiff` |
| `dpi` | 600 |
| `output_dir` | `result/06_compare/A549_150epochs/` |

### Example

```bash
bash 06_compare.sh --dry-run
bash 06_compare.sh
bash 06_compare.sh --stages comparison
bash 06_compare.sh --stages temporal
bash 06_compare.sh --figure-formats png pdf svg tiff
```

Changing experiments requires updating both the profile and temporal inputs in the launcher. `--stages comparison` does not require running temporal retrieval, and vice versa. Only `status=complete` in `run_status.csv` indicates that all selected stages completed successfully.

### Two retrieval definitions

| Property | Pooled-profile comparison | Time-stratified retrieval |
|---|---|---|
| Time handling | All input times pooled | Four time combinations per target modality |
| PCA | Each representation's full profile set | Query and candidate profiles jointly, separately for each method/time comparison |
| Query unit | Compound profile or CRISPR target | Compound Broad Sample ID |
| Directions | Compound→CRISPR, Compound→ORF, CRISPR→ORF | Compound→CRISPR and Compound→ORF |
| Weighting | Individual compound–target queries equally weighted; CRISPR→ORF contributes one query per gene | Drug IDs weighted equally within a time comparison |
| Tie rule | Average tied rank | Worst tied rank |
| Correct target | Matching gene | Best annotated target for a multi-target drug |
| Statistical unit | Query observations for displayed MRR/Hit bootstrap intervals; auxiliary gene-level tests retain their separate definition | Paired drug IDs after averaging their four time comparisons |

MRR averages reciprocal target ranks. Hit@K measures whether a correct target is retrieved within K, under the respective weighting rule. The temporal stage's legacy `Recall_at_K` columns represent Hit@K, not the fraction of all annotated targets recovered. The combined summary records `workflow`, `unit`, and `tie_rule`; do not average its two workflows into one MRR.

Step 6 now applies temporal stability filtering automatically to A (annotated) and B (unannotated) candidates. Within each target modality, compound ID, and predicted gene, retain only rank-passing rows when at least 3 of the 4 distinct time comparisons satisfy DeSCORT rank <= 5, Original rank > 20, and rank gain >= 20. Configure `--minimum-time-combinations` (default 3) and `--time-count-mode at-least|exact` in `06_compare.sh`. The main A/B CSVs and candidate evidence overview use this final filter; full rank tables retain all pairs with separate `passes_rank_rule` and `passes_exploratory_rule` flags. Each `filtered_A_candidates_min3_of4/` or `filtered_B_candidates_min3_of4/` folder contains CRISPR/ORF passing-time rows, per-modality mean tables, and `filter_summary.csv`. Means use only passing rows and group by compound name, predicted gene, and SMILES; mean ranks are not reranked. MRR/Hit summaries continue to use all annotated retrieval queries, not the candidate subset. No separate Step 8 invocation is required for these outputs.

### Figure numbering

Figures are numbered in actual export order. A full `comparison temporal` run exports 11 figures: (1) Top-k overlap, (2) distance distributions, (3) pooled MRR, (4) combined Hit@5/10/20, (5–7) modality-specific Hit bars/lines, (8) combined three-panel Hit bars/lines, and (9–11) temporal overall retrieval, MRR, and Hit@5. The distance scatter, four-panel Hit figure, and four individual Hit@K figures are no longer generated; numerical tables remain. Additional formats share the same number. Use `figure_index.csv` to find an export by its descriptive stem. Single-stage runs start their own numbering. Existing historical files are not removed automatically.

### Output

| Relative to `result/06_compare/A549_150epochs/` | Content |
|---|---|
| `REPORT_zh.md` | Integrated report |
| `retrieval_summary_all_workflows.csv` | Both retrieval definitions, explicitly identified |
| `run_parameters.csv` | Resolved run parameters |
| `run_status.csv` | Stage status and failure/completion information |
| `profile_comparison/REPORT_zh.md` | Pooled-profile report |
| `profile_comparison/results/profile_input_alignment.csv` | Profile membership and input-well count differences |
| `profile_comparison/results/paired_gene_distances.csv` | Per-gene paired distances |
| `profile_comparison/results/true_target_retrieval_summary.csv` | Three-direction MRR/Hit summaries |
| `profile_comparison/results/true_target_retrieval_per_query.csv` | Individual compound–target or gene retrieval observations |
| `profile_comparison/results/true_target_retrieval_query_summary.csv` | Query-weighted MRR/Hit summaries used by the current plots |
| `profile_comparison/results/profile_Hit_plot_summary.csv` | Hit means and bootstrap intervals |
| `profile_comparison/results/up_down_classification.csv` | Cosine-sign assignments |
| `profile_comparison/figures/` | Eight current figures in a full run |
| `temporal_retrieval/` | Time-specific ranks, candidate evidence, summaries, and three retrieval figures |
| `temporal_retrieval/{A_annotated_candidates,B_unannotated_candidates_NEEDS_LITERATURE}.csv` | A/B candidate time rows passing both rank and time-stability criteria |
| `temporal_retrieval/filtered_{A,B}_candidates_min3_of4/` | Separate CRISPR/ORF passing-time rows, candidate means, and filter summaries |
| `figure_index.csv` | Sequential figure names and their previous descriptive stems |

After Step 6, pooled-profile figures are saved under `result/06_compare/A549_150epochs/profile_comparison/figures/`, with actual numbered filenames recorded in `figure_index.csv`. These experiment outputs are not included in the package; run the comparison to generate them. Single-stage runs start figure numbering from 1 and write a new index for that invocation. Rerun the temporal stage to apply the integrated filter to historical outputs; deleting the old standalone filter scripts does not update existing CSVs.

## Step 7 — Retrieve Five-Channel Microscopy Fields

[07_get_image.py](07_get_image.py) uses [multimodality/get_image.py](../../src/descort/multimodality/get_image.py). It matches perturbation annotations to `load_data.csv`, resolves public S3 image URLs, downloads the five original TIFF channels, and renders color PNGs.

### Key arguments and presets

Configure the query arrays in [07_get_image.sh](07_get_image.sh).

```bash
compound_queries=()
crispr_queries=(HSP90AB1)
orf_queries=()
```

Set an unused query type to `()`. Gene names match annotated Treatment targets; compound names match `Pert_IName`, ignoring case and punctuation. Compound targets do not imply direct gene editing. For example, `CCG50014` matches `CCG-50014`; DMSO can be requested as a compound query.

| Setting | Default / meaning |
|---|---|
| `annotation` | Existing JUMP pilot annotations |
| `index_dir` | Well-index cache directory |
| `load_data_dir` | Root containing `<batch>/<plate>/load_data.csv` |
| `cell_line` | A549 |
| `batch` | `2020_11_04_CPJUMP1` |
| `plate` | Empty; no additional plate restriction |
| `well` | Empty; no additional well restriction |
| `timepoint` | 96 h |
| `site` | 1; a single-site selector when `all_sites` is false |
| `max_fields` | At most 100 sites total per query across matching wells |
| `all_sites` | `true`; consider all available sites before applying the total cap |
| `all_fields` | `false`; enabling it expands the fields selected within the site |
| `save_composite_tiff` | `false`; optionally retain the ImageJ composite TIFF |
| `java_bin` | `JAVA_BIN` environment variable, otherwise `java`; needed for ImageJ rendering |
| `GET_IMAGE_USE_PROXY` | `true`; set to `false` for direct access |
| `GET_IMAGE_PROXY_URL` | `http://127.0.0.1:7890` by default |
| `dpi` | 600 |
| `output_dir` | `07_get_image_results/` |

### Example

```bash
# Inspect the selected fields before downloading TIFFs.
bash 07_get_image.sh --dry-run

# Download/render the configured queries.
bash 07_get_image.sh

# All wells and sites satisfying the filters, without the max_fields cap.
bash 07_get_image.sh --all-sites --all-fields
```

The dry-run writes a download plan without fetching image TIFFs or rendering. Missing image-location CSVs may still be downloaded. `--sync-metadata` refreshes location metadata; `--rebuild-index` rebuilds the well-index cache. The script reuses existing TIFFs and does not copy the large annotation table into the tutorial directory.

### Output

Each selected field uses the following directory structure.

```text
07_get_image_results/<query>_<type>/<cell_line>/<batch>/time_<hours>h/<plate>/<well>/site_<NN>/
├── raw/                         # Five original TIFF channels
├── DNA_color_<hours>h.png        # Also ER, RNA, AGP, Mito
├── merged_rgb_<hours>h.png
├── figure<N>_channels_and_merged_<hours>h.png
└── manifest.json
```

Query roots also contain `matching_wells.csv`, `download_plan.csv`, and, after rendering, `run_summary.csv`.

Channels use fixed Fiji/ImageJ LUTs and raw-intensity display ranges: Mito/ch1 Red (1078–10191), AGP/ch2 Orange Hot (426–22225), RNA/ch3 Yellow (360–33716), ER/ch4 Green (238–14272), and DNA/ch5 Cyan (238–20508). All five pseudocolored channels are combined using ImageJ Composite Max, taking the maximum separately for each RGB component. The same display ranges are shared across fields; no percentile stretch or post-merge normalization is applied. Raw 16-bit TIFFs are retained. Individual channel and merged PNGs keep their native pixel dimensions; DPI metadata does not add microscope resolution. The montage is rendered at the requested DPI. ImageJ render plans, validation JSON and check logs are temporary; `manifest.json` retains the field/channel provenance needed by downstream re-rendering.

## Output Directory Structure

The supplied analysis and microscopy launchers use these output roots.

```text
result/
├── 05_umap/A549_150epochs/     # Aggregated profiles and UMAP figures
└── 06_compare/A549_150epochs/  # Pooled and temporal retrieval results

07_get_image_results/         # Microscopy fields and download manifests
```

Steps 05–07 number presentation figures in actual export order, starting from `figure1` for each invocation. Formats of the same figure share a number; `figure_index.csv` maps new names to descriptive stems. Plotting checks use automatically cleaned temporary storage. Optional configuration/QA JSON files are omitted; parameters and execution status are recorded in CSV. Profile summaries, temporal settings, metadata-index signatures and microscopy `manifest.json` files are retained because downstream workflows read them. Microscopy channel and `merged_rgb` PNG names remain stable as reusable image assets; the montage is numbered.
