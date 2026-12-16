# 06 — Generate Virtual Cell Profiles from Controls

## Pipeline Overview

```text
    Normalized control Parquet + request CSV + trained predictor
                                 │
                                 ▼
         ┌──────────────────────────────────────────────┐
         │            generate_from_control             │
         │ Validate inputs and the training feature axis │
         │ Sample controls for each requested condition │
         │        Predict perturbed morphology          │
         └──────────────────────┬───────────────────────┘
                                │
                                ▼
                 Generated morphological Parquet
```

## Before You Start

Generate predicted Cell Painting morphological profiles from normalized control profiles, with the perturbations and output counts specified in a CSV file.

This workflow uses a trained **DeSCORTForPerturbPrediction** model. It supports the CRISPR and Compound models used for cell-line transfer and unseen-gene generation. Use the checkpoint and training resources for the intended task. A foundation representation model cannot replace a trained perturbation predictor.

Generation can run independently after training using the trained checkpoint and resources below. The separate training and evaluation workflows live under `cell_line_transfer/` and `unseen_gene_generation/`.

- Entry point: [generate_from_control.py](generate_from_control.py)
- Bash launcher: [generate_from_control.sh](generate_from_control.sh)
- Argument parsing and input validation: [src/descort/vc/generate_from_control.py](../../src/descort/vc/generate_from_control.py)

Follow the [installation guide](../../docs/installation.md), activate the environment, and enter this tutorial directory. The launcher uses a relative Python filename.

```bash
conda activate DeSCORT
cd /absolute/path/tutorials/06_virtual_cell
```

### Required inputs

| Input | Requirement |
|---|---|
| Trained model directory | A compatible perturbation-prediction checkpoint for the intended task |
| Normalized Parquet | Control rows, their perturbation labels, and the numerical morphological features used in training |
| Request CSV | Perturbation labels and the number of profiles to generate for each request |
| Perturbation vocabulary | The training perturbation-name-to-integer-ID mapping |
| Condition vectors | Integer-ID-to-ESM2 vectors for CRISPR, or integer-ID-to-Morgan vectors for Compound |
| Feature vocabulary | The feature-name-to-integer-ID mapping used in training |
| Ordered training feature list | Required if the checkpoint does not save `population_feature_ids` |

Use normalized morphological feature values and match the normalization and feature processing used in training.

The Parquet must contain the label column specified by `--pert_col`. Its controls are selected by exact equality with `--control_label`.

## Step 1 — Prepare the Generation Requests

### Example request CSV

```text
pert_col,number
PSMA1,100
ATP6V0C,50
```

This example requests 100 profiles for `PSMA1` and 50 for `ATP6V0C`.

The CSV column named `pert_col` and the command-line argument `--pert_col` have different roles:

- `--pert_col` specifies the **Parquet label column**, used to identify controls and store generated perturbation labels.
- `--csv_pert_col` specifies the **CSV perturbation column**, defaulting to `pert_col`.

For example, if the CSV also uses `Metadata_Treatment` as its column name, pass `--csv_pert_col Metadata_Treatment`.

`number` must be a nonnegative integer. A zero-count request generates no profiles, but its perturbation and condition vector are still validated. At least one request must have a positive count. Duplicate perturbation rows are processed separately, and their generated counts add up.

For CRISPR, request labels must match the training gene vocabulary. For Compound, use the SMILES strings in the training SMILES vocabulary; do not substitute unmapped drug names. Quote SMILES containing commas according to CSV rules. The script uses existing condition vectors and does not calculate new ESM2 or Morgan vectors.

## Step 2 — Confirm the Training Feature Order

The script uses the checkpoint's saved `population_feature_ids` preferentially.

The current CRISPR fine-tuning entry point does not explicitly save this field. For checkpoints without it, supply `--need_feature_list_pkl` containing the **actual ordered feature names used in training**. Do not substitute an arbitrary Parquet column order or an unordered feature-selection list.

The feature vocabulary must match training. For checkpoints without a saved axis, the same ordered-feature-list requirement applies to Compound models as well.

## Step 3 — Generate Perturbed Profiles

### Key arguments

| Argument | Meaning or default |
|---|---|
| `--pretrained_model_path` | Trained perturbation-prediction model directory for the intended task |
| `--parquet_path` | One normalized morphological feature Parquet |
| `--csv_path` | One generation-request CSV |
| `--pert_col` | Parquet label column used to select controls and store requested perturbations |
| `--control_label` | `nontargeting`; exact match, replace with the actual control label |
| `--csv_pert_col` | CSV perturbation column; default `pert_col` |
| `--number_col` | CSV count column; default `number` |
| `--perturbation2index_pkl` | Training perturbation-name-to-integer-ID mapping |
| `--index2condition_pkl` | Integer-ID-to-condition-vector mapping: ESM2 for CRISPR, Morgan for Compound |
| `--feature2index_pkl` | Training feature-name-to-integer-ID mapping |
| `--need_feature_list_pkl` | Ordered training feature list; required when the checkpoint lacks `population_feature_ids` |
| `--output_path` | Output filename ending in `.parquet` |
| `--batch_size` | 64 |
| `--device` | `cuda:0`; use `--device cpu` for CPU inference |
| `--seed` | 42 |
| `--replacement` | `auto`, `never`, or `always`; default `auto` |
| `--overwrite` | Allow replacement of an existing output file; refused by default |

### Example

Replace the example paths with your actual inputs and outputs.

#### CRISPR

```bash
bash generate_from_control.sh \
  --pretrained_model_path /absolute/path/crispr/models \
  --parquet_path /absolute/path/normalized_profiles.parquet \
  --csv_path /absolute/path/generation_requests.csv \
  --pert_col Metadata_Foci_Barcode_MatchedTo_GeneCode \
  --control_label nontargeting \
  --perturbation2index_pkl /absolute/path/gene2index.pkl \
  --index2condition_pkl /absolute/path/index2esm2.pkl \
  --feature2index_pkl /absolute/path/feature2index.pkl \
  --need_feature_list_pkl /absolute/path/training_feature_order.pkl \
  --output_path /absolute/path/crispr_generated.parquet
```

#### Compound

Use the same launcher with the Compound model, label column, and condition resources:

```bash
bash generate_from_control.sh \
  --pretrained_model_path /absolute/path/compound/models \
  --parquet_path /absolute/path/compound_normalized.parquet \
  --csv_path /absolute/path/compound_requests.csv \
  --pert_col Metadata_SMILES \
  --control_label nontargeting \
  --perturbation2index_pkl /absolute/path/smiles2index.pkl \
  --index2condition_pkl /absolute/path/index2morgan.pkl \
  --feature2index_pkl /absolute/path/feature2index.pkl \
  --output_path /absolute/path/compound_generated.parquet
```

`Metadata_SMILES` is an example label column. Use the column and control label actually present in your Parquet. The CSV still defaults to `pert_col,number`, with perturbation values matching the training SMILES vocabulary. Add `--need_feature_list_pkl /absolute/path/training_feature_order.pkl` if this checkpoint has no saved feature axis.

### Sampling behavior

For each CSV request:

- `auto`: sample controls without replacement if the requested count fits the control pool; otherwise sample with replacement.
- `never`: sample without replacement; fail if the requested count exceeds the pool.
- `always`: sample with replacement.

Requests are sampled independently and may reuse the same controls. All rows matching the control label form one pool, without further grouping by plate, batch, or cell line. Filter the input Parquet first if you need to restrict the control source.

The sequence length comes from the checkpoint's `max_seq_len`. Excess features are truncated from the end of the ordered axis, with a log message. Shorter inputs are padded, but padding is not exported. Features are not randomly sampled. Missing required features, NaN values, and infinite values in the selected control features cause errors.

The model determines whether predictions are direct or residual. Do not add the controls again outside the model.

### Output

The output contains exactly the sum of the CSV `number` values, preserving request order. Only generated profiles are saved; original controls, observed perturbation profiles, and mean baselines are not appended.

| Output columns | Content |
|---|---|
| Numerical feature columns | Predicted morphological values, in the effective input feature order |
| Column named by `--pert_col` | Requested perturbation label from the CSV |
| Other original `Metadata_` columns | Metadata inherited from the sampled controls; these describe the source controls, not experimental annotations for the requested perturbation |
| `Metadata_Generation_ControlRow` | Zero-based position of the sampled control row in the original Parquet |
| `Metadata_Generation_ControlLabel` | Label used to select the control |
| `Metadata_Generation_RequestRow` | Zero-based CSV request row, excluding the header |
| `Metadata_Generation_ConditionIndex` | Integer ID of the requested perturbation condition |

The output is written to a temporary file and moved to the requested destination only after successful completion. Existing output files are protected unless `--overwrite` is supplied.
