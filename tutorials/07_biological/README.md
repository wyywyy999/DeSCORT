# 07 — Biological Interpretation of Morphological Representations

## Pipeline Overview

```text
DeSCORT embeddings + normalized morphology + annotations
    ├── 01_umap_analysis: hit enrichment, PCA/UMAP, pathway distances, neighbors
    ├── 02_CORUM_STRING: known-complex and interaction-pair similarity
    └── 03_de_cluster: clustering, differential morphology, cluster enrichment
            └── results/cluster_pathway_complex_enrichment.csv
                    └── 04_cluster_enrichment: cluster enrichment bubble plots
```

Steps 1–3 analyze the profile inputs independently. The Step 3 example reuses pathway memberships exported in Step 1. Step 4 reads the enrichment table produced by Step 3.

## Before You Start

Complete [data preprocessing](../01_preprocess_data/README.md), then extract DeSCORT embeddings with `04_run_emb.sh` in [pretraining](../02_pretrain/README.md) or `03_run_emb.sh` in [fine-tuning](../03_finetune/README.md). Set the biological analysis `--model-input` to the directory containing those embedding Parquet files and `--original-input` to the corresponding normalized morphology files.

This tutorial uses **cpg0021 A549 DMEM** as the example. Both inputs must preserve the gene and guide metadata needed for aggregation. It compares DeSCORT representations with original morphological features; it does not load a model or generate embeddings.

Activate the environment and enter this tutorial directory. Set `PYTHON_BIN` to the active Python for the launchers that default to a machine-specific interpreter.

```bash
conda activate DeSCORT
cd /absolute/path/tutorials/07_biological
export PYTHON_BIN="$(command -v python)"
```
Replace `/absolute/path/...` with actual absolute paths. The examples explicitly override the experiment input/output presets.

### Required inputs

| Input | A549 example requirements |
|---|---|
| DeSCORT embedding Parquet | `emb_0` through `emb_255` and gene/guide metadata |
| Normalized morphology Parquet | Matching plates and gene/guide metadata, with numerical morphology features |
| Gene column | `Metadata_Foci_Barcode_MatchedTo_GeneCode` |
| Guide column | `Metadata_Foci_Barcode_MatchedTo_Barcode` |
| Negative-control label | `nontargeting` |
| Hit list | `A549_DMEM_hits.xlsx`, with gene names in column `Gene` |
| Morphology feature list | `cpg0021_A549_union_feature_1382.pkl`; candidate feature names |
| Manual annotations | `annotated_gene_sets.json` |
| Full pathway JSON | Offline `database → pathway → gene list` mapping, such as a previous `gene_sets_used.json` |
| CORUM table | Tab-separated complex membership, including `subunits(Gene name)` |
| STRING table | CSV containing `protein1`, `protein2`, and `combined_score`, using matching gene symbols |

The example uses plates `CP186A CP186B CP186C CP186D CP186E CP186F CP186G CP186H CP186N`. Input directories must directly contain the selected Parquet files: these biological entries do not recursively search subdirectories. Passing `--plates` without values removes the plate-name filter.

Ensure the hit-list file exists. Step 1 enrichment requires a nonempty hit subset smaller than the background; using all genes as the query cannot define hit over-representation.

Optional helpers from the original project are listed below for reference. These files are outside this checkout.

| Helper | Purpose |
|---|---|
| `export_figure12_illustrator.py` | Re-export cached Figure 12 with individually editable vector marks and optional outlined text for Illustrator. |
| `plot_figure12_alternatives.py` | Export alternative line, heatmap, and lollipop views of cached Figure 12 statistics. |
| `run_three_contexts.py` / `run_three_contexts.sh` | Batch-run selected steps for A549 DMEM, HeLa DMEM, and HeLa HPLM, with input checks and resume support. |

For new neighbor queries, use `bash 01_umap_analysis.sh --stage query --query-gene GENE1 GENE2` with the matching dataset paths.

## Step 1 — Analyze Gene Profiles, Pathway UMAPs, and Neighbors

The workflow averages profiles within gene/guide groups, then takes the median across guides for each gene. It performs PCA separately for DeSCORT and original morphology, retaining 95% variance. Pathway compactness is measured using distances in PCA space; UMAP provides the two-dimensional visualization.

Step 1 retains only significantly enriched pathways with at least 5 shared valid hit genes, including custom ANNOTATED sets. It uses the common finite measured genes as the background and the common valid hits as the query. One-sided hypergeometric P values are BH-adjusted across all terms within each database before applying the overlap-size filter; the default cutoff is adjusted P < 0.05 (`--enrichment-fdr`). Both representations use identical query genes. `pathway_enrichment.csv` records every tested term, and `enrichment_background_genes.csv` / `enrichment_query_genes.csv` record the gene lists. Distance tables include enrichment P values, adjusted P values, and fold enrichment. Rerun `--stage all` to regenerate older cached results; compactness ranking and plot fractions apply only after enrichment filtering.

The supplied preset uses `--compact-percentile 100` and `--top-fraction 1.0`: all significant terms meeting the size criteria enter the distance analysis. `--pathway-plot-fraction 0.05` draws only the most compact 5% per GO/KEGG database (rounded up), while all eligible ANNOTATED sets are drawn. This plotting fraction is not a P-value threshold. Comparison summaries use one mean distance per matched pathway and a one-sided paired Wilcoxon test for smaller DeSCORT distances. Shared genes and GO hierarchy make these pathway-level tests exploratory. Enrichment significance and distance-comparison significance answer different questions.

### Key arguments and presets

| Argument | Supplied Bash preset / meaning |
|---|---|
| `--model-input` | Embedding input directory |
| `--original-input` | Normalized morphological input directory |
| `--output-dir` | Independent output directory for this step |
| `--hit-file` | Hit file |
| `--hit-column` | `Gene` column |
| `--original-features-pkl` | Candidate original morphology features |
| `--annotated-gene-sets` | Manual pathway annotations |
| `--gene-sets-json` | Offline full pathway mapping; otherwise use library JSON caches, then local GSEApy GMT caches, then Enrichr |
| `--gene-column` | Gene metadata column used for gene-level aggregation |
| `--guide-column` | Guide metadata column used for gene-level aggregation |
| `--plates` | The nine A549 plates listed above |
| `--model-feature-prefix` | `emb_` |
| `--model-feature-dim` | 256 |
| `--pca-variance` | 0.95 |
| `--umap-n-neighbors` | 10 |
| `--umap-min-dist` | 0.05 |
| `--umap-metric` | `cosine` |
| `--distance-metric` | `cosine` for pathway distances |
| `--min-go-kegg-genes` | At least 5 selected genes per GO/KEGG pathway |
| `--max-go-kegg-genes` | 0: no upper limit on overlapping selected genes |
| `--min-annotated-genes` | 5 |
| `--enrichment-fdr` | 0.05; BH-adjusted enrichment P must be below this value |
| `--query-gene` | Bash enables queries for `B4GALT1 VPS18`; examples can override this |
| `--pathway-plot-fraction` | 0.05 for GO/KEGG; ANNOTATED plots all eligible sets |
| `--compact-percentile` | 100; no additional compactness cutoff |
| `--top-fraction` | 1.0; compare all strictly matched eligible pathways |
| `--query-top-n` | Retrieve 20 neighbors for each query gene |
| `--seed` | 42 |
| `--threads` | 8 |
| `--memory-limit` | `24GB` |
| `--stage` | `all`, `model`, `original`, `compare`, `check`, `combined-plot`, or `query` |

### Example

```bash
bash 01_umap_analysis.sh \
  --model-input /absolute/path/embeddings/A549_DMEM \
  --original-input /absolute/path/normalized_profiles/A549_DMEM \
  --output-dir /absolute/path/biological/A549_DMEM/01_umap \
  --hit-file /absolute/path/annotations/A549_DMEM_hits.xlsx \
  --hit-column Gene \
  --original-features-pkl /absolute/path/selected_features/cpg0021_A549_union_feature_1382.pkl \
  --annotated-gene-sets /absolute/path/annotations/annotated_gene_sets.json \
  --gene-sets-json /absolute/path/annotations/gene_sets_used.json \
  --corum-file /absolute/path/annotations/CORUM_humanComplexes.txt \
  --string-file /absolute/path/annotations/STRING_data.csv \
  --dataset-name A549_DMEM \
  --plates CP186A CP186B CP186C CP186D CP186E CP186F CP186G CP186H CP186N \
  --pca-variance 0.95 \
  --query-gene PSMA1 ATP6V0C \
  --query-top-n 20 \
  --stage all
```

Use `--stage check` with the same paths before a full run. It inspects profile schemas and manual-annotation existence, but does not validate the complete offline pathway JSON. Use a fixed annotation snapshot when reproducing an experiment.

### Output

| File relative to `01_umap/` | Content |
|---|---|
| `gene_sets_used.json` | Full pathway mapping used by the run |
| `pathway_enrichment.csv` | Every tested term with overlap, enrichment P, database-wise BH-adjusted P, and fold enrichment |
| `enrichment_background_genes.csv` | Common finite measured genes used as the enrichment background |
| `enrichment_query_genes.csv` | Common valid hit genes used as the enrichment query |
| `model/results/hit_gene_profiles.parquet` | Selected valid DeSCORT gene profiles |
| `original/results/hit_gene_profiles.parquet` | Selected valid original morphology gene profiles |
| `model/results/global_hit_gene_UMAP.csv` | DeSCORT gene-level UMAP coordinates |
| `model/results/pathway_distance_df_model.csv` | DeSCORT pathway distances and members |
| `comparison/all_strict_pathways.csv` | Paired pathways with gene-set consistency information |
| `comparison/top_strict_pathways.csv` | Pathway subset selected for comparison |

![Existing A549 DeSCORT pathway UMAP](../../result/07_biological/A549_DMEM/pathway_umap.png)

For nearest-neighbor analysis only, rerun the example with `--stage query`. To redraw saved combined pathway UMAPs after a completed run, use `--stage combined-plot` and the same output directory. The Python entry skips neighbor analysis if no query gene is supplied, whereas the Bash preset already supplies two genes.

## Step 2 — Validate CORUM Complexes and STRING Interactions

This step selects valid hit genes common to both representations, fits PCA separately, L2-normalizes gene vectors, and calculates background-corrected cosine similarities. CORUM subtracts the mean of non-co-complex pairs in its CORUM gene universe; STRING subtracts the mean of nonedges among the selected genes. These similarity calculations do not perform pathway over-representation tests. The STRING line uses five fixed corrected-similarity intervals spanning [-1, 1], and plots mean STRING combined score with 1.96 × SEM error bars; the historical filename still contains `quantiles`. Its intermediate representation is specific to this analysis.

### Key arguments and presets

| Argument | Supplied Bash preset / meaning |
|---|---|
| `--model-input` | Embedding input directory matching Step 1 |
| `--original-input` | Normalized morphological input directory matching Step 1 |
| `--hit-file` | Hit table matching Step 1 |
| `--original-features-pkl` | Candidate morphology features |
| `--corum-file` | CORUM complex membership table |
| `--string-file` | STRING interaction table |
| `--output-dir` | CORUM/STRING output directory |
| `--pca-variance` | 0.95 |
| `--corum-min-coverage` | 0.333; coverage criterion for CORUM complexes |
| `--string-low-score` | 300; lower score threshold used in analysis |
| `--string-high-score` | 700; upper score threshold used in analysis |
| `--string-chunk-size` | 500000 |
| `--pair-chunk-size` | 50000 |
| `--seed` | 20260918 |
| `--threads` | 8 |
| `--memory-limit` | `24GB` |
| `--stage` | Includes `all`, `check`, `corum-plot`, and `string-plot` |

### Example

```bash
bash 02_CORUM_STRING.sh \
  --model-input /absolute/path/embeddings/A549_DMEM \
  --original-input /absolute/path/normalized_profiles/A549_DMEM \
  --output-dir /absolute/path/biological/A549_DMEM/02_CORUM_STRING \
  --hit-file /absolute/path/annotations/A549_DMEM_hits.xlsx \
  --original-features-pkl /absolute/path/selected_features/cpg0021_A549_union_feature_1382.pkl \
  --corum-file /absolute/path/annotations/CORUM_humanComplexes.txt \
  --string-file /absolute/path/annotations/STRING_data.csv \
  --dataset-name A549_DMEM \
  --plates CP186A CP186B CP186C CP186D CP186E CP186F CP186G CP186H CP186N \
  --pca-variance 0.95 \
  --corum-min-coverage 0.333 \
  --string-low-score 300 \
  --string-high-score 700 \
  --stage all
```

Use `--stage check` with these paths before calculation. Use `--stage corum-plot` or `--stage string-plot` to redraw figures from existing result tables in the same output directory.

### Output

| File relative to `02_CORUM_STRING/` | Content |
|---|---|
| `results/common_selected_genes.csv` | Genes used in both representations |
| `all.log` | Input and processing records |
| `results/CORUM_background_corrected.csv` | Background-corrected CORUM similarities |
| `results/STRING_background_corrected.csv` | Background-corrected STRING similarities |
| `results/metrics.csv` | Evaluation metrics |
| `results/paired_change_summary.csv` | Summary of paired representation comparisons |
| `figures/figure1_CORUM_background_corrected_distribution.png` | CORUM similarity distribution |
| `figures/figure2_STRING_similarity_quantiles_line.png` | STRING similarity-bin curves |

The full run exports only these two figures (also in the requested PDF/SVG formats). Numerical metrics and paired-comparison tables are retained. Plot-only stages number their single export from Figure 1.

![Existing A549 CORUM similarity distribution](../../result/07_biological/A549_DMEM/corum_similarity.png)

## Step 3 — Cluster Representations and Analyze Differential Morphology

Clustering uses DeSCORT PCA representations without pathway labels as inputs. Original morphology explains feature differences between those clusters. The workflow also computes biological-pair support, pathway/complex enrichment, and nearest-neighbor tables, with an original-feature clustering comparison.

For cluster enrichment, the query is one cluster and the background is the shared valid gene set participating in clustering. The code applies one-sided Fisher exact tests and BH correction across all cluster–term tests within each database, separately for DeSCORT and Original. Figure 9 counts tests with adjusted P < 0.05, so one term significant in two clusters counts twice. Unlike Step 1, it does not require at least five overlapping genes in each cluster: the five-gene GO/KEGG filter applies to term membership in the full clustering universe. Significant cluster overlaps can be smaller. `--de-fdr` controls differential morphology features, not this fixed 0.05 enrichment-count threshold.

Differential morphology compares each DeSCORT cluster against the remaining genes using a two-sided pooled-variance t test, with BH correction across features within each cluster. Displayed feature selection also applies the configured Cohen's d and mean-difference cutoffs. Figure 12 summarizes saved biological-unit mean distances with equal weight per unit; these units are not restricted to FDR-significant enrichments. This differs from Step 1's significant-hit-pathway selection.

### Prepare a pathway membership snapshot

The cluster workflow needs a CSV containing `database`, `pathway`, and `genes`. To use the same full annotations as Step 1, convert that run's `gene_sets_used.json`:

```python
from pathlib import Path
import json
import pandas as pd

source = Path("/absolute/path/biological/A549_DMEM/01_umap/gene_sets_used.json")
output = Path("/absolute/path/biological/A549_DMEM/annotations/pathway_membership.csv")
sets = json.loads(source.read_text())
rows = []
for database, pathways in sets.items():
    for pathway, genes in pathways.items():
        members = list(dict.fromkeys(str(g).strip() for g in genes
                                    if g is not None and str(g).strip()))
        if members:
            rows.append({"database": database, "pathway": pathway,
                         "genes": ";".join(members)})
output.parent.mkdir(parents=True, exist_ok=True)
pd.DataFrame(rows, columns=["database", "pathway", "genes"]).to_csv(output, index=False)
print(output)
```

This creates membership annotations, not pathway distances. The cluster workflow ignores distance/rank columns if present. To reproduce a historical experiment exactly, supply its original snapshot; a newly generated annotation scope can differ.

### Key arguments and presets

| Argument | Supplied Bash preset / meaning |
|---|---|
| `--model-input` | Embedding input directory matching Step 1 |
| `--original-input` | Normalized morphological input directory matching Step 1 |
| `--hit-file` | Hit table matching Step 1 |
| `--pathway-snapshot` | Membership CSV prepared above; specify explicitly for this run |
| `--selected-pathways-json` | List of `[database, pathway]` pairs; supplied JSON must remain available |
| `--corum-file` | CORUM complex membership table |
| `--string-file` | STRING interaction table |
| `--output-dir` | Cluster-analysis output directory |
| `--n-clusters` | 10; override for another experiment |
| `--stability-seeds` | 5 |
| `--kmeans-n-init` | 20 |
| `--de-fdr` | 0.05 |
| `--min-cohens-d` | 0.5 |
| `--min-mean-difference` | 0.2 |
| `--pair-permutations` | 200 |
| `--cluster-permutations` | 200 |
| `--case-random-repeats` | 10000 |
| `--pathway-random-repeats` | 10000 |
| `--seed` | 20260926 |
| `--umap-seed` | 42 |
| `--stage` | `all`, `check`, `plot`, or `query` |

### Example

```bash
bash 03_de_cluster.sh \
  --model-input /absolute/path/embeddings/A549_DMEM \
  --original-input /absolute/path/normalized_profiles/A549_DMEM \
  --output-dir /absolute/path/biological/A549_DMEM/03_de_cluster \
  --hit-file /absolute/path/annotations/A549_DMEM_hits.xlsx \
  --original-features-pkl /absolute/path/selected_features/cpg0021_A549_union_feature_1382.pkl \
  --corum-file /absolute/path/annotations/CORUM_humanComplexes.txt \
  --string-file /absolute/path/annotations/STRING_data.csv \
  --pathway-snapshot /absolute/path/biological/A549_DMEM/annotations/pathway_membership.csv \
  --selected-pathways-json ./03_de_cluster_selected_pathways.json \
  --dataset-name A549_DMEM \
  --plates CP186A CP186B CP186C CP186D CP186E CP186F CP186G CP186H CP186N \
  --n-clusters 10 \
  --de-fdr 0.05 \
  --min-cohens-d 0.5 \
  --min-mean-difference 0.2 \
  --stage all
```

Use `--stage check` first. After a completed run, `--stage plot` redraws cached figures, while `--stage query --query-gene PSMA1 ATP6V0C` exports query tables from the saved neighbor table. Cluster IDs depend on the data and settings; do not transfer their biological interpretation between runs without checking membership.

### Output

| File relative to `03_de_cluster/` | Content |
|---|---|
| `results/gene_cluster_assignment.csv` | Gene assignments for DeSCORT and original-feature clustering |
| `results/cluster_differential_features.csv` | Differential morphology features for DeSCORT clusters |
| `results/cluster_pathway_complex_enrichment.csv` | Enrichment table used by Step 4 |
| `results/cluster_top_biological_terms.csv` | Leading biological terms per cluster/database |
| `results/biological_pair_support.csv` | Biological-pair support results |
| `all.log` | Analysis summary |
| `figures/figure1_unsupervised_clusters.png` | Cluster UMAP |
| `figures/figure3_differential_feature_heatmap_clustered.png` | Differential morphology heatmap |

![Existing A549 DeSCORT clusters](../../result/07_biological/A549_DMEM/embedding_clusters.png)

## Step 4 — Plot Enrichment for Selected Clusters

This step reads Step 3's enrichment table. It does not rerun clustering or recalculate BH correction. The current Bash and Python entry presets select all ten DeSCORT clusters, IDs `0 1 2 3 4 5 6 7 8 9`; override `--cluster` for another experiment.

### Key arguments

| Argument | Meaning |
|---|---|
| `--enrichment-file` | `cluster_pathway_complex_enrichment.csv` from Step 3 |
| `--output-dir` | Root directory for enrichment figures and selected tables |
| `--cluster` | One or more DeSCORT cluster IDs |
| `--top-n` | Maximum plotted terms per cluster; preset 10 |
| `--fdr` | Threshold for existing database-wise BH-adjusted values; preset 0.05 |
| `--p-value-mode` | `raw` by default, or `adjusted` |
| `--figure-formats` | Preset `pdf svg png` |
| `--png-dpi` | 400 |

### Choose the plotting mode

| Mode | Plot selection and ranking | Bubble color | Output subdirectories |
|---|---|---|---|
| `raw` | Raw `p_value < 0.05`, ascending raw P | `−log10(p_value)` | `results/`, `figures/` |
| `adjusted` | Existing `p_adj_BH_within_database < --fdr`, ascending adjusted P | `−log10(p.adjust)` | `results_p.adjust/`, `figures_p.adjust/` |

In both modes, the exported `cluster*_DeSCORT_enrichment_significant.csv` uses the existing BH-adjusted values and `--fdr`. Thus, in raw mode, plotted terms and BH-significant exported terms need not be the same. `GeneRatio = overlap_n / cluster_size`, and bubble area represents `Count = overlap_n`.

The default raw-P bubble plots must not be described as FDR-significant enrichment plots. Use `--p-value-mode adjusted` when every plotted term must meet the BH-adjusted threshold. No new five-gene overlap filter is applied by Step 4. `--color-scale individual` is the default; use `shared` for a common color scale across requested clusters. Pathway labels are on the x axis by default (`--pathway-axis x`).

### Example

Plot raw-P-ranked enrichment:

```bash
bash 04_cluster_enrichment.sh \
  --enrichment-file /absolute/path/biological/A549_DMEM/03_de_cluster/results/cluster_pathway_complex_enrichment.csv \
  --output-dir /absolute/path/biological/A549_DMEM/04_cluster_enrichment \
  --cluster 2 3 4 \
  --top-n 10 \
  --fdr 0.05 \
  --p-value-mode raw \
  --figure-formats pdf svg png \
  --png-dpi 400
```

Run the same command with `--p-value-mode adjusted` for adjusted-P filtering, ranking, and coloring. The directory suffix keeps both modes' results separate. If a cluster has no eligible terms, raw mode skips its bubble plot; adjusted mode exports a figure stating that no significant enrichment was found.

### Output

For raw mode, paths relative to `04_cluster_enrichment/` include:

| File | Content |
|---|---|
| `results/cluster3_DeSCORT_enrichment_significant.csv` | BH-significant terms for cluster 3 |
| `analysis.log` | Selection counts, plotting mode, and ranking details |
| `figures/figureN_cluster3_enrichment_bubble.png` | Cluster 3 bubble plot; N follows actual export order |
| `figures/figureN_cluster3_enrichment_bubble_data.csv` | Eligible terms; `plotted` marks displayed terms |

Adjusted mode uses the corresponding `_p.adjust` directories and suffixed parameter/log filenames.

<img src="../../result/07_biological/A549_DMEM/cluster3_enrichment.png" alt="Existing A549 cluster 3 enrichment bubble plot" width="600">

## Output Directory Structure

Scripts 01–04 use opaque black (`#000000`) axes, ticks, and ordinary text. Data colors, designated pathway/cluster labels, and labels inside channel bars retain their plotting styles. The shared export helper does not force every data line or error bar to black. Existing files require re-export to adopt the current style.

Scripts 01–04 number figures consecutively from `figure1` in their actual export order within each invocation. All formats of one figure share a number. The output root contains `figure_index.csv`, mapping current names to the previous descriptive stems; a plot-only invocation numbers its own exports afresh. Plotting checks still run in automatically cleaned temporary storage, without persistent `qa/` or `qa_p.adjust/` directories. Optional parameter, validation and summary JSON outputs are omitted: parameters are saved as CSV and summaries are logged. Pathway gene sets, redraw inputs and numerical cache metadata required by later stages are retained. Use `figure_index.csv` to look up the descriptive filenames shown in the step examples.

The existing A549 DMEM results use this final layout:

```text
result/
├── 01_umap_analysis/cpg0021_A549_DMEM/
│   ├── model/{results,figures}/
│   ├── original/{results,figures}/
│   ├── comparison/
│   ├── library_cache/
│   └── gene_sets_used.json
├── 02_CORUM_STRING/
│   ├── results/{model,original}/
│   ├── figures/
│   └── figure_index.csv
├── 03_de_cluster/hit_10_cluster/
│   ├── results/profiles/{model,original}/
│   ├── figures/
│   └── figure_index.csv
└── 04_cluster_enrichment/hit_10_cluster/
    ├── results/, figures/
    └── results_p.adjust/, figures_p.adjust/
```

Use the output tables listed above and each run's `figure_index.csv` to locate figures. The supplied Step 2 preset writes directly to `result/02_CORUM_STRING/`; change `--output-dir` to separate experiments. Step 1's HeLa reruns are stored in the sibling directories `01_umap_analysis/cpg0021_HeLa_DMEM/` and `01_umap_analysis/cpg0021_HeLa_HPLM/`. Files from historical exports or external figure reviews are not all regenerated by a single `all` run.
