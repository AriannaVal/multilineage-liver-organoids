# Reproducing the benchmark

## Environment

The recorded benchmark used R 4.5.0 and Seurat 5.3.0. Required packages are `Seurat`, `Matrix`, `future`, `dplyr`, `ggplot2` and `patchwork`; raw-reference preparation also needs `rhdf5`. The figure-only scripts require `ggplot2` and `patchwork`. Exact dependency locking is not supplied; numerical differences may occur with different library versions.

## Required external inputs

Use an existing analysis input directory with the original relative layout:

```text
INPUT/
  query_mapping_input.rds
  references/                         # deposited matrices / annotations
    Velazquez/DesLO_D17_author_clusters.csv
  mapping/
    references/
      Carolina.rds
      Saiki.rds
      Velazquez_DesLO.rds
    paper_guided/
      Carolina/
      Saiki/
    Velazquez_DesLO/
```

Each result directory contains `query_predictions.csv`, `reference_coordinates_metadata.rds` and `sample1_mapping.rds` through `sample4_mapping.rds`. These large objects are not included. `query_mapping_input.rds` must contain the original RNA counts, sample labels and original query annotations. Raw mode additionally requires the original downloaded matrices in the layout specified in the script and the frozen curated reference objects for membership validation.

## Regenerate three-reference figures and summaries

Run from any directory, replacing paths with your own:

```sh
Rscript /path/to/repository/scripts/benchmark/reproduce_benchmark.R /path/to/INPUT figures /path/to/new-results
```

This reads saved predictions and coordinates without rerunning anchors. Use a new output directory to keep the deposited outputs unchanged.

## Recompute mapping from frozen reference objects

```sh
Rscript /path/to/repository/scripts/benchmark/reproduce_benchmark.R /path/to/INPUT mapping /path/to/new-run
```

The output directory must not already exist. The script processes Carolina, Saiki and DesLO only, preserves query annotations and applies the original paper-guided annotation update. It uses symbolic links and therefore expects a Unix-like environment. The `references/` directory, including the DesLO author annotation file, is required even in mapping mode.

The optional `raw` mode rebuilds references before mapping and checks exact cell/cluster membership against the frozen curated references. It intentionally stops if those memberships differ; manual labels must not be assigned to different cluster IDs. A complete raw-data rerun was not performed for this repository preparation.

## Figure 2

In R:

```r
source("/path/to/repository/scripts/benchmark/figure_2.R")
ricostruisci_figura("/path/to/INPUT", cartella_output = "/path/to/new-figures")
```

This reads saved coordinates and writes a vector PDF. It refuses to overwrite an existing output with the same name.

## Figure S1

From the external input directory:

```sh
cd /path/to/INPUT
Rscript /path/to/repository/scripts/benchmark/figure_S1.R
```

The existing script writes to `supplementary_figure_S1/` and `output/pdf/` beneath that working directory. Use a working copy if you need to preserve previous figure exports. It does not recalculate mapping.

`S1_AB_percentages.csv` contains the displayed distributions: supported fine identities, low-confidence assignments and unresolved assignments. Denominators include all cells of each original query population. `S1_all_predictions_by_support.csv` retains predictions at all support levels. `S1_C_confidence.csv` contains overall support counts. Colours are reference-specific and do not imply biological equivalence.

## Verification scope

The saved Figure S1 input fingerprints still match the three current prediction files. Repository checks cover script syntax, file provenance and aggregate consistency; they are not a new end-to-end rerun or biological validation. Existing results have been copied without changing predictions, scores or coordinates.
