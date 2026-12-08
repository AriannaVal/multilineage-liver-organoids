# Wesley primary-liver benchmark

Additional comparison with the primary fetal/adult liver data from [Wesley et al. (2022)](https://doi.org/10.1038/s41556-022-00989-7), using the same Seurat mapping workflow and parameters as the organoid benchmarks.

## Reference and scope

The reference combines four author-deposited compartments: hepatocytes/hepatoblasts, cholangiocytes/hepatoblasts, endothelial cells and stellate cells. Kupffer cells are excluded **before** normalization, variable-feature selection, PCA and UMAP. This is a restricted primary-tissue reference, not the complete atlas. Absence of macrophage predictions follows from this restriction and does not establish accuracy or exclude macrophage identity independently.

Author state labels are read from `cell`, or `new_cell` for stellate cells. HB1/HB2 are grouped as `Hepatic progenitor` in broad-lineage summaries; the detailed author labels remain available. Fine-state and broad-lineage predictions are transferred separately and their winning labels need not coincide. Shared barcodes are deduplicated; barcodes with conflicting author states are excluded and recorded.

Deposited compartment UMAPs are not combined or used for query projection. A new reference UMAP with a fitted projection model is computed, as in the other benchmarks. It is not a reproduction of the published atlas embedding.

## External inputs

Download the four processed AnnData files from the [author portal](https://cellatlas.io/studies/liver-development). The direct URL pattern is:

```text
https://storage.googleapis.com/haniffalab/liver-development/primary_cell_types/NAME_primary_ad.h5ad
```

Replace `NAME` with `Hepatocytes`, `Cholangiocytes`, `Endothelial` or `Stellate`. See [input fingerprints](../../docs/wesley_input_checksums.csv). These are processed retained-gene matrices, not full raw sequencing libraries. The script reverses log1p and verifies the integer-count round trip before normalization. Only genes measured in all four matrices are combined.

Use this layout in a separate analysis directory:

```text
WORK/
  query_mapping_input.rds
  references/Wesley/
    Hepatocytes_primary_ad.h5ad
    Cholangiocytes_primary_ad.h5ad
    Endothelial_primary_ad.h5ad
    Stellate_primary_ad.h5ad
  mapping/references/
```

The query is the original Seurat object containing RNA counts and `sample`, `query_label`, `query_lineage` metadata: 52,819 cells, four samples (`sample1`–`sample4`) and 13 original populations. It is an external input, as in the three-reference workflow. Query labels are restored after mapping and do not determine reference annotations.

## Execution

Recorded environment: R 4.5.0, Seurat 5.3.0, SeuratObject 5.1.0, Matrix 1.7-3 and rhdf5 2.52.1. Also requires `future`, `ggplot2`, `patchwork`, and Python 3 (standard library). Exact dependency locking is not provided.

From `WORK`, using an absolute path to this repository:

```sh
mkdir -p mapping/references
Rscript /path/to/repository/scripts/wesley/01_prepare_reference.R
Rscript /path/to/repository/scripts/wesley/02_map_query.R
Rscript /path/to/repository/scripts/wesley/03_plot_results.R
python3 /path/to/repository/scripts/wesley/04_benchmark_table.py
Rscript /path/to/repository/scripts/wesley/05_supplementary_figure.R
```

Use a fresh work directory for a full rerun. Mapping resumes from existing per-sample results; do not reuse cached results after changing inputs or settings. Preparation and figure/table exports overwrite their own outputs.

The preparation retains cells with ≥200 detected genes and ≤20% mitochondrial expression, uses LogNormalize and 3,000 initial variable genes, excludes MT/RPL/RPS/ENSG features, and computes 30 PCs and UMAP with seed 42. Mapping is run separately for each query sample with `pcaproject`, `k.anchor=5`, `k.filter=NA`, and `MapQuery`. Supported broad-lineage assignments require score ≥0.50 and top-two margin ≥0.15; unresolved labels take precedence. These thresholds describe transfer support, not calibrated annotation accuracy.

## Outputs and verification

Analysis objects, per-cell predictions and audit records are saved under `mapping/Wesley_noKupffer/`. Figures and summary tables are saved under `revision_wesley_noKupffer/`. The detailed benchmark table includes population, reference, assigned broad lineage, support category, count, denominator and percentage; all query cells are included in each population denominator.

The final script combines the reference UMAP, query projection and assignment heatmap into a three-panel supplementary figure, exported as 300-dpi PNG and TIFF under `outputs/wesley_supplementary/`. Display labels “Hepatoblast” and “Stellate” correspond to the unchanged computational categories `Hepatic progenitor` and `Mesenchymal`.

The recorded run contains 13,208 reference cells after QC and all 52,819 query cells: 48,768 supported and 4,051 low-confidence assignments. These are descriptive results within the selected reference, not a validation of every original population. The original preparation and plotting scripts are retained; the mapping script removes unused branches and external helper dependencies while preserving the original mapping calls. Repository preparation checks syntax, call equivalence and saved-output aggregation; it does not rerun the full mapping.
