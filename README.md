# Multilineage liver organoid analysis

Analysis code accompanying **Unravelling signaling axes shaping iPSC-derived multilineage liver organoid architecture through single-cell resolved cell-cell communication analysis**.

This repository contains analysis code for reference-based transcriptomic benchmarking and developmental trajectory analysis of iPSC-derived multilineage liver organoids.

## Analyses

- **Transcriptomic benchmarking:** comparison with BVLO, HLBO and DesLO references, plus a primary-liver comparison using Wesley et al.
- **Developmental trajectories:** diffusion maps and Palantir pseudotime analysis.
- **Cell–cell communication:** intercellular signalling analyses.

### Transcriptomic benchmark

All 52,819 query cells from four samples retain their 13 original annotations. Each reference is processed and queried independently.

| Reference | GEO accession | Reference cells | Annotation provenance |
| --- | --- | ---: | --- |
| Carolina et al., BVLO | [GSE240019](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE240019) | 2,991 | Reference-only reconstruction guided by published markers |
| Saiki et al., HLBO | [GSE270807](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE270807) | 14,516 | Reference-only reconstruction guided by published markers |
| Velazquez et al., DesLO, day 17 | [GSE159491](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE159491) | 5,770 | Author-team TraSig labels, matched by complete barcode |

The established workflow uses LogNormalize, 3,000 initial variable features with documented exclusions, 30 PCs, `pcaproject`, `k.anchor=5`, `k.filter=NA` and `MapQuery`. Reference UMAPs are recalculated; they are not the original paper embeddings. Lineage support requires a score ≥0.50 and a top-two margin ≥0.15; these are descriptive thresholds, not calibrated annotation accuracy.

See [reproduction instructions](docs/REPRODUCING.md) and [input file fingerprints](docs/benchmark_input_checksums.csv).

### Primary-liver comparison

The additional Wesley et al. benchmark uses 13,208 primary fetal/adult reference cells from four author-deposited compartments and retains all 52,819 query cells. Mapping parameters are unchanged. Author annotations are retained, shared barcodes are deduplicated and Kupffer cells are excluded before reference preprocessing. The reference UMAP is recalculated. See [Wesley code and reproduction instructions](scripts/wesley/README.md) for inputs, execution and interpretation limits.

### Developmental trajectories

The author-supplied trajectory workflow selects the parenchymal populations, uses an HP-1 starting cell with highest SOX2 expression and two terminal states selected from preliminary pseudotime. Recorded R and Python environments and selected cell identifiers accompany the script.

See [trajectory analysis instructions](trajectory_reconstruction/README.md).

## Repository contents

- `scripts/benchmark/`: three-reference reproduction, Figure 2 and Figure S1 scripts.
- `scripts/wesley/`: primary-liver reference preparation, mapping, plots and detailed benchmark table.
- `results/benchmark/`: existing Figure S1 PNG, percentage tables and colour key.
- `trajectory_reconstruction/`: trajectory analysis scripts and recorded parameters.
- `cell_communication/`: CellChat analysis, statistics and recorded software versions.
- `figure1/`: GO enrichment, population composition and recorded software versions.
- `docs/`: input requirements and source provenance.

The original benchmark command accepts only the three organoid references; Wesley is run separately using `scripts/wesley/`. The three-reference implementation retains shared helper code from the original pipeline so that the original annotation-update procedure remains reproducible. The included Figure S1 results correspond to the three organoid references.

## Data and execution limits

Expression matrices and large Seurat objects are external inputs. Public accessions identify the reference sources; they do not supply the study-specific query object or the frozen curated references. This is a code repository, not a self-contained data archive. No analyses were rerun when assembling it.

