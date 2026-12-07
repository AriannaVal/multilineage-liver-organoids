# Palantir — provisional local reconstruction

This section preserves the local reconstruction so it can be reconciled with the final analysis supplied by the collaborators. **Do not use it as the definitive trajectory analysis for the manuscript.** The recorded run inferred one terminal state (a cholangiocyte-like cell) and zero entropy for all 35,076 cells, unlike the two-terminal interpretation in the submitted text.

## Inputs and software

- External `sub_chol_bkp.rds`: the already selected 35,076-cell object, before Palantir. Manual CellSelector selection is not repeated.
- R packages: Seurat, SeuratExtend, ggplot2 and patchwork.
- Python: Palantir **1.4.5**, pandas and numpy, with their compatible dependencies. Only the Palantir version is pinned here; this is not a full environment lock.

## Execution

Run from the repository root in an environment containing the required packages:

```sh
Rscript trajectory_reconstruction/01_riparti_dopo_CellSelector.R /path/to/sub_chol_bkp.rds
python trajectory_reconstruction/02_diffusion.py
python trajectory_reconstruction/04_palantir.py
Rscript trajectory_reconstruction/05_figura_finale.R
```

Step 05 sources step 03 for plotting. The code creates ignored intermediate files under `trajectory_reconstruction/` and figures under that directory and `output/pdf/`; it can overwrite previous reconstruction outputs.

Step 01 retains original annotations, removes unused non-RNA assays from the working copy, normalizes RNA, selects the default 2,000 variable genes, scores cell cycle, regresses percent.mt/S.Score/G2M.Score, and computes PCA and UMAP. Diffusion maps use 50 components. Palantir uses 500 waypoints, `seed=20`, automatic terminal states and `use_early_cell_as_start=True`. The root is chosen among HP-1 cells by the minimum first multiscale coordinate. This is a specified biological/root choice, not a random seed.

`parameters_recorded.json` describes the existing run. A new execution writes `parametri_palantir.json` and may differ numerically. MS2 is reflected only for display. No terminal state is manually added to force a bifurcation.

The only packaging change to the original scientific scripts is that step 01 receives the input RDS path as a command-line argument. Numerical results, source data and diagnostic experiments are not included in this section.
