# Developmental trajectory analysis

Author-supplied workflow for Figure 3 and Figure S2.

Run from the repository root with the annotated Seurat object at `data/hobj_annotated.rds`:

```sh
Rscript trajectory_reconstruction/palantir_trajectory.R
```

The script selects HP-1/2/3, Cholangiocyte-1/2/3/4 and Hepatocytes, reprocesses the RNA assay and runs diffusion maps and Palantir through SeuratExtend. The starting cell is the HP-1 cell with highest SOX2 expression. Hepatocyte and Cholangiocyte-2 terminal cells are selected near the 99th percentile of preliminary pseudotime within each population. The final run uses these two fixed terminal states.

`selected_cells.rds` records the supplied start and terminal cell identifiers. The script regenerates this record under `results/palantir/`; it does not read the supplied record as an input. Additional outputs include gene trends and ten alternative-start runs with the same terminal states. These assess sensitivity to the starting cell, not independent terminal-state stability.

Software records are in `sessionInfo_palantir.txt` and `python_config_palantir.txt`. The latter records the author's Windows environment; recreate the `seuratextend` conda environment locally. Outputs are written to `results/palantir/`. The large input object is external.

These author-supplied files replace the earlier local reconstruction in the current repository; earlier files remain in Git history. Scripts were syntax-checked, not rerun during repository assembly.
