# Eseguire dalla cartella Paper. Non ripete selezioni manuali.
# Ricostruzione da tesi_laura_v.R; seed casuale fissato per questa esecuzione.
# Il seed della cellula iniziale di Palantir e' distinto e va fornito separatamente.
suppressPackageStartupMessages(library(Seurat))
suppressPackageStartupMessages(library(SeuratExtend))
out <- "trajectory_reconstruction"
dir.create(out, showWarnings = FALSE)
set.seed(42)
input_args <- commandArgs(trailingOnly = TRUE)
if (!length(input_args)) stop("Provide the path to sub_chol_bkp.rds as the first argument")
sub_chol <- readRDS(input_args[1])
writeLines(colnames(sub_chol), file.path(out, "cellule_selezionate.txt"))
write.csv(sub_chol@meta.data, file.path(out, "metadata_originali.csv"))
# Mantiene soltanto RNA per evitare di duplicare l'assay ALRA inutilizzato.
DefaultAssay(sub_chol) <- "RNA"
for (a in setdiff(Assays(sub_chol), "RNA")) sub_chol[[a]] <- NULL
sub_chol <- NormalizeData(sub_chol)
sub_chol <- FindVariableFeatures(sub_chol)
sub_chol <- CellCycleScoring(sub_chol,
  s.features = Seurat::cc.genes.updated.2019$s.genes,
  g2m.features = Seurat::cc.genes.updated.2019$g2m.genes)
sub_chol <- ScaleData(sub_chol, vars.to.regress = c("percent.mt", "S.Score", "G2M.Score"))
sub_chol <- RunPCA(sub_chol)
sub_chol <- RunUMAP(sub_chol, dims = 1:30, reduction.name = "umap_prova")
sub_chol <- FindNeighbors(sub_chol, dims = 1:20)
for (r in seq(0.1, 1.0, by = 0.1)) sub_chol <- FindClusters(sub_chol, resolution = r)
saveRDS(sub_chol, file.path(out, "sub_chol_pre_palantir.rds"))
write.csv(Embeddings(sub_chol, "pca"), file.path(out, "pca.csv"))
write.csv(Embeddings(sub_chol, "umap_prova"), file.path(out, "umap.csv"))
writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
# Diffusion map: eseguire 02_diffusion.py nell'ambiente Python locale.
# Pseudotempo ed entropia si calcolano solo dopo aver definito la cellula iniziale.
