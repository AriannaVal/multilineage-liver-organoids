## palantir_trajectory.R
## Trajectory of the parenchymal compartment (Figure 3A-D, Figure S2).
## Input : annotated Seurat object (hobj_annotated.rds)
## Output: results/palantir/ (object, pseudotime table, figures)
## Palantir runs in Python through SeuratExtend (conda env "seuratextend").

library(Seurat)
library(SeuratExtend)
library(dplyr)
library(ggplot2)
library(ggridges)
library(clustree)
library(reticulate)

use_condaenv("seuratextend", required = TRUE)
set.seed(1)

out_dir <- "results/palantir"
dir.create(file.path(out_dir, "figures"), recursive = TRUE, showWarnings = FALSE)
f <- function(x) file.path(out_dir, x)

# ---- 1. Subset and reprocessing --------------------------------------------------
hobj <- readRDS("data/hobj_annotated.rds")

populations <- c("HP-1", "HP-2", "HP-3",
                 "Cholangiocyte-1", "Cholangiocyte-2", "Cholangiocyte-3", "Cholangiocyte-4",
                 "Hepatocytes")
sub <- subset(hobj, subset = lineage_subclusters %in% populations)
DefaultAssay(sub) <- "RNA"
print(ncol(sub))                       # 35134

sub <- NormalizeData(sub)
sub <- FindVariableFeatures(sub)
sub <- CellCycleScoring(sub, s.features = cc.genes.updated.2019$s.genes,
                        g2m.features = cc.genes.updated.2019$g2m.genes)
sub <- ScaleData(sub, vars.to.regress = c("percent.mt", "S.Score", "G2M.Score"))
sub <- RunPCA(sub)
sub <- RunUMAP(sub, dims = 1:30)
sub <- FindNeighbors(sub, dims = 1:20)
sub <- FindClusters(sub, resolution = seq(0.1, 1, by = 0.1))

p_tree <- clustree(sub, prefix = "RNA_snn_res.")
ggsave(f("figures/clustree.pdf"), p_tree, width = 9, height = 10)
Idents(sub) <- "RNA_snn_res.0.2"

# ---- 2. Diffusion map -----------------------------------------------------------
sub <- Palantir.RunDM(sub, reduction = "pca")

# ---- 3. Start cell and terminal states ----------------------------------------------
# start cell: HP-1 cell with the highest SOX2 expression
hp1  <- colnames(sub)[sub$lineage_subclusters == "HP-1"]
sox2 <- FetchData(sub, vars = "SOX2", cells = hp1)[, 1]
seed <- hp1[which.max(sox2)]

# terminal states: for each terminal population, the cell at the 99th percentile of
# pseudotime from a preliminary run initialised with the same start cell
pre <- Palantir.Pseudotime(sub, start_cell = seed)
pt0 <- setNames(pre@misc$Palantir$Pseudotime$Pseudotime,
                rownames(pre@misc$Palantir$Pseudotime))
rm(pre)

pick_terminal <- function(pop, prob = 0.99) {
  cells <- colnames(sub)[sub$lineage_subclusters == pop]
  q <- quantile(pt0[cells], prob)
  cells[which.min(abs(pt0[cells] - q))]
}
terminals <- c(Hepatocyte    = pick_terminal("Hepatocytes"),
               Cholangiocyte = pick_terminal("Cholangiocyte-2"))

saveRDS(list(seed = seed, terminal = terminals,
             criterion = "99th percentile of preliminary pseudotime within the terminal population"),
        f("selected_cells.rds"))

stopifnot(all(c(seed, terminals) %in% colnames(sub)))
print(sub$lineage_subclusters[c(seed, terminals)])

# ---- 4. Palantir ------------------------------------------------------------------
sub <- Palantir.Pseudotime(sub, start_cell = seed, terminal_states = terminals)
ps  <- sub@misc$Palantir$Pseudotime     # Pseudotime, Entropy, Hepatocyte, Cholangiocyte
sub <- AddMetaData(sub, ps)
write.csv(ps, f("palantir_pseudotime.csv"))

# ---- 5. Figure 3 ------------------------------------------------------------------
p_A <- DimPlot(sub, reduction = "ms", group.by = "lineage_subclusters", label = TRUE)
ggsave(f("figures/Fig3A_ms_embedding.pdf"), p_A, width = 7, height = 6)

p_BC <- DimPlot2(sub, features = c("Pseudotime", "Entropy"), reduction = "ms",
                 cols = list(continuous = "A", Entropy = "D"), theme = NoAxes())
ggsave(f("figures/Fig3BC_pseudotime_entropy.pdf"), p_BC, width = 10, height = 5)

fates <- c("Hepatocyte", "Cholangiocyte")
p_fates <- DimPlot2(sub, features = fates, reduction = "ms",
                    cols = list(continuous = "A"), theme = NoAxes())
ggsave(f("figures/fate_probabilities.pdf"), p_fates, width = 8, height = 4)

# pseudotime density, populations ordered by median pseudotime
df_pt <- data.frame(pseudotime = sub$Pseudotime, pop = sub$lineage_subclusters)
ord <- df_pt %>% group_by(pop) %>% summarise(med = median(pseudotime)) %>%
  arrange(med) %>% pull(pop)
df_pt$pop <- factor(df_pt$pop, levels = as.character(ord))

p_D <- ggplot(df_pt, aes(pseudotime, pop, fill = pop, colour = pop)) +
  geom_density_ridges(scale = 2, rel_min_height = 0.01, linewidth = 0.3, alpha = 0.9) +
  labs(x = "Pseudotime", y = NULL) +
  theme_classic() + theme(legend.position = "none")
ggsave(f("figures/Fig3D_pseudotime_density.pdf"), p_D, width = 6, height = 5)

# ---- 6. Figure S2: gene trends along each lineage -----------------------------------
# Lineages are defined by population: hepatocyte lineage = HP-1/2/3 + Hepatocytes;
# cholangiocyte lineage = HP-1/2/3 + Cholangiocyte-1/2/3/4 (progenitors shared).
# For each lineage, log-normalised expression is modelled as a smooth function of
# pseudotime with a GAM. Curves run from 0 to the highest pseudotime in the lineage.
# The same fitted values are used in both panels.
library(mgcv)
library(patchwork)

genes_S2  <- c("SOX2", "FOXA2", "DLK1", "KRT19", "ALB", "TF", "FGB", "SERPINA1", "PROX1",
               "HES1", "SOX9", "EPCAM", "CLDN4", "ANXA4", "MUC1", "CFTR", "SPP1")
genes_S2A <- c("ALB", "TF", "SERPINA1", "CLDN4", "MUC1", "SPP1")
lineages  <- c("Hepatocyte", "Cholangiocyte")
lin_cols  <- c(Hepatocyte = "#E64B35", Cholangiocyte = "#00A087")

expr     <- FetchData(sub, vars = genes_S2, layer = "data")
meta     <- sub@meta.data[, c("Pseudotime", lineages)]
progenitors <- c("HP-1", "HP-2", "HP-3")
lineage_pops <- list(
  Hepatocyte    = c(progenitors, "Hepatocytes"),
  Cholangiocyte = c(progenitors, "Cholangiocyte-1", "Cholangiocyte-2",
                    "Cholangiocyte-3", "Cholangiocyte-4"))
pop <- as.character(sub$lineage_subclusters)

fit_trend <- function(gene, lin, n = 100) {
  keep <- pop %in% lineage_pops[[lin]]
  d <- data.frame(y = expr[[gene]][keep], pt = meta$Pseudotime[keep])
  m <- bam(y ~ s(pt, bs = "cr", k = 10), data = d)
  grid <- data.frame(pt = seq(0, max(d$pt), length.out = n))
  pr <- predict(m, grid, se.fit = TRUE)
  data.frame(gene = gene, lineage = lin, pseudotime = grid$pt,
             fit = pr$fit, lower = pr$fit - 1.96 * pr$se.fit, upper = pr$fit + 1.96 * pr$se.fit,
             width = diff(grid$pt[1:2]))
}
trends <- do.call(rbind, lapply(genes_S2, function(g)
  do.call(rbind, lapply(lineages, function(l) fit_trend(g, l)))))
write.csv(trends, f("FigS2_gene_trends.csv"), row.names = FALSE)

# panel A: selected genes, fitted trend with 95% confidence band
dA <- subset(trends, gene %in% genes_S2A)
dA$gene    <- factor(dA$gene, levels = genes_S2A)
dA$lineage <- factor(dA$lineage, levels = lineages)
pA <- ggplot(dA, aes(pseudotime, fit, colour = lineage, fill = lineage)) +
  geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.4, colour = NA) +
  geom_line(linewidth = 1) +
  facet_wrap(~ gene, ncol = 2, dir = "v", scales = "free_y") +
  scale_colour_manual(values = lin_cols) +
  scale_fill_manual(values = lin_cols) +
  labs(x = "Palantir pseudotime", y = NULL, colour = "Lineage", fill = "Lineage") +
  theme_classic(base_size = 11) +
  theme(strip.background = element_rect(colour = "black"))

# panel B: all genes, fitted trend scaled per gene (z-score across both lineages)
dB <- trends %>%
  group_by(gene) %>%
  mutate(z = (fit - mean(fit)) / sd(fit)) %>%
  ungroup() %>%
  mutate(gene = factor(gene, levels = rev(genes_S2)),
         lineage = factor(lineage, levels = lineages))
pB <- ggplot(dB, aes(pseudotime, gene, fill = z)) +
  geom_tile(aes(width = width)) +
  facet_wrap(~ lineage, scales = "free_x") +
  scale_fill_gradient2(low = "#4575B4", mid = "white", high = "#B2182B",
                       name = "Expression\n(gene z-score)") +
  scale_x_continuous(expand = c(0, 0)) +
  labs(x = "Palantir pseudotime", y = NULL) +
  theme_classic(base_size = 11) +
  theme(strip.background = element_rect(colour = "black"))

p_S2 <- pA / pB + plot_layout(heights = c(1.4, 1)) + plot_annotation(tag_levels = "A")
ggsave(f("figures/FigS2_gene_trends.pdf"), p_S2, width = 9, height = 12)

# ---- 7. Robustness checks ------------------------------------------------------------
# (a) alternative starting cells: 10 HP-1 cells drawn at random (no quality filter),
#     same terminal states. For each run: Spearman correlation with the main pseudotime,
#     ordering of the populations (median pseudotime) and genes detected in the start cell.
pt_main  <- setNames(sub$Pseudotime, colnames(sub))
pop_main <- tapply(pt_main, sub$lineage_subclusters, median)
pop_main <- sort(pop_main[!is.na(pop_main)])

set.seed(42)
alt_cells <- sample(setdiff(hp1, seed), 10)

alt_starts <- bind_rows(lapply(alt_cells, function(s) {
  tmp <- Palantir.Pseudotime(sub, start_cell = s, terminal_states = terminals)
  pt  <- setNames(tmp@misc$Palantir$Pseudotime$Pseudotime,
                  rownames(tmp@misc$Palantir$Pseudotime))[names(pt_main)]
  pop <- tapply(pt, sub$lineage_subclusters, median)[names(pop_main)]
  data.frame(start_cell    = s,
             nFeature_RNA  = sub$nFeature_RNA[s],
             spearman      = cor(pt_main, pt, method = "spearman"),
             same_ordering = identical(names(sort(pop)), names(pop_main)),
             ordering      = paste(names(sort(pop)), collapse = " < "))
}))
write.csv(alt_starts, f("robustness_alternative_start_cells.csv"), row.names = FALSE)
print(alt_starts[, c("start_cell", "nFeature_RNA", "spearman", "same_ordering")])
print(median(sub$nFeature_RNA[hp1]))

# (b) manifold and pseudotime in each sample
emb <- as.data.frame(Embeddings(sub, "ms")[, 1:2])
colnames(emb) <- c("MS1", "MS2")
emb$pseudotime <- sub$Pseudotime
emb$sample     <- sub$sample

bg <- emb[, c("MS1", "MS2")]
p_samp_emb <- ggplot(emb, aes(MS1, MS2)) +
  geom_point(data = bg, colour = "grey85", size = 0.2) +
  geom_point(aes(colour = pseudotime), size = 0.3) +
  facet_wrap(~ sample, nrow = 1) +
  scale_colour_viridis_c(name = "Pseudotime") +
  labs(x = "MS-1", y = "MS-2") +
  theme_bw()

p_samp_dens <- ggplot(emb, aes(pseudotime, colour = sample)) +
  geom_density(linewidth = 0.8) +
  labs(x = "Palantir pseudotime", y = "Density", colour = NULL) +
  theme_bw() + theme(legend.position = "bottom")

p_samp <- p_samp_emb / p_samp_dens + plot_layout(heights = c(1, 1))
ggsave(f("figures/robustness_pseudotime_per_sample.pdf"), p_samp, width = 12, height = 8)

pt_sample <- emb %>% group_by(sample) %>%
  summarise(n_cells = n(), min_pt = min(pseudotime), median_pt = median(pseudotime),
            max_pt = max(pseudotime))
write.csv(pt_sample, f("robustness_pseudotime_per_sample.csv"), row.names = FALSE)
print(pt_sample)

saveRDS(sub, f("palantir_parenchyma.rds"))
writeLines(capture.output(sessionInfo()), f("sessionInfo_palantir.txt"))
writeLines(capture.output(py_config()), f("python_config_palantir.txt"))
