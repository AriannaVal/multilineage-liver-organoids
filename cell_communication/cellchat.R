## cellchat.R
## Cell-cell communication analysis (CellChat) on the full organoid dataset.
## Input : data/hobj_annotated.rds (column lineage_subclusters)
## Output: results/cellchat/cellchat_final.rds, tables and panels of Figures 4-7 and S3

library(Seurat)
library(CellChat)
library(dplyr)
library(ggplot2)
library(patchwork)

options(future.globals.maxSize = 50 * 1024^3)
future::plan("sequential")
set.seed(1)

out_dir <- "results/cellchat"
dir.create(file.path(out_dir, "figures"), recursive = TRUE, showWarnings = FALSE)
f <- function(x) file.path(out_dir, x)

# ---- 1. Input ---------------------------------------------------------------
hobj <- readRDS("data/hobj_annotated.rds")
DefaultAssay(hobj) <- "RNA"
hobj$samples <- hobj$sample

groups <- c("Cholangiocyte-1", "Cholangiocyte-2", "Cholangiocyte-3", "Cholangiocyte-4",
            "Hepatocytes", "HP-1", "HP-2", "HP-3", "HSC activated", "HSC quiescent",
            "LSEC", "Off-target", "Vascular-Endothelial")
stopifnot(all(unique(as.character(hobj$lineage_subclusters)) %in% groups))
hobj$lineage_subclusters <- factor(hobj$lineage_subclusters, levels = groups)
print(ncol(hobj))                        # 52819

# ---- 2. Inference -------------------------------------------------------------
cellchat <- createCellChat(object = hobj, group.by = "lineage_subclusters", assay = "RNA")
cellchat@DB <- CellChatDB.human
cellchat <- subsetData(cellchat)
cellchat <- identifyOverExpressedGenes(cellchat)
cellchat <- identifyOverExpressedInteractions(cellchat)
cellchat <- computeCommunProb(cellchat, type = "truncatedMean", trim = 0.1,
                              raw.use = TRUE, population.size = TRUE,
                              nboot = 100, seed.use = 1L)
cellchat <- filterCommunication(cellchat, min.cells = 10)
cellchat <- computeCommunProbPathway(cellchat)
cellchat <- aggregateNet(cellchat)
cellchat <- netAnalysis_computeCentrality(cellchat)

cat("significant L-R interactions:", sum(cellchat@net$count), "\n")   # 17602
cat("significant pathways:", length(cellchat@netP$pathways), "\n")     # 123

# functional similarity between pathways
cellchat <- computeNetSimilarity(cellchat, type = "functional")
cellchat <- netEmbedding(cellchat, type = "functional")
cellchat <- netClustering(cellchat, type = "functional", do.parallel = FALSE, nCores = 1)

saveRDS(cellchat, f("cellchat_final.rds"))

df_sig <- subsetCommunication(cellchat)          # significant interactions (p < 0.05)
write.table(df_sig[order(df_sig$prob, decreasing = TRUE), ], f("cellchat_significant_LR.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

groupSize <- as.numeric(table(cellchat@idents))

# ---- 3. Figure 4: network overview ------------------------------------------------
pdf(f("figures/Fig4A_circle_count.pdf"), width = 8, height = 8)
netVisual_circle(cellchat@net$count, vertex.weight = groupSize, weight.scale = TRUE,
                 label.edge = FALSE, title.name = "Number of interactions")
dev.off()

pdf(f("figures/Fig4B_heatmap_strength.pdf"), width = 8, height = 7)
print(netVisual_heatmap(cellchat, measure = "weight", color.heatmap = "Blues"))
dev.off()

ggsave(f("figures/Fig4C_scatter_out_in.pdf"), netAnalysis_signalingRole_scatter(cellchat),
       width = 6, height = 5)

pathway_strength <- data.frame(
  pathway  = cellchat@netP$pathways,
  strength = sapply(cellchat@netP$pathways,
                    function(pw) sum(cellchat@netP$prob[, , pw], na.rm = TRUE))) %>%
  arrange(desc(strength)) %>%
  mutate(rank = row_number())
write.csv(pathway_strength, f("pathway_strength.csv"), row.names = FALSE)

p4D <- ggplot(head(pathway_strength, 30), aes(x = reorder(pathway, strength), y = strength)) +
  geom_col(fill = "firebrick") +
  coord_flip() +
  labs(x = NULL, y = "Total communication probability", title = "Top CellChat signaling pathways") +
  theme_classic()
ggsave(f("figures/Fig4D_pathway_rank.pdf"), p4D, width = 5, height = 7)

pdf(f("figures/functional_similarity.pdf"), width = 7, height = 6)
print(netVisual_embedding(cellchat, type = "functional", label.size = 3.5))
dev.off()

# ---- 4. Figure 5: signals converging on HP-1 --------------------------------------------
HSC  <- c("HSC activated", "HSC quiescent")
endo <- c("LSEC", "Vascular-Endothelial")
chol <- c("Cholangiocyte-1", "Cholangiocyte-2", "Cholangiocyte-3", "Cholangiocyte-4")
HP   <- c("HP-1", "HP-2", "HP-3")

pdf(f("figures/Fig5A_chord_to_HP1.pdf"), width = 8, height = 8)
netVisual_chord_cell(cellchat, net = cellchat@net$weight, targets.use = "HP-1",
                     title.name = "Signaling inputs converging on HP-1")
dev.off()

bubble <- function(signaling, targets, sources = NULL, title = NULL) {
  netVisual_bubble(cellchat, signaling = intersect(signaling, cellchat@netP$pathways),
                   sources.use = sources, targets.use = targets,
                   remove.isolate = TRUE, title.name = title)
}
ggsave(f("figures/Fig5B_bubble_MK_PTN.pdf"),
       bubble(c("MK", "PTN"), "HP-1", sources = c("HP-1", HSC), title = "Niche maintenance"), width = 5, height = 5)
ggsave(f("figures/Fig5C_bubble_FGF_BMP.pdf"),
       bubble(c("FGF", "BMP"), "HP-1",
              sources = c(chol, "Hepatocytes", "HP-1", HSC, "Vascular-Endothelial"),
              title = "Embryonic patterning"), width = 7, height = 9)
ggsave(f("figures/Fig5D_bubble_WNT_HGF.pdf"),
       bubble(c("WNT", "HGF"), "HP-1", title = "Hepatic maturation"), width = 6, height = 7)

# ---- 5. Figure 6: NOTCH modules and hepatocyte-fate signals --------------------------
modules <- list("DLK1-NOTCH (non canonical)"  = "DLK1",
                "JAG1-NOTCH (canonical)"      = "JAG1",
                "DLL4/JAG2-NOTCH (endothelial)" = c("DLL4", "JAG2"))

notch_LR <- cellchat@LR$LRsig %>% filter(pathway_name == "NOTCH")

# network of one module: sum of significant probabilities over its L-R pairs
module_net <- function(ligands) {
  lr <- intersect(notch_LR$interaction_name[notch_LR$ligand %in% ligands],
                  dimnames(cellchat@net$prob)[[3]])
  p  <- cellchat@net$prob[, , lr, drop = FALSE]
  p[cellchat@net$pval[, , lr, drop = FALSE] >= 0.05] <- 0
  apply(p, c(1, 2), sum)
}
pdf(f("figures/Fig6A_NOTCH_modules.pdf"), width = 6, height = 18)
par(mfrow = c(3, 1), xpd = TRUE)
for (m in names(modules)) {
  netVisual_circle(module_net(modules[[m]]), vertex.weight = groupSize, weight.scale = TRUE,
                   label.edge = FALSE, title.name = m)
}
dev.off()

module_tot <- data.frame(
  module = names(modules),
  total_prob = sapply(modules, function(lig)
    sum(df_sig$prob[df_sig$pathway_name == "NOTCH" & df_sig$ligand %in% lig])))
module_tot$fold_lower <- module_tot$total_prob[1] / module_tot$total_prob
module_tot$label <- ifelse(seq_len(nrow(module_tot)) == 1,
                           formatC(module_tot$total_prob, format = "e", digits = 1),
                           sprintf("%s (%.1f-fold lower)",
                                   formatC(module_tot$total_prob, format = "e", digits = 1),
                                   module_tot$fold_lower))
module_tot$module <- factor(module_tot$module, levels = rev(names(modules)))
write.csv(module_tot, f("NOTCH_modules_total.csv"), row.names = FALSE)

p6B <- ggplot(module_tot, aes(total_prob, module)) +
  geom_segment(aes(x = 1e-5, xend = total_prob, yend = module), colour = "grey50") +
  geom_point(size = 5, colour = "darkorchid") +
  geom_text(aes(label = label), hjust = -0.2, size = 3.5) +
  scale_x_log10(limits = c(1e-5, 1e-2)) +
  labs(x = "Total communication probability (log10 scale)", y = NULL,
       title = "NOTCH signaling: relative strength of the three axes") +
  theme_minimal()
ggsave(f("figures/Fig6B_NOTCH_modules_strength.pdf"), p6B, width = 7, height = 3.5)

ggsave(f("figures/Fig6C_bubble_hep_fate.pdf"),
       bubble(c("WNT", "HGF", "EGF", "OSM"), c("HP-3", "Hepatocytes"),
              title = "Hepatocyte-fate signals -> HP-3 and hepatocytes"),
       width = 10, height = 5)

fate_pw <- c(NOTCH = "Biliary-associated", OSM = "Hepatocyte-fate", HGF = "Hepatocyte-fate",
             EGF = "Hepatocyte-fate", WNT = "Hepatocyte-fate")
fate_tot <- data.frame(pathway = names(fate_pw), group = unname(fate_pw),
                       total_prob = sapply(names(fate_pw), function(pw)
                         sum(df_sig$prob[df_sig$pathway_name == pw])))
fate_tot$label <- ifelse(fate_tot$total_prob > 0,
                         formatC(fate_tot$total_prob, format = "e", digits = 1), "not detected")
fate_tot$pathway <- factor(fate_tot$pathway, levels = rev(names(fate_pw)))
write.csv(fate_tot, f("biliary_vs_hepatocyte_fate_total.csv"), row.names = FALSE)

det <- subset(fate_tot, total_prob > 0)
p6D <- ggplot(fate_tot, aes(y = pathway)) +
  geom_segment(data = det, aes(x = 1e-7, xend = total_prob, yend = pathway, colour = group)) +
  geom_point(data = det, aes(x = total_prob, colour = group), size = 3) +
  geom_text(aes(x = ifelse(total_prob > 0, total_prob, 1e-7), label = label),
            hjust = -0.2, size = 3) +
  scale_x_log10(limits = c(1e-7, 1e-1)) +
  scale_y_discrete(limits = rev(names(fate_pw))) +
  scale_colour_manual(values = c("Biliary-associated" = "firebrick",
                                 "Hepatocyte-fate" = "steelblue")) +
  labs(x = "Communication probability (log10 scale)", y = NULL, colour = NULL,
       title = "Biliary vs hepatocyte-fate signaling") +
  theme_bw() + theme(legend.position = "top")
ggsave(f("figures/Fig6D_biliary_vs_hep_fate.pdf"), p6D, width = 6, height = 4)

# ---- 6. Figure 7: HSC and vascular signaling --------------------------------------
ggsave(f("figures/Fig7A_bubble_PDGF_TGFb.pdf"),
       bubble(c("PDGF", "TGFb"), HSC, sources = c(chol, "HP-1", HSC)), width = 9, height = 5)

p7B <- DotPlot(hobj, features = c("ACTA2", "TAGLN", "LOX", "TIMP1", "SERPINE1",
                                  "POSTN", "COL1A1", "COL1A2"),
               group.by = "lineage_subclusters") + RotatedAxis()
ggsave(f("figures/Fig7B_dotplot_HSC_activation.pdf"), p7B, width = 7, height = 5)

pdf(f("figures/Fig7C_chord_COLLAGEN.pdf"), width = 8, height = 8)
netVisual_aggregate(cellchat, signaling = "COLLAGEN", layout = "chord")
dev.off()

ggsave(f("figures/Fig7D_bubble_vascular_support.pdf"),
       bubble(c("CD99", "ANGPT"), endo, sources = c(chol, HSC)), width = 8, height = 5)

# LSEC receptor-restricted program: L-R pairs with ITGA4/ITGB1, ADGRE2 or ADGRA2 as receptor
lsec_LR <- cellchat@LR$LRsig %>%
  filter(receptor %in% c("ITGA4_ITGB1", "ADGRE2", "ADGRA2")) %>%
  select(interaction_name)
p7E <- netVisual_bubble(cellchat, pairLR.use = lsec_LR, targets.use = endo,
                        sources.use = c(chol, "Hepatocytes", HP, HSC),
                        remove.isolate = TRUE)
ggsave(f("figures/Fig7E_bubble_LSEC_receptors.pdf"), p7E, width = 10, height = 5)

# ---- 7. Figure S3: NOTCH pathway ---------------------------------------------------
pdf(f("figures/FigS3A_chord_NOTCH.pdf"), width = 8, height = 8)
netVisual_aggregate(cellchat, signaling = "NOTCH", layout = "chord")
dev.off()

pS3B <- netVisual_bubble(cellchat, signaling = "NOTCH", remove.isolate = TRUE,
                         title.name = "NOTCH: three-module architecture")
ggsave(f("figures/FigS3B_bubble_NOTCH.pdf"), pS3B, width = 20, height = 6)

pS3C1 <- DotPlot(hobj, features = c("NOTCH1", "NOTCH2", "NOTCH3", "NOTCH4",
                                    "DLK1", "JAG1", "JAG2", "DLL4", "DLL1"),
                 group.by = "lineage_subclusters") + RotatedAxis()
pS3C2 <- DotPlot(hobj, features = c("HES1", "HES5", "HEY1", "HEYL", "SOX9", "HNF1B", "JAG1"),
                 group.by = "lineage_subclusters") + RotatedAxis()
ggsave(f("figures/FigS3C_dotplot_NOTCH.pdf"), pS3C1 | pS3C2, width = 13, height = 5)

writeLines(capture.output(sessionInfo()), f("sessionInfo_cellchat.txt"))
