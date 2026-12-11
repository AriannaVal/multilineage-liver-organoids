## figure1_GO_composition.R
## Figure 1B (GO:BP enrichment per population) and Figure 1C (cellular composition).
## Input : data/hobj_annotated.rds (column lineage_subclusters)
## Output: results/figure1/ (marker and GO tables, panels 1B and 1C)

library(Seurat)
library(dplyr)
library(ggplot2)
library(clusterProfiler)
library(org.Hs.eg.db)

set.seed(1)
out_dir <- "results/figure1"
dir.create(file.path(out_dir, "figures"), recursive = TRUE, showWarnings = FALSE)
f <- function(x) file.path(out_dir, x)

hobj <- readRDS("data/hobj_annotated.rds")
DefaultAssay(hobj) <- "RNA"
Idents(hobj) <- "lineage_subclusters"

populations <- c("Hepatocytes", "HSC activated", "HSC quiescent",
                 "Cholangiocyte-1", "Cholangiocyte-2", "Cholangiocyte-3", "Cholangiocyte-4",
                 "LSEC", "Vascular-Endothelial", "HP-1", "HP-2", "HP-3", "Off-target")

# ---- 1. Marker genes ----------------------------------------------------------------
markers <- FindAllMarkers(hobj, only.pos = TRUE, test.use = "wilcox")
markers <- subset(markers, p_val_adj < 0.05)
write.csv(markers, f("markers_lineage_subclusters.csv"), row.names = FALSE)

# ---- 2. GO:BP over-representation per population ------------------------------------
go_all <- bind_rows(lapply(populations, function(p) {
  genes <- markers$gene[markers$cluster == p]
  ego <- enrichGO(genes, OrgDb = org.Hs.eg.db, keyType = "SYMBOL", ont = "BP",
                  pAdjustMethod = "BH", pvalueCutoff = 0.05, qvalueCutoff = 1)
  if (is.null(ego) || nrow(as.data.frame(ego)) == 0) return(NULL)
  as.data.frame(ego) %>% mutate(population = p)
}))
write.csv(go_all, f("GO_BP_enrichment_per_population.csv"), row.names = FALSE)

# ---- 3. Figure 1B: representative terms ----------------------------------------------
terms <- c("urea cycle", "xenobiotic metabolic process", "bile acid metabolic process",
           "cholesterol metabolic process", "fatty acid metabolic process",
           "extracellular matrix organization", "collagen fibril organization",
           "cell-cell junction organization", "organic anion transport",
           "digestive system process", "cilium assembly", "endothelium development",
           "endothelial cell migration", "response to oxygen levels")

hm <- go_all %>%
  filter(Description %in% terms, p.adjust < 0.05) %>%
  dplyr::select(Description, population, Count) %>%
  group_by(Description) %>%
  mutate(scaled = Count / max(Count)) %>%
  ungroup() %>%
  mutate(Description = factor(Description, levels = rev(terms)),
         population  = factor(population, levels = populations))
write.csv(hm, f("Fig1B_GO_terms_scaled.csv"), row.names = FALSE)

p1B <- ggplot(hm, aes(population, Description, fill = scaled)) +
  geom_tile(colour = "white") +
  scale_fill_gradient(low = "#FDE0DD", high = "#CB181D", limits = c(0, 1),
                      name = "Relative\ngene count\n(row-scaled)") +
  scale_x_discrete(drop = FALSE) +
  labs(x = NULL, y = NULL) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid = element_blank())
ggsave(f("figures/Fig1B_GO_heatmap.pdf"), p1B, width = 8, height = 5)

# ---- 4. Figure 1C: cellular composition -----------------------------------------------
pal <- c("Cholangiocyte-1" = "#E59C1A", "Cholangiocyte-2" = "#F0766B",
         "Cholangiocyte-3" = "#D2A21B", "Cholangiocyte-4" = "#A3A52A",
         "Hepatocytes" = "#1FB0C8", "HP-1" = "#E6559A", "HP-2" = "#B47AD6",
         "HP-3" = "#2CAD8A", "HSC activated" = "#1FB4E8", "HSC quiescent" = "#9C8FD9",
         "LSEC" = "#7DC243", "Vascular-Endothelial" = "#2E9E45", "Off-target" = "#9E9E9E")
legend_order <- c("Cholangiocyte-1", "Cholangiocyte-2", "Cholangiocyte-3", "Cholangiocyte-4",
                  "Hepatocytes", "HP-1", "HP-2", "HP-3", "HSC activated", "HSC quiescent",
                  "LSEC", "Vascular-Endothelial", "Off-target")

comp <- as.data.frame(table(population = hobj$lineage_subclusters)) %>%
  mutate(pct = 100 * Freq / sum(Freq),
         population = factor(population, levels = legend_order)) %>%
  arrange(population)
write.csv(comp, f("Fig1C_composition.csv"), row.names = FALSE)

legend_lab <- ifelse(comp$pct < 0.75,
                     sprintf("%s (%.1f%%)", comp$population, comp$pct),
                     as.character(comp$population))

p1C <- ggplot(comp, aes(x = 2, y = pct, fill = population)) +
  geom_col(colour = "white", width = 1) +
  geom_text(aes(x = ifelse(pct < 3, 2.8, 2),
                label = ifelse(pct >= 0.75, sprintf("%.1f%%", pct), "")),
            position = position_stack(vjust = 0.5), size = 3, fontface = "bold") +
  annotate("text", x = 0.5, y = 0,
           label = paste0(format(sum(comp$Freq), big.mark = ","), "\ntotal cells"),
           size = 5, fontface = "bold") +
  coord_polar(theta = "y") +
  xlim(0.5, 3) +
  scale_fill_manual(values = pal, labels = legend_lab, name = NULL) +
  labs(title = "Organoid cellular composition") +
  theme_void()
ggsave(f("figures/Fig1C_composition.pdf"), p1C, width = 7, height = 5)

writeLines(capture.output(sessionInfo()), f("sessionInfo_figure1.txt"))
