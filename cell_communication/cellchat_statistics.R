## cellchat_statistics.R
## Statistics underlying the main CellChat claims (Supplementary Table).
## Input : results/cellchat/cellchat_final.rds (04_cellchat.R), data/hobj_annotated.rds
## Output: results/cellchat_stats/*.csv

library(Seurat)
library(CellChat)
library(dplyr)

options(future.globals.maxSize = 50 * 1024^3)
future::plan("sequential")
set.seed(1)

out_dir    <- "results/cellchat_stats"
sample_col <- "sample"   # 4 biological samples
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

cellchat <- readRDS("results/cellchat/cellchat_final.rds")
hobj     <- readRDS("data/hobj_annotated.rds")
DefaultAssay(hobj) <- "RNA"

# same settings as 04_cellchat.R
run_cellchat <- function(obj, population.size = TRUE, nboot = 100) {
  cc <- createCellChat(object = obj, group.by = "lineage_subclusters", assay = "RNA")
  cc@DB <- CellChatDB.human
  cc <- subsetData(cc)
  cc <- identifyOverExpressedGenes(cc)
  cc <- identifyOverExpressedInteractions(cc)
  cc <- computeCommunProb(cc, type = "truncatedMean", trim = 0.1, raw.use = TRUE,
                          population.size = population.size, nboot = nboot, seed.use = 1L)
  cc <- filterCommunication(cc, min.cells = 10)
  cc <- computeCommunProbPathway(cc)
  aggregateNet(cc)
}

# all interactions with prob > 0, significant or not
all_LR <- function(cc) subsetCommunication(cc, thresh = 1)

# number of L-R pairs available per pathway / ligand in the dataset
lr_tested <- function(cc) {
  cc@LR$LRsig %>% select(interaction_name, pathway_name, ligand)
}

summarise_LR <- function(df) {
  df %>% summarise(
    n_LR_sig        = n_distinct(interaction_name[pval < 0.05]),
    n_sig_cellpairs = sum(pval < 0.05),
    sum_prob_sig    = sum(prob[pval < 0.05]),
    sum_prob_all    = sum(prob),
    min_pval        = if (n() > 0) min(pval) else NA_real_
  )
}

notch_modules <- function(cc) {
  module_of <- function(lig) case_when(
    lig == "DLK1"                ~ "DLK1 (non-canonical)",
    lig == "JAG1"                ~ "JAG1 (canonical)",
    lig %in% c("DLL4", "JAG2")   ~ "DLL4/JAG2 (lateral)",
    TRUE                         ~ lig)
  tested <- lr_tested(cc) %>% filter(pathway_name == "NOTCH") %>%
    mutate(module = module_of(ligand)) %>% count(module, name = "n_LR_tested")
  stats <- all_LR(cc) %>% filter(pathway_name == "NOTCH") %>%
    mutate(module = module_of(ligand)) %>% group_by(module) %>% summarise_LR()
  left_join(tested, stats, by = "module") %>%
    mutate(across(c(n_LR_sig, n_sig_cellpairs, sum_prob_sig, sum_prob_all), ~ coalesce(.x, 0)))
}

pathways_report <- c("COLLAGEN", "MK", "FN1", "LAMININ", "CD99", "PTN", "VEGF", "THBS",
                     "BMP", "NOTCH", "EGF", "HGF", "OSM", "PERIOSTIN", "PDGF", "ncWNT", "WNT")

pathway_rank <- function(cc) {
  pw <- cc@netP$pathways
  data.frame(pathway_name = pw,
             total_prob = sapply(pw, function(p) sum(cc@netP$prob[, , p], na.rm = TRUE))) %>%
    arrange(desc(total_prob)) %>% mutate(rank = row_number())
}

# ---- S5a. NOTCH modules, whole dataset -------------------------------------------
S5a <- notch_modules(cellchat)
write.csv(S5a, file.path(out_dir, "S5a_NOTCH_modules.csv"), row.names = FALSE)
with(S5a, sum_prob_sig[module == "DLK1 (non-canonical)"] / sum_prob_sig[module == "JAG1 (canonical)"])  # ~35

# ---- S5b. Pathways, global network ---------------------------------------------
tested_pw <- lr_tested(cellchat) %>% count(pathway_name, name = "n_LR_tested")
S5b <- all_LR(cellchat) %>% group_by(pathway_name) %>% summarise_LR() %>%
  right_join(tested_pw, by = "pathway_name") %>%
  left_join(pathway_rank(cellchat), by = "pathway_name") %>%
  filter(pathway_name %in% pathways_report) %>%
  arrange(rank)
write.csv(S5b, file.path(out_dir, "S5b_pathways_global.csv"), row.names = FALSE)
# pathways with no significant interaction (e.g. OSM) appear with n_LR_sig = 0 / NA rank

# ---- S5c-S5d. Each sample separately ----------------------------------------------
samples <- unique(as.character(hobj[[sample_col, drop = TRUE]]))
stopifnot(length(samples) == 4)
per_sample <- lapply(samples, function(s) {
  message("sample ", s)
  run_cellchat(hobj[, hobj[[sample_col, drop = TRUE]] == s])
})
names(per_sample) <- samples
saveRDS(per_sample, file.path(out_dir, "cellchat_per_sample.rds"))

S5c <- bind_rows(lapply(samples, function(s) {
  m <- notch_modules(per_sample[[s]])
  data.frame(sample    = s,
             n_cells   = sum(hobj[[sample_col, drop = TRUE]] == s),
             DLK1_prob = m$sum_prob_sig[m$module == "DLK1 (non-canonical)"],
             JAG1_prob = m$sum_prob_sig[m$module == "JAG1 (canonical)"])
})) %>% mutate(ratio = DLK1_prob / JAG1_prob)
write.csv(S5c, file.path(out_dir, "S5c_DLK1_JAG1_per_sample.csv"), row.names = FALSE)
print(S5c)
print(range(S5c$ratio))

S5d_long <- bind_rows(lapply(samples, function(s)
  pathway_rank(per_sample[[s]]) %>% mutate(sample = s)))
S5d <- S5d_long %>%
  filter(pathway_name %in% pathways_report) %>%
  group_by(pathway_name) %>%
  summarise(n_samples  = n(),
            prob_mean  = mean(total_prob),
            prob_min   = min(total_prob),
            prob_max   = max(total_prob),
            rank_mean  = mean(rank),
            rank_worst = max(rank)) %>%
  arrange(rank_mean)
write.csv(S5d, file.path(out_dir, "S5d_pathways_per_sample.csv"), row.names = FALSE)

# NOTCH vs HGF in every sample
S5d_long %>% filter(pathway_name %in% c("NOTCH", "HGF", "WNT")) %>%
  select(sample, pathway_name, total_prob, rank) %>% arrange(sample, rank) %>% print()

# ---- S5e. Without population-size weighting ---------------------------------------
cc_nopop <- run_cellchat(hobj, population.size = FALSE)
saveRDS(cc_nopop, file.path(out_dir, "cellchat_no_popsize.rds"))
S5e <- notch_modules(cc_nopop) %>% select(module, n_LR_sig, sum_prob_sig)
write.csv(S5e, file.path(out_dir, "S5e_NOTCH_no_popsize.csv"), row.names = FALSE)

writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo_stats.txt"))
