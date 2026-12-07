# MAPPING DI ORGANOIDI EPATICI MULTILINEAGE SU REFERENCE PUBBLICI
# GitHub manuscript scope: Carolina, Saiki, Velazquez_DesLO only.
# Source report version 2026-09-13. Script unico: nessun source di altri file R.
# I moduli storici sono incorporati sotto per riprodurre le due fasi effettive:
# proiezione iniziale e revisione documentata delle annotazioni.
# Le etichette query NON sono utilizzate per annotare i reference.
# Non e una integrazione congiunta dei dataset o una nuova annotazione originale.
#
# USO (da terminale, cambiare /percorso/Paper):
# Rscript riproduci_mapping_organoidi.R /percorso/Paper figures
# Rscript riproduci_mapping_organoidi.R /percorso/Paper mapping /percorso/nuovo_output
# Rscript riproduci_mapping_organoidi.R /percorso/Paper raw /percorso/nuovo_output
# Quarto argomento opzionale: Carolina,Saiki,Velazquez_DesLO
# figures: verifica risultati correnti, rigenera le 3 UMAP del manoscritto e tabelle; non ricalcola ancore.
# mapping: usa i reference curati congelati in mapping/references; ricalcola
#          tutte le ancore/proiezioni e applica la revisione paper-guided.
# raw: ricrea anche reference dai depositi locali. Richiede il confronto esatto
#      cellule/cluster con i reference curati prima di applicare chiavi manuali.
#      Se fallisce, non applicare le etichette per numero: serve nuova curatela.
# mapping/raw: output NUOVO, separato; non sovrascrive analisi precedenti.
# Richiede input originali/locali: questo script non incorpora matrici biologiche.
# R 4.5 / Seurat 5.3; Matrix, dplyr, future, ggplot2, patchwork; rhdf5 per raw.
# Nessuna installazione automatica, nessun download o invio di dati.
# Figure: tutte le cellule, annotazioni query originali; score non calibrati.
# Una nuova esecuzione puo avere differenze numeriche/stocastiche rispetto alle
# coordinate congelate del report. Il report descrive i risultati correnti.
args <- commandArgs(trailingOnly=TRUE)
input_root <- normalizePath(if(length(args)) args[1] else getwd(),mustWork=TRUE)
mode <- if(length(args)>=2) args[2] else 'figures'
stopifnot(mode %in% c('figures','mapping','raw'))
studies_all <- c('Carolina','Saiki','Velazquez_DesLO')
studies_run <- if(length(args)>=4) strsplit(args[4],',',fixed=TRUE)[[1]] else studies_all
stopifnot(length(studies_run)>0,all(studies_run %in% studies_all),!anyDuplicated(studies_run))
reviewed <- c('Carolina','Harrison','Saiki','Ouchi','Velazquez_FeLO')
required <- c('Seurat','Matrix','future','dplyr','ggplot2','patchwork')
if(mode=='raw') required<-c(required,'rhdf5')
missing<-required[!vapply(required,requireNamespace,logical(1),quietly=TRUE)]
if(length(missing)) stop('Pacchetti mancanti: ',paste(missing,collapse=', '))
suppressPackageStartupMessages({library(Seurat);library(Matrix);library(ggplot2);library(patchwork)})
future::plan('sequential');options(future.globals.maxSize=Inf);set.seed(42)
modules <- list()

# ---- Modulo incorporato reference_labels.R ----
modules[["reference_labels.R"]] <- r"---(# Manual curation of REFERENCE expression only. Query labels never used here.
# Guan labels derive from published Supplementary Table 1. Other cluster IDs are
# reconstructed at resolution 0.6 and must NOT be equated with author cluster IDs.
reference_maps <- list(
  Saiki = data.frame(cluster=as.character(0:19),
    label=c("Mesenchymal","Hepatocyte-like","Mesenchymal","Cycling hepatic progenitor",
      "Endothelial sinusoidal-enriched","Hepatobiliary progenitor","Cycling mesenchymal",
      "Epithelial mesenchymal hybrid","Mesenchymal developmental","Hepatobiliary progenitor",
      "Hepatocyte-like","Hepatocyte-like","Mesenchymal low-RNA","Endothelial arterial-enriched",
      "Mesodermal cardiac-like","Endothelial arterial-enriched","Mesenchymal remodeling",
      "Unassigned","Mesenchymal developmental","Endothelial low-RNA"),
    lineage=c("Mesenchymal","Hepatocyte","Mesenchymal","Hepatic progenitor","Endothelial",
      "Hepatic progenitor","Mesenchymal","Unresolved epithelial","Mesenchymal","Hepatic progenitor",
      "Hepatocyte","Hepatocyte","Mesenchymal","Endothelial","Other mesoderm","Endothelial",
      "Mesenchymal","Unassigned","Mesenchymal","Endothelial"),
    evidence=c("COL1A1 DCN LUM DES DLK1", "ALB ASGR1 CYP3A7 ABCB11 G6PC SLCO1B1",
      "COL1A1 COL1A2 DCN LUM PDGFRA", "HNF4A AFP GPC3 EPCAM PROX1 TOP2A",
      "PECAM1 CDH5 LYVE1 FCGR2B STAB1 F8; also arterial markers, not purified author EC4",
      "HNF4A HNF1B CFTR EPCAM AFP; hybrid hepatobiliary",
      "COL1A1 DCN LUM TOP2A MKI67", "EPCAM KRT19 KRT7 with COL1A1 LUM; mixed",
      "COL1A1 DCN LUM DLK1 PDGFRA", "EPCAM HNF1B SOX9 HNF4A AFP",
      "ALB ASGR1 APOA4 AFP", "ALB APOH AGXT FABP1 SERPINA1 AFP",
      "COL1A1 DCN LUM PTGDS; low-RNA state", "PECAM1 CDH5 EFNB2 GJA5 DLL4",
      "ACTC1 MYL7 HAND1 TECRL with mesenchymal program",
      "PECAM1 CDH5 EFNB2 GJA5 DLL4", "COL1A1 DCN LUM WNT2 CXCL12 ACTA2",
      "Low-information transcript pattern", "COL1A1 COL1A2 PRRX1 PDGFRA",
      "PECAM1 CDH5 CLDN5 KDR LYVE1; low-RNA")),
  Harrison = data.frame(cluster=as.character(0:15),
    label=c("Mesenchymal","Mesenchymal","Mesenchymal vascular-associated",
      "Hepatocyte precursor","Hepatocyte-like","Neural progenitor-like","Cycling mesenchymal",
      "Mesenchymal vascular-associated","Mesenchymal","Cholangiocyte-like keratinizing",
      "Cycling neural progenitor-like","Mesenchymal stress-associated","Ciliated unassigned",
      "Mesenchymal stress-associated","Neuronal","Macrophage-like"),
    lineage=c("Mesenchymal","Mesenchymal","Mesenchymal","Hepatic progenitor","Hepatocyte",
      "Neural","Mesenchymal","Mesenchymal","Mesenchymal","Cholangiocyte","Neural",
      "Mesenchymal","Unassigned","Mesenchymal","Neural","Immune"),
    evidence=c("COL1A1 COL1A2 DCN LUM PDGFRA PDPN", "COL1A1 LUM DLK1 PDGFRA",
      "COL1A1 LUM PDGFRA KDR GJA5; insufficient endothelial identity",
      "EPCAM AFP FGA FGB FGG TTR", "ALB HNF4A FABP1 APOA2 APOB; immature epithelial context",
      "SOX2 MAP2 ZIC4 PTPRZ1 GAP43", "MKI67 TOP2A COL1A1 DCN LUM",
      "KDR with COL1A1 LUM PDGFRA; insufficient endothelial identity", "COL1A1 COL1A2 PRRX1 BGN",
      "KRT7 KRT19 SOX9 SPP1; keratinizing program KRT13 KRT5",
      "SOX2 MAP2 TOP2A MKI67 FABP7", "COL1A1 LUM PDPN DLK1 CRYAB CLU",
      "CDC20B CCNO TEKT1 CLDN5; no PECAM1/CDH5 support", "COL1A1 LUM PDPN SAA1 SAA2",
      "STMN2 MAP2 SNAP25 SYT1 ELAVL4 DCX", "C1QA C1QB TYROBP FCER1G CSF1R")),
  Carolina = data.frame(cluster = as.character(0:10),
    label = c("Unassigned", "Hepatobiliary progenitor", "Epithelial hybrid",
      "Endothelial", "Hepatocyte precursor", "Mesenchymal", "Cholangiocyte-like",
      "Hepatobiliary progenitor", "Cycling unassigned", "Endothelial", "Hepatocyte-like"),
    lineage = c("Unassigned","Hepatic progenitor","Unresolved epithelial","Endothelial",
      "Hepatic progenitor","Mesenchymal","Cholangiocyte","Hepatic progenitor",
      "Unassigned","Endothelial","Hepatocyte"),
    evidence = c("Low-information marker pattern", "EPCAM KRT19 DLK1 FOXA2 PROX1; immature/hybrid",
      "KRT8 KRT18 KRT19 TFF3 TTR FABP1; mixed epithelial", "PECAM1 CLDN5 ESAM CD34",
      "ALB AFP GPC3 APOA1", "COL1A1 COL1A2 DCN LUM PDGFRA PDPN",
      "KRT19 EPCAM MUC1 CLDN4 GRHL2", "EPCAM KRT19 DLK1 PROX1 SOX2; immature/hybrid",
      "TOP2A UBE2C; lineage not resolved", "PECAM1 CDH5 KDR ESAM ERG", "ALB APOA1 APOA2 MAT1A AGXT"))
)
)---"

# ---- Modulo incorporato additional_reference_labels.R ----
modules[["additional_reference_labels.R"]] <- r"---(# Reference-only marker curation for new references; completed before query mapping.
reference_maps$Ouchi<-data.frame(cluster=as.character(0:11),
 label=c('Hepatobiliary progenitor-like','Mesenchymal','Mesenchymal contractile','Hepatocyte-like immature','Intestinal-like epithelial','Cycling hepatobiliary','Hepatobiliary epithelial','Enteroendocrine-like','Cycling mesenchymal','Neural progenitor-like','Epithelial mesenchymal hybrid','Mesenchymal inflammatory'),
 lineage=c('Hepatic progenitor','Mesenchymal','Mesenchymal','Hepatocyte','Other epithelial','Hepatic progenitor','Hepatic progenitor','Other epithelial','Mesenchymal','Neural','Unresolved epithelial','Mesenchymal'),
 evidence=c('EPCAM KRT19 CFTR SOX9 with HNF4A ASGR1 AFP; mixed hepatobiliary','COL1A1 DCN LUM PDGFRA CXCL12','COL1A1 LUM MYLK ACTG2 SYNPO2','ASGR1 ASGR2 APOA1 TF TM4SF5 HNF4A AFP; immature and KRT19-positive','FABP2 FABP6 MUC17 SLC15A1 SLC26A3 APOA4; intestinal signature despite hepatic genes','MKI67 TOP2A UBE2C with EPCAM KRT19 HNF4A','EPCAM KRT19 HNF4A NR1H4 LGALS4; mixed epithelial identity','CHGA NEUROD1 INSM1 SYP with MUC2 GUCA2A GUCA2B; enteroendocrine-like','TOP2A MKI67 with COL1A1 DCN LUM','SOX2 NCAM1 TUBB2B CHL1 TTYH1; neural-like and mixed epithelial','KRT7 KRT19 KRT17 with COL1A1 DCN LUM; unresolved mixed phenotype','COL1A1 DCN LUM PDGFRA with SAA1 SAA2 CD14; not sufficient for macrophage identity'))
reference_maps$Velazquez_FeLO<-data.frame(cluster=as.character(0:10),
 label=c('Hepatocyte-like','Hepatobiliary progenitor-like','Hepatocyte-like metabolic','Hepatobiliary intestinal-biased','Mesenchymal contractile','Cholangiocyte-like','Hepatobiliary progenitor-like','Hepatocyte-like low-complexity','Cycling hepatic progenitor','Endothelial-like','Unassigned'),
 lineage=c('Hepatocyte','Hepatic progenitor','Hepatocyte','Unresolved epithelial','Mesenchymal','Cholangiocyte','Hepatic progenitor','Hepatocyte','Hepatic progenitor','Endothelial','Unassigned'),
 evidence=c('ALB HNF4A ASGR1 ARG1 FBP1 ORM1; AFP ubiquitous, not independently diagnostic','EPCAM KRT19 HNF4A ASGR1 with CST1 GUCA2A TFF1; immature mixed epithelial','CPS1 MAT1A ALB HNF4A ASGR1; metabolic hepatic','EPCAM KRT19 HNF4A CFTR with CDX2 TFF2 TFF3; unresolved hepatobiliary/intestinal','COL1A1 DCN LUM DES ACTA2 POSTN HAND1; mesenchymal rather than mature HSC certainty','KRT7 KRT19 MUC1 CFTR SOX9; hepatic and stromal signals also present','HHEX ONECUT1 PROX1 ALB ASGR1 EPCAM KRT19','ARG1 HPD GSTA1 FBP1 FABP1; weaker broad complexity, cautious hepatic label','MKI67 TOP2A FOXM1 with ALB HNF4A ASGR1 EPCAM','PECAM1 CDH5 CLDN5 CD34 ROBO4 ESM1','22 cells, no coherent lineage-specific differential program'))
)---"

# ---- Modulo incorporato paper_guided_reference_labels.R ----
modules[["paper_guided_reference_labels.R"]] <- r"---(# Analyst reconstruction guided by paper markers. Never author barcode labels.
source('reference_labels.R');source('additional_reference_labels.R')
paper_maps<-reference_maps
paper_maps$Carolina$label<-c('Unassigned','Immature hepatobiliary epithelial','Immature epithelial hybrid (low complexity)',
  'Endothelial-like','Immature hepatocyte-like','Mesenchymal-like','Cholangiocyte-like',
  'Immature hepatobiliary epithelial (SOX2+)','Cycling unassigned','Endothelial-like','Hepatocyte-like')
# Hybrid status is retained: it is not converted into confident progenitor identity.
paper_maps$Harrison$label<-c('Stellate-like','Stellate-like','Mesenchymal vascular-associated (EC unresolved)',
  'Hepatocyte precursor-like','Hepatocyte-like','Neural progenitor-like','Cycling stellate-like',
  'Mesenchymal vascular-associated (EC unresolved)','Stellate-like','Cholangiocyte-like keratinizing',
  'Cycling neural progenitor-like','Stellate-like stress-associated','Cilia-bearing cell-like',
  'Stellate-like stress-associated','Neuron-like','Kupffer/macrophage-like')
paper_maps$Harrison$lineage[paper_maps$Harrison$cluster=='12']<-'Neural'
paper_maps$Saiki$label<-c('Stellate-like','Hepatocyte-like','Stellate-like','Cycling hepatoblast-like',
  'Endothelial sinusoidal-enriched','Hepatoblast-like','Cycling stellate-like',
  'Mesodermal progenitor-like (ISL1+)','Stellate-like developmental','Cholangiocyte-like (hepatobiliary)',
  'Hepatoblast-like','Hepatocyte-like','Stellate-like low-RNA','Endothelial arterial/venous mixed',
  'Mesodermal progenitor-like (ACTC1+)','Endothelial arterial-enriched','Stellate-like remodeling',
  'Stellate-like low-RNA','Mesenchymal ISL1+ (mixed progenitor)','Endothelial low-RNA')
paper_maps$Saiki$lineage[match(c('7','9','10','17'),paper_maps$Saiki$cluster)]<-
  c('Other mesoderm','Cholangiocyte','Hepatic progenitor','Mesenchymal')
paper_maps$Ouchi$label<-c('Hepatocyte-like immature','Stellate-like','Stellate-like contractile',
  'Hepatocyte-like immature','Hepatic/intestinal epithelial','Cycling hepatocyte-like immature',
  'Hepatocyte-like immature','Enteroendocrine-like (biliary progenitor unresolved)',
  'Cycling stellate-like','Neural progenitor-like','Biliary/mesenchymal hybrid','Inflammatory mesenchymal (Kupffer unresolved)')
paper_maps$Ouchi$lineage[match(c('0','5','6'),paper_maps$Ouchi$cluster)]<-'Hepatocyte'
paper_maps$Velazquez_FeLO$label<-c('Hepatocyte-like','Hepatobiliary progenitor-like','Hepatocyte-like metabolic',
  'Hepatobiliary intestinal-biased','Stellate-like contractile','Cholangiocyte-like','Hepatobiliary progenitor-like',
  'Hepatocyte-like low-complexity','Cycling hepatic progenitor','Endothelial-like','Unassigned')
paper_sources<-c(Carolina='10.1038/s41467-024-51487-3 Fig.5A',
  Harrison='10.1038/s12276-023-01074-1 Methods and Supplementary Fig.2',
  Saiki='10.1038/s41551-025-01416-6 Supplementary Tables 5 and 7',
  Ouchi='10.1016/j.cmet.2019.05.007 Fig.1F and Results',
  Velazquez_FeLO='10.1016/j.cels.2020.11.002 single-cell Results and Fig.4')
paper_notes<-list(
  Carolina=c('Sparse lineage markers; ALB alone cannot resolve identity',
  'Mixed epithelial/hepatic program; not assigned an author cluster number',
  'KRT19 64%, HNF4A 4%, ASGR1 5%; hybrid retained with low-complexity caveat',
  'PECAM1/ESAM/CLDN5 program','ALB/AFP 100%, ASGR1 56%; immature hepatic',
  'PDGFRB 32%, COL1A1/DCN/LUM; compatible mesenchymal',
  'EPCAM 90%, KRT19 95%, SOX9 42%, HES1 61%',
  'EPCAM/KRT19 and SOX2/TUBB3; mixed phenotype retained',
  'Cell-cycle program without convincing lineage assignment','PECAM1 97%; endothelial',
  'ALB 100%, MAT1A/AGXT/APOA2; hepatic'),
  Harrison=c('Stromal program; AST/RST distinction not established',
  'Stromal program; AST/RST distinction not established',
  'KDR/HAND1 positive but endothelial core incomplete; no forced EC call',
  'Immature hepatic program','Hepatic program',
  'SOX2 68%, PAX6 31%; neural, glial subtype not established',
  'MKI67 73% with COL1A1/DCN/LUM; cycling stellate-like, compatible AST',
  'KDR/HAND1 positive but endothelial core incomplete; no forced MVEC call',
  'MGP 88%, ELN 39%; compatible resting stellate-like, grouped at broader level',
  'Biliary/keratinizing program compatible CHO',
  'MKI67 84%, SOX2 85%, PAX6 44%; cycling neural progenitor',
  'Stromal with stress signature',
  'FOXJ1 57%, CCNO 49%, TEKT1 46%, CDC20B 25%; compatible CBC, not author UN',
  'Stromal with inflammatory/stress signature','STMN2 94%, neuronal differential markers',
  'C1QA 95%, CD14 75%, CSF1R 56%; macrophage, KPC/KPP not separated'),
  Saiki=c('Table5 stellate program','Table5 hepatocyte program',
  'Table5 stellate program; proliferation heterogeneous','Table5 hepatoblast and cell-cycle program',
  'Table7 EC4 enrichment and endothelial core; not purified original EC4',
  'Table5 hepatoblast program; CFTR expression is not sufficient for mature cholangiocyte',
  'Table5 proliferating stellate program','Table5 ISL1 mesodermal program; ISL1 68%, HAND1 71%',
  'Stellate markers dominate; tiny undefined signature is not a classifier',
  'Table5 cholangiocyte program strongest; SOX9/KRT19, hepatic coexpression retained',
  'Table5 hepatoblast program stronger than hepatocyte; immature hepatic state',
  'Hepatic identity retained with low complexity','Stromal identity with low complexity',
  'Arterial and venous markers; do not equate with original author EC numbers',
  'Table5 ACTC1 mesodermal program, ACTC1 90%, HAND1 79%',
  'Table7 arterial enrichment; GJA5/EFNB2 100%',
  'Table5 stellate program, WNT2/CXCL12 remodeling',
  'COL1A1 99%, DCN 66%, LUM 81% and Table5 stellate enrichment; low-RNA caveat',
  'ISL1 60% with COL1A1 99%, LUM 86%; mixed mesenchymal/progenitor identity',
  'PECAM1 72%, CDH5 57%; low-RNA endothelial'),
  Ouchi=c('HNF4A 49%, CEBPA 59%, RBP4 72%, ASGR1 41%; paper hepatic markers',
  'VIM 99%, COL1A1 98%, DES 52%; stellate-like',
  'VIM 100%, COL1A1 90%, DES 47%; contractile stellate-like',
  'Four paper hepatic markers; immature identity retained',
  'Hepatic markers coexist with FABP6/MUC17/SLC15A1; not forced into paper hepatic class',
  'Four paper hepatic markers with cell cycle; immature hepatic',
  'HNF4A 45%, CEBPA 61%, RBP4 63%; hepatic, low ASGR1',
  'FOXA2/PROX1 and some NEUROG3 overlap with paper progenitors, but CHGA/NEUROD1/INSM1; unresolved relation',
  'Stromal program and cell cycle','SOX2/NCAM1 and neural differential markers',
  'KRT7 42%, KRT17 25%, TACSTD2 56% but COL1A1 85%; biliary/stromal hybrid',
  'CD14/FLT1/GPBAR1 overlap paper Kupffer markers; COL1A1 100%, negligible TYROBP/C1QA/CSF1R; not secure Kupffer'),
  Velazquez_FeLO=reference_maps$Velazquez_FeLO$evidence)
for(s in names(paper_sources)) {
  stopifnot(nrow(paper_maps[[s]])==length(paper_notes[[s]]))
  paper_maps[[s]]$paper_source<-paper_sources[s]
  paper_maps[[s]]$paper_evidence<-paper_notes[[s]]
  paper_maps[[s]]$annotation_status<-'Paper-guided reconstruction; not original author barcode labels'
}
)---"

# ---- Modulo incorporato prepare_query_mapping.R ----
modules[["prepare_query_mapping.R"]] <- r"---(suppressPackageStartupMessages(library(Seurat))
input <- "hobj (2).RDS"
output <- "query_mapping_input.rds"
if (file.exists(output)) stop("Output exists; inspect before overwriting")
x <- readRDS(input)
m <- x[[]]
stopifnot(identical(rownames(m), colnames(x)))
stopifnot(!anyNA(m$lineage_subclusters), !anyNA(m$lineage), !anyNA(m$sample))
stopifnot(identical(as.character(Idents(x)), as.character(m$lineage_subclusters)))
m$query_label <- as.character(m$lineage_subclusters)
m$query_lineage <- as.character(m$lineage)
m$query_label_source <- "original lineage_subclusters; selected by user 2026-09-10"
counts <- LayerData(x, assay = "RNA", layer = "counts")
stopifnot(identical(colnames(counts), rownames(m)))
query <- CreateSeuratObject(counts = counts, meta.data = m, project = "organoidi_epatici_multilineage_mapping")
Idents(query) <- "query_label"
stopifnot(identical(colnames(query), colnames(x)), ncol(query) == 52819L)
stopifnot(identical(as.character(Idents(query)), as.character(x$lineage_subclusters)))
# RNA counts and complete metadata only: normalization and reference projection
# will be performed explicitly in the mapping pipeline. Original reductions and
# ALRA data remain in the untouched input object.
saveRDS(query, output, compress = "gzip")
saved <- readRDS(output)
stopifnot(identical(colnames(saved), colnames(query)),
          identical(saved$query_label, query$query_label),
          identical(dim(saved[["RNA"]]), dim(query[["RNA"]])))
writeLines(c(
  paste("Input:", normalizePath(input)),
  paste("Output:", normalizePath(output)),
  paste("Cells:", ncol(query), "Genes:", nrow(query)),
  "Label: query_label copied from lineage_subclusters",
  "Lineage: query_lineage copied from lineage",
  "All original metadata preserved; RNA counts only; no mapping run yet",
  "Saved object reread: cell order, labels and dimensions verified",
  capture.output(table(query$query_label)),
  capture.output(sessionInfo())
), "query_mapping_preparation.txt")
)---"

# ---- Modulo incorporato prepare_public_references.R ----
modules[["prepare_public_references.R"]] <- r"---(suppressPackageStartupMessages({library(Seurat); library(Matrix); library(dplyr)})
options(future.globals.maxSize = 8 * 1024^3)
future::plan("sequential")
set.seed(42)
dir.create("mapping", showWarnings = FALSE)
dir.create("mapping/references", showWarnings = FALSE)

read_tar_reference <- function(study, accession) {
  tmp <- tempfile(paste0(study, "_")); dir.create(tmp)
  on.exit(unlink(tmp, recursive = TRUE))
  untar(file.path("references", study, paste0(accession, "_RAW.tar")), exdir = tmp)
  files <- list.files(tmp, pattern = "matrix.mtx.gz$", full.names = TRUE)
  mats <- list(); metas <- list()
  for (f in files) {
    prefix <- sub("matrix.mtx.gz$", "", f)
    id <- sub("_$", "", basename(prefix))
    mat <- ReadMtx(mtx = f, cells = paste0(prefix, "barcodes.tsv.gz"),
                   features = paste0(prefix, "features.tsv.gz"), feature.column = 2)
    original <- colnames(mat)
    colnames(mat) <- paste(id, original, sep = "_")
    mats[[id]] <- mat
    metas[[id]] <- data.frame(reference_sample = id, original_barcode = original,
                              row.names = colnames(mat))
  }
  stopifnot(all(vapply(mats, function(m) identical(rownames(m), rownames(mats[[1]])), logical(1))))
  counts <- do.call(cbind, mats)
  metadata <- do.call(rbind, unname(metas))
  CreateSeuratObject(counts, meta.data = metadata, project = study)
}

prepare <- function(study, accession) {
  dest <- file.path("mapping/references", paste0(study, ".rds"))
  if (file.exists(dest)) {message("Already prepared: ", study); return(invisible(NULL))}
  message(format(Sys.time()), " Preparing ", study)
  if (study == "Guan") {
    e <- new.env(); load("references/Guan/GSE154883_C123.SeuratV3.Robj.gz", e)
    old <- e$C123v3
    m <- old@meta.data
    m$original_cluster <- as.character(m$res.0.6)
    # Supplement Fig. S2c: control donors ~1601/1595/2178; ARPKD ~4110/226/2870.
    # Group assignment inferred by matching these donor counts, not from query.
    m$condition_inferred <- ifelse(as.character(m$group) == "2", "Control", "ARPKD")
    write.csv(as.data.frame(table(m$donor, m$group)), "mapping/references/Guan_donor_groups.csv", row.names = FALSE)
    m$reference_sample <- paste(m$donor, m$condition_inferred, sep = "_")
    keep <- as.character(m$group) == "2"
    ref <- CreateSeuratObject(old@assays$RNA@counts[, keep], meta.data = m[keep, ], project = study)
    rm(old, e); gc()
    # Author assignments: Supplementary Table 1, page 16; unknowns remain unknown.
    label <- c(`0`="Mesenchymal",`1`="Mesenchymal",`2`="Mesothelial",`3`="Mesenchymal",
      `4`="Mesenchymal",`5`="Hepatocyte precursor",`6`="Mesenchymal",`7`="Mesenchymal",
      `8`="Early endothelial",`9`="Early endothelial",`10`="Cholangiocyte",
      `11`="Unassigned",`12`="Unassigned",`13`="Unassigned",`14`="Endothelial")
    ref$reference_label <- unname(label[ref$original_cluster])
    ref$reference_annotation_source <- "Guan Supplementary Table 1; original deposited clusters"
    ref$reference_cluster <- ref$original_cluster
  } else {
    ref <- read_tar_reference(study, accession)
  }
  n_before <- ncol(ref)
  ref$percent.mt <- PercentageFeatureSet(ref, pattern = "^MT-")
  # Conservative common basic QC; retain original identities for all retained cells.
  ref <- subset(ref, subset = nFeature_RNA >= 200 & percent.mt <= 20)
  ref$reference_dataset <- study
  ref <- NormalizeData(ref, verbose = FALSE)
  ref <- FindVariableFeatures(ref, nfeatures = 3000, verbose = FALSE)
  use <- VariableFeatures(ref)
  use <- use[!grepl("^MT-|^RPL|^RPS|^ENSG", use)]
  VariableFeatures(ref) <- use
  ref <- ScaleData(ref, features = use, verbose = FALSE)
  ref <- RunPCA(ref, features = use, npcs = 30, seed.use = 42, verbose = FALSE)
  if (study != "Guan") {
    ref <- FindNeighbors(ref, dims = 1:30, verbose = FALSE)
    ref <- FindClusters(ref, resolution = 0.6, random.seed = 42, verbose = FALSE)
    ref$reference_cluster <- as.character(Idents(ref))
  }
  Idents(ref) <- "reference_cluster"
  ref <- RunUMAP(ref, reduction = "pca", dims = 1:30, return.model = TRUE, seed.use = 42, verbose = FALSE)
  message(format(Sys.time()), " Markers ", study)
  markers <- FindAllMarkers(ref, only.pos = TRUE, min.pct = 0.25,
       logfc.threshold = 0.25, max.cells.per.ident = 800, random.seed = 42, verbose = FALSE)
  write.csv(markers, file.path("mapping/references", paste0(study, "_markers.csv")), row.names = FALSE)
  top <- markers %>% group_by(cluster) %>% slice_max(avg_log2FC, n = 20, with_ties = FALSE)
  write.csv(top, file.path("mapping/references", paste0(study, "_top_markers.csv")), row.names = FALSE)
  write.csv(as.data.frame(table(ref$reference_cluster, ref$reference_sample)),
     file.path("mapping/references", paste0(study, "_cluster_samples.csv")), row.names = FALSE)
  writeLines(c(paste("Cells before QC", n_before), paste("Cells after QC", ncol(ref)),
       paste("Genes", nrow(ref)), paste("Variable features", length(use))),
       file.path("mapping/references", paste0(study, "_qc.txt")))
  saveRDS(ref, dest)
  message(format(Sys.time()), " Saved ", dest)
}
ids <- c(Carolina = "GSE240019", Harrison = "GSE245379", Saiki = "GSE270807", Guan = "GSE154883")
requested <- commandArgs(trailingOnly = TRUE)
if (length(requested)) ids <- ids[requested]
for (study in names(ids)) {prepare(study, ids[[study]]); gc()}
)---"

# ---- Modulo incorporato prepare_additional_references.R ----
modules[["prepare_additional_references.R"]] <- r"---(suppressPackageStartupMessages({library(Seurat);library(Matrix);library(dplyr);library(rhdf5)})
future::plan('sequential');options(future.globals.maxSize=Inf);set.seed(42)
read_input<-function(study) {
 if(study=='Hess_D21') {
  f<-'references/Hess/day21.h5ad'; get<-function(path) h5read(f,path)
  obs<-h5readAttributes(f,'obs')[['column-order']]
  meta<-setNames(lapply(obs,function(n) {
   path<-paste0('obs/',n);v<-get(path)
   if(is.list(v)&&all(c('categories','codes') %in% names(v))) {stopifnot(all(v$codes>=0));v$categories[v$codes+1L]} else as.vector(v)
  }),obs)
  meta<-as.data.frame(meta,stringsAsFactors=FALSE);meta$original_barcode<-get('obs/barcode')
  rownames(meta)<-paste0('Hess_',meta$original_barcode)
  shape<-h5readAttributes(f,'raw/X')$shape
  x<-as.numeric(get('raw/X/data'));stopifnot(all(is.finite(x)),all(x>=0),all(abs(x-round(x))<1e-6))
  mat<-new('dgCMatrix',x=x,i=as.integer(get('raw/X/indices')),p=as.integer(get('raw/X/indptr')),Dim=as.integer(rev(shape)))
  rownames(mat)<-as.vector(get('raw/var/_index'));colnames(mat)<-rownames(meta)
  stopifnot(!anyDuplicated(rownames(mat)),!anyDuplicated(colnames(mat)),all(meta$condition=='Day21'),all(meta$culture=='ULA'))
  # AnnData raw/X was verified as integer UMI counts; CSR cells x genes is CSC genes x cells.
  stopifnot(max(abs(Matrix::colSums(mat)-meta$total_counts))<1e-5)
  meta$reference_sample<-paste0('Hess_D21_',meta$sample)
  meta$reference_cluster<-as.character(meta$leiden_0.1)
  meta$reference_label<-meta$celltype_literature
  map<-c('Cholangiocyte-like'='Cholangiocyte','Embryonic stem cell-like'='Pluripotent-like','HSC-like'='Mesenchymal','Hepatocyte-like'='Hepatocyte')
  meta$reference_lineage<-unname(map[meta$reference_label]);stopifnot(!anyNA(meta$reference_lineage))
  meta$reference_annotation_source<-'Author-deposited celltype_literature in GSE207889_day21.h5ad; Day21 ULA only'
  return(CreateSeuratObject(mat,meta.data=meta,project=study))
 }
 is_ouchi<-study=='Ouchi'
 archive<-if(is_ouchi)'references/Ouchi/GSE130073_RAW.tar' else 'references/Velazquez/GSE159491_RAW.tar'
 prefix<-if(is_ouchi)'GSM3731527_Human_liver_organoids_' else if(study=='Velazquez_FeLO')'GSM4830978_FeLO_D17_' else 'GSM4830979_DesLO_D17_'
 feature<-if(is_ouchi)'genes.tsv.gz' else 'features.tsv.gz'
 tmp<-tempfile();dir.create(tmp);on.exit(unlink(tmp,recursive=TRUE))
 wanted<-paste0(prefix,c('matrix.mtx.gz','barcodes.tsv.gz',feature));untar(archive,files=wanted,exdir=tmp)
 for(f in list.files(tmp,full.names=TRUE)) {con<-gzfile(f,'rb');while(length(readBin(con,'raw',n=1048576))>0){};close(con)}
 mat<-ReadMtx(file.path(tmp,wanted[1]),file.path(tmp,wanted[2]),file.path(tmp,wanted[3]),feature.column=2)
 orig<-colnames(mat);colnames(mat)<-paste0(prefix,orig)
 meta<-data.frame(original_barcode=orig,reference_sample=sub('_$','',prefix),row.names=colnames(mat))
 CreateSeuratObject(mat,meta.data=meta,project=study)
}
for(study in commandArgs(trailingOnly=TRUE)) {
 dest<-file.path('mapping/references',paste0(study,'.rds'))
 if(file.exists(dest))next
 message(Sys.time(),' Preparing ',study)
 ref<-read_input(study);n0<-ncol(ref)
 ref$percent.mt<-PercentageFeatureSet(ref,pattern='^MT-')
 ref<-subset(ref,subset=nFeature_RNA>=200 & percent.mt<=20)
 if(study=='Velazquez_FeLO') ref<-subset(ref,subset=nFeature_RNA>1250 & nFeature_RNA<7500)
 ref$reference_dataset<-study
 ref<-NormalizeData(ref,verbose=FALSE);ref<-FindVariableFeatures(ref,nfeatures=3000,verbose=FALSE)
 use<-VariableFeatures(ref);use<-use[!grepl('^MT-|^RPL|^RPS|^ENSG|GFP|mCherry|WPRE|dCas|SynTF',use,ignore.case=FALSE)]
 VariableFeatures(ref)<-use
 ref<-ScaleData(ref,features=use,verbose=FALSE);ref<-RunPCA(ref,features=use,npcs=30,seed.use=42,verbose=FALSE)
 if(study!='Hess_D21') {
  ref<-FindNeighbors(ref,dims=1:30,verbose=FALSE);ref<-FindClusters(ref,resolution=.6,random.seed=42,verbose=FALSE)
  ref$reference_cluster<-as.character(Idents(ref))
 }
 Idents(ref)<-'reference_cluster';ref<-RunUMAP(ref,dims=1:30,return.model=TRUE,seed.use=42,verbose=FALSE)
 markers<-FindAllMarkers(ref,only.pos=TRUE,min.pct=.25,logfc.threshold=.25,max.cells.per.ident=800,random.seed=42,verbose=FALSE)
 write.csv(markers,file.path('mapping/references',paste0(study,'_markers.csv')),row.names=FALSE)
 write.csv(markers %>% group_by(cluster) %>% slice_max(avg_log2FC,n=25,with_ties=FALSE),file.path('mapping/references',paste0(study,'_top_markers.csv')),row.names=FALSE)
 writeLines(c(paste('Cells before QC',n0),paste('Cells after QC',ncol(ref)),paste('Genes',nrow(ref)),paste('HVG',length(use))),file.path('mapping/references',paste0(study,'_qc.txt')))
 if(study=='Hess_D21') write.csv(unique(ref[[]][,c('reference_cluster','reference_label','reference_lineage','reference_annotation_source')]),'mapping/references/Hess_D21_author_labels.csv',row.names=FALSE)
 saveRDS(ref,dest);message(Sys.time(),' SAVED ',dest);rm(ref,markers);gc()
}
)---"

# ---- Modulo incorporato map_query_to_references.R ----
modules[["map_query_to_references.R"]] <- r"---(suppressPackageStartupMessages({library(Seurat); library(Matrix)})
future::plan("sequential")
# Sequential execution: no export to parallel workers. Seurat closures can
# exceed the default globals-size cap even without parallel data transfer.
options(future.globals.maxSize = Inf)
set.seed(42)
source("reference_labels.R")
studies <- commandArgs(trailingOnly = TRUE)
if (!length(studies)) studies <- c("Carolina","Harrison","Saiki","Guan")
query_base <- readRDS("query_mapping_input.rds")
stopifnot(ncol(query_base) == 52819, !anyDuplicated(colnames(query_base)))
for (study in studies) {
  message(format(Sys.time()), " START reference=", study, " query=organoidi_epatici_multilineage")
  outdir <- file.path("mapping", study); dir.create(outdir, showWarnings = FALSE)
  reference <- readRDS(file.path("mapping/references", paste0(study, ".rds")))
  if (study == "Guan") {
    broad <- c("Mesenchymal"="Mesenchymal", "Mesothelial"="Mesothelial",
      "Hepatocyte precursor"="Hepatic progenitor", "Early endothelial"="Endothelial",
      "Cholangiocyte"="Cholangiocyte", "Unassigned"="Unassigned", "Endothelial"="Endothelial")
    reference$reference_lineage <- unname(broad[reference$reference_label])
    annotation_source <- "Original clusters and Guan Supplementary Table 1"
  } else {
    config <- reference_maps[[study]]
    stopifnot(!is.null(config), !anyDuplicated(config$cluster))
    stopifnot(setequal(config$cluster, unique(reference$reference_cluster)))
    idx <- match(reference$reference_cluster, config$cluster)
    reference$reference_label <- config$label[idx]
    reference$reference_lineage <- config$lineage[idx]
    annotation_source <- "Reconstructed reference-only marker curation; not author barcode labels"
    write.csv(config, file.path(outdir,"reference_annotation_key.csv"), row.names=FALSE)
  }
  stopifnot(!anyNA(reference$reference_label), !anyNA(reference$reference_lineage))
  # Strip query labels out of the computational query metadata. They are restored
  # for comparison only AFTER mapping, so they cannot influence reference labels.
  saveRDS(list(umap=Embeddings(reference,"umap"), metadata=reference[[]],
       annotation_source=annotation_source), file.path(outdir,"reference_coordinates_metadata.rds"))
  parts <- list()
  for (sample_id in unique(query_base$sample)) {
    dest <- file.path(outdir,paste0(sample_id,"_mapping.rds"))
    if (file.exists(dest)) {parts[[sample_id]] <- readRDS(dest); next}
    cells <- colnames(query_base)[query_base$sample == sample_id]
    query <- CreateSeuratObject(LayerData(query_base,layer="counts")[,cells], project="organoidi_epatici_multilineage_query")
    query <- NormalizeData(query, verbose=FALSE)
    shared <- intersect(VariableFeatures(reference), rownames(query))
    stopifnot(length(shared) >= 1000)
    message(format(Sys.time())," ",study," / ",sample_id," shared HVG=",length(shared)," query cells=",ncol(query))
    anchors <- FindTransferAnchors(reference=reference, query=query,
      normalization.method="LogNormalize", reference.reduction="pca",
      reduction="pcaproject", project.query=FALSE, features=shared,
      dims=1:30, npcs=30, k.anchor=5, k.filter=NA, verbose=FALSE)
    mapped <- MapQuery(anchorset=anchors, query=query, reference=reference,
       refdata=list(label="reference_label", lineage="reference_lineage", cluster="reference_cluster"),
       reference.reduction="pca", reduction.model="umap", verbose=FALSE)
    scores <- as.matrix(GetAssayData(mapped[["prediction.score.lineage"]], layer="data"))
    top2 <- apply(scores,2,function(z) sort(z,decreasing=TRUE)[1:2])
    md <- mapped[[]]
    md$barcode <- rownames(md); md$sample <- sample_id
    md$query_label <- query_base$query_label[match(rownames(md),colnames(query_base))]
    md$query_lineage <- query_base$query_lineage[match(rownames(md),colnames(query_base))]
    md$lineage_margin <- top2[1,] - top2[2,]
    md$mapping_support <- ifelse(md$predicted.lineage %in% c("Unassigned","Unresolved epithelial"),
      "Unresolved reference", ifelse(md$predicted.lineage.score >= 0.5 & md$lineage_margin >= 0.15,
      "Supported", "Low confidence"))
    md$reference_dataset <- study
    res <- list(metadata=md, lineage_scores=scores,
      label_scores=as.matrix(GetAssayData(mapped[["prediction.score.label"]],layer="data")),
      umap=Embeddings(mapped,"ref.umap"), pca=Embeddings(mapped,"ref.pca"),
      shared_variable_features=shared, n_anchors=nrow(anchors@anchors),
      reference_cells=ncol(reference), annotation_source=annotation_source)
    stopifnot(identical(rownames(res$metadata),rownames(res$umap)),nrow(md)==length(cells),
       !anyNA(md$predicted.label),all(is.finite(res$umap)),
       max(abs(colSums(scores)-1)) < 1e-5)
    saveRDS(res,dest)
    parts[[sample_id]] <- res
    message(format(Sys.time())," SAVED ",dest)
    rm(query,anchors,mapped,scores,res);gc()
  }
  md <- do.call(rbind,lapply(parts,`[[`,"metadata")); rownames(md) <- md$barcode
  md <- md[colnames(query_base),]
  stopifnot(nrow(md)==52819,!anyDuplicated(md$barcode),identical(md$barcode,colnames(query_base)))
  write.csv(md,file.path(outdir,"query_predictions.csv"),row.names=FALSE)
  write.csv(as.data.frame(table(md$query_label,md$predicted.label,md$mapping_support)),
    file.path(outdir,"query_label_vs_reference.csv"),row.names=FALSE)
  writeLines(c(annotation_source, "Direction: public reference -> organoidi_epatici_multilineage query",
    "Support flag: lineage score >=0.5 and top-two margin >=0.15; exploratory, not calibrated probabilities",
    capture.output(sessionInfo())),file.path(outdir,"methods_session.txt"))
  message(format(Sys.time())," COMPLETE ",study)
  rm(reference,parts,md);gc()
}
)---"

# ---- Modulo incorporato map_additional_references.R ----
modules[["map_additional_references.R"]] <- r"---(suppressPackageStartupMessages({library(Seurat); library(Matrix)})
future::plan("sequential")
# Sequential execution: no export to parallel workers. Seurat closures can
# exceed the default globals-size cap even without parallel data transfer.
options(future.globals.maxSize = Inf)
set.seed(42)
source("reference_labels.R")
source("additional_reference_labels.R")
studies <- commandArgs(trailingOnly = TRUE)
if (!length(studies)) studies <- c("Hess_D21","Ouchi","Velazquez_FeLO","Velazquez_DesLO")
query_base <- readRDS("query_mapping_input.rds")
stopifnot(ncol(query_base) == 52819, !anyDuplicated(colnames(query_base)))
for (study in studies) {
  message(format(Sys.time()), " START reference=", study, " query=organoidi_epatici_multilineage")
  outdir <- file.path("mapping", study); dir.create(outdir, showWarnings = FALSE)
  reference <- readRDS(file.path("mapping/references", paste0(study, ".rds")))
  if (study == "Velazquez_DesLO") {
    # Missing author metadata must never become a transferable biological class.
    author <- read.csv("references/Velazquez/DesLO_D17_author_clusters.csv",check.names=FALSE)
    match_id <- match(reference$original_barcode,author[[1]])
    stopifnot(!anyNA(match_id),!any(reference$reference_label == "Unassigned"),
      identical(as.character(reference$author_cluster_label),author[[2]][match_id]))
  }
  if (study %in% c("Hess_D21","Velazquez_DesLO")) {
    annotation_source <- unique(reference$reference_annotation_source)
    stopifnot(length(annotation_source)==1)
    write.csv(unique(reference[[]][,c("reference_cluster","reference_label","reference_lineage")]),file.path(outdir,"reference_annotation_key.csv"),row.names=FALSE)
  } else if (study == "Guan") {
    broad <- c("Mesenchymal"="Mesenchymal", "Mesothelial"="Mesothelial",
      "Hepatocyte precursor"="Hepatic progenitor", "Early endothelial"="Endothelial",
      "Cholangiocyte"="Cholangiocyte", "Unassigned"="Unassigned", "Endothelial"="Endothelial")
    reference$reference_lineage <- unname(broad[reference$reference_label])
    annotation_source <- "Original clusters and Guan Supplementary Table 1"
  } else {
    config <- reference_maps[[study]]
    stopifnot(!is.null(config), !anyDuplicated(config$cluster))
    stopifnot(setequal(config$cluster, unique(reference$reference_cluster)))
    idx <- match(reference$reference_cluster, config$cluster)
    reference$reference_label <- config$label[idx]
    reference$reference_lineage <- config$lineage[idx]
    annotation_source <- "Reconstructed reference-only marker curation; not author barcode labels"
    write.csv(config, file.path(outdir,"reference_annotation_key.csv"), row.names=FALSE)
  }
  stopifnot(!anyNA(reference$reference_label), !anyNA(reference$reference_lineage))
  # Strip query labels out of the computational query metadata. They are restored
  # for comparison only AFTER mapping, so they cannot influence reference labels.
  saveRDS(list(umap=Embeddings(reference,"umap"), metadata=reference[[]],
       annotation_source=annotation_source), file.path(outdir,"reference_coordinates_metadata.rds"))
  parts <- list()
  for (sample_id in unique(query_base$sample)) {
    dest <- file.path(outdir,paste0(sample_id,"_mapping.rds"))
    if (file.exists(dest)) {
      cached <- readRDS(dest)
      stopifnot(cached$reference_cells == ncol(reference),identical(cached$annotation_source,annotation_source))
      parts[[sample_id]] <- cached; next
    }
    cells <- colnames(query_base)[query_base$sample == sample_id]
    query <- CreateSeuratObject(LayerData(query_base,layer="counts")[,cells], project="organoidi_epatici_multilineage_query")
    query <- NormalizeData(query, verbose=FALSE)
    shared <- intersect(VariableFeatures(reference), rownames(query))
    stopifnot(length(shared) >= 1000)
    message(format(Sys.time())," ",study," / ",sample_id," shared HVG=",length(shared)," query cells=",ncol(query))
    anchors <- FindTransferAnchors(reference=reference, query=query,
      normalization.method="LogNormalize", reference.reduction="pca",
      reduction="pcaproject", project.query=FALSE, features=shared,
      dims=1:30, npcs=30, k.anchor=5, k.filter=NA, verbose=FALSE)
    mapped <- MapQuery(anchorset=anchors, query=query, reference=reference,
       refdata=list(label="reference_label", lineage="reference_lineage", cluster="reference_cluster"),
       reference.reduction="pca", reduction.model="umap", verbose=FALSE)
    scores <- as.matrix(GetAssayData(mapped[["prediction.score.lineage"]], layer="data"))
    top2 <- apply(scores,2,function(z) sort(z,decreasing=TRUE)[1:2])
    md <- mapped[[]]
    md$barcode <- rownames(md); md$sample <- sample_id
    md$query_label <- query_base$query_label[match(rownames(md),colnames(query_base))]
    md$query_lineage <- query_base$query_lineage[match(rownames(md),colnames(query_base))]
    md$lineage_margin <- top2[1,] - top2[2,]
    md$mapping_support <- ifelse(md$predicted.lineage %in% c("Unassigned","Unresolved epithelial"),
      "Unresolved reference", ifelse(md$predicted.lineage.score >= 0.5 & md$lineage_margin >= 0.15,
      "Supported", "Low confidence"))
    md$reference_dataset <- study
    res <- list(metadata=md, lineage_scores=scores,
      label_scores=as.matrix(GetAssayData(mapped[["prediction.score.label"]],layer="data")),
      umap=Embeddings(mapped,"ref.umap"), pca=Embeddings(mapped,"ref.pca"),
      shared_variable_features=shared, n_anchors=nrow(anchors@anchors),
      reference_cells=ncol(reference), annotation_source=annotation_source)
    stopifnot(identical(rownames(res$metadata),rownames(res$umap)),nrow(md)==length(cells),
       !anyNA(md$predicted.label),all(is.finite(res$umap)),
       max(abs(colSums(scores)-1)) < 1e-5)
    saveRDS(res,dest)
    parts[[sample_id]] <- res
    message(format(Sys.time())," SAVED ",dest)
    rm(query,anchors,mapped,scores,res);gc()
  }
  md <- do.call(rbind,lapply(parts,`[[`,"metadata")); rownames(md) <- md$barcode
  md <- md[colnames(query_base),]
  stopifnot(nrow(md)==52819,!anyDuplicated(md$barcode),identical(md$barcode,colnames(query_base)))
  write.csv(md,file.path(outdir,"query_predictions.csv"),row.names=FALSE)
  write.csv(as.data.frame(table(md$query_label,md$predicted.label,md$mapping_support)),
    file.path(outdir,"query_label_vs_reference.csv"),row.names=FALSE)
  writeLines(c(annotation_source, "Direction: organoidi_epatici_multilineage cells are query projected onto public reference; labels transfer from reference to query",
    "Support flag: lineage score >=0.5 and top-two margin >=0.15; exploratory, not calibrated probabilities",
    capture.output(sessionInfo())),file.path(outdir,"methods_session.txt"))
  message(format(Sys.time())," COMPLETE ",study)
  rm(reference,parts,md);gc()
}
)---"

# ---- Modulo incorporato update_paper_guided_mapping.R ----
modules[["update_paper_guided_mapping.R"]] <- r"---(suppressPackageStartupMessages({library(Seurat);library(Matrix)})
future::plan('sequential');options(future.globals.maxSize=Inf)
source('paper_guided_reference_labels.R')
root<-'mapping/paper_guided';dir.create(root,recursive=TRUE,showWarnings=FALSE)
base<-readRDS('query_mapping_input.rds')
aggregate_scores<-function(scores,key) {
  stopifnot(all(rownames(scores)%in%names(key)),!anyNA(key))
  rowsum(scores,group=unname(key[rownames(scores)]),reorder=TRUE)
}
get_scores<-function(anchors,labels,cells) {
  # Same anchor weighting as MapQuery's TransferData step. Geometry is unchanged.
  x<-TransferData(anchorset=anchors,refdata=labels,dims=1:30,verbose=FALSE,prediction.assay=TRUE)
  scores<-as.matrix(GetAssayData(x,layer='data'))
  scores<-scores[setdiff(rownames(scores),'max'),cells,drop=FALSE]
  stopifnot(setequal(rownames(scores),unique(labels)))
  scores
}
verify<-character()
for(s in intersect(names(paper_sources), requested_studies)) {
  message(format(Sys.time()),' START ',s)
  out<-file.path(root,s);dir.create(out,showWarnings=FALSE)
  old<-reference_maps[[s]];new<-paper_maps[[s]]
  key<-merge(old[,c('cluster','label','lineage')],new,by='cluster',suffixes=c('_old',''))
  write.csv(key,file.path(out,'reference_annotation_key.csv'),row.names=FALSE)
  refmeta<-readRDS(file.path('mapping',s,'reference_coordinates_metadata.rds'))
  ii<-match(as.character(refmeta$metadata$reference_cluster),new$cluster);stopifnot(!anyNA(ii))
  refmeta$metadata$reference_label<-new$label[ii];refmeta$metadata$reference_lineage<-new$lineage[ii]
  refmeta$metadata$paper_evidence<-new$paper_evidence[ii]
  refmeta$annotation_source<-'Paper-guided reconstruction, reviewed 2026-09-11; not original author barcode labels'
  saveRDS(refmeta,file.path(out,'reference_coordinates_metadata.rds'))
  relation<-unique(data.frame(old=old$label,new=new$label,lineage=new$lineage))
  can_aggregate<-!anyDuplicated(relation$old)
  reference<-NULL
  if(!can_aggregate) {
    reference<-readRDS(file.path('mapping/references',paste0(s,'.rds')))
    jj<-match(reference$reference_cluster,new$cluster)
    reference$reference_label<-new$label[jj];reference$reference_lineage<-new$lineage[jj]
  }
  parts<-list()
  for(part in unique(base$sample)) {
    dest<-file.path(out,paste0(part,'_mapping.rds'))
    if(file.exists(dest)) {
      cached<-readRDS(dest);stopifnot(identical(cached$paper_annotation_key,new))
      parts[[part]]<-cached;next
    }
    z<-readRDS(file.path('mapping',s,paste0(part,'_mapping.rds')))
    cells<-rownames(z$metadata)
    # Verify exact regrouping reproduces the old lineage transfer before reuse.
    oldkey<-unique(old[,c('label','lineage')]);stopifnot(!anyDuplicated(oldkey$label))
    expected<-aggregate_scores(z$label_scores,setNames(oldkey$lineage,oldkey$label))
    stopifnot(setequal(rownames(expected),rownames(z$lineage_scores)))
    err<-max(abs(expected[rownames(z$lineage_scores),colnames(z$lineage_scores)]-z$lineage_scores))
    stopifnot(err<1e-6)
    if(can_aggregate) {
      ls<-aggregate_scores(z$label_scores,setNames(relation$new,relation$old))
      gs<-aggregate_scores(z$label_scores,setNames(relation$lineage,relation$old))
      method<-'Exact regrouping of existing anchor-weighted label scores; old lineage-score equivalence verified <1e-6'
    } else {
      set.seed(42)
      query<-CreateSeuratObject(LayerData(base,layer='counts')[,cells],project='organoidi_epatici_multilineage_query')
      query<-NormalizeData(query,verbose=FALSE)
      shared<-intersect(VariableFeatures(reference),rownames(query))
      stopifnot(identical(shared,z$shared_variable_features))
      message(format(Sys.time()),' recalculating transfer ',s,' / ',part)
      anchors<-FindTransferAnchors(reference=reference,query=query,normalization.method='LogNormalize',
        reference.reduction='pca',reduction='pcaproject',project.query=FALSE,features=shared,
        dims=1:30,npcs=30,k.anchor=5,k.filter=NA,verbose=FALSE)
      ls<-get_scores(anchors,reference$reference_label,cells)
      gs<-get_scores(anchors,reference$reference_lineage,cells)
      method<-'Recalculated FindTransferAnchors and TransferData for split labels; existing reference/query geometry preserved'
      rm(query,anchors);gc()
    }
    stopifnot(max(abs(colSums(ls)-1))<1e-5,max(abs(colSums(gs)-1))<1e-5)
    md<-z$metadata
    md$predicted.label<-rownames(ls)[max.col(t(ls),ties.method='first')]
    md$predicted.label.score<-apply(ls,2,max)
    md$predicted.lineage<-rownames(gs)[max.col(t(gs),ties.method='first')]
    md$predicted.lineage.score<-apply(gs,2,max)
    top<-apply(gs,2,function(x)sort(x,decreasing=TRUE)[1:2])
    md$lineage_margin<-top[1,]-top[2,]
    md$mapping_support<-ifelse(md$predicted.lineage%in%c('Unassigned','Unresolved epithelial'),
      'Unresolved reference',ifelse(md$predicted.lineage.score>=.5 & md$lineage_margin>=.15,'Supported','Low confidence'))
    md$predicted.label<-as.character(md$predicted.label);md$predicted.lineage<-as.character(md$predicted.lineage)
    z$metadata<-md;z$label_scores<-ls;z$lineage_scores<-gs
    z$annotation_source<-refmeta$annotation_source;z$paper_annotation_key<-new
    z$paper_guided_update_method<-method;z$old_score_regrouping_max_error<-err
    saveRDS(z,dest);parts[[part]]<-z
    message(format(Sys.time()),' SAVED ',s,' / ',part)
  }
  md<-do.call(rbind,lapply(parts,`[[`,'metadata'));rownames(md)<-md$barcode
  md<-md[colnames(base),];stopifnot(identical(md$barcode,colnames(base)),nrow(md)==52819)
  write.csv(md,file.path(out,'query_predictions.csv'),row.names=FALSE)
  writeLines(unique(vapply(parts,function(x)x$paper_guided_update_method,'')),file.path(out,'update_method.txt'))
  verify<-c(verify,paste(s,'52819 query cells; original labels and projected coordinates preserved.'))
  rm(reference,parts,md);gc()
}
writeLines(verify,file.path(root,'transfer_verification.txt'))
)---"

# ---- Modulo incorporato paper_guided_reference_evidence.R ----
modules[["paper_guided_reference_evidence.R"]] <- r"---(suppressPackageStartupMessages({library(Seurat);library(Matrix)})
out <- 'mapping/paper_guided_review'
dir.create(out,showWarnings=FALSE,recursive=TRUE)
studies <- c('Carolina','Harrison','Saiki','Ouchi','Velazquez_FeLO')
source('reference_labels.R');source('additional_reference_labels.R')
for (s in studies) {
  message(s)
  r <- readRDS(file.path('mapping/references',paste0(s,'.rds')))
  if (!'data' %in% Layers(r[['RNA']])) r<-NormalizeData(r,verbose=FALSE)
  d<-LayerData(r,assay='RNA',layer='data')
  cl<-as.character(r$reference_cluster);lev<-as.character(sort(as.integer(unique(cl))))
  g<-sparseMatrix(i=seq_along(cl),j=match(cl,lev),x=1,dims=c(length(cl),length(lev)))
  n<-as.numeric(colSums(g));w<-g %*% Diagonal(x=1/n)
  avg<-as.matrix(d %*% w);pct<-100*as.matrix((d>0) %*% w)
  colnames(avg)<-colnames(pct)<-lev
  saveRDS(list(mean_log=avg,pct=pct,cluster=lev,n=n,config=reference_maps[[s]]),
          file.path(out,paste0(s,'_cluster_expression.rds')))
  md<-r[[]];qc<-do.call(rbind,lapply(lev,function(c) {
    ii<-cl==c
    data.frame(cluster=c,n=sum(ii),median_genes=median(md$nFeature_RNA[ii]),median_UMI=median(md$nCount_RNA[ii]))
  }))
  write.csv(qc,file.path(out,paste0(s,'_cluster_qc.csv')),row.names=FALSE)
  rm(r,d,g,w,avg,pct,md);gc()
}
)---"

# Executes embedded code in a private environment. source() resolves ONLY the
# strings above; no external .R dependency, no installed hidden helper.
run_module <- function(name, selected=character()) {
 e<-new.env(parent=globalenv())
 e$commandArgs<-function(trailingOnly=FALSE) selected
 e$requested_studies<-selected
 e$source<-function(file,...) eval(parse(text=modules[[file]]),envir=e)
 eval(parse(text=modules[[name]]),envir=e)
 invisible(NULL)
}

correct_deslo <- function() {
 p<-'mapping/references/Velazquez_DesLO.rds';r<-readRDS(p)
 a<-read.csv('references/Velazquez/DesLO_D17_author_clusters.csv',check.names=FALSE)
 stopifnot(!anyDuplicated(a[[1]]));i<-match(r$original_barcode,a[[1]])
 keep<-!is.na(i);stopifnot(sum(keep)==5770,sum(!keep)==688)
 write.csv(r[[]][!keep,,drop=FALSE],'mapping/references/DesLO_excluded_missing_annotation.csv')
 m<-r[[]][keep,,drop=FALSE];lab<-a[[2]][i[keep]]
 fine<-c('D17 DesLO HL1'='Hepatocyte-like HL1','D17 DesLO HL2'='Hepatocyte-like HL2','D17 DesLO DL'='Ductal/cholangiocyte-like','D17 DesLO SL'='Stellate-like','D17 DesLO EC'='Endothelial-like')
 broad<-c('D17 DesLO HL1'='Hepatocyte','D17 DesLO HL2'='Hepatocyte','D17 DesLO DL'='Cholangiocyte','D17 DesLO SL'='Mesenchymal','D17 DesLO EC'='Endothelial')
 stopifnot(!anyNA(fine[lab]));m$author_cluster_label<-lab;m$reference_cluster<-lab
 m$reference_label<-unname(fine[lab]);m$reference_lineage<-unname(broad[lab])
 m$reference_annotation_source<-'Author-team TraSig DesLO D17 labels; 5770 exact-matched annotated cells only; no missing-label class'
 r<-CreateSeuratObject(LayerData(r,layer='counts')[,keep],meta.data=m,project='Velazquez_DesLO')
 r<-NormalizeData(r,verbose=FALSE);r<-FindVariableFeatures(r,nfeatures=3000,verbose=FALSE)
 f<-VariableFeatures(r);f<-f[!grepl('^MT-|^RPL|^RPS|^ENSG|GFP|mCherry|WPRE|dCas|SynTF',f)]
 VariableFeatures(r)<-f;r<-ScaleData(r,features=f,verbose=FALSE)
 r<-RunPCA(r,features=f,npcs=30,seed.use=42,verbose=FALSE)
 r<-RunUMAP(r,dims=1:30,return.model=TRUE,seed.use=42,verbose=FALSE)
 saveRDS(r,p)
}

# The manual cluster lookup is valid only for these exact reference memberships.
check_memberships <- function(studies) {
 for(s in studies) {
   current<-readRDS(file.path('mapping/references',paste0(s,'.rds')))
   original<-readRDS(file.path(input_root,'mapping/references',paste0(s,'.rds')))
   stopifnot(identical(colnames(current),colnames(original)),
     identical(as.character(current$reference_cluster),as.character(original$reference_cluster)),
     identical(rownames(current),rownames(original)))
   rm(current,original);gc()
 }
}

qp<-c('Cholangiocyte-1'='#1B9E77','Cholangiocyte-2'='#66A61E','Cholangiocyte-3'='#A6D854','Cholangiocyte-4'='#006D2C','Hepatocytes'='#E69F00','HP-1'='#E7298A','HP-2'='#AD1457','HP-3'='#F781BF','HSC activated'='#6A3D9A','HSC quiescent'='#B39DDB','LSEC'='#0072B2','Vascular-Endothelial'='#56B4E9','Off-target'='#777777')

make_outputs <- function(work_root, output_dir, selected, save_object=FALSE) {
 dir.create(output_dir,recursive=TRUE,showWarnings=FALSE)
 dir.create(file.path(output_dir,'figures'),showWarnings=FALSE)
 q<-readRDS(file.path(work_root,'query_mapping_input.rds'))
 stopifnot(ncol(q)==52819,!anyDuplicated(colnames(q)),
 identical(as.character(Idents(q)),as.character(q$query_label)))
 support<-list();distribution<-list();tops<-list();refcounts<-list();checks<-character()
 write.csv(as.data.frame(table(query_label=q$query_label)),file.path(output_dir,'query_composition.csv'),row.names=FALSE)
 write.csv(as.data.frame(table(sample=q$sample)),file.path(output_dir,'sample_composition.csv'),row.names=FALSE)
 for(s in selected) {
  message('Verifica e UMAP: ',s)
  path<-if(s%in%reviewed)file.path(work_root,'mapping/paper_guided',s) else file.path(work_root,'mapping',s)
  p<-read.csv(file.path(path,'query_predictions.csv'),check.names=FALSE)
  r<-readRDS(file.path(path,'reference_coordinates_metadata.rds'))
  stopifnot(identical(p$barcode,colnames(q)),identical(p$query_label,unname(as.character(q$query_label))),
    identical(p$query_lineage,unname(as.character(q$query_lineage))),identical(rownames(r$umap),rownames(r$metadata)))
  parts<-lapply(unique(p$sample),function(sample) {
    z<-readRDS(file.path(path,paste0(sample,'_mapping.rds')))
    stopifnot(identical(rownames(z$metadata),rownames(z$umap)),
      identical(colnames(z$lineage_scores),rownames(z$metadata)),
      identical(colnames(z$label_scores),rownames(z$metadata)),
      all(is.finite(z$umap)),max(abs(colSums(z$lineage_scores)-1))<1e-5,
      max(abs(colSums(z$label_scores)-1))<1e-5)
    ii<-match(rownames(z$metadata),p$barcode);stopifnot(!anyNA(ii))
    for(f in c('predicted.label','predicted.lineage','mapping_support'))
      stopifnot(identical(as.character(z$metadata[[f]]),as.character(p[[f]][ii])))
    for(f in c('predicted.label.score','predicted.lineage.score','lineage_margin'))
      stopifnot(max(abs(z$metadata[[f]]-p[[f]][ii]))<1e-10)
    z$umap
  })
  coords<-do.call(rbind,parts)[p$barcode,,drop=FALSE]
  stopifnot(nrow(coords)==52819,all(is.finite(coords)),all(p$query_label%in%names(qp)))
  # Validate all six current prediction columns against saved per-sample objects.
  if(save_object) {
    for(f in c('predicted.label','predicted.lineage','predicted.label.score','predicted.lineage.score','mapping_support','lineage_margin'))q[[paste0(s,'_',f)]]<-p[[f]]
    colnames(coords)<-paste0('REF',match(s,studies_all),'_',1:2)
    q[[paste0('refumap_',s)]]<-CreateDimReducObject(embeddings=coords,key=paste0('REF',match(s,studies_all),'_'),assay='RNA')
  }
  st<-table(factor(p$mapping_support,levels=c('Supported','Low confidence','Unresolved reference')))
  support[[s]]<-data.frame(reference=s,reference_cells=nrow(r$metadata),query_cells=nrow(p),supported=as.integer(st[1]),low_confidence=as.integer(st[2]),unresolved=as.integer(st[3]),supported_pct=100*as.integer(st[1])/nrow(p))
  d<-as.data.frame(table(query_label=p$query_label,predicted_lineage=p$predicted.lineage));d<-d[d$Freq>0,]
  d$percent<-100*d$Freq/as.numeric(table(p$query_label)[as.character(d$query_label)]);d$reference<-s;distribution[[s]]<-d
  tops[[s]]<-do.call(rbind,lapply(names(qp),function(l) {
    x<-d[as.character(d$query_label)==l,];x<-x[order(-x$Freq,as.character(x$predicted_lineage)),]
    data.frame(reference=s,query_label=l,top_lineage=as.character(x$predicted_lineage[1]),top_n=x$Freq[1],top_pct=x$percent[1],supported_pct=100*mean(p$mapping_support[p$query_label==l]=='Supported'))
  }))
  rc<-as.data.frame(table(label=r$metadata$reference_label));rc$reference<-s;refcounts[[s]]<-rc
  labels<-sort(unique(r$metadata$reference_label));pal<-setNames(grDevices::hcl.colors(length(labels),'Dark 3'),labels)
  pal[grepl('Unassigned|unassigned',names(pal))]<-'#A9A9A9'
  origin<-if(s%in%reviewed)'Ricostruzione guidata dal paper' else if(s=='Guan')'Cluster originali e supplemento' else if(s=='Hess_D21')'Annotazioni depositate dagli autori' else 'Team autori TraSig; barcode verificati'
  wrap<-function(v)vapply(v,function(x) {
    if(x=='Unassigned')x<-if(s=='Guan')'Identita incerta (autori)' else 'Non risolto (ricostruzione)'
    if(x=='Cycling unassigned')x<-'Cycling: lineage non risolto'
    paste(strwrap(x,width=32),collapse='\n')
  },'')
  a<-data.frame(x=r$umap[,1],y=r$umap[,2],label=r$metadata$reference_label)
  b<-data.frame(x=coords[,1],y=coords[,2],label=factor(p$query_label,levels=names(qp)))
  set.seed(42);a<-a[sample(nrow(a)),];b<-b[sample(nrow(b)),]
  xr<-range(c(a$x,b$x));yr<-range(c(a$y,b$y))
  th<-theme_minimal(base_size=14)+theme(panel.grid=element_blank(),legend.position='bottom',legend.text=element_text(size=13),legend.title=element_text(size=12),plot.title=element_text(face='bold',size=17))
  left<-ggplot(a,aes(x,y,color=label))+geom_point(size=.2,alpha=.75)+scale_color_manual(values=pal,labels=wrap)+coord_equal(xlim=xr,ylim=yr)+labs(title='Reference: popolazioni annotate',subtitle=origin,x='Reference UMAP 1',y='Reference UMAP 2',color='Reference')+th+guides(color=guide_legend(ncol=2,byrow=TRUE,override.aes=list(size=3,alpha=1)))
  right<-ggplot(b,aes(x,y,color=label))+geom_point(size=.15,alpha=.65)+scale_color_manual(values=qp,drop=FALSE)+coord_equal(xlim=xr,ylim=yr)+labs(title='Query: annotazioni originali',subtitle='Organoidi epatici multilineage | 52.819 cellule',x='Reference UMAP 1',y='Reference UMAP 2',color='Query originale')+th+guides(color=guide_legend(ncol=3,byrow=TRUE,override.aes=list(size=3,alpha=1)))
  if(s=='Saiki'){left<-left+labs(color=NULL);right<-right+labs(color=NULL)}
  fig<-(left|right)+plot_annotation(title=paste('Organoidi epatici multilineage su',gsub('_',' ',s)),
    caption='I colori dei due pannelli hanno legende distinte. A destra sono mostrate le annotazioni originali, non le predizioni.\nCoordinate ottenute nella nostra analisi; non sono le coordinate delle figure pubblicate.',theme=theme(plot.title=element_text(size=23,face='bold'),plot.caption=element_text(size=12)))
  ggsave(file.path(output_dir,'figures',paste0(s,'_UMAP.png')),fig,width=18,height=11,dpi=220,bg='white')
  checks<-c(checks,paste('PASS',s,'52819 query; barcode/label originali; score normalizzati; coordinate finite.'))
 }
 write.csv(do.call(rbind,support),file.path(output_dir,'support_summary.csv'),row.names=FALSE)
 write.csv(do.call(rbind,distribution),file.path(output_dir,'lineage_distribution.csv'),row.names=FALSE)
 write.csv(do.call(rbind,tops),file.path(output_dir,'dominant_mapping_by_query_label.csv'),row.names=FALSE)
 write.csv(do.call(rbind,refcounts),file.path(output_dir,'reference_populations.csv'),row.names=FALSE)
 writeLines(c(checks,capture.output(sessionInfo())),file.path(output_dir,'verification_session.txt'))
 if(save_object) {
  q@misc$reproducibility<-list(script='riproduci_mapping_organoidi.R',references=selected,direction='Query organoids projected onto public references',annotation='Paper-guided reconstruction for five references; see embedded keys',timestamp=as.character(Sys.time()))
  saveRDS(q,file.path(output_dir,'query_mapped_reproduced.rds'))
  saved<-readRDS(file.path(output_dir,'query_mapped_reproduced.rds'))
  stopifnot(identical(LayerData(saved,layer='counts'),LayerData(q,layer='counts')),identical(Idents(saved),Idents(q)))
 }
 invisible(NULL)
}

if(mode=='figures') {
 destination<-if(length(args)>=3)args[3] else file.path(input_root,'report_mapping')
 make_outputs(input_root,destination,studies_run)
} else {
 if(length(args)<3)stop('Specificare una nuova cartella output come terzo argomento')
 destination<-args[3]
 if(file.exists(destination))stop('La cartella output deve essere nuova: ',destination)
 dir.create(destination,recursive=TRUE);destination<-normalizePath(destination)
 setwd(destination);dir.create('mapping');dir.create('mapping/references')
 if(!file.symlink(file.path(input_root,'references'),'references'))stop('Impossibile collegare dati raw; copiare la cartella references nel nuovo output e adattare questa riga')
 if(file.exists(file.path(input_root,'query_mapping_input.rds'))) {
  stopifnot(file.symlink(file.path(input_root,'query_mapping_input.rds'),'query_mapping_input.rds'))
 } else {
  stopifnot(file.symlink(file.path(input_root,'hobj (2).RDS'),'hobj (2).RDS'))
  run_module('prepare_query_mapping.R')
 }
 if(mode=='raw') {
  a<-intersect(c('Carolina','Harrison','Saiki','Guan'),studies_run)
  if(length(a))run_module('prepare_public_references.R',a)
  a<-intersect(c('Hess_D21','Ouchi','Velazquez_FeLO','Velazquez_DesLO'),studies_run)
  if(length(a))run_module('prepare_additional_references.R',a)
  if('Velazquez_DesLO'%in%studies_run)correct_deslo()
  check_memberships(studies_run)
 } else {
  for(s in studies_run)stopifnot(file.symlink(file.path(input_root,'mapping/references',paste0(s,'.rds')),file.path('mapping/references',paste0(s,'.rds'))))
 }
 # Checksum identity of the effective input files is recorded for this run.
 paths<-c('query_mapping_input.rds',file.path('mapping/references',paste0(studies_run,'.rds')))
 write.csv(data.frame(file=paths,md5=unname(tools::md5sum(paths))),'input_md5.csv',row.names=FALSE)
 a<-intersect(c('Carolina','Harrison','Saiki','Guan'),studies_run)
 if(length(a))run_module('map_query_to_references.R',a)
 a<-intersect(c('Hess_D21','Ouchi','Velazquez_FeLO','Velazquez_DesLO'),studies_run)
 if(length(a))run_module('map_additional_references.R',a)
 if(length(intersect(reviewed,studies_run)))run_module('update_paper_guided_mapping.R',studies_run)
 make_outputs(destination,file.path(destination,'results'),studies_run,save_object=TRUE)
}
message('Completato: ',mode,' | ',paste(studies_run,collapse=', '))
