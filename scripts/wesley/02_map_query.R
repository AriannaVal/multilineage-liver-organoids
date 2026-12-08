suppressPackageStartupMessages({library(Seurat); library(Matrix)})
future::plan("sequential")
# Sequential execution: no export to parallel workers. Seurat closures can
# exceed the default globals-size cap even without parallel data transfer.
options(future.globals.maxSize = Inf)
set.seed(42)
studies <- "Wesley_noKupffer"
query_base <- readRDS("query_mapping_input.rds")
stopifnot(ncol(query_base) == 52819, !anyDuplicated(colnames(query_base)))
for (study in studies) {
  message(format(Sys.time()), " START reference=", study, " query=PIERA")
  outdir <- file.path("mapping", study); dir.create(outdir, showWarnings = FALSE)
  reference <- readRDS(file.path("mapping/references", paste0(study, ".rds")))
  annotation_source <- unique(reference$reference_annotation_source)
  stopifnot(length(annotation_source)==1,
            !any(reference$source_file == "Kupffer"),
            !any(reference$reference_lineage == "Macrophage"))
  write.csv(unique(reference[[]][,c("reference_cluster","reference_label","reference_lineage")]),
    file.path(outdir,"reference_annotation_key.csv"),row.names=FALSE)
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
    query <- CreateSeuratObject(LayerData(query_base,layer="counts")[,cells], project="PIERA_query")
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
  writeLines(c(annotation_source, "Direction: PIERA cells are query projected onto public reference; labels transfer from reference to query",
    "Support flag: lineage score >=0.5 and top-two margin >=0.15; exploratory, not calibrated probabilities",
    capture.output(sessionInfo())),file.path(outdir,"methods_session.txt"))
  message(format(Sys.time())," COMPLETE ",study)
  rm(reference,parts,md);gc()
}
