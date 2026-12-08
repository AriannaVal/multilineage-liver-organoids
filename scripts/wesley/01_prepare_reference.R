suppressPackageStartupMessages({library(Seurat);library(Matrix);library(rhdf5)})
future::plan('sequential'); options(future.globals.maxSize=Inf); set.seed(42)
dir.create('mapping/Wesley_noKupffer',showWarnings=FALSE)
parts<-list(); audit<-list()
for(kind in c('Hepatocytes','Cholangiocytes','Endothelial','Stellate')) {
 f<-paste0('references/Wesley/',kind,'_primary_ad.h5ad'); message(Sys.time(),' Read ',kind)
 o<-h5read(f,'obs'); v<-h5read(f,'var'); listing<-h5ls(f)
 for(n in names(o)) if(paste0(n,'_categories') %in% listing$name[listing$group=='/uns']) {
  cats<-h5read(f,paste0('uns/',n,'_categories')); codes<-o[[n]]
  stopifnot(all(codes>=0),all(codes<length(cats)));o[[n]]<-cats[codes+1L]
 }
 shape<-h5readAttributes(f,'X')$h5sparse_shape
 x<-h5read(f,'X/data'); recovered<-expm1(x)
 # Deposited X is log1p of integer expression counts, verified by inverse-roundtrip.
 stopifnot(all(is.finite(recovered)),all(recovered>=0),max(abs(x-log1p(round(recovered))))<1e-6)
 mat<-sparseMatrix(i=as.integer(h5read(f,'X/indices'))+1L,p=as.integer(h5read(f,'X/indptr')),x=as.numeric(round(recovered)),dims=as.integer(rev(shape)))
 rownames(mat)<-v$index; colnames(mat)<-trimws(o$index)
 stopifnot(!anyDuplicated(rownames(mat)),!anyDuplicated(colnames(mat)))
 label<-if(kind=='Stellate') o$new_cell else o$cell
 md<-data.frame(original_barcode=colnames(mat),reference_sample=o$name,author_cell=o$cell,reference_label=label,reference_cluster=label,reference_time=o$time,reference_stage=o$stage,reference_source=o$source,source_file=kind,row.names=colnames(mat))
 lineage<-if(kind=='Hepatocytes')ifelse(grepl('^HB',label),'Hepatic progenitor','Hepatocyte') else if(kind=='Cholangiocytes')ifelse(grepl('^HB',label),'Hepatic progenitor','Cholangiocyte') else if(kind=='Endothelial')'Endothelial' else if(kind=='Stellate')'Mesenchymal' else 'Macrophage'
 md$reference_lineage<-lineage
 audit[[kind]]<-data.frame(compartment=kind,cells=ncol(mat),genes=nrow(mat),inverse_log_max_error=max(abs(recovered-round(recovered))))
 parts[[kind]]<-list(mat=mat,md=md);rm(x,recovered);gc()
}
common<-Reduce(intersect,lapply(parts,function(p)rownames(p$mat)))
stopifnot(length(common)>10000)
allmeta<-do.call(rbind,lapply(parts,`[[`,'md'))
labels_by_id<-split(allmeta$reference_label,allmeta$original_barcode)
conflicts<-names(labels_by_id)[vapply(labels_by_id,function(x)length(unique(x))>1,logical(1))]
write.csv(allmeta[allmeta$original_barcode %in% conflicts,],'mapping/Wesley_noKupffer/conflicting_author_annotations_excluded.csv',row.names=FALSE)
for(kind in names(parts)) {keep<-!parts[[kind]]$md$original_barcode %in% conflicts;parts[[kind]]$mat<-parts[[kind]]$mat[,keep];parts[[kind]]$md<-parts[[kind]]$md[keep,]}
seen<-character(); mats<-list(); metas<-list(); duplicates<-list()
for(kind in names(parts)) {
 p<-parts[[kind]]; dup<-colnames(p$mat)%in%seen
 if(any(dup)) {
  previous<-do.call(rbind,metas);idx<-match(colnames(p$mat)[dup],previous$original_barcode)
  stopifnot(all(p$md$reference_label[dup]==previous$reference_label[idx]))
  duplicates[[kind]]<-p$md[dup,]
 }
 keep<-!dup;mats[[kind]]<-p$mat[common,keep];metas[[kind]]<-p$md[keep,];seen<-c(seen,colnames(p$mat)[keep])
}
write.csv(do.call(rbind,audit),'mapping/Wesley_noKupffer/input_audit.csv',row.names=FALSE)
write.csv(do.call(rbind,duplicates),'mapping/Wesley_noKupffer/duplicate_cells_removed.csv',row.names=FALSE)
mat<-do.call(cbind,mats);md<-do.call(rbind,unname(metas));stopifnot(identical(colnames(mat),rownames(md)))
saveRDS(list(mat=mat,md=md), 'mapping/Wesley_noKupffer/combined_counts_metadata.rds'); ref<-CreateSeuratObject(counts=CreateAssayObject(counts=mat),meta.data=md,project='Wesley');rm(parts,mats,mat);gc()
ref$percent.mt<-PercentageFeatureSet(ref,pattern='^MT-');n0<-ncol(ref)
ref<-subset(ref,subset=nFeature_RNA>=200 & percent.mt<=20)
ref$reference_dataset<-'Wesley_noKupffer';ref$reference_annotation_source<-'Wesley 2022 four author compartments; Kupffer excluded before reference preprocessing by design; cell labels, new_cell for stellate; shared barcodes deduplicated'
stopifnot(!any(ref$source_file=='Kupffer'),!any(ref$reference_lineage=='Macrophage'));ref<-NormalizeData(ref,verbose=FALSE);ref<-FindVariableFeatures(ref,nfeatures=3000,verbose=FALSE)
use<-VariableFeatures(ref);use<-use[!grepl('^MT-|^RPL|^RPS|^ENSG',use)];VariableFeatures(ref)<-use
ref<-ScaleData(ref,features=use,verbose=FALSE);ref<-RunPCA(ref,features=use,npcs=30,seed.use=42,verbose=FALSE)
ref<-RunUMAP(ref,dims=1:30,return.model=TRUE,seed.use=42,verbose=FALSE)
writeLines(c(paste('Unique cells before QC',n0),paste('Cells after QC',ncol(ref)),paste('Common measured genes',length(common)),paste('Retained HVG',length(use)),capture.output(sessionInfo())),'mapping/Wesley_noKupffer/preparation_session.txt')
write.csv(ref[[]],'mapping/Wesley_noKupffer/reference_metadata.csv',row.names=FALSE)
saveRDS(ref,'mapping/references/Wesley_noKupffer.rds');message(Sys.time(),' COMPLETE')
