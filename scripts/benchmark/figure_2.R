# FIGURA DEI TRE MAPPING - SCRIPT DEDICATO
# Carolina et al. 2024 / Saiki et al. 2025 / Velazquez et al. 2021 (DesLO)
# Ricostruisce la figura dai risultati salvati, NON dallo screenshot.
# Non ricalcola ancore, UMAP, clustering o predizioni e non modifica i dati.
# Sinistra: reference con annotazioni fini. Destra: query con label originali.
# I colori delle due legende non indicano corrispondenze tra categorie.
# Saiki e Carolina: annotazioni ricostruite guidate dai paper.
# DesLO: annotazioni del team autori da TraSig, solo barcode verificati.
#
# USO IN RSTUDIO
# 1. Apri questo file ed eseguilo con Source: definisce soltanto la funzione.
# 2. Nella Console esegui, sostituendo il percorso:
# ricostruisci_figura("/percorso/della/cartella/Paper")
# Se la cartella di lavoro e gia Paper: ricostruisci_figura()
#
# Pacchetti: ggplot2 e patchwork; grid e incluso in R.
# File necessari, per ogni reference:
# reference_coordinates_metadata.rds, query_predictions.csv,
# sample1_mapping.rds ... sample4_mapping.rds.
# Per Carolina e Saiki: Paper/mapping/paper_guided/<reference>/
# Per DesLO: Paper/mapping/Velazquez_DesLO/
# Non serve caricare il grande oggetto Seurat originale.
#
# Il PDF viene scritto in Paper/output/pdf/Figura_mapping_A4_da_R.pdf.
# Se esiste gia, scegli un nuovo nome_file; nessuna sovrascrittura automatica.
# Esempio:
# ricostruisci_figura("/percorso/Paper", nome_file="Figura_mapping_v2.pdf")

ricostruisci_figura <- function(cartella_paper = getwd(),
                               cartella_output = NULL,
                               nome_file = "Figura_mapping_A4_da_R.pdf") {
  cartella_paper <- normalizePath(cartella_paper, mustWork = TRUE)
  if (is.null(cartella_output)) cartella_output <- file.path(cartella_paper, "output", "pdf")
  dir.create(cartella_output, recursive = TRUE, showWarnings = FALSE)
  cartella_output <- normalizePath(cartella_output, mustWork = TRUE)
  if (basename(nome_file) != nome_file || !grepl("[.]pdf$", nome_file, ignore.case = TRUE))
    stop("nome_file deve essere un nome semplice con estensione .pdf")
  if (file.exists(file.path(cartella_output, nome_file))) stop("PDF gia presente: scegli un nuovo nome_file.")
  mancanti <- c("ggplot2", "patchwork")[!vapply(c("ggplot2", "patchwork"), requireNamespace, logical(1), quietly = TRUE)]
  if (length(mancanti)) stop("Pacchetti mancanti: ", paste(mancanti, collapse=", "))
  precedente <- getwd()
  on.exit(setwd(precedente), add = TRUE)
  setwd(cartella_paper)
suppressPackageStartupMessages({library(ggplot2);library(patchwork);library(grid)})
qp<-c('Cholangiocyte-1'='#1B9E77','Cholangiocyte-2'='#66A61E','Cholangiocyte-3'='#A6D854','Cholangiocyte-4'='#006D2C','Hepatocytes'='#E69F00','HP-1'='#E7298A','HP-2'='#AD1457','HP-3'='#F781BF','HSC activated'='#6A3D9A','HSC quiescent'='#B39DDB','LSEC'='#0072B2','Vascular-Endothelial'='#56B4E9','Off-target'='#777777')
studies<-c('Carolina','Saiki','Velazquez_DesLO')
authors<-c('Carolina et al. 2024','Saiki et al. 2025','Velazquez et al. 2021')
plots<-list()
for(i in seq_along(studies)){
 s<-studies[i];path<-if(s=='Velazquez_DesLO')file.path('mapping',s) else file.path('mapping/paper_guided',s)
 p<-read.csv(file.path(path,'query_predictions.csv'),check.names=FALSE)
 r<-readRDS(file.path(path,'reference_coordinates_metadata.rds'))
 xy<-do.call(rbind,lapply(unique(p$sample),function(x)readRDS(file.path(path,paste0(x,'_mapping.rds')))$umap))
 xy<-xy[p$barcode,,drop=FALSE]
 stopifnot(nrow(xy)==52819,identical(rownames(xy),p$barcode),identical(rownames(r$umap),rownames(r$metadata)))
 labels<-sort(unique(r$metadata$reference_label));pal<-setNames(hcl.colors(length(labels),'Dark 3'),labels)
 pal[grepl('Unassigned|unassigned',names(pal))]<-'#A9A9A9'
 wrap<-function(v)vapply(v,function(x){if(x=='Unassigned')x<-'Non risolto (ricostruzione)';if(x=='Cycling unassigned')x<-'Cycling: lineage non risolto';paste(strwrap(x,width=29),collapse='\n')},'')
 a<-data.frame(x=r$umap[,1],y=r$umap[,2],label=r$metadata$reference_label)
 b<-data.frame(x=xy[,1],y=xy[,2],label=factor(p$query_label,levels=names(qp)))
 set.seed(42);a<-a[sample(nrow(a)),];b<-b[sample(nrow(b)),]
 xr<-range(c(a$x,b$x));yr<-range(c(a$y,b$y))
 th<-theme_minimal(base_size=6)+theme(panel.grid=element_blank(),legend.position='bottom',legend.title=element_blank(),legend.text=element_text(size=5.1),legend.key.height=unit(2.5,'mm'),legend.key.width=unit(2,'mm'),legend.spacing.x=unit(.5,'mm'),legend.margin=margin(1,0,0,0),plot.margin=margin(2,3,2,3),axis.title=element_text(size=5.5),axis.text=element_text(size=4.8),plot.title=element_text(size=7,face='bold'))
 left<-ggplot(a,aes(x,y,color=label))+geom_point(size=.22,alpha=.8,stroke=0)+scale_color_manual(values=pal,labels=wrap)+coord_equal(xlim=xr,ylim=yr)+labs(x='Reference UMAP 1',y='Reference UMAP 2')+th+guides(color=guide_legend(ncol=2,byrow=TRUE,override.aes=list(size=1.2,alpha=1)))
 right<-ggplot(b,aes(x,y,color=label))+geom_point(size=.16,alpha=.7,stroke=0)+scale_color_manual(values=qp,drop=FALSE)+coord_equal(xlim=xr,ylim=yr)+labs(x='Reference UMAP 1',y='Reference UMAP 2')+th+guides(color=guide_legend(ncol=3,byrow=TRUE,override.aes=list(size=1.2,alpha=1)))
 plots[[i]]<-wrap_elements(full=textGrob(authors[i],rot=90,gp=gpar(fontsize=10,fontface='bold')))+(left|right)+plot_layout(widths=c(.055,.945))
}
fig<-wrap_plots(plots,ncol=1,heights=c(1,1.16,1))
# Formato A4 verticale; punti e testi vettoriali, senza bordo.
# Il dispositivo PDF di R puo arrotondare la pagina a punti tipografici interi.
pdf(file.path(cartella_output, nome_file),width=210/25.4,height=297/25.4,useDingbats=FALSE,compress=TRUE,paper='special',title='Mapping organoidi epatici multilineage',family='Helvetica')
grid.newpage();pushViewport(viewport(width=.96,height=.97));print(fig,newpage=FALSE);popViewport();dev.off()

  destinazione <- file.path(cartella_output, nome_file)
  message("Figura salvata: ", destinazione)
  invisible(destinazione)
}
