suppressPackageStartupMessages(library(ggplot2))
suppressPackageStartupMessages(library(patchwork))
out <- "trajectory_reconstruction"
md <- read.csv(file.path(out,"metadata_originali.csv"), row.names=1)
long <- c("Cholangiocyte-like (ductal / epithelial)",
 "Cholangiocyte-like (absorptive / secretory)",
 "Cholangiocyte-like (mucinous / secretory)",
 "Cholangiocyte-like (secretory / signaling)",
 "Hepatocyte-like (mature secretory / metabolic)",
 "Immature hepatic epithelium (ribosomal-high)",
 "Hepatobiliary progenitors / hepatoblast-like")
short <- c("CHOL-1","CHOL-2","CHOL-3","CHOL-4","Hepatocyte","HP-2","HP-3")
labs <- setNames(short,long)
md$label <- unname(labs[md$lineage_subclusters])
md$label[grepl("SOX2",md$lineage_subclusters)] <- "HP-1"
stopifnot(!anyNA(md$label))
pal <- c("CHOL-1"="#D6AD00","CHOL-2"="#F8766D","CHOL-3"="#91CB51",
 "CHOL-4"="#55B783","Hepatocyte"="#56B4E9","HP-1"="#E779B9",
 "HP-2"="#B69BD4","HP-3"="#67CDD0")
plot_embedding <- function(file,title) {
 xy <- read.csv(file,row.names=1,check.names=FALSE)
 stopifnot(setequal(rownames(xy),rownames(md)))
 d <- data.frame(x=xy[,1],y=xy[,2],label=md[rownames(xy),"label"])
 # Il segno degli autovettori e' arbitrario: orienta MS2 come nello screenshot.
 # Modifica esclusivamente la visualizzazione, non i dati salvati o Palantir.
 if(grepl("diffusion_multiscale",file)) d$y <- -d$y
 centers <- aggregate(cbind(x,y)~label,d,median)
 ggplot(d,aes(x,y,color=label))+geom_point(size=.13,alpha=.6)+
 ggrepel::geom_text_repel(data=centers,aes(label=label),color="black",size=3,
   seed=42,max.overlaps=Inf,min.segment.length=0,box.padding=.6)+
 scale_color_manual(values=pal)+theme_bw(base_size=11)+
 theme(legend.position="none",panel.grid.minor=element_blank())+
 labs(title=title,x=NULL,y=NULL)
}
p1 <- plot_embedding(file.path(out,"umap.csv"),"UMAP - cholangiocyte subclusters")
ggsave(file.path(out,"UMAP_anteprima.png"),p1,width=7,height=6,dpi=200)
if(file.exists(file.path(out,"diffusion_multiscale.csv"))) {
 p2 <- plot_embedding(file.path(out,"diffusion_multiscale.csv"),"Diffusion map (MS) - cholangiocyte subclusters")
 ggsave(file.path(out,"UMAP_diffusion_anteprima.png"),p1+p2+plot_annotation(tag_levels="A"),width=12,height=5.8,dpi=200)
}
