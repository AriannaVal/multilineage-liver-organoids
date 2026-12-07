# Eseguire dalla cartella Paper, dopo 04_palantir.py.
source("trajectory_reconstruction/03_anteprima.R")
ms <- read.csv(file.path(out,"diffusion_multiscale.csv"),row.names=1,check.names=FALSE)
pr <- read.csv(file.path(out,"palantir_results.csv"),row.names=1,check.names=FALSE)
stopifnot(setequal(rownames(ms),rownames(pr)))
pr <- pr[rownames(ms),,drop=FALSE]
root <- readLines(file.path(out,"seed_palantir.txt"))[1]
stopifnot(root %in% rownames(pr),pr[root,"Pseudotime"] < 1e-8)
saveRDS(root,file.path(out,"seed_palantir.rds"))
plot_continuous <- function(value,title,legend,option,direction=1) {
 d <- data.frame(x=ms[,1],y=-ms[,2],value=value)
 ggplot(d,aes(x,y,color=value))+geom_point(size=.12,alpha=.8)+
 scale_color_viridis_c(option=option,direction=direction,name=legend)+
 theme_bw(base_size=10)+theme(panel.grid.minor=element_blank(),
 legend.title=element_text(size=7),legend.text=element_text(size=6),
 legend.key.width=grid::unit(2.5,"mm"),legend.key.height=grid::unit(6,"mm"))+
 labs(title=title,x=NULL,y=NULL)
}
p3 <- plot_continuous(pr$Pseudotime,"Palantir pseudotime","Pseudotime","magma")
p4 <- plot_continuous(pr$Entropy,"Branching entropy","Entropy","viridis")
if(length(unique(pr$Entropy))==1 && unique(pr$Entropy)==0) {
 p4 <- p4+scale_color_viridis_c(option="viridis",limits=c(0,1),breaks=0,name="Entropy")+
   labs(subtitle="One inferred terminal state: entropy = 0 for all cells")+
   theme(plot.subtitle=element_text(size=8))
}
fig <- (p1+p2)/(p3+p4)+plot_annotation(tag_levels="A") &
 theme(plot.title=element_text(size=10),plot.tag=element_text(size=12,face="bold"),
       axis.text=element_text(size=7),
       panel.grid.major=element_blank(),panel.grid.minor=element_blank())
dir.create("output/pdf",recursive=TRUE,showWarnings=FALSE)
ggsave("output/pdf/Figura_traiettoria_Palantir_A4.pdf",fig,
       width=297,height=210,units="mm",device=cairo_pdf)
ggsave(file.path(out,"Figura_traiettoria_Palantir_A4.png"),fig,
       width=297,height=210,units="mm",dpi=300)
write.csv(data.frame(cell=rownames(pr),label=md[rownames(pr),"label"],pr),
          file.path(out,"risultati_con_annotazioni.csv"),row.names=FALSE)
