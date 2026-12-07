# Run from Paper. Uses existing predictions only; no integration or mapping rerun.
suppressPackageStartupMessages({library(ggplot2);library(patchwork)})
out <- 'supplementary_figure_S1'
dir.create(out,showWarnings=FALSE)
refs <- c('Carolina','Saiki','Velazquez_DesLO')
titles <- c(Carolina='Carolina et al.',Saiki='Saiki et al.',Velazquez_DesLO='Velazquez et al. (DesLO)')
paths <- c(Carolina='mapping/paper_guided/Carolina/query_predictions.csv',Saiki='mapping/paper_guided/Saiki/query_predictions.csv',Velazquez_DesLO='mapping/Velazquez_DesLO/query_predictions.csv')
qlevels <- c('Cholangiocyte-1','Cholangiocyte-2','Cholangiocyte-3','Cholangiocyte-4','Hepatocytes','HP-1','HP-2','HP-3','HSC activated','HSC quiescent','LSEC','Vascular-Endothelial','Off-target')
qshort <- c('CHOL-1','CHOL-2','CHOL-3','CHOL-4','Hepatocytes','HP-1','HP-2','HP-3','HSC activated','HSC quiescent','LSEC','Vascular-Endothelial','Off-target')
statuses <- c('Supported','Low-confidence','Unresolved')
sc <- c(Supported='#238B8D','Low-confidence'='#BDBDBD',Unresolved='#414141')
wrap <- function(x,n=22) vapply(x,function(z)paste(strwrap(z,width=n),collapse='\n'),'')
th <- theme_classic(base_size=7,base_family='Arial')+theme(panel.grid=element_blank(),plot.title=element_text(face='plain',size=8),legend.title=element_text(size=8),legend.text=element_text(size=6),plot.margin=margin(6,9,6,9))
data <- list(); stacks <- list(); raw <- list(); conf <- list(); palette <- list(); A <- list(); B <- list()
for(s in refs){
 p <- read.csv(paths[s],check.names=FALSE)
 stopifnot(nrow(p)==52819,!anyDuplicated(p$barcode),setequal(unique(p$query_label),qlevels),!anyNA(p[c('predicted.lineage.score','lineage_margin','predicted.label')]))
 expected <- ifelse(p$predicted.lineage %in% c('Unassigned','Unresolved epithelial'),'Unresolved reference',ifelse(p$predicted.lineage.score>=.5 & p$lineage_margin>=.15,'Supported','Low confidence'))
 stopifnot(identical(expected,p$mapping_support))
 if(length(data)) stopifnot(identical(p$barcode,data[[1]]$barcode),identical(as.character(p$query_label),as.character(data[[1]]$query_label)))
 p$status <- c('Supported'='Supported','Low confidence'='Low-confidence','Unresolved reference'='Unresolved')[p$mapping_support]
 p$display_identity <- ifelse(p$status=='Supported',p$predicted.label,p$status)
 p$query_label <- factor(p$query_label,levels=qlevels)
 data[[s]] <- p
 ids <- c(sort(unique(p$display_identity[p$status=='Supported'])),'Low-confidence','Unresolved')
 col <- setNames(grDevices::hcl.colors(length(ids)-2,'Dark 3'),ids[seq_len(length(ids)-2)])
 col <- c(col,'Low-confidence'='#BDBDBD','Unresolved'='#414141');palette[[s]]<-col
 tab <- as.data.frame(table(query_label=p$query_label,identity=factor(p$display_identity,levels=ids)))
 tab$denominator <- as.numeric(table(p$query_label)[as.character(tab$query_label)])
 tab$percent <- 100*tab$Freq/tab$denominator; tab$reference <- s
 stopifnot(max(abs(tapply(tab$percent,tab$query_label,sum)-100))<1e-8)
 stacks[[s]] <- tab
 rt<-as.data.frame(table(query_label=p$query_label,predicted_identity=p$predicted.label,status=p$status));rt<-rt[rt$Freq>0,]
 rt$denominator<-as.numeric(table(p$query_label)[as.character(rt$query_label)]);rt$percent<-100*rt$Freq/rt$denominator;rt$reference<-s;raw[[s]]<-rt
 ct<-as.data.frame(table(status=factor(p$status,levels=statuses)));ct$percent<-100*ct$Freq/nrow(p);ct$reference<-s;conf[[s]]<-ct
 A[[s]]<-ggplot(tab,aes(query_label,percent,fill=identity))+geom_col(width=.83)+
  scale_fill_manual(values=col,drop=FALSE,labels=wrap)+scale_x_discrete(labels=qshort)+
  scale_y_continuous(limits=c(0,100),breaks=c(0,25,50,75,100),expand=c(0,0))+
  labs(title=titles[s],x=NULL,y='Query cells (%)',fill=NULL)+th+
  theme(axis.text.x=element_text(angle=65,hjust=1,size=6),legend.position='bottom',legend.title.position='top',legend.key.height=grid::unit(2,'mm'),legend.key.width=grid::unit(1.8,'mm'),legend.text=element_text(size=5.5),legend.key.spacing.x=grid::unit(1,'mm'),legend.key.spacing.y=grid::unit(.25,'mm'),legend.spacing.y=grid::unit(0,'mm'),legend.margin=margin(2,0,0,0))+
  guides(fill=guide_legend(ncol=2,byrow=TRUE,override.aes=list(colour=NA)))
 tab$identity<-factor(tab$identity,levels=ids)
 B[[s]]<-ggplot(tab,aes(identity,query_label,fill=percent))+geom_tile(color='white',linewidth=.15)+
  scale_fill_gradientn(colors=c('#FFFFFF','#D6E6EF','#79AFCB','#246591','#082C50'),limits=c(0,100),breaks=c(0,25,50,75,100),name='Query cells (%)')+
  scale_x_discrete(expand=c(0,0))+
  scale_y_discrete(limits=rev(qlevels),labels=setNames(qshort,qlevels),expand=c(0,0))+
  labs(title=if(s=='Velazquez_DesLO')'Velazquez et al.\n(DesLO)' else titles[s],x=NULL,y=NULL)+th+
  theme(axis.text.x=element_text(angle=90,hjust=1,vjust=.5,size=5.2),axis.text.y=element_text(size=6),axis.ticks=element_blank(),axis.line=element_blank(),legend.position='right')
 if(s!=refs[1])B[[s]]<-B[[s]]+theme(axis.text.y=element_blank())
}
cc<-do.call(rbind,conf);cc$reference<-factor(cc$reference,levels=refs)
C<-ggplot(cc,aes(reference,percent,fill=status))+geom_col(width=.5)+
 geom_text(aes(label=ifelse(percent>0,sprintf('%.1f%%',percent),''),colour=status),position=position_stack(vjust=.5),size=1.8)+
 scale_fill_manual(values=sc,drop=FALSE)+scale_colour_manual(values=c(Supported='white','Low-confidence'='#202020',Unresolved='white'),guide='none')+scale_x_discrete(limits=refs,labels=c(Carolina='Carolina\net al.',Saiki='Saiki\net al.',Velazquez_DesLO='Velazquez\net al. (DesLO)'))+
 scale_y_continuous(limits=c(0,100),breaks=c(0,50,100),expand=c(0,0))+
 labs(x=NULL,y='All query cells (%)',fill=NULL)+th+theme(legend.position='bottom',axis.text.x=element_text(size=6),legend.text=element_text(size=5.5),legend.key.height=grid::unit(2.5,'mm'),legend.key.width=grid::unit(2.5,'mm'),legend.key.spacing.y=grid::unit(.5,'mm'),plot.margin=margin(6,9,6,12))+guides(fill=guide_legend(ncol=1))
heading<-function(letter,title) {
 ggplot()+annotate('text',x=0,y=0,label=letter,hjust=0,fontface='bold',family='Arial',size=2.7)+
 annotate('text',x=if(letter=='C').14 else .075,y=0,label=title,hjust=0,family='Arial',size=2.7)+
 scale_x_continuous(limits=c(0,1),expand=c(0,0))+ylim(-1,1)+theme_void()+theme(plot.margin=margin(0,9,0,9))
}
rowA<-wrap_plots(A,nrow=1)
rowB<-wrap_plots(B,nrow=1,widths=c(10,18,7),guides='collect')&
 theme(legend.position='bottom',legend.direction='horizontal')&
 guides(fill=guide_colourbar(direction='horizontal',barwidth=grid::unit(27,'mm'),barheight=grid::unit(2,'mm'),title.position='top'))
blockB<-wrap_plots(heading('B','Identity correspondence'),rowB,ncol=1,heights=c(.24,3.8))
blockC<-wrap_plots(heading('C','Confidence'),C,ncol=1,heights=c(.24,3.8))
bottom<-wrap_plots(blockB,blockC,nrow=1,widths=c(3.8,1))
fig<-wrap_plots(heading('A','Transferred cell identities'),rowA,bottom,
 ncol=1,heights=c(.24,5.4,4.64))
# A4 page with a compact 200 x 225 mm figure, preserving physical font sizes.
# Whitespace belongs to the page; panels are not stretched to fill it.
page <- grid::grobTree(patchwork::patchworkGrob(fig),
 vp=grid::viewport(x=.5,y=.53,width=grid::unit(200,'mm'),height=grid::unit(225,'mm')))
dir.create('output/pdf',showWarnings=FALSE,recursive=TRUE)
ggsave('output/pdf/Supplementary_Figure_S1.pdf',page,width=210,height=297,units='mm',device=cairo_pdf,bg='white',limitsize=FALSE)
ggsave(file.path(out,'Supplementary_Figure_S1.png'),page,width=210,height=297,units='mm',dpi=300,bg='white',limitsize=FALSE)
write.csv(do.call(rbind,stacks),file.path(out,'S1_AB_percentages.csv'),row.names=FALSE)
write.csv(do.call(rbind,raw),file.path(out,'S1_all_predictions_by_support.csv'),row.names=FALSE)
write.csv(cc,file.path(out,'S1_C_confidence.csv'),row.names=FALSE)
write.csv(data.frame(path=paths,md5=unname(tools::md5sum(paths))),file.path(out,'input_checksums.csv'),row.names=FALSE)
write.csv(do.call(rbind,lapply(refs,function(s)data.frame(reference=s,identity=names(palette[[s]]),colour=unname(palette[[s]])))),file.path(out,'colours.csv'),row.names=FALSE)
writeLines(c('PASS: 52,819 unique, identical barcodes in all references.','PASS: 13 original populations preserved.','PASS: stored support classifications exactly match Methods thresholds.','PASS: every original-population denominator includes all support classes.','PASS: all A/B distributions sum to 100%.',capture.output(sessionInfo())),file.path(out,'verification.txt'))
