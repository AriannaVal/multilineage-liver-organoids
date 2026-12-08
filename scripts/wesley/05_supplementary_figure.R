# Run from the external analysis directory; uses saved mapping results.
args <- commandArgs(trailingOnly=FALSE)
script <- normalizePath(sub('^--file=', '', args[grepl('^--file=',args)][1]))
source(file.path(dirname(script),'03_plot_results.R'))
dir.create('outputs/wesley_supplementary',recursive=TRUE,showWarnings=FALSE)
left <- left + scale_color_manual(values=lp,labels=c('Cholangiocyte'='Cholangiocyte',
  'Endothelial'='Endothelial','Hepatic progenitor'='Hepatoblast',
  'Hepatocyte'='Hepatocyte','Mesenchymal'='Stellate')) +
  labs(title='Primary liver reference',subtitle='13,208 cells; author developmental states')
right <- right + labs(title='Organoid query',subtitle='52,819 cells; original population labels')
supp <- (left | right) +
  plot_annotation(title='Organoid mapping to the Wesley primary liver reference',tag_levels='A',
    theme=theme(plot.title=element_text(size=17,face='bold'),plot.tag=element_text(face='bold')))
ggsave('outputs/wesley_supplementary/Wesley_supplementary_figure.png',supp,width=15,height=8,dpi=300,bg='white')
ggsave('outputs/wesley_supplementary/Wesley_supplementary_figure.tiff',supp,width=15,height=8,dpi=300,bg='white',compression='lzw')
ggsave(file.path(src,'supplementary_preview.png'),supp,width=15,height=8,dpi=100,bg='white')
