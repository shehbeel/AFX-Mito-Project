# Shared settings: run all scripts from project root, or set AFX_ROOT.
suppressPackageStartupMessages(library(tidyverse))
root <- normalizePath(Sys.getenv('AFX_ROOT', unset=getwd()), mustWork=TRUE)
analysis_dir <- file.path(root,'analyses','05-tf-analysis')
results_dir <- file.path(analysis_dir,'results'); plots_dir <- file.path(analysis_dir,'plots')
de_dir <- file.path(root,'analyses','02-de-analysis','results')
geneset_dir <- file.path(root,'data','genesets')
dir.create(results_dir, recursive=TRUE, showWarnings=FALSE)
dir.create(plots_dir, recursive=TRUE, showWarnings=FALSE)
FDR <- 0.05; GSEA_FDR <- 0.25; LFC <- 1; MIN_SIZE <- 10L; MAX_SIZE <- 1000L; SEED <- 42L
COL <- c(Normal='#3C5488', AFX='#B9363E', Negative='#315A9A', Positive='#B9363E', NS='#9CA3AF')
focus <- c('ATF4','ATF5','DDIT3','ATF3','ATF6','XBP1','HIF1A','EPAS1','ARNT','NFE2L2','BACH1','NRF1','GABPA','TFEB','TFE3','FOXO1','FOXO3','ESRRA','PPARA','PPARD','PPARG','MYC','TP53','E2F1','E2F2','RELA','NFKB1','STAT1','STAT3','CEBPB','CEBPD','SPI1','IRF1','IRF8','SMAD3','SMAD4','TEAD1','TEAD2','TWIST1','TWIST2','PRRX1','PRRX2','RUNX2','GATA3','GATA4','GATA6','GLIS1','GLIS2')
read_input <- function(path) {
 if (!file.exists(path)) stop('Missing input: ',path,call.=FALSE)
 readr::read_csv(path,show_col_types=FALSE)
}
resource <- function(name) {
 paths <- file.path(c(geneset_dir,file.path(root,'data'),file.path(root,'data','GSE85671')),name)
 hits <- paths[file.exists(paths)]
 if(!length(hits)) stop('Place ',name,' in data/genesets/',call.=FALSE)
 if(length(hits)>1) message('Multiple copies; using ',hits[1])
 hits[1]
}
read_de <- function() {
 d <- read_input(file.path(de_dir,'GSE85671_AFX_vs_Normal_DE_genes.csv'))
 req <- c('Gene','baseMean','log2FoldChange','lfcSE','stat','pvalue','padj')
 stopifnot(all(req %in% names(d)),all(vapply(d[setdiff(req,'Gene')],is.numeric,logical(1))))
 d <- dplyr::mutate(d,Gene=trimws(as.character(Gene)))
 stopifnot(!anyNA(d$Gene),all(nzchar(d$Gene)),!anyDuplicated(d$Gene))
 d
}
rankable <- function(d) dplyr::filter(d,is.finite(stat),is.finite(pvalue),is.finite(baseMean),is.finite(log2FoldChange))
ora_eligible <- function(d) dplyr::filter(rankable(d),is.finite(padj))
write_result <- function(x,name) readr::write_csv(x,file.path(results_dir,paste0(name,'.csv')))
save_plot <- function(p,name,w=8,h=6) ggplot2::ggsave(file.path(plots_dir,paste0(name,'.pdf')),plot=p,width=w,height=h,limitsize=FALSE)
save_session <- function(name) writeLines(capture.output(sessionInfo()),file.path(results_dir,paste0(name,'_sessionInfo.txt')))
theme_tf <- function() ggplot2::theme_classic(base_size=14)+ggplot2::theme(legend.position='bottom',axis.text=ggplot2::element_text(color='black'))
# Display top N per direction by FDR, then magnitude (not a significance filter).
top_signed <- function(d,score,q,n=15L) {
 d %>% dplyr::filter(is.finite(.data[[score]]),is.finite(.data[[q]]),.data[[score]]!=0) %>%
  dplyr::mutate(Direction=if_else(.data[[score]]>0,'Positive','Negative')) %>%
  dplyr::group_by(Direction) %>% dplyr::arrange(.data[[q]],desc(abs(.data[[score]])),.by_group=TRUE) %>%
  dplyr::slice_head(n=n) %>% dplyr::ungroup()
}
signed_plot <- function(d,label,score,q,xlabel,cutoff=FDR) {
 d <- dplyr::mutate(d,Label=reorder(.data[[label]],.data[[score]]),Significant=if_else(.data[[q]]<cutoff,'Yes','No'),Magnitude=-log10(pmax(.data[[q]],1e-300)))
 ggplot(d,aes(x=.data[[score]],y=Label)) + geom_vline(xintercept=0,linewidth=.4,color='grey70') +
  geom_segment(aes(x=0,xend=.data[[score]],yend=Label,color=Direction),linewidth=.7) +
  geom_point(aes(color=Direction,size=Magnitude,shape=Significant)) +
  scale_color_manual(values=COL[c('Negative','Positive')]) + scale_shape_manual(values=c(Yes=16,No=1)) +
  labs(x=xlabel,y=NULL,size='-log10(FDR)',color='Direction',shape=paste0('FDR < ',cutoff)) + theme_tf()
}
