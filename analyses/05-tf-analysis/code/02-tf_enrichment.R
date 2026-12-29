###############################################################################
# GSE85671 | AFX vs Normal: TF target enrichment (unsigned ENCODE/ChEA)
# Run from the project root, or set AFX_ROOT to the project root.
# Paired design is inherited from the DESeq2 Wald statistics.
###############################################################################
run_tf_enrichment <- function() {
  pkgs <- c('readr','tibble','dplyr','purrr','ggplot2','fgsea','BiocParallel')
  missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly=TRUE)]
  if (length(missing)) stop('Install required packages: ', paste(missing,collapse=', '),call.=FALSE)
  
  root <- normalizePath(Sys.getenv('AFX_ROOT',unset=getwd()),mustWork=TRUE)
  de_file <- file.path(root,'analyses','02-de-analysis','results',
                       'GSE85671_AFX_vs_Normal_DE_genes.csv')
  analysis_dir <- file.path(root,'analyses','05-tf-analysis')
  results_dir <- file.path(analysis_dir,'results')
  plots_dir <- file.path(analysis_dir,'plots')
  dir.create(results_dir,recursive=TRUE,showWarnings=FALSE)
  dir.create(plots_dir,recursive=TRUE,showWarnings=FALSE)
  FDR <- 0.05; GSEA_FDR <- 0.25; LFC <- 1
  MIN_SIZE <- 10L; MAX_SIZE <- 1000L; SEED <- 42L
  TOP_N <- 15L
  
  write_result <- function(x,name) {
    if (!is.data.frame(x)) stop('Cannot export ',name,': expected a data frame.',call.=FALSE)
    readr::write_csv(x,file.path(results_dir,paste0(name,'.csv')))
  }
  save_plot <- function(p,name,w,h) {
    ggplot2::ggsave(file.path(plots_dir,paste0(name,'.pdf')),plot=p,width=w,height=h,limitsize=FALSE)
  }
  theme_tf <- function() ggplot2::theme_classic(base_size=14) +
    ggplot2::theme(legend.position='bottom',axis.text=ggplot2::element_text(color='black'))
  
  message('[1/6] Read and validate paired DESeq2 results')
  if (!file.exists(de_file)) stop('Missing DE results: ',de_file,call.=FALSE)
  d <- readr::read_csv(de_file,show_col_types=FALSE)
  required <- c('Gene','baseMean','log2FoldChange','stat','pvalue','padj')
  if (!all(required %in% names(d))) stop('Missing DE columns: ',paste(setdiff(required,names(d)),collapse=', '),call.=FALSE)
  if (!all(vapply(d[setdiff(required,'Gene')],is.numeric,logical(1)))) stop('DE statistics must be numeric.',call.=FALSE)
  d$Gene <- trimws(as.character(d$Gene))
  if (anyNA(d$Gene) || any(!nzchar(d$Gene)) || anyDuplicated(d$Gene)) stop('DE Gene column contains missing, empty or duplicate symbols.',call.=FALSE)
  rankable <- dplyr::filter(d,is.finite(stat),is.finite(pvalue),is.finite(baseMean),is.finite(log2FoldChange))
  if (any(rankable$pvalue < 0 | rankable$pvalue > 1) || any(d$padj < 0 | d$padj > 1,na.rm=TRUE)) stop('P-values must be in [0,1].',call.=FALSE)
  callable <- dplyr::filter(rankable,is.finite(padj))
  rank_df <- dplyr::arrange(rankable,dplyr::desc(stat),Gene)
  ranks <- stats::setNames(rank_df$stat,rank_df$Gene)
  if (length(ranks)<2L || !any(ranks!=0)) stop('No usable nonzero Wald statistics.',call.=FALSE)
  if (!any(ranks>0) || !any(ranks<0)) warning('Wald ranks contain only one sign; inspect DE results before interpreting two-sided enrichment.')
  write_result(dplyr::select(rank_df,Gene,stat,baseMean,pvalue),'ENCODE_ChEA_TF_ranked_genes')
  message('Ranked genes: ',length(ranks),'; ORA-callable genes: ',nrow(callable))
  
  message('[2/6] Read ENCODE/ChEA GMT and export target coverage')
  gmt_name <- 'ENCODE_and_ChEA_Consensus_TFs_from_ChIP-X.txt'
  candidates <- file.path(root,c('data/genesets','data','data/GSE85671'),gmt_name)
  hits <- candidates[file.exists(candidates)]
  if (!length(hits)) stop('Missing gene-set file: ',gmt_name,' (expected in data/genesets/)',call.=FALSE)
  gmt_file <- hits[1]
  message('Using ',gmt_file)
  lines <- readLines(gmt_file,warn=FALSE)
  lines <- lines[nzchar(trimws(lines))]
  fields <- strsplit(lines,'\t',fixed=TRUE)
  if (!length(fields) || any(lengths(fields)<3L)) stop('Invalid GMT: expected term, description, and at least one gene per nonempty line.',call.=FALSE)
  terms <- trimws(vapply(fields,`[[`,character(1),1L))
  if (any(!nzchar(terms)) || anyDuplicated(terms)) stop('GMT has blank or duplicate pathway names.',call.=FALSE)
  sets <- stats::setNames(lapply(fields,function(x) {g <- trimws(x[-c(1L,2L)]); unique(g[nzchar(g)])}),terms)
  if (any(lengths(sets)==0L)) stop('Empty gene set after GMT cleaning.',call.=FALSE)
  universe <- intersect(callable$Gene,unique(unlist(sets,use.names=FALSE)))
  ora_sets <- lapply(sets,intersect,y=universe)
  ora_ok <- lengths(ora_sets)>=MIN_SIZE & lengths(ora_sets)<=MAX_SIZE & lengths(ora_sets)<length(universe)
  matched <- lapply(sets,intersect,y=names(ranks))
  pathway_coverage <- tibble::tibble(pathway=names(sets),GMT_size=as.integer(lengths(sets)),
                                     ORA_size=as.integer(lengths(ora_sets)),ORA_eligible=as.logical(ora_ok),Matched_size=as.integer(lengths(matched)))
  pathway_coverage <- dplyr::mutate(pathway_coverage,Coverage=Matched_size/GMT_size,
                                    Eligible=Matched_size>=MIN_SIZE & Matched_size<=MAX_SIZE & Matched_size<length(ranks),Tested=FALSE)
  # Export before enrichment: useful even if fgsea fails.
  write_result(pathway_coverage,'TF_target_set_coverage')
  write_result(tibble::tibble(Gene=universe),'TF_ORA_universe')
  write_result(tibble::tibble(Ranked_genes=length(ranks),ORA_callable_genes=nrow(callable),
                              ORA_universe=length(universe),GMT_sets=length(sets),ORA_eligible=sum(ora_ok),
                              fgsea_eligible=sum(pathway_coverage$Eligible),Tied_stat_fraction=mean(duplicated(unname(ranks)))),
               'TF_enrichment_QC')
  message('ORA universe: ',length(universe),'; eligible fgsea sets: ',sum(pathway_coverage$Eligible))
  
  message('[3/6] Directional overrepresentation analysis')
  queries <- list(Up=intersect(universe,callable$Gene[callable$padj<FDR & callable$log2FoldChange>=LFC]),
                  Down=intersect(universe,callable$Gene[callable$padj<FDR & callable$log2FoldChange<=-LFC]))
  write_result(tibble::tibble(Direction=names(queries),Query_size=as.integer(lengths(queries))),'TF_ORA_query_summary')
  if (any(ora_ok)) {
    ora <- purrr::imap_dfr(queries,function(q,direction) {
      if (!length(q)) message('No significant ',direction,' DEGs in ORA universe; p-values set to 1.')
      z <- purrr::imap_dfr(ora_sets[ora_ok],function(g,term) {
        hit <- intersect(q,g); k <- length(hit); K <- length(g); N <- length(universe); n <- length(q)
        tibble::tibble(pathway=term,Direction=direction,Overlap=k,Set_size=K,Query_size=n,Universe_size=N,
                       Fold_enrichment=if(n>0) (k/n)/(K/N) else NA_real_,
                       pval=if(n>0) stats::phyper(k-1,K,N-K,n,lower.tail=FALSE) else 1,Genes=paste(hit,collapse='; '))
      })
      dplyr::mutate(z,padj=stats::p.adjust(pval,method='BH'))
    })
    ora <- dplyr::mutate(ora,padj_both_directions=stats::p.adjust(pval,method='BH'))
    ora <- dplyr::arrange(ora,Direction,padj,pval)
  } else {
    message('No eligible ORA sets; writing an empty ORA table and continuing to fgsea.')
    ora <- tibble::tibble(pathway=character(),Direction=character(),Overlap=integer(),Set_size=integer(),
                          Query_size=integer(),Universe_size=integer(),Fold_enrichment=double(),pval=double(),Genes=character(),
                          padj=double(),padj_both_directions=double())
  }
  write_result(ora,'dge_tf_ora_enricher_results')
  
  message('[4/6] Run Wald-ranked fgsea')
  eligible <- pathway_coverage$pathway[pathway_coverage$Eligible]
  if (!length(eligible)) stop('No eligible fgsea target sets. Inspect TF_target_set_coverage.csv and gene identifiers.',call.=FALSE)
  set.seed(SEED)
  raw_fgsea <- tryCatch(fgsea::fgseaMultilevel(pathways=matched[eligible],stats=ranks,
                                               minSize=MIN_SIZE,maxSize=MAX_SIZE,eps=0,BPPARAM=BiocParallel::SerialParam()),
                        error=function(e) stop('fgseaMultilevel failed: ',conditionMessage(e),call.=FALSE))
  f <- tibble::as_tibble(raw_fgsea)
  if (!nrow(f) || !all(c('pathway','NES','pval','padj','leadingEdge') %in% names(f))) stop('fgsea returned no usable results.',call.=FALSE)
  f <- dplyr::mutate(f,leadingEdge=purrr::map_chr(leadingEdge,function(x) paste(x,collapse='; ')))
  pathway_coverage$Tested <- pathway_coverage$pathway %in% f$pathway[is.finite(f$pval)&is.finite(f$NES)]
  f <- dplyr::left_join(f,pathway_coverage,by='pathway')
  f <- dplyr::arrange(f,padj,pval)
  
  message('[5/6] Export enrichment tables')
  write_result(pathway_coverage,'TF_target_set_coverage')
  write_result(f,'ENCODE_ChEA_TF_fgsea_ALL')
  write_result(dplyr::filter(f,is.finite(padj),padj<GSEA_FDR),'ENCODE_ChEA_TF_fgsea_FDR025')
  write_result(dplyr::filter(f,is.finite(padj),padj<FDR),'ENCODE_ChEA_TF_fgsea_FDR005')
  writeLines(capture.output(sessionInfo()),file.path(results_dir,'02-tf-enrichment_sessionInfo.txt'))
  message('Tested target sets: ',sum(pathway_coverage$Tested),'; FDR < 0.05: ',sum(f$padj<FDR,na.rm=TRUE))
  
  message('[6/6] Generate plots')
  # Plotting is deliberately after all result exports.
  ora_top <- dplyr::filter(ora,Overlap>0,is.finite(Fold_enrichment),is.finite(padj))
  ora_top <- dplyr::group_by(ora_top,Direction)
  ora_top <- dplyr::ungroup(dplyr::slice_min(ora_top,padj,n=TOP_N,with_ties=FALSE))
  if (nrow(ora_top)>0L) {
    ora_top$Label <- stats::reorder(ora_top$pathway,ora_top$Fold_enrichment)
    p <- ggplot2::ggplot(ora_top,ggplot2::aes(Fold_enrichment,Label,size=Overlap,color=-log10(pmax(padj,1e-300)))) +
      ggplot2::geom_point() + ggplot2::facet_wrap(~Direction,scales='free_y') +
      ggplot2::scale_color_gradient(low='grey75',high='#B9363E') +
      ggplot2::labs(x='Fold enrichment',y=NULL,color='-log10(FDR)',size='Overlap') + theme_tf()
    save_plot(p,'TF_ORA_dotplot',12,8)
  }
  top <- dplyr::filter(f,is.finite(NES),is.finite(padj),NES!=0)
  top <- dplyr::mutate(top,Direction=ifelse(NES>0,'Positive','Negative'))
  top <- dplyr::group_by(top,Direction)
  top <- dplyr::arrange(top,padj,dplyr::desc(abs(NES)),.by_group=TRUE)
  top <- dplyr::ungroup(dplyr::slice_head(top,n=TOP_N))
  if (nrow(top)>0L) {
    top$Label <- stats::reorder(top$pathway,top$NES)
    top$Significant <- ifelse(top$padj<GSEA_FDR,'Yes','No')
    top$Magnitude <- -log10(pmax(top$padj,1e-300))
    p <- ggplot2::ggplot(top,ggplot2::aes(NES,Label)) +
      ggplot2::geom_vline(xintercept=0,linewidth=.4,color='grey70') +
      ggplot2::geom_segment(ggplot2::aes(x=0,xend=NES,yend=Label,color=Direction),linewidth=.7) +
      ggplot2::geom_point(ggplot2::aes(color=Direction,size=Magnitude,shape=Significant)) +
      ggplot2::scale_color_manual(values=c(Negative='#315A9A',Positive='#B9363E')) +
      ggplot2::scale_shape_manual(values=c(Yes=16,No=1)) +
      ggplot2::labs(x='Normalized enrichment score (NES)',y=NULL,color='Direction',size='-log10(FDR)',shape='FDR < 0.25') + theme_tf()
    save_plot(p,'ENCODE_ChEA_TF_fgsea_lollipop',10,max(7,2+.27*nrow(top)))
  }
  message('TF target enrichment complete: ',results_dir)
  invisible(list(ora=ora,fgsea=f,coverage=pathway_coverage,ranks=ranks))
}

# Isolate the computation from stale objects left in the interactive workspace.
tf_enrichment_results <- run_tf_enrichment()
