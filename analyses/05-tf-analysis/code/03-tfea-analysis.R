# TFEA.ChIP: published ChIP binding enrichment (NOT signed TF activity).
source(file.path(Sys.getenv('AFX_ROOT',unset=getwd()),'utils','tf-helpers.R'))
# Native GSEA uses log2FC as documented. Wald-ranked target enrichment is in script 02.
# Native permutations can be slow. Increase for final analyses if needed.
RUN_NATIVE_GSEA <- TRUE; PERMS <- 1000L
RUN_TF_RANKING <- TRUE
suppressPackageStartupMessages(library(TFEA.ChIP))
d <- rankable(read_de())
db <- org.Hs.eg.db::org.Hs.eg.db
valid_keys <- intersect(d$Gene,AnnotationDbi::keys(db,keytype='SYMBOL'))
if(!length(valid_keys)) stop('No gene symbol mappings to Entrez.')
map <- AnnotationDbi::select(db,keys=valid_keys,keytype='SYMBOL',columns='ENTREZID') %>% as_tibble() %>%
 dplyr::filter(!is.na(ENTREZID)) %>% dplyr::distinct(SYMBOL,ENTREZID) %>%
 dplyr::add_count(SYMBOL,name='n_entrez')
write_result(map,'TFEA_symbol_Entrez_mapping')
mapped <- d %>% dplyr::inner_join(dplyr::filter(map,n_entrez==1L),by=c('Gene'='SYMBOL')) %>%
 dplyr::arrange(desc(baseMean),Gene) %>% dplyr::distinct(ENTREZID,.keep_all=TRUE)
if(!nrow(mapped)) stop('No unambiguous Entrez mappings.')
write_result(mapped,'TFEA_mapped_DE_genes')
write_result(tibble(DE_rankable=nrow(d),Mapped_unique_Entrez=nrow(mapped),Mapping_fraction=nrow(mapped)/nrow(d)),'TFEA_mapping_QC')
index <- TFEA.ChIP::get_chip_index()
write_result(as_tibble(index),'TFEA_ChIP_reference_index')
# Use complementary tested genes as controls, not just a cherry-picked null set.
callable <- dplyr::filter(mapped,is.finite(padj))
queries <- list(Up=callable$ENTREZID[callable$padj<FDR & callable$log2FoldChange>=LFC],Down=callable$ENTREZID[callable$padj<FDR & callable$log2FoldChange<=-LFC])
ora <- list(); tf_ranks <- list()
for(direction in names(queries)) {
 q <- queries[[direction]]; control <- setdiff(callable$ENTREZID,q)
 if(!length(q)||!length(control)) {warning('Empty query or control: ',direction);next}
 cm <- TFEA.ChIP::contingency_matrix(q,control,chip_index=index)
 result <- TFEA.ChIP::getCMstats(cm,chip_index=index)
 write_result(as_tibble(result),paste0('TFEA_ChIP_ORA_',direction))
 ora[[direction]] <- as_tibble(result) %>% dplyr::mutate(Direction=direction)
 if(RUN_TF_RANKING) {
  # Package-specific secondary ranking. Preserve object and raw ranking fields.
  set.seed(SEED)
  rr <- tryCatch(TFEA.ChIP::rankTFs(result,rankMethod='wilcoxon',makePlot=FALSE),error=function(e){warning(conditionMessage(e));NULL})
  if(!is.null(rr)) {
   saveRDS(rr,file.path(results_dir,paste0('TFEA_TF_ranking_',direction,'.rds')))
   tab <- if(is.data.frame(rr)||is.matrix(rr)) rr else rr[['TF_ranking']]
   if(!is.null(tab)) {tab<-as_tibble(as.data.frame(tab),rownames='Row_ID');write_result(tab,paste0('TFEA_TF_ranking_',direction));tf_ranks[[direction]]<-dplyr::mutate(tab,Direction=direction)}
  }
 }
}
if(length(ora)) {
 all_ora <- dplyr::bind_rows(ora)
 if('p.value' %in% names(all_ora)) all_ora <- dplyr::mutate(all_ora,padj_both_directions=p.adjust(p.value,'BH'))
 write_result(all_ora,'TFEA_ChIP_ORA_ALL')
 if(all(c('TF','Accession','OR','adj.p.value') %in% names(all_ora))) {
  plot_data <- all_ora %>% dplyr::filter(is.finite(OR),OR>0,is.finite(adj.p.value)) %>%
   dplyr::mutate(logOR=log2(OR),y=-log10(pmax(adj.p.value,1e-300)),Focus=TF %in% focus)
  labs <- plot_data %>% dplyr::filter(Focus) %>% dplyr::group_by(Direction,TF) %>% dplyr::slice_min(adj.p.value,n=1,with_ties=FALSE) %>% dplyr::ungroup()
  if(nrow(plot_data)) {
   p <- ggplot(plot_data,aes(logOR,y,color=Focus))+geom_point(alpha=.65)+
    geom_hline(yintercept=-log10(FDR),linetype=2,color='grey60')+geom_vline(xintercept=0,color='grey70')+
    ggrepel::geom_text_repel(data=labs,aes(label=TF),seed=SEED,max.overlaps=25,size=3,show.legend=FALSE)+
    facet_wrap(~Direction)+scale_color_manual(values=c('TRUE'='#B9363E','FALSE'='#9CA3AF'))+labs(x='Log2 odds ratio (binding enrichment)',y='-log10(ChIP FDR)',color='Focus TF')+theme_tf()
   save_plot(p,'TFEA_ChIP_ORA_volcano',11,6)
  }
 }
}
if(length(tf_ranks)) write_result(dplyr::bind_rows(tf_ranks),'TFEA-ChIP_enriched_tfs')
if(RUN_NATIVE_GSEA) {
 g <- mapped %>% dplyr::arrange(desc(log2FoldChange),Gene)
 set.seed(SEED)
 args <- list(g$ENTREZID,g$log2FoldChange,chip_index=index,get.RES=FALSE)
 if('perms' %in% names(formals(TFEA.ChIP::GSEA_run))) args$perms <- PERMS else warning('Installed GSEA_run has no perms argument; using package default.')
 native <- do.call(TFEA.ChIP::GSEA_run,args)
 saveRDS(native,file.path(results_dir,'TFEA_ChIP_GSEA_object.rds'))
 tab <- if(is.data.frame(native)||is.matrix(native)) native else native[['Enrichment.table']]
 if(is.null(tab)) stop('GSEA_run did not return Enrichment.table; inspect saved RDS.')
 tab <- as_tibble(as.data.frame(tab),rownames='Row_ID')
 write_result(tab,'TFEA-ChIP_gsea_tfs')
 if(all(c('TF','Accession','ES','pval.adj') %in% names(tab))) {
  # Show native ES and FDR, not NES. Native permutation p-values may be zero.
  top <- top_signed(dplyr::mutate(tab,Label_ID=paste(TF,Accession,sep=' | ')),'ES','pval.adj',n=12L)
  if(nrow(top)) save_plot(signed_plot(top,'Label_ID','ES','pval.adj','Native ChIP enrichment score (ES)',GSEA_FDR),'TFEA_ChIP_GSEA_lollipop',10,8)
 }
}
# Native p-values and adjusted fields are retained as returned by the installed package.
# ChIP experiments can be correlated; TF-level rankings are exploratory.
save_session('03-tfea-analysis')
