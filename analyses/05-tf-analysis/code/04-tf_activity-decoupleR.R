# GSE85671 AFX-Mito-Project | Signed CollecTRI TF activity
# Run from the project root or set AFX_ROOT.
# Primary: patient-paired limma on sample ULM scores; secondary: Wald ULM.
# Local, version-pinned regulatory reference; no get_collectri() call.

# 1. Project configuration and helper functions (self-contained).
options(error = NULL)
required_packages <- c('tidyverse', 'decoupleR', 'limma', 'pheatmap')
missing_packages <- required_packages[!vapply(required_packages, requireNamespace, logical(1), quietly=TRUE)]
if(length(missing_packages)) stop('Install required packages: ', paste(missing_packages, collapse=', '), call.=FALSE)
suppressPackageStartupMessages(library(tidyverse))
root <- normalizePath(Sys.getenv('AFX_ROOT', unset=getwd()), mustWork=TRUE)
analysis_dir <- file.path(root,'analyses','05-tf-analysis')
results_dir <- file.path(analysis_dir,'results'); plots_dir <- file.path(analysis_dir,'plots')
de_dir <- file.path(root,'analyses','02-de-analysis','results')
geneset_dir <- file.path(root,'data','genesets')
dir.create(results_dir, recursive=TRUE, showWarnings=FALSE)
dir.create(plots_dir, recursive=TRUE, showWarnings=FALSE)
FDR <- 0.05
MIN_TARGETS <- 10L
COL <- c(Normal='#3C5488', AFX='#B9363E', Negative='#315A9A', Positive='#B9363E', NS='#9CA3AF')
focus <- c('ATF4','ATF5','DDIT3','ATF3','ATF6','XBP1','HIF1A','EPAS1','ARNT','NFE2L2','BACH1','NRF1','GABPA','TFEB','TFE3','FOXO1','FOXO3','ESRRA','PPARA','PPARD','PPARG','MYC','TP53','E2F1','E2F2','RELA','NFKB1','STAT1','STAT3','CEBPB','CEBPD','SPI1','IRF1','IRF8','SMAD3','SMAD4','TEAD1','TEAD2','TWIST1','TWIST2','PRRX1','PRRX2','RUNX2','GATA3','GATA4','GATA6','GLIS1','GLIS2')
read_input <- function(path) {
  if (!file.exists(path)) stop('Missing input: ',path,call.=FALSE)
  readr::read_csv(path,show_col_types=FALSE)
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
write_result <- function(x,name) readr::write_csv(x,file.path(results_dir,paste0(name,'.csv')))
save_plot <- function(p,name,w=8,h=6) ggplot2::ggsave(file.path(plots_dir,paste0(name,'.pdf')),plot=p,device=grDevices::pdf,width=w,height=h,limitsize=FALSE)
save_session <- function(name) writeLines(capture.output(sessionInfo()),file.path(results_dir,paste0(name,'_sessionInfo.txt')))
theme_tf <- function() ggplot2::theme_classic(base_size=14)+ggplot2::theme(legend.position='bottom',axis.text=ggplot2::element_text(color='black'))
# Display top N per direction by FDR, then magnitude (not a significance filter).
top_signed <- function(d,score,q,n=15L) {
  d %>% dplyr::filter(is.finite(.data[[score]]),is.finite(.data[[q]]),.data[[score]]!=0) %>%
    dplyr::mutate(Direction=if_else(.data[[score]]>0,'Positive','Negative')) %>%
    dplyr::group_by(Direction) %>% dplyr::arrange(.data[[q]],dplyr::desc(abs(.data[[score]])),.by_group=TRUE) %>%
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

###############################################################################
# 2. Solution #1: published CollecTRI v2.0 (no OmniPath API retrieval)
###############################################################################
message('[1/5] Load and validate the published CollecTRI network')
# Use the versioned human regulons deposited by the authors (Zenodo 8192729).
# Preserve regulator names, including complexes, exactly as supplied.
# Do not split complexes or infer activity for their individual subunits.
dir.create(geneset_dir, recursive=TRUE, showWarnings=FALSE)
original_net_file <- file.path(geneset_dir, 'CollecTRI_regulons.csv')
net_file <- file.path(geneset_dir, 'CollecTRI_human_complexes.csv')
net_url <- 'https://zenodo.org/records/8192729/files/CollecTRI_regulons.csv?download=1'
expected_md5 <- 'cee4a3943c059e6dd8796ced6dec44f6'

# Download only if the original published CSV is missing. A temporary file
# prevents an interrupted download from being mistaken for a valid cache.
if (!file.exists(original_net_file)) {
  message('Downloading CollecTRI v2.0 from Zenodo...')
  tmp <- tempfile('collectri_', tmpdir=geneset_dir, fileext='.csv')
  old_timeout <- getOption('timeout')
  options(timeout=max(600, old_timeout))
  status <- tryCatch(
    utils::download.file(net_url, tmp, mode='wb', method='libcurl'),
    error=function(e) {
      message('Download error: ', conditionMessage(e))
      1L
    },
    finally=options(timeout=old_timeout)
  )
  if (!identical(as.integer(status), 0L) || !file.exists(tmp) ||
      !identical(unname(tools::md5sum(tmp)), expected_md5)) {
    unlink(tmp)
    stop('Download failed or checksum mismatch. Download the original CSV manually from ',
         net_url, '\nand place it at: ', original_net_file, call.=FALSE)
  }
  if (!file.rename(tmp, original_net_file)) {
    unlink(tmp)
    stop('Could not save the original network: ', original_net_file, call.=FALSE)
  }
}
actual_md5 <- unname(tools::md5sum(original_net_file))
if (!identical(actual_md5, expected_md5)) {
  stop('Checksum mismatch for ', original_net_file,
       '\nExpected: ', expected_md5, '\nObserved: ', actual_md5,
       '\nReplace with the unmodified published Zenodo CSV.', call.=FALSE)
}

# Always regenerate the cleaned cache from the verified local original.
# This avoids silently reusing an older, dynamically retrieved OmniPath cache.
raw_net <- read_input(original_net_file)
if ('weight' %in% names(raw_net) && !'mor' %in% names(raw_net)) {
  raw_net <- dplyr::rename(raw_net, mor=weight)
}
if (!all(c('source','target','mor') %in% names(raw_net))) {
  stop('Unexpected CollecTRI columns: ', paste(names(raw_net), collapse=', '), call.=FALSE)
}
net_pre <- raw_net %>%
  dplyr::transmute(source=trimws(as.character(source)),
                   target=trimws(as.character(target)),
                   mor=suppressWarnings(as.numeric(mor)))
valid_edges <- with(net_pre, !is.na(source) & nzchar(source) &
                      !is.na(target) & nzchar(target) & mor %in% c(-1,1))
write_result(net_pre[!valid_edges,,drop=FALSE], 'CollecTRI_excluded_edges')
net0 <- dplyr::distinct(net_pre[valid_edges,,drop=FALSE])
# Remove both signs of a conflicting TF-target pair rather than choosing one.
conflict <- net0 %>% dplyr::count(source,target) %>% dplyr::filter(n>1)
write_result(conflict,'CollecTRI_conflicting_edges')
net <- dplyr::anti_join(net0,conflict,by=c('source','target'))
stopifnot(nrow(net)>0, all(net$mor %in% c(-1,1)), !anyDuplicated(net[c('source','target')]))
raw_net <- net
readr::write_csv(net,net_file)
write_result(net,'CollecTRI_network_used')
write_result(tibble::tibble(
  Reference='CollecTRI v2.0', DOI='10.5281/zenodo.8192729',
  URL=net_url, MD5=actual_md5, Original_rows=nrow(net_pre),
  Excluded_invalid_rows=sum(!valid_edges), Conflicting_pairs=nrow(conflict),
  Clean_edges=nrow(net), Regulators=dplyr::n_distinct(net$source),
  Targets=dplyr::n_distinct(net$target), Min_targets=MIN_TARGETS),
  'CollecTRI_network_QC')
message('Regulatory edges: ', nrow(net), '; regulators: ', dplyr::n_distinct(net$source))
print(table(net$mor))

###############################################################################
# 3. Contrast-level activity: paired DESeq2 Wald statistics
###############################################################################
message('[2/5] Infer contrast-level TF activity')
d <- read_de(); r <- rankable(d) %>% dplyr::arrange(dplyr::desc(stat),Gene)
if(nrow(r)<MIN_TARGETS+1L) stop('Too few valid Wald statistics.',call.=FALSE)
wald <- matrix(r$stat,ncol=1,dimnames=list(r$Gene,'AFX_vs_Normal'))
target_coverage <- function(mat) net %>% dplyr::group_by(source) %>% dplyr::summarise(Total_targets=dplyr::n_distinct(target),Matched_targets=sum(target %in% rownames(mat)),.groups='drop') %>% dplyr::mutate(Eligible=Matched_targets>=MIN_TARGETS,Coverage=Matched_targets/Total_targets)
infer_ulm <- function(mat) {
  cv <- target_coverage(mat); if(!any(cv$Eligible)) stop('No regulators meet target coverage threshold.',call.=FALSE)
  ans <- decoupleR::run_ulm(mat=mat,network=net,.source='source',.target='target',.mor='mor',minsize=MIN_TARGETS,center=FALSE) %>% tibble::as_tibble()
  stopifnot(nrow(ans)>0,all(c('source','condition','score','p_value') %in% names(ans)))
  if(!any(is.finite(ans$score))) stop('ULM returned no finite scores.',call.=FALSE)
  ans
}
# Signed enrichment across genes, not a patient-level p-value.
cv <- target_coverage(wald); write_result(cv,'CollecTRI_Wald_coverage')
acts <- infer_ulm(wald) %>% dplyr::mutate(padj=stats::p.adjust(p_value,'BH')) %>% dplyr::left_join(cv,by='source') %>% dplyr::arrange(padj)
write_result(acts,'CollecTRI_Wald_ULM_ALL')
write_result(dplyr::filter(acts,is.finite(score),is.finite(padj),padj<FDR),'CollecTRI_Wald_ULM_FDR005')
###############################################################################
# 4. Sample-level activity: gene-centered VST expression
###############################################################################
message('[3/5] Infer activity across all 16 patient-matched samples')
metadata <- read_input(file.path(root,'data','GSE85671','AFX_meta.csv')) %>% dplyr::mutate(condition=factor(condition,levels=c('Normal','AFX')),patient_id=factor(patient_id)) %>% dplyr::arrange(patient_id,condition)
stopifnot(nrow(metadata)==16L,!anyNA(metadata$condition),!anyNA(metadata$patient_id),!anyNA(metadata$SRA_ID),!anyDuplicated(metadata$SRA_ID),nlevels(metadata$patient_id)==8L,all(table(metadata$patient_id,metadata$condition)==1L))
v <- read_input(file.path(de_dir,'GSE85671_VST_expression.csv'))
stopifnot('Gene' %in% names(v),all(metadata$SRA_ID %in% names(v)))
v <- dplyr::mutate(v,Gene=trimws(Gene)); stopifnot(!anyNA(v$Gene),all(nzchar(v$Gene)),!anyDuplicated(v$Gene))
m <- v %>% dplyr::select(Gene,dplyr::all_of(metadata$SRA_ID)) %>% tibble::column_to_rownames('Gene') %>% as.matrix()
stopifnot(is.numeric(m),all(is.finite(m)),identical(colnames(m),metadata$SRA_ID))
# Keep the same feature universe in both ULM analyses where possible.
m <- m[intersect(rownames(wald),rownames(m)),,drop=FALSE]
stopifnot(nrow(m)>MIN_TARGETS)
m <- sweep(m,1,rowMeans(m),'-')
cv_sample <- target_coverage(m); write_result(cv_sample,'CollecTRI_sample_coverage')
sample_acts <- infer_ulm(m)
stopifnot(all(c('source','condition','score') %in% names(sample_acts)),!anyDuplicated(sample_acts[c('source','condition')]))
long <- sample_acts %>% dplyr::select(source,SRA_ID=condition,score) %>% dplyr::left_join(metadata,by='SRA_ID')
stopifnot(!anyNA(long$patient_id))
write_result(long,'CollecTRI_sample_activity_long')
wide <- sample_acts %>% dplyr::select(source,condition,score) %>% tidyr::pivot_wider(names_from=condition,values_from=score)
a <- wide %>% dplyr::select(source,dplyr::all_of(metadata$SRA_ID)) %>% tibble::column_to_rownames('source') %>% as.matrix()
write_result(tibble::rownames_to_column(as.data.frame(a),'TF'),'CollecTRI_sample_activity_matrix')
###############################################################################
# 5. Paired limma analysis and integration
###############################################################################
message('[4/5] Fit paired limma model and export integrated results')
# Explicitly compare patient-matched sample activity, not per-sample ULM p-values.
keep <- apply(a,1,function(x) all(is.finite(x)) && stats::sd(x)>0)
write_result(tibble::tibble(source=rownames(a), Eligible_for_paired_model=keep), 'CollecTRI_paired_model_QC')
if(!any(keep)) stop('No finite variable TF sample activities.')
a <- a[keep,,drop=FALSE]
model <- stats::model.matrix(~patient_id+condition,data=metadata)
rownames(model) <- metadata$SRA_ID
stopifnot(identical(colnames(a),rownames(model)),qr(model)$rank==ncol(model),'conditionAFX' %in% colnames(model))
fit <- limma::eBayes(limma::lmFit(a,model))
paired <- limma::topTable(fit,coef='conditionAFX',number=Inf,sort.by='none') %>% tibble::rownames_to_column('source') %>% as_tibble() %>%
  dplyr::rename(Activity_difference=logFC,pvalue=P.Value,padj=adj.P.Val,Moderated_t=t) %>% dplyr::left_join(cv_sample,by='source') %>% dplyr::arrange(padj)
write_result(paired,'CollecTRI_sample_paired_limma_ALL')
write_result(dplyr::filter(paired,padj<FDR),'CollecTRI_sample_paired_limma_FDR005')
# Integration: retain expression/activity discordance and complex names; no combined p-value.
expr <- d %>% dplyr::transmute(source=Gene,TF_log2FC=log2FoldChange,TF_expression_FDR=padj)
combined <- acts %>% dplyr::transmute(source,Wald_ULM_score=score,Wald_ULM_FDR=padj) %>%
  dplyr::full_join(dplyr::select(paired,source,Activity_difference,Sample_paired_FDR=padj),by='source') %>% dplyr::left_join(expr,by='source') %>%
  dplyr::mutate(Activity_direction_agreement=sign(Wald_ULM_score)==sign(Activity_difference),
                Both_activity_FDR005= is.finite(Wald_ULM_score)&is.finite(Activity_difference)&!is.na(Wald_ULM_FDR)&!is.na(Sample_paired_FDR)&Wald_ULM_FDR<FDR&Sample_paired_FDR<FDR&!is.na(Activity_direction_agreement)&Activity_direction_agreement,
                Focus_TF=source %in% focus) %>% dplyr::arrange(Sample_paired_FDR,Wald_ULM_FDR)
write_result(combined,'AFX_TF_integrated_expression_activity')
write_result(dplyr::filter(combined,Focus_TF),'AFX_TF_mitochondrial_focus_integrated')
save_session('04-tf-activity')

###############################################################################
# 6. Figures (all statistical tables are already saved)
###############################################################################
message('[5/5] Generate TF activity figures')
plot_safely <- function(label, expr) {
  tryCatch(force(expr), error=function(e) warning(label, ': ', conditionMessage(e),call.=FALSE))
}
top_wald <- top_signed(acts,'score','padj')
if(nrow(top_wald)) plot_safely('Wald lollipop',
                               save_plot(signed_plot(top_wald,'source','score','padj','Signed TF activity (Wald ULM t-score)'),'CollecTRI_Wald_ULM_lollipop',8,9))
# Plot top sample-level effects and pair-aligned heatmap.
top <- top_signed(paired,'Activity_difference','padj',n=12L)
if(nrow(top)) {
  plot_safely('Paired lollipop', save_plot(signed_plot(top,'source','Activity_difference','padj','Paired difference in ULM activity (AFX - Normal)'),'CollecTRI_paired_activity_lollipop',9,8))
  z <- t(scale(t(a[top$source,,drop=FALSE])))
  annot <- as.data.frame(metadata[,c('condition','patient_id')]);rownames(annot)<-metadata$SRA_ID
  plot_safely('Paired heatmap', pheatmap::pheatmap(z,annotation_col=annot,annotation_colors=list(condition=COL[c('Normal','AFX')]),cluster_cols=FALSE,cluster_rows=nrow(z)>1,show_colnames=FALSE,gaps_col=seq(2,ncol(z)-2,by=2),color=colorRampPalette(c('#315A9A','white','#B9363E'))(100),filename=file.path(plots_dir,'CollecTRI_paired_activity_heatmap.pdf'),width=10,height=8,border_color=NA))
  dat <- dplyr::filter(long,source %in% top$source[seq_len(min(12,nrow(top)))])
  p <- ggplot(dat,aes(condition,score,group=patient_id))+geom_line(color='grey65')+geom_point(aes(color=condition),size=2)+facet_wrap(~source,scales='free_y',ncol=4)+scale_color_manual(values=COL[c('Normal','AFX')])+labs(x=NULL,y='ULM activity score',color=NULL)+theme_tf()
  plot_safely('Paired dot plots', save_plot(p,'CollecTRI_paired_activity_dotplots',12,9))
}
save_session('04-tf-activity')

message('TF activity analysis complete. Results: ', results_dir)

