# GSE85671 — Differential expression of human transcription factors
# Run from AFX-Mito-Project root (or set AFX_ROOT).
suppressPackageStartupMessages({
  library(tidyverse)
  library(ggrepel)
})

run_de_tfs <- function() {
  root <- normalizePath(Sys.getenv('AFX_ROOT', unset = getwd()), mustWork = TRUE)
  de_file <- file.path(root, 'analyses', '02-de-analysis', 'results',
                       'GSE85671_AFX_vs_Normal_DE_genes.csv')
  analysis_dir <- file.path(root, 'analyses', '05-tf-analysis')
  results_dir <- file.path(analysis_dir, 'results')
  plots_dir <- file.path(analysis_dir, 'plots')
  dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(plots_dir, recursive = TRUE, showWarnings = FALSE)
  FDR <- 0.05; LFC <- 1; SEED <- 42L
  COL <- c(Up = '#B9363E', Down = '#315A9A', NS = '#9CA3AF')
  focus <- c('ATF4','ATF5','DDIT3','ATF3','ATF6','XBP1','HIF1A','EPAS1','ARNT',
             'NFE2L2','BACH1','NRF1','GABPA','TFEB','TFE3','FOXO1','FOXO3',
             'ESRRA','PPARA','PPARD','PPARG','MYC','TP53','E2F1','E2F2','RELA',
             'NFKB1','STAT1','STAT3','CEBPB','CEBPD','SPI1','IRF1','IRF8','SMAD3',
             'SMAD4','TEAD1','TEAD2','TWIST1','TWIST2','PRRX1','PRRX2','RUNX2',
             'GATA3','GATA4','GATA6','GLIS1','GLIS2')
  
  message('[1/4] Reading DESeq2 results: ', de_file)
  if (!file.exists(de_file)) stop('Missing DESeq2 file: ', de_file, call. = FALSE)
  d <- readr::read_csv(de_file, show_col_types = FALSE)
  required <- c('Gene','baseMean','log2FoldChange','lfcSE','stat','pvalue','padj')
  missing <- setdiff(required, names(d))
  if (length(missing)) stop('Missing DE columns: ', paste(missing, collapse=', '), call. = FALSE)
  for (nm in setdiff(required, 'Gene')) {
    if (!is.numeric(d[[nm]]) && !all(is.na(d[[nm]]))) stop('Non-numeric DE column: ', nm, call. = FALSE)
    d[[nm]] <- as.numeric(d[[nm]])
  }
  d$Gene <- trimws(as.character(d$Gene))
  if (anyNA(d$Gene) || any(!nzchar(d$Gene)) || anyDuplicated(d$Gene))
    stop('DE gene symbols must be nonmissing, nonempty and unique.', call. = FALSE)
  
  message('[2/4] Reading human TF census')
  candidates <- file.path(root, c('data/genesets','data','data/GSE85671'), 'DatabaseExtract_v_1.01.csv')
  hits <- candidates[file.exists(candidates)]
  if (!length(hits)) stop('TF database not found. Expected: ', candidates[1], call. = FALSE)
  if (length(hits) > 1L) message('Multiple TF databases found; using ', hits[1])
  tf_db <- readr::read_csv(hits[1], col_types = readr::cols(.default = readr::col_character()))
  if (!all(c('Is TF?', 'HGNC symbol') %in% names(tf_db)))
    stop('TF database requires Is TF? and HGNC symbol. Found: ', paste(names(tf_db), collapse=', '), call. = FALSE)
  tfs <- tf_db %>%
    dplyr::filter(tolower(trimws(`Is TF?`)) == 'yes') %>%
    dplyr::pull(`HGNC symbol`) %>% trimws() %>% unique()
  tfs <- tfs[!is.na(tfs) & nzchar(tfs)]
  message('TF census: ', length(tfs), '; matched DE genes: ', sum(d$Gene %in% tfs))
  if (!length(tfs) || !any(d$Gene %in% tfs)) stop('No TF matches. Check gene symbol annotation and TF database.', call. = FALSE)
  
  message('[3/4] Extracting and exporting TF differential expression')
  all_tf <- d %>% dplyr::filter(Gene %in% tfs) %>%
    dplyr::mutate(
      padj_TF = stats::p.adjust(pvalue, method = 'BH'),
      Direction = dplyr::case_when(
        !is.finite(padj) | !is.finite(log2FoldChange) ~ 'Not_tested',
        padj < FDR & log2FoldChange >= LFC ~ 'Up',
        padj < FDR & log2FoldChange <= -LFC ~ 'Down',
        TRUE ~ 'NS'
      )) %>% dplyr::arrange(padj)
  write_result <- function(x, name) readr::write_csv(x, file.path(results_dir, paste0(name,'.csv')))
  write_result(all_tf, 'de_transcription_factors')
  write_result(dplyr::filter(all_tf, Direction %in% c('Up','Down')), 'significant_de_transcription_factors')
  write_result(dplyr::filter(all_tf, Gene %in% focus), 'TF_mitochondrial_focus_expression')
  write_result(tibble::tibble(Gene=tfs, Present_in_DE=tfs %in% d$Gene), 'TF_census_coverage')
  
  message('[4/4] Generating volcano plots')
  vol <- all_tf %>%
    dplyr::filter(is.finite(padj), padj >= 0, padj <= 1, is.finite(log2FoldChange)) %>%
    dplyr::mutate(y = -log10(pmax(padj, 1e-300)))
  if (base::nrow(vol) == 0L) {
    warning('No TFs with finite DESeq2 FDR and log2FC; tables saved, plots skipped.', call. = FALSE)
  } else {
    labels <- vol %>% dplyr::filter(Direction %in% c('Up','Down')) %>%
      dplyr::group_by(Direction) %>% dplyr::slice_min(padj, n=10, with_ties=FALSE) %>% dplyr::ungroup()
    labels_focus <- dplyr::filter(vol, Gene %in% focus)
    make_volcano <- function(label_df, label_size) {
      p <- ggplot2::ggplot(vol, ggplot2::aes(log2FoldChange, y, color=Direction)) +
        ggplot2::geom_point(alpha=.7, size=1.6) +
        ggplot2::geom_hline(yintercept=-log10(FDR), linetype=2, color='grey60') +
        ggplot2::geom_vline(xintercept=c(-LFC,LFC), linetype=2, color='grey60') +
        ggplot2::scale_color_manual(values=COL) +
        ggplot2::labs(x='Log2 fold change (AFX / Normal)', y='-log10(DESeq2 FDR)', color=NULL) +
        ggplot2::theme_classic(base_size=14) +
        ggplot2::theme(legend.position='bottom', axis.text=ggplot2::element_text(color='black'))
      if (base::nrow(label_df) > 0L) p <- p + ggrepel::geom_text_repel(
        data=label_df, ggplot2::aes(label=Gene), seed=SEED, max.overlaps=Inf,
        size=label_size, show.legend=FALSE)
      p
    }
    ggplot2::ggsave(file.path(plots_dir,'de_TF_volcano_plot.pdf'), plot=make_volcano(labels,3.5), width=9, height=7)
    ggplot2::ggsave(file.path(plots_dir,'select_TF_volcano_plot.pdf'), plot=make_volcano(labels_focus,3), width=11, height=8)
  }
  print(dplyr::count(all_tf, Direction))
  writeLines(capture.output(sessionInfo()), file.path(results_dir,'01-de-tfs_sessionInfo.txt'))
  message('TF analysis complete: ', results_dir)
  invisible(all_tf)
}

all_tf <- run_de_tfs()
