###############################################################################
# GSE85671 | AFX vs Normal | Preranked fgsea (paired DESeq2 Wald statistics)
###############################################################################
suppressPackageStartupMessages({
  library(tidyverse)
  library(fgsea)
  library(BiocParallel)
})

## 1. DIRECTORIES AND SETTINGS (run from project root)
root <- normalizePath(Sys.getenv('AFX_ROOT', unset = getwd()), mustWork = TRUE)
de_dir <- file.path(root, 'analyses', '02-de-analysis', 'results')
fg_dir <- file.path(root, 'analyses', '03-fgsea')
results_dir <- file.path(fg_dir, 'results')
plots_dir <- file.path(fg_dir, 'plots')
rank_dir <- file.path(results_dir, 'ranked_genes')
gmt_dir <- file.path(root, 'data', 'genesets')
for (d in c(results_dir, plots_dir, rank_dir))
  dir.create(d, recursive = TRUE, showWarnings = FALSE)

comp <- 'GSE85671_AFX_vs_Normal'
DE_FILE <- file.path(de_dir, paste0(comp, '_DE_genes.csv'))
MAIN_GMT <- '24_11.27_MT-SpaceBio_Pathways_Hm_Recent.gmt'
IRON_GMT <- 'PD2_Hm.gmt'
MIN_SIZE <- 5L
MAX_SIZE <- 500L
FDR_GSEA <- 0.25
SEED <- 42L
# Template-compatible exploratory plots; switch to padj_all_GMT for stricter FDR.
PLOT_FDR_COLUMN <- 'padj_module'
module_order <- c('Protein', 'OXPHOS', 'Metabolism', 'Stress_Response',
                  'Immune', 'PANoptosis', 'Iron', 'RAAS', 'Other')
stopifnot(MIN_SIZE >= 1, MAX_SIZE >= MIN_SIZE,
          PLOT_FDR_COLUMN %in% c('padj_module', 'padj_all_GMT'),
          FDR_GSEA > 0, FDR_GSEA <= 1)
missing_files <- c(DE_FILE, file.path(gmt_dir, c(MAIN_GMT, IRON_GMT)))
missing_files <- missing_files[!file.exists(missing_files)]
if (length(missing_files)) stop('Missing input files:\n', paste(missing_files, collapse = '\n'))

## 2. PATHWAY LABELS AND BIOLOGICAL MODULES
canonical <- function(x) {
  x <- str_squish(x)
  x <- sub('^Signaling pathways: Iron/Heme related Pathways: ', '', x)
  x <- str_replace_all(x, 'Survivial', 'Survival')
  x <- str_replace_all(x, 'Coq', 'CoQ')
  x <- str_replace_all(x, 'Panapoptosis', 'PANoptosis')
  x <- str_replace_all(x, 'Regulation Of', 'Regulation of')
  x <- str_replace_all(x, '^Innate\\s*/\\s*Adaptive\\s*/\\s*mtDNA/dsRNA Immune$',
                       'Innate / Adaptive / mtDNA/dsRNA Immune')
  str_replace(x, '^Cyto-Ribosome:$', 'Cyto-Ribosome')
}
module_for <- function(x) {
  label <- canonical(x)
  case_when(
    str_detect(label, '^OXPHOS') ~ 'OXPHOS',
    str_detect(label, '^Metabolism') ~ 'Metabolism',
    str_detect(label, '^(Cytosolic Protein Import|Global Translation|Cyto-Ribosome)') ~ 'Protein',
    str_detect(label, '^(ISR|UPR|mTOR|HIF|Antioxidant Defenses|Mitophagy)') ~ 'Stress_Response',
    str_detect(label, '^PANoptosis') ~ 'PANoptosis',
    str_detect(label, '^(Senescence|Extracellular Matrix|Innate|Adaptive Immune|mtDNA/dsRNA)') ~ 'Immune',
    str_detect(label, '^RAAS') ~ 'RAAS',
    str_detect(x, regex('Iron', ignore_case = TRUE)) ~ 'Iron',
    TRUE ~ 'Other'
  )
}
read_gmt <- function(filename) {
  gs <- fgsea::gmtPathways(file.path(gmt_dir, filename))
  # Human gene symbols: remove blanks and repeated case-insensitive identifiers.
  gs <- lapply(gs, function(g) unique(toupper(trimws(g[!is.na(g) & nzchar(trimws(g))]))))
  stopifnot(length(gs) > 0, !anyDuplicated(names(gs)),
            !anyDuplicated(canonical(names(gs))))
  gs
}
main <- read_gmt(MAIN_GMT)
pd2 <- read_gmt(IRON_GMT)
iron <- pd2[startsWith(names(pd2), 'Signaling pathways: Iron/Heme related Pathways:')]
expected_iron <- c('Ferroptosis', 'Heme Metabolic process',
                   'Intracellular Iron Homeostasis', 'Transferrin Receptor Complex')
if (length(iron) != length(expected_iron) || !setequal(canonical(names(iron)), expected_iron))
  stop('Unexpected PD2 iron/heme pathways. Check GMT version and pathway labels.')
pathways <- c(main, iron)
stopifnot(!anyDuplicated(names(pathways)), !anyDuplicated(canonical(names(pathways))))

catalog <- tibble(Species = 'Human', pathway = names(pathways),
                  Pathway_label = canonical(names(pathways)),
                  Module = module_for(names(pathways)), GMT_size = lengths(pathways),
                  GMT_source = c(rep(MAIN_GMT, length(main)), rep(IRON_GMT, length(iron))))
write_csv(catalog, file.path(results_dir, 'GMT_pathway_catalog.csv'))
print(dplyr::count(catalog, Module))

## 3. RANK ALL ELIGIBLE GENES BY WALD STATISTIC
# Input is the COMPLETE paired DE results, not the significant DEG file.
df <- read_csv(DE_FILE, show_col_types = FALSE)
stopifnot(all(c('Gene', 'baseMean', 'stat', 'pvalue') %in% names(df)))
valid <- df %>%
  filter(!is.na(Gene), nzchar(trimws(Gene)), is.finite(stat),
         is.finite(pvalue), is.finite(baseMean)) %>%
  mutate(Gene = trimws(Gene), Symbol_key = toupper(Gene), Input_row = row_number())
# Retain the most highly expressed row for duplicate symbols, not largest |stat|.
# AFX DE exports have no GeneID column; Input_row breaks any remaining ties.
rank_df <- valid %>%
  arrange(desc(baseMean), Gene, Input_row) %>%
  distinct(Symbol_key, .keep_all = TRUE) %>%
  arrange(desc(stat), Gene)
stats <- setNames(rank_df$stat, rank_df$Gene)
stopifnot(length(stats) > 1, all(is.finite(stats)), !anyDuplicated(toupper(names(stats))))
if (!any(stats > 0) || !any(stats < 0)) stop('Expected both positive and negative Wald statistics.')
write_csv(rank_df %>% select(any_of(c('GeneID', 'Gene', 'baseMean', 'stat', 'pvalue'))),
          file.path(rank_dir, paste0(comp, '_ranks.csv')))
saveRDS(stats, file.path(rank_dir, paste0(comp, '_ranks.rds')))
write_csv(valid %>% filter(duplicated(Symbol_key) | duplicated(Symbol_key, fromLast = TRUE)) %>%
            mutate(Retained = Input_row %in% rank_df$Input_row),
          file.path(results_dir, 'duplicate_symbol_audit.csv'))
rank_qc <- tibble(Comparison = comp, DE_rows = nrow(df),
                  Mapped_finite_rows = nrow(valid), Ranked_symbols = length(stats),
                  Duplicate_symbols_removed = nrow(valid) - nrow(rank_df),
                  Tied_stat_fraction = mean(duplicated(unname(stats))),
                  MT_encoded_ranked = sum(startsWith(toupper(names(stats)), 'MT-')))
write_csv(rank_qc, file.path(results_dir, 'ALL_COMPARISONS_rank_QC.csv'))
print(rank_qc)

## 4. MATCH GMT GENES AND CHECK PATHWAY COVERAGE
lut <- setNames(names(stats), toupper(names(stats)))
matched <- lapply(pathways, function(g) {
  hits <- unname(lut[g]); unique(hits[!is.na(hits)])
})
coverage <- catalog %>%
  mutate(Matched_size = lengths(matched),
         Coverage = if_else(GMT_size > 0, Matched_size / GMT_size, NA_real_),
         Status = case_when(Matched_size < MIN_SIZE ~ 'Below_minSize',
                            Matched_size > MAX_SIZE ~ 'Above_maxSize',
                            Matched_size >= length(stats) ~ 'Entire_ranked_universe',
                            TRUE ~ 'Eligible'), Comparison = comp)
eligible <- coverage$pathway[coverage$Status == 'Eligible']
coverage_file <- file.path(results_dir, 'ALL_COMPARISONS_pathway_coverage.csv')
write_csv(coverage, coverage_file)
if (!length(eligible)) stop('No eligible pathways. See pathway coverage CSV.')
if (length(unique(unlist(matched))) < 50) warning('Low gene-set overlap; inspect gene identifiers.')

## 5. RUN FGSEA AND ADJUST P-VALUES
set.seed(SEED)
res <- fgsea::fgseaMultilevel(pathways = matched[eligible], stats = stats,
                             minSize = MIN_SIZE, maxSize = MAX_SIZE, eps = 0,
                             BPPARAM = BiocParallel::SerialParam()) %>% as_tibble()
if (!nrow(res)) stop('fgsea returned no pathways.')
res <- res %>%
  mutate(leadingEdge = map_chr(leadingEdge, ~ paste(.x, collapse = '; ')),
         padj_all_GMT = padj, Module = module_for(pathway),
         Pathway_label = canonical(pathway)) %>%
  group_by(Module) %>% mutate(padj_module = p.adjust(pval, method = 'BH')) %>% ungroup() %>%
  mutate(padj = padj_module, padj_global = padj_all_GMT,
         Dataset = 'GSE85671', Species = 'Human', Model = 'AFX', Comparison = comp,
         Numerator = 'AFX', Denominator = 'Normal', Contrast_type = 'Paired_tumor_vs_normal',
         FDR_025 = !is.na(padj) & padj < 0.25,
         FDR_005 = !is.na(padj) & padj < 0.05) %>%
  left_join(select(coverage, pathway, GMT_size, Matched_size, Coverage, GMT_source), by = 'pathway') %>%
  mutate(Small_set = Matched_size < 10) %>%
  arrange(match(Module, module_order), padj, desc(NES)) %>%
  relocate(Dataset, Species, Model, Comparison, Numerator, Denominator, Contrast_type,
           Module, pathway, Pathway_label, size, ES, NES, pval, padj,
           padj_module, padj_all_GMT, padj_global, leadingEdge)
coverage$Status[coverage$pathway %in% res$pathway[is.finite(res$pval) & is.finite(res$NES)]] <- 'Tested'
coverage$Status[coverage$Status == 'Eligible'] <- 'No_finite_result'
write_csv(coverage, coverage_file)
write_csv(res, file.path(results_dir, paste0(comp, '_fgsea_ALL.csv')))
for (mod in unique(res$Module)) {
  write_csv(filter(res, Module == mod), file.path(results_dir, paste0(comp, '_fgsea_', mod, '.csv')))
}
write_csv(filter(res, FDR_025), file.path(results_dir, paste0(comp, '_significant_FDR025.csv')))
write_csv(filter(res, FDR_005), file.path(results_dir, paste0(comp, '_significant_FDR005.csv')))
write_csv(filter(res, !is.na(padj_all_GMT), padj_all_GMT < 0.05),
          file.path(results_dir, paste0(comp, '_significant_allGMT_FDR005.csv')))
writeLines(capture.output(sessionInfo()), file.path(results_dir, 'fgsea_sessionInfo.txt'))

## 6. LOLLIPOP PLOTS (all finite NES, shared symmetric scale)
fdr_label <- paste0('FDR < ', FDR_GSEA)
fdr_nonsig <- paste0('FDR >= ', FDR_GSEA)
fdr_levels <- c(fdr_label, fdr_nonsig, 'FDR unavailable')
plot_df <- res %>% filter(is.finite(NES)) %>%
  mutate(Plot_FDR = .data[[PLOT_FDR_COLUMN]],
         Significance = factor(case_when(is.na(Plot_FDR) ~ 'FDR unavailable',
                                          Plot_FDR < FDR_GSEA ~ fdr_label,
                                          TRUE ~ fdr_nonsig), levels = fdr_levels),
         Point_FDR = if_else(is.na(Plot_FDR), 1, Plot_FDR),
         Module = factor(Module, levels = module_order))
if (!nrow(plot_df)) stop('No finite NES values; inspect results and coverage.')
nes_lim <- max(0.5, ceiling(max(abs(plot_df$NES)) * 2) / 2)
plot_module <- function(d) {
  shown <- catalog$Pathway_label[catalog$Pathway_label %in% d$Pathway_label]
  d <- d %>% mutate(Pathway_label = factor(Pathway_label, levels = rev(shown)))
  ggplot(d, aes(x = NES, y = Pathway_label)) +
    geom_vline(xintercept = 0, linewidth = 0.35) +
    geom_segment(aes(x = 0, xend = NES, yend = Pathway_label,
                     color = NES, linetype = Significance), linewidth = 0.65) +
    geom_point(aes(color = NES, size = Point_FDR, shape = Significance),
               fill = 'white', stroke = 0.8) +
    scale_color_gradient2(low = '#315A9A', mid = 'grey85', high = '#B9363E',
                          midpoint = 0, limits = c(-nes_lim, nes_lim), name = 'NES') +
    scale_x_continuous(limits = c(-nes_lim, nes_lim)) +
    scale_size_continuous(range = c(2, 5), trans = 'reverse', limits = c(0, 1), name = 'FDR') +
    scale_shape_manual(values = setNames(c(16, 21, 4), fdr_levels), name = 'Significance') +
    scale_linetype_manual(values = setNames(c('solid', 'dashed', 'dotted'), fdr_levels), name = 'Significance') +
    theme_bw(base_size = 14) +
    theme(panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(),
          axis.text = element_text(size = 12), legend.position = 'bottom') +
    labs(x = 'Normalized enrichment score (NES)', y = NULL,
         caption = paste0('FDR scope: ', PLOT_FDR_COLUMN, '; AFX vs Normal'))
}
for (mod in module_order) {
  d <- filter(plot_df, Module == mod)
  if (!nrow(d)) next
  ggsave(file.path(plots_dir, paste0(comp, '_', mod, '_lollipop.pdf')),
         plot_module(d), width = 11, height = max(4.5, 2.5 + 0.33 * nrow(d)), limitsize = FALSE)
}

## 7. COMBINED SINGLE-CONTRAST NES HEATMAP
# Include untested pathways in grey; mark finite FDR results only.
heat_df <- catalog %>%
  left_join(select(res, pathway, NES, all_of(PLOT_FDR_COLUMN)), by = 'pathway') %>%
  mutate(Module = factor(Module, levels = module_order),
         Pathway_label = factor(Pathway_label, levels = rev(catalog$Pathway_label)),
         Mark = case_when(.data[[PLOT_FDR_COLUMN]] < 0.05 ~ '**',
                          .data[[PLOT_FDR_COLUMN]] < 0.25 ~ '*', TRUE ~ ''),
         Contrast = 'AFX vs Normal')
p_heat <- ggplot(heat_df, aes(Contrast, Pathway_label, fill = NES)) +
  geom_tile(color = 'grey90', linewidth = 0.2) + geom_text(aes(label = Mark), size = 3) +
  scale_fill_gradient2(low = '#315A9A', mid = 'white', high = '#B9363E',
                       limits = c(-nes_lim, nes_lim), na.value = 'grey85', name = 'NES') +
  facet_grid(Module ~ ., scales = 'free_y', space = 'free_y', switch = 'y') +
  theme_bw(base_size = 12) + theme(panel.grid = element_blank(),
    strip.placement = 'outside', strip.text.y.left = element_text(angle = 0),
    axis.text.x = element_text(angle = 0), legend.position = 'bottom') +
  labs(x = NULL, y = NULL, caption = paste0(PLOT_FDR_COLUMN, ': * < 0.25; ** < 0.05; grey = unavailable NES'))
ggsave(file.path(plots_dir, paste0(comp, '_ALL_NES_heatmap.pdf')), p_heat,
       width = 10, height = max(6, 3 + 0.26 * nrow(heat_df)), limitsize = FALSE)

message('fgsea complete: ', nrow(res), ' returned pathways; ', sum(coverage$Status == 'Tested'), ' finite tests.')
print(dplyr::count(res, Module, FDR_025), n = Inf)
