###############################################################################
# AFX-Mito-Project | Merge fgsea comparison-level results
###############################################################################
library(tidyverse)
root <- normalizePath(Sys.getenv('AFX_ROOT', unset = getwd()), mustWork = TRUE)
results_dir <- file.path(root, 'analyses', '03-fgsea', 'results')

## 1. SELECT ONLY COMPARISON-LEVEL FILES (not module or consolidated exports)
fgsea_files <- list.files(results_dir, pattern = '^GSE85671_.+_fgsea_ALL\\.csv$', full.names = TRUE)
if (!length(fgsea_files)) stop('No comparison-level fgsea CSV files in: ', results_dir)
required <- c('Comparison', 'pathway', 'NES', 'pval', 'padj', 'padj_module', 'padj_all_GMT',
              'Dataset', 'Species', 'Module')
all_fgsea_results <- map_dfr(fgsea_files, function(file) {
  d <- read_csv(file, show_col_types = FALSE)
  if (!all(required %in% names(d))) stop('Missing columns in ', basename(file))
  d %>% mutate(Source_file = basename(file))
})
if (!nrow(all_fgsea_results)) stop('No result rows.')

## 2. REMOVE IDENTICAL DUPLICATES; STOP ON CONFLICTING COMPARISON/PATHWAY ROWS
# Recompute global FDR below, so ignore any previously computed global column.
all_fgsea_results <- all_fgsea_results %>% select(-any_of('padj_global')) %>%
  distinct(across(-Source_file), .keep_all = TRUE)
duplicate_results <- all_fgsea_results %>% dplyr::count(Comparison, pathway) %>% filter(n > 1)
if (nrow(duplicate_results)) {
  write_csv(duplicate_results, file.path(results_dir, 'duplicate_fgsea_results.csv'))
  stop('Conflicting duplicate pathways. Inspect duplicate_fgsea_results.csv before merging.')
}

## 3. GLOBAL FDR AND EXPORT
all_fgsea_results <- all_fgsea_results %>%
  mutate(padj_global = p.adjust(pval, method = 'BH')) %>%
  relocate(any_of(c('Dataset', 'Species', 'Model', 'Comparison', 'Numerator', 'Denominator',
                   'Contrast_type', 'Module', 'pathway', 'Pathway_label', 'size', 'ES', 'NES',
                   'pval', 'padj', 'padj_module', 'padj_all_GMT', 'padj_global', 'leadingEdge', 'Source_file'))) %>%
  arrange(Species, Dataset, Comparison, Module, padj, desc(NES))
output_file <- file.path(results_dir, 'ALL_fgsea_merged_results.csv')
write_csv(all_fgsea_results, output_file)

## 4. SUMMARY BY BIOLOGICAL MODULE
summary_df <- all_fgsea_results %>%
  group_by(Dataset, Species, Module) %>%
  summarise(Comparisons = n_distinct(Comparison), Pathways = n_distinct(pathway),
            Total_tests = sum(is.finite(pval)),
            Significant_FDR_025 = sum(padj < 0.25, na.rm = TRUE),
            Significant_FDR_005 = sum(padj < 0.05, na.rm = TRUE),
            Significant_Global_FDR_005 = sum(padj_global < 0.05, na.rm = TRUE),
            Positive_NES_FDR_025 = sum(NES > 0 & padj < 0.25, na.rm = TRUE),
            Negative_NES_FDR_025 = sum(NES < 0 & padj < 0.25, na.rm = TRUE),
            .groups = 'drop')
write_csv(summary_df, file.path(results_dir, 'ALL_fgsea_module_summary.csv'))
print(summary_df, n = Inf)
message('Files merged: ', length(fgsea_files), '; rows: ', nrow(all_fgsea_results),
        '; comparisons: ', n_distinct(all_fgsea_results$Comparison), '\nOutput: ', output_file)
