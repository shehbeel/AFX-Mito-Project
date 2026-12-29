# Differential Expression Analysis — GSE85671 (AFX vs Normal)
# Run from the AFX-Mito-Project root directory.
library(tidyverse)
library(DESeq2)

# 1. Directories
root <- getwd()
data_dir <- file.path(root, "data", "GSE85671")
analysis_dir <- file.path(root, "analyses", "02-de-analysis")
results_dir <- file.path(analysis_dir, "results")
plots_dir <- file.path(analysis_dir, "plots")
dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(plots_dir, recursive = TRUE, showWarnings = FALSE)

# 2. Import metadata and unnormalized estimated gene counts
# Do not use TPM, FPKM or normalized expression as DESeq2 input.
metadata <- read_csv(file.path(data_dir, "AFX_meta.csv"), show_col_types = FALSE)
counts_df <- read_csv(file.path(data_dir, "AFX_counts_with_gene_symbols.csv"), show_col_types = FALSE)

# Allow the gene-symbol column used in the original expression file
if (!"Gene" %in% names(counts_df) && "external_gene_name" %in% names(counts_df)) {
  counts_df <- rename(counts_df, Gene = external_gene_name)
}

# 3. Prepare metadata
metadata <- metadata %>%
  mutate(condition = factor(condition, levels = c("Normal", "AFX")),
         patient_id = factor(patient_id)) %>%
  as.data.frame()
stopifnot(!anyNA(metadata$condition), !anyNA(metadata$patient_id),
          !anyNA(metadata$SRA_ID), !anyDuplicated(metadata$SRA_ID),
          nlevels(metadata$patient_id) == 8L,
          all(table(metadata$patient_id, metadata$condition) == 1L))
rownames(metadata) <- metadata$SRA_ID

# 4. Prepare count matrix (remove HTSeq summary rows)
stopifnot(all(metadata$SRA_ID %in% names(counts_df)))
counts_df <- counts_df %>% filter(!str_starts(Gene, "__"))
stopifnot(!anyNA(counts_df$Gene), all(nzchar(counts_df$Gene)),
          !anyDuplicated(counts_df$Gene))
gene_matrix <- counts_df %>%
  select(Gene, all_of(metadata$SRA_ID)) %>%
  column_to_rownames("Gene") %>% as.matrix()
stopifnot(identical(colnames(gene_matrix), rownames(metadata)),
          is.numeric(gene_matrix), all(is.finite(gene_matrix)),
          all(gene_matrix >= 0))

# Round estimated counts BEFORE low-expression filtering
gene_matrix <- round(gene_matrix)
gene_matrix <- gene_matrix[rowSums(gene_matrix) >= 10, , drop = FALSE]

# 5. Paired differential expression
dds <- DESeqDataSetFromMatrix(countData = gene_matrix,
                              colData = metadata,
                              design = ~ patient_id + condition)
dds <- DESeq(dds)
res <- DESeq2::results(dds, contrast = c("condition", "AFX", "Normal"), alpha = 0.05)
df <- as.data.frame(res) %>% rownames_to_column("Gene") %>%
  arrange(desc(log2FoldChange))

# 6. Save results and downstream inputs
write_csv(df, file.path(results_dir, "GSE85671_AFX_vs_Normal_DE_genes.csv"))
write_csv(filter(df, !is.na(padj), padj <= 0.05),
          file.path(results_dir, "GSE85671_AFX_vs_Normal_significant_DE_genes.csv"))
saveRDS(dds, file.path(results_dir, "GSE85671_DESeq2_object.rds"))

# Mitochondrial genome-encoded gene results
mito_genes <- df %>% filter(str_starts(Gene, "MT-"))
print(mito_genes)
write_csv(mito_genes, file.path(results_dir, "GSE85671_MT_encoded_DE_genes.csv"))
write_csv(as.data.frame(counts(dds, normalized = TRUE)) %>% rownames_to_column("Gene"),
          file.path(results_dir, "GSE85671_normalized_counts.csv"))
vsd <- varianceStabilizingTransformation(dds, blind = FALSE)
write_csv(as.data.frame(assay(vsd)) %>% rownames_to_column("Gene"),
          file.path(results_dir, "GSE85671_VST_expression.csv"))
rank_df <- df %>% filter(is.finite(stat), is.finite(pvalue)) %>%
  select(Gene, stat) %>% arrange(desc(stat), Gene)
write_csv(rank_df, file.path(results_dir, "GSE85671_fgsea_ranked_genes.csv"))
saveRDS(setNames(rank_df$stat, rank_df$Gene), file.path(results_dir, "GSE85671_fgsea_ranks.rds"))

# 7. PCA and volcano plots
pca <- plotPCA(vsd, intgroup = "condition") +
  scale_color_manual(values = c(Normal = "#3C5488", AFX = "#B9363E")) +
  theme_classic()
ggsave(file.path(plots_dir, "GSE85671_PCA.pdf"), pca, width = 7, height = 5)
volcano <- EnhancedVolcano::EnhancedVolcano(
  df, lab = df$Gene, x = "log2FoldChange", y = "padj",
  pCutoff = 0.01, FCcutoff = 1, title = "AFX vs. Normal")
ggsave(file.path(plots_dir, "GSE85671_volcano.pdf"), volcano, width = 10, height = 8)

# 8. Summary
summary(res)


