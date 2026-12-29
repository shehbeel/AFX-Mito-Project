# GSE85671 | immunedeconv and paired analysis
suppressPackageStartupMessages(library(tidyverse))

# Run from the project root (or set AFX_ROOT).
root <- normalizePath(Sys.getenv("AFX_ROOT", unset = getwd()), mustWork = TRUE)
data_dir <- file.path(root, "data", "GSE85671")
analysis_dir <- file.path(root, "analyses", "04-cell-deconvolution")
results_dir <- file.path(analysis_dir, "results")
plots_dir <- file.path(analysis_dir, "plots")
dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(plots_dir, recursive = TRUE, showWarnings = FALSE)

TPM_FILE <- file.path(data_dir, "AFX_TPM_with_gene_symbols.csv")
# TRUE only if the source values are transcript-level TPM (not repeated gene TPM).
# Duplicate symbols are summed only for uniquely identified ENST transcripts.
TRANSCRIPT_TPM <- TRUE
condition_colors <- c(Normal = "#3C5488", AFX = "#B9363E")
FDR <- 0.05
TOP_N <- 12L

## 1. Load metadata and unlogged TPM
metadata <- readr::read_csv(file.path(data_dir, "AFX_meta.csv"),
                            col_types = readr::cols(.default = readr::col_character()))
stopifnot(all(c("SRA_ID", "sample_id", "condition", "patient_id") %in% names(metadata)))
metadata <- metadata %>%
  dplyr::mutate(dplyr::across(dplyr::everything(), trimws),
                condition = factor(condition, levels = c("Normal", "AFX"))) %>%
  dplyr::arrange(patient_id, condition)
stopifnot(nrow(metadata) == 16L, dplyr::n_distinct(metadata$patient_id) == 8L,
          !anyNA(metadata[, c("SRA_ID", "sample_id", "condition", "patient_id")]),
          all(nzchar(metadata$SRA_ID)), all(nzchar(metadata$sample_id)),
          all(nzchar(metadata$patient_id)), !anyDuplicated(metadata$SRA_ID),
          !anyDuplicated(metadata$sample_id),
          all(table(metadata$patient_id, metadata$condition) == 1L))

tpm <- readr::read_csv(TPM_FILE, show_col_types = FALSE)
gene_col <- if ("Gene" %in% names(tpm)) "Gene" else "external_gene_name"
stopifnot(gene_col %in% names(tpm))
ids <- if (all(metadata$SRA_ID %in% names(tpm))) metadata$SRA_ID else metadata$sample_id
stopifnot(all(ids %in% names(tpm)))
expr <- as.matrix(tpm[, ids])
stopifnot(is.numeric(expr), all(is.finite(expr)), all(expr >= 0))
colnames(expr) <- metadata$SRA_ID
symbols <- trimws(as.character(tpm[[gene_col]]))
valid <- !is.na(symbols) & nzchar(symbols) & !startsWith(symbols, "__") &
  !grepl("^[0-9]{1,2}-[A-Za-z]{3}$", symbols) & !symbols %in% c("NA", "N/A", "-")
readr::write_csv(tibble::tibble(Gene = symbols[!valid],
                              Input_row = which(!valid)),
                 file.path(results_dir, "AFX_TPM_excluded_gene_rows.csv"))
expr <- expr[valid, , drop = FALSE]
symbols <- symbols[valid]
if (anyDuplicated(symbols)) {
  # Additive only for true transcript-level TPM, not repeated gene-level values.
  stopifnot(TRANSCRIPT_TPM, "Name" %in% names(tpm))
  tx <- as.character(tpm$Name[valid])
  stopifnot(!anyNA(tx), all(grepl("^ENST[0-9]+(\\.[0-9]+)?$", tx)),
            !anyDuplicated(sub("\\.[0-9]+$", "", tx)))
  expr <- rowsum(expr, group = symbols, reorder = TRUE)
} else {
  rownames(expr) <- symbols
}
stopifnot(nrow(expr) > 0, all(colSums(expr) > 0))
readr::write_csv(tibble::tibble(SRA_ID = colnames(expr),
                              Input_TPM_sum = colSums(as.matrix(tpm[, ids])),
                              Retained_TPM_sum = colSums(expr)),
                 file.path(results_dir, "AFX_TPM_sample_QC.csv"))
if (any(abs(colSums(as.matrix(tpm[, ids])) - 1e6) > 1e5)) {
  warning("Input TPM sums differ from 1 million by >10%; verify units/coverage. No rescaling applied.")
}
stopifnot(identical(colnames(expr), metadata$SRA_ID))
message("TPM matrix: ", nrow(expr), " genes x ", ncol(expr), " samples")

## 2. Paired exact signed-rank test (enumerates all signs; handles ties and zeros)
paired_p <- function(delta) {
  delta <- delta[is.finite(delta) & delta != 0]
  if (!length(delta)) return(1)
  r <- rank(abs(delta), ties.method = "average")
  signs <- as.matrix(expand.grid(rep(list(c(-1, 1)), length(r))))
  observed <- abs(sum(sign(delta) * r))
  mean(abs(drop(signs %*% r)) >= observed)
}

## 3. Save scores, paired results and figures for a method
save_method <- function(scores, method) {
  scores <- as.matrix(scores)
  stopifnot(is.numeric(scores), !is.null(rownames(scores)),
            !anyNA(rownames(scores)), !anyDuplicated(rownames(scores)),
            !anyDuplicated(colnames(scores)), setequal(colnames(scores), metadata$SRA_ID))
  scores <- scores[, metadata$SRA_ID, drop = FALSE]
  prefix <- paste0("AFX_", method)
  readr::write_csv(tibble::rownames_to_column(as.data.frame(scores), "cell_type"),
                   file.path(results_dir, paste0(prefix, "_Deconvolution_TPM.csv")))
  normal <- metadata$SRA_ID[metadata$condition == "Normal"]
  afx <- metadata$SRA_ID[metadata$condition == "AFX"]
  stopifnot(identical(metadata$patient_id[metadata$condition == "Normal"],
                      metadata$patient_id[metadata$condition == "AFX"]))
  stat <- purrr::map_dfr(rownames(scores), function(ct) {
    a <- scores[ct, afx]; n <- scores[ct, normal]
    ok <- is.finite(a) & is.finite(n)
    a <- a[ok]; n <- n[ok]; delta <- a - n
    # Require all eight pairs for the inferential comparison.
    tibble::tibble(Method = method, cell_type = ct, n_pairs = length(delta),
                   Normal_median = if (length(n)) median(n) else NA_real_,
                   AFX_median = if (length(a)) median(a) else NA_real_,
                   mean_delta = if (length(delta)) mean(delta) else NA_real_,
                   median_delta = if (length(delta)) median(delta) else NA_real_,
                   pvalue = if (length(delta) == 8L) paired_p(delta) else NA_real_)
  }) %>%
    dplyr::mutate(padj = p.adjust(pvalue, method = "BH"),
                  FDR_005 = !is.na(padj) & padj < FDR,
                  FDR_025 = !is.na(padj) & padj < 0.25) %>%
    dplyr::arrange(padj, pvalue, cell_type)
  readr::write_csv(stat, file.path(results_dir, paste0(prefix, "_paired_results.csv")))
  long <- tibble::rownames_to_column(as.data.frame(scores), "cell_type") %>%
    tidyr::pivot_longer(-cell_type, names_to = "SRA_ID", values_to = "Score") %>%
    dplyr::left_join(metadata, by = "SRA_ID") %>% dplyr::mutate(Method = method)
  readr::write_csv(long, file.path(results_dir, paste0(prefix, "_scores_long.csv")))
  
  # Row Z-scores only for plotting; never for statistical testing.
  finite_rows <- apply(scores, 1, function(x) all(is.finite(x)) && sd(x) > 0)
  if (any(finite_rows)) {
    z <- t(scale(t(scores[finite_rows, , drop = FALSE])))
    annot <- as.data.frame(metadata[, c("condition", "patient_id")])
    rownames(annot) <- metadata$SRA_ID
    patients <- unique(metadata$patient_id)
    patient_colors <- setNames(grDevices::hcl.colors(length(patients), "Dark 3"), patients)
    pheatmap::pheatmap(z, cluster_rows = nrow(z) > 1L, cluster_cols = FALSE,
      annotation_col = annot,
      annotation_colors = list(condition = condition_colors, patient_id = patient_colors),
      color = grDevices::colorRampPalette(c("#315A9A", "#F7F7F7", "#B9363E"))(100),
      breaks = seq(-2.5, 2.5, length.out = 101),
      labels_col = paste(metadata$patient_id, metadata$condition, sep = "\n"),
      gaps_col = seq(2, ncol(z) - 2, by = 2), border_color = NA,
      fontsize = 10, fontsize_col = 8,
      filename = file.path(plots_dir, paste0(prefix, "_Heatmap_TPM.pdf")),
      width = 11, height = max(5, 2.5 + 0.19 * nrow(z)))
  }
  # Show top tests by FDR (all tests are exported, including nonsignificant ones).
  shown <- stat %>% dplyr::filter(is.finite(pvalue)) %>% dplyr::slice_head(n = TOP_N)
  if (nrow(shown)) {
    labels <- setNames(paste0(shown$cell_type, "\nFDR = ", format.pval(shown$padj, digits = 2)), shown$cell_type)
    dat <- long %>% dplyr::filter(cell_type %in% shown$cell_type) %>%
      dplyr::mutate(cell_type = factor(cell_type, levels = shown$cell_type))
    p <- ggplot2::ggplot(dat, ggplot2::aes(condition, Score)) +
      ggplot2::geom_line(ggplot2::aes(group = patient_id), color = "grey70", linewidth = 0.4) +
      ggplot2::geom_point(ggplot2::aes(color = condition), size = 2.2) +
      ggplot2::facet_wrap(~ cell_type, scales = "free_y", ncol = 4,
                           labeller = ggplot2::as_labeller(labels)) +
      ggplot2::scale_color_manual(values = condition_colors) +
      ggplot2::theme_classic(base_size = 12) +
      ggplot2::theme(legend.position = "bottom", strip.background = ggplot2::element_blank()) +
      ggplot2::labs(x = NULL, y = "Inferred score / fraction", color = NULL)
    ggplot2::ggsave(file.path(plots_dir, paste0(prefix, "_paired_top_cell_types.pdf")),
                    p, width = 11, height = max(3.5, 2.8 * ceiling(nrow(shown)/4)))
  }
  list(stat = stat, long = long)
}

## 4. Run immunedeconv methods on the same 16 samples
if (!requireNamespace("immunedeconv", quietly = TRUE)) {
  stop("Install immunedeconv: remotes::install_github('omnideconv/immunedeconv')")
}
# xCell is already run by script 01. Enable only to reproduce the wrapper output.
RUN_XCELL <- FALSE
RUN_CIBERSORT <- FALSE
RUN_TIMER <- FALSE
RUN_CONSENSUS_TME <- FALSE
# No AFX-specific TCGA indication. A sarcoma proxy is optional/exploratory only.
PROXY_INDICATION <- "sarc"
# Same reference/procedure applied to AFX and Normal for every method.
# TRUE uses tumor-optimized EPIC/quanTIseq profiles; FALSE is a sensitivity option.
TUMOR_REFERENCE <- TRUE
methods <- c("quantiseq", "mcp_counter", "epic", "abis", "estimate")
if (RUN_XCELL) methods <- c(methods, "xcell")
if (RUN_CIBERSORT) methods <- c(methods, "cibersort", "cibersort_abs")
if (RUN_TIMER) methods <- c(methods, "timer")
if (RUN_CONSENSUS_TME) methods <- c(methods, "consensus_tme")

if (RUN_CIBERSORT) {
  cibersort_r <- file.path(root, "utils", "CIBERSORT.R")
  lm22 <- file.path(root, "utils", "LM22.txt")
  stopifnot(file.exists(cibersort_r), file.exists(lm22))
  immunedeconv::set_cibersort_binary(cibersort_r)
  immunedeconv::set_cibersort_mat(lm22)
}

outputs <- list(); status <- list()
for (method in methods) {
  message("Running ", method)
  set.seed(42)
  ans <- tryCatch({
    args <- list(gene_expression = expr, method = method, arrays = FALSE,
                 tumor = TUMOR_REFERENCE)
    if (method %in% c("timer", "consensus_tme")) {
      args$indications <- rep(PROXY_INDICATION, ncol(expr))
    }
    raw <- do.call(immunedeconv::deconvolute, args)
    stopifnot("cell_type" %in% names(raw), all(metadata$SRA_ID %in% names(raw)))
    mat <- as.matrix(raw[, metadata$SRA_ID, drop = FALSE])
    rownames(mat) <- raw$cell_type
    # Distinct method label prevents overwriting the standalone xCell outputs.
    tag <- if (method == "xcell") "immunedeconv_xcell" else method
    save_method(mat, tag)
  }, error = function(e) e)
  if (inherits(ans, "error")) {
    status[[method]] <- tibble::tibble(Method = method, Status = "Failed", Detail = conditionMessage(ans))
    warning(method, ": ", conditionMessage(ans), call. = FALSE)
  } else {
    outputs[[method]] <- ans
    status[[method]] <- tibble::tibble(Method = method, Status = "Completed", Detail = "")
  }
}
readr::write_csv(dplyr::bind_rows(status), file.path(results_dir, "AFX_immunedeconv_method_status.csv"))
if (!length(outputs)) stop("No immunedeconv methods completed. Inspect the method status CSV.")
all_stats <- purrr::map_dfr(outputs, "stat") %>%
  dplyr::mutate(padj_global = p.adjust(pvalue, method = "BH"))
readr::write_csv(all_stats, file.path(results_dir, "AFX_immunedeconv_ALL_paired_results.csv"))
readr::write_csv(purrr::map_dfr(outputs, "long"),
                 file.path(results_dir, "AFX_immunedeconv_ALL_scores_long.csv"))
print(all_stats %>% dplyr::group_by(Method) %>%
        dplyr::summarise(Tests = sum(is.finite(pvalue)), FDR_005 = sum(FDR_005),
                         FDR_025 = sum(FDR_025), .groups = "drop"))
writeLines(capture.output(sessionInfo()), file.path(results_dir, "immunedeconv_sessionInfo.txt"))
