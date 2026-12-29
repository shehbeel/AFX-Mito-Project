# Prefer existing analysis results. The supplied manuscript CSVs are a fallback.
# Set AFX_FIGURE_DATA to explicitly choose a different input directory.
input_dir <- Sys.getenv("AFX_FIGURE_DATA", unset = file.path(root, "data"))
# Lai et al. 2017. Read the original Excel workbooks, including their title rows.
lai_workbook <- function(number) {
  directory <- Sys.getenv("AFX_LAI_SUPP_DIR",
                          unset = file.path(input_dir, "GSE85671_supplementary_data"))
  if (!dir.exists(directory)) stop("Missing Lai workbook folder: ", directory, call. = FALSE)
  paths <- list.files(directory, pattern = "\\.xlsx$", full.names = TRUE, ignore.case = TRUE)
  filenames <- basename(paths)
  # Accept publisher downloads with either the descriptive or DOI-based names.
  pattern <- sprintf("^(s%d([^0-9]|$)|supplement(al|ary)?[ ._-]*table[ ._-]*s?%d([^0-9]|$))|[.]s00%d[.]xlsx$", number, number, number)
  matches <- paths[!grepl("^(~|[.])", filenames) & grepl(pattern, filenames, ignore.case = TRUE)]
  if (length(matches) != 1L) {
    stop("Expected one Lai S", number, " .xlsx workbook in ", directory,
         ". Found ", length(matches), if (length(matches)) paste0(": ", paste(basename(matches), collapse = ", ")),
         ". Use one file starting with S", number, " Table.", call. = FALSE)
  }
  matches[[1]]
}

lai_number <- function(x, field) {
  x <- trimws(as.character(x))
  x[x %in% c("", "NA", "N/A")] <- NA_character_
  converted <- suppressWarnings(as.numeric(x))
  if (any(!is.na(x) & !is.finite(converted))) {
    stop("Invalid numeric entry in Lai ", field, call. = FALSE)
  }
  converted
}

read_lai <- function(number) {
  stopifnot(length(number) == 1L, number %in% 1:3)
  if (!requireNamespace("readxl", quietly = TRUE)) {
    stop("Reading Lai workbooks requires readxl. Run install.packages('readxl') once.", call. = FALSE)
  }
  path <- lai_workbook(number)
  expected <- paste("Supplementary Table", number)
  sheets <- readxl::excel_sheets(path)
  sheet <- if (expected %in% sheets) expected else if (length(sheets) == 1L) sheets[1] else {
    stop("Cannot identify ", expected, " in ", basename(path), call. = FALSE)
  }
  
  # Read as text so that annotation rows and mixed Excel column types cannot
  # change the data types. The first row contains the published table title.
  raw <- as.data.frame(readxl::read_excel(path, sheet = sheet, col_names = FALSE,
                                          col_types = "text", .name_repair = "minimal"),
                       stringsAsFactors = FALSE)
  anchor <- if (number == 1L) "Hugo_Symbol" else "Gene"
  header <- which(trimws(raw[[1]]) == anchor)
  header <- header[header <= 20L]
  if (length(header) != 1L || header >= nrow(raw)) {
    stop("Could not locate the ", anchor, " header in ", basename(path), call. = FALSE)
  }
  fields <- trimws(as.character(unlist(raw[header, ], use.names = FALSE)))
  rows <- seq.int(header + 1L, nrow(raw))
  get_columns <- function(required) {
    idx <- match(required, fields)
    if (anyNA(idx)) stop("Missing columns in ", basename(path), ": ",
                         paste(required[is.na(idx)], collapse = ", "), call. = FALSE)
    result <- raw[rows, idx, drop = FALSE]
    names(result) <- required
    result
  }
  
  if (number == 1L) {
    d <- get_columns(c("Tumor_Sample_Barcode", "Variant_Type", "Reference_Allele", "Tumor_Seq_Allele2"))
    d <- d[!is.na(d$Variant_Type), , drop = FALSE]
    if (anyNA(d[d$Variant_Type == "SNP", ])) stop("Missing SNP identifiers or alleles in Lai S1.")
  } else if (number == 2L) {
    ids <- paste0("AFX", 1:8)
    d <- get_columns(c("Gene", ids))
    for (id in ids) d[[id]] <- lai_number(d[[id]], paste("S2", id))
    # Unlisted copy-number calls stay NA. Only the chosen loci must be unique.
    d <- d[!is.na(d$Gene), , drop = FALSE]
  } else {
    # The original table has two identically named sets of expression fields.
    # Locate each block by its heading above the logFC column.
    locate_block <- function(comparator) {
      labels <- raw[seq_len(header - 1L), , drop = FALSE]
      heading <- paste0("^AFX[[:space:]]+vs[.]?[[:space:]]+", comparator, "$")
      start <- which(vapply(labels, function(z) any(grepl(heading, trimws(z), ignore.case = TRUE)), logical(1)))
      if (length(start) != 1L || !identical(fields[c(start, start + 4L)], c("logFC", "FDR"))) {
        stop("Cannot identify the logFC and FDR columns for ", comparator, " in Lai S3.", call. = FALSE)
      }
      start
    }
    k <- locate_block("Keratinocytes")
    f <- locate_block("Fibroblasts")
    d <- data.frame(Gene = raw[[1]][rows],
                    vs_keratinocytes = lai_number(raw[[k]][rows], "S3 keratinocyte logFC"),
                    q_K = lai_number(raw[[k + 4L]][rows], "S3 keratinocyte FDR"),
                    vs_fibroblasts = lai_number(raw[[f]][rows], "S3 fibroblast logFC"),
                    q_F = lai_number(raw[[f + 4L]][rows], "S3 fibroblast FDR"),
                    stringsAsFactors = FALSE)
    d <- d[!is.na(d$Gene), , drop = FALSE]
  }
  rownames(d) <- NULL
  message("Lai S", number, " | ", basename(path), " | ", nrow(d), " data rows")
  d
}

# Locate one CSV without requiring copies of existing analysis results.
# An explicit AFX_FIGURE_DATA directory takes priority when it contains the file.
find_csv <- function(file, folder = "GSE85671") {
  bundled <- file.path(input_dir, folder, file)
  custom_data <- nzchar(Sys.getenv("AFX_FIGURE_DATA"))
  if (custom_data && file.exists(bundled)) return(bundled)
  
  if (folder == "GSE85671") {
    # Use the two known analysis paths first.
    if (file == "GSE85671_AFX_vs_Normal_DE_genes.csv") {
      preferred <- file.path(root, "analyses", "02-de-analysis", "results", file)
      if (file.exists(preferred)) return(preferred)
    }
    if (file == "ALL_fgsea_merged_results.csv") {
      preferred <- file.path(root, "analyses", "03-fgsea", "results", file)
      if (file.exists(preferred)) return(preferred)
    }
    
    # Locate the remaining original results by exact filename. This also
    # handles differently numbered TF and immune-deconvolution folders.
    analysis_dirs <- list.dirs(file.path(root, "analyses"),
                               full.names = TRUE, recursive = FALSE)
    analysis_dirs <- analysis_dirs[basename(analysis_dirs) != "manuscript-figures"]
    result_dirs <- file.path(analysis_dirs, "results")
    result_dirs <- result_dirs[dir.exists(result_dirs)]
    candidates <- list.files(result_dirs, recursive = TRUE, full.names = TRUE)
    matches <- candidates[basename(candidates) == file]
    
    # Identical copies are interchangeable. Different versions need a choice.
    if (length(matches) > 1L) {
      if (length(unique(unname(tools::md5sum(matches)))) != 1L) {
        stop("Multiple different versions of ", file, " found:\n",
             paste(matches, collapse = "\n"),
             "\nPlace the intended file in an AFX_FIGURE_DATA directory.",
             call. = FALSE)
      }
    }
    if (length(matches)) return(matches[1])
  }
  
  # The supplied manuscript CSVs are the fallback when no upstream file exists.
  if (file.exists(bundled)) return(bundled)
  
  stop("Missing input: ", file,
       "\nChecked ", bundled,
       if (folder == "GSE85671") "\nand the results folders under analyses/.",
       "\nUse the supplied manuscript input CSV or restore the original result.",
       call. = FALSE)
}

# Read the original Ak et al. supplementary workbooks.
# Table S3 is patient-level known/likely gene alterations.
# Table S6 lists profiled specimens, including unsuccessful assays.
ak_workbook <- function(number) {
  stopifnot(length(number) == 1L, number %in% c(3L, 6L))
  directory <- Sys.getenv("AFX_AK_SUPP_DIR",
                          unset = file.path(input_dir, "Ak_et_al_2021_supplementary_data"))
  filename <- switch(as.character(number),
                     "3" = "Supplemental_Table_S3_Analysis_known_and_likely_genes.xlsx",
                     "6" = "Supplemental_Table_S6_F1CDx_TMB_MSI.xlsx")
  path <- file.path(directory, filename)
  if (file.exists(path)) return(path)
  
  # A browser download may append a number in parentheses to the filename.
  # Accept that copy if it is the only matching workbook.
  workbooks <- list.files(directory, pattern = "\\.xlsx$", full.names = TRUE,
                          ignore.case = TRUE)
  original <- sub(" *\\([0-9]+\\)(?=\\.xlsx$)", "",
                  basename(workbooks), perl = TRUE)
  matches <- workbooks[tolower(original) == tolower(filename)]
  if (length(matches) > 1L) {
    stop("Multiple Ak workbooks match ", filename, ":\n",
         paste(matches, collapse = "\n"), call. = FALSE)
  }
  if (length(matches) == 1L) return(matches[1])
  path
}

read_ak <- function(number, path = ak_workbook(number)) {
  if (!file.exists(path)) stop("Missing Ak workbook: ", path, call. = FALSE)
  if (!requireNamespace("readxl", quietly = TRUE)) {
    stop("Install readxl with install.packages('readxl').", call. = FALSE)
  }
  
  # Use the published sheet names. Allow an equivalent single-sheet workbook.
  expected <- if (number == 3L) "Tabelle1" else "Sheet1"
  sheets <- readxl::excel_sheets(path)
  sheet <- if (expected %in% sheets) expected else if (length(sheets) == 1L) sheets[1] else {
    stop("Cannot identify the data sheet in ", basename(path), call. = FALSE)
  }
  d <- as.data.frame(readxl::read_excel(path, sheet = sheet, .name_repair = "minimal"),
                     stringsAsFactors = FALSE)
  
  # Match the original CSV extracts exactly so existing plotting code still works.
  columns <- if (number == 3L) {
    c("Group1", "Group2", "Gene", "n1", "n2", "freq1", "freq2",
      "diff", "Fisher-test-p-value", "FDR")
  } else {
    c("Study ID", "MTP Status", "Disease", "TMB (Mut/Mb)", "MS-Status")
  }
  missing <- setdiff(columns, names(d))
  if (length(missing)) {
    stop("Missing columns in ", basename(path), ": ",
         paste(missing, collapse = ", "), call. = FALSE)
  }
  d <- d[, columns, drop = FALSE]
  message("Ak S", number, " | ", normalizePath(path, winslash = "/"),
          " | ", nrow(d), " data rows")
  d
}

read_data <- function(file, folder = "GSE85671") {
  filename <- basename(file)
  extension <- tolower(tools::file_ext(filename))
  direct_path <- file.path(input_dir, folder, file)
  
  # Accept both legacy manuscript names and the published Excel filenames.
  # Removing a download suffix is for matching only; the file is not renamed.
  original <- sub(" *\\([0-9]+\\)(?=\\.xlsx$)", "",
                  filename, perl = TRUE, ignore.case = TRUE)
  names_S3 <- c("ak_s3.csv", "supplemental_table_s3_analysis_known_and_likely_genes.xlsx")
  names_S6 <- c("ak_s6.csv", "supplemental_table_s6_f1cdx_tmb_msi.xlsx")
  number <- if (tolower(original) %in% names_S3) 3L else if (
    tolower(original) %in% names_S6) 6L else NA_integer_
  
  if (!is.na(number)) {
    # If the caller supplies an existing workbook, read that exact file.
    if (extension == "xlsx" && file.exists(direct_path)) {
      return(read_ak(number, direct_path))
    }
    # Otherwise find the original workbook in the Ak supplementary folder.
    workbook <- ak_workbook(number)
    if (file.exists(workbook)) return(read_ak(number, workbook))
    
    # Retain support for the older manuscript CSV inputs.
    csv <- file.path(input_dir, "Ak", paste0("Ak_S", number, ".csv"))
    if (file.exists(csv)) {
      message("Reading ", normalizePath(csv, winslash = "/"))
      return(read.csv(csv, stringsAsFactors = FALSE, check.names = FALSE,
                      na.strings = c("", "NA"), fileEncoding = "UTF-8"))
    }
    stop("Missing Ak input. Checked:\n", direct_path, "\n", workbook,
         "\n", csv, call. = FALSE)
  }
  
  # Use readxl for other Excel inputs and preserve the original column names.
  if (extension %in% c("xlsx", "xls")) {
    if (!file.exists(direct_path)) stop("Missing Excel input: ", direct_path, call. = FALSE)
    if (!requireNamespace("readxl", quietly = TRUE)) {
      stop("Install readxl with install.packages('readxl').", call. = FALSE)
    }
    message("Reading ", normalizePath(direct_path, winslash = "/"))
    return(as.data.frame(readxl::read_excel(direct_path, .name_repair = "minimal"),
                         stringsAsFactors = FALSE))
  }
  
  # Remaining inputs are CSVs resolved from the existing analysis results.
  path <- find_csv(file, folder)
  message("Reading ", normalizePath(path, winslash = "/"))
  read.csv(path, stringsAsFactors = FALSE, check.names = FALSE,
           na.strings = c("", "NA"), fileEncoding = "UTF-8")
}

# Select in the requested order. Fail on ambiguous IDs instead of joining extra rows.
select_rows <- function(d, field, ids) {
  if (!field %in% names(d)) stop("Missing column ", field)
  values <- as.character(d[[field]])
  if (anyDuplicated(values[values %in% ids])) stop("Duplicate key in ", field)
  where <- match(ids, values)
  if (anyNA(where)) stop("Missing ", field, " values ", paste(ids[is.na(where)], collapse = ", "))
  d[where, , drop = FALSE]
}
# All expression panels use the same resolver and paired contrast.
expression_table <- function() {
  read_data("GSE85671_AFX_vs_Normal_DE_genes.csv")
}
gene_table <- function(genes) select_rows(expression_table(), "Gene", genes)

# Normal approximation for a two-sided 95% Wald interval.
intervals <- function(d) {
  stopifnot(all(is.finite(d$lfcSE)), all(is.finite(d$log2FoldChange)))
  transform(d, lower = log2FoldChange - 1.96 * lfcSE,
            upper = log2FoldChange + 1.96 * lfcSE)
}

# Fixed manuscript order for genes, regulators and matched samples.
loci <- c("CDKN2A", "MTAP", "RB1", "MRPS31", "MTRF1")
regulators <- c("E2F1", "PPARA", "PPARG", "ZEB2", "TWIST1", "SMAD3", "HIF1A", "STAT1", "RELA")
patients <- sprintf("P%02d", 1:8)
tumors <- paste0("AFX", 1:8)

# Match each regulator to the same patient in the two conditions.
paired_activity <- function() {
  activity <- read_data("CollecTRI_sample_activity_long.csv")
  extract_scores <- function(condition) {
    x <- activity[activity$condition == condition, ]
    x$key <- paste(x$source, x$patient_id)
    keys <- as.vector(outer(regulators, patients, paste))
    scores <- select_rows(x, "key", keys)$score
    matrix(scores, nrow = length(regulators), dimnames = list(regulators, patients))
  }
  delta <- extract_scores("AFX") - extract_scores("Normal")
  stopifnot(all(is.finite(delta)))
  data.frame(source = regulators, delta, row.names = NULL)
}

# Contrast-level ULM. For each regulator, fit Wald ~ intercept + signed weight.
# Unlisted edges carry weight zero. Sums over nonzero edges avoid a dense matrix.
regulon_sensitivity <- function() {
  de <- expression_table()
  de <- de[is.finite(de$stat), ]
  net <- read_data("CollecTRI_network_used.csv")
  reference <- read_data("CollecTRI_Wald_ULM_ALL.csv")
  pathways <- read_data("ALL_fgsea_merged_results.csv")
  sets <- select_rows(pathways, "pathway", c("Extracellular Matrix", "OXPHOS",
                                             "HIF: Selected HIF Target"))
  # Exclude the genes driving each enrichment from both targets and background.
  leading <- strsplit(sets$leadingEdge, ";[[:space:]]*")
  drops <- list(full = character(), no_matrix = unique(leading[[1]]),
                no_three = unique(unlist(leading)))
  stopifnot(!anyDuplicated(de$Gene), !anyDuplicated(net[c("source", "target")]))
  net <- net[net$source %in% reference$source & net$target %in% de$Gene, ]
  fit_one <- function(exclude) {
    keep <- !de$Gene %in% exclude
    y <- setNames(de$stat[keep], de$Gene[keep])
    y <- y - mean(y)
    n <- length(y)
    edges <- net[!net$target %in% exclude, ]
    # sx, sxx and sxy are the sums of weights, squared weights and
    # weight times centered Wald statistic, grouped by transcription factor.
    sums <- rowsum(cbind(targets = rep(1, nrow(edges)), sx = edges$mor,
                         sxx = edges$mor^2, sxy = edges$mor * y[edges$target]), edges$source)
    sums <- sums[sums[, "targets"] >= 10, , drop = FALSE]
    # Convert the correlation to a slope t statistic with n - 2 degrees of freedom.
    r <- sums[, "sxy"] / sqrt((sums[, "sxx"] - sums[, "sx"]^2 / n) * sum(y^2))
    score <- r * sqrt((n - 2) / (1 - r^2))
    p <- 2 * pt(-abs(score), df = n - 2)
    data.frame(source = rownames(sums), score = score, targets = sums[, "targets"],
               p = p, q = p.adjust(p, method = "BH"), row.names = NULL)
  }
  fits <- lapply(drops, fit_one)
  # Require the complete model to agree with the original CollecTRI export.
  baseline <- select_rows(fits$full, "source", reference$source)
  if (max(abs(baseline$score - reference$score)) > 1e-6 ||
      max(abs(baseline$q - reference$padj)) > 1e-6) {
    stop("Full model differs from the supplied CollecTRI reference. Check the network and Wald table.")
  }
  result <- data.frame(source = regulators)
  for (key in names(fits)) {
    z <- select_rows(fits[[key]], "source", regulators)
    for (field in c("score", "q", "targets")) result[[paste(key, field, sep = "_")]] <- z[[field]]
    result[[paste0(key, "_excluded")]] <- length(drops[[key]])
    result[[paste0(key, "_tested")]] <- nrow(fits[[key]])
  }
  result
}
