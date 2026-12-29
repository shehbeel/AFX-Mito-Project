# Substitution spectrum. Source this script to update its PDF and CSV.
local({
  # Locate the project from the script path or the open RStudio project.
  frames <- unlist(lapply(sys.frames(), function(x) x$ofile), use.names = FALSE)
  cli <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  files <- gsub("~+~", " ", c(rev(frames), cli), fixed = TRUE)
  paths <- c(file.path(dirname(files[file.exists(files)]), "../../../.."),
             getwd(), Sys.getenv("AFX_ROOT"))
  root <- paths[file.exists(file.path(paths, "utils", "figures.R"))][1]
  if (is.na(root)) stop("Open AFX_Manuscript.Rproj or set AFX_ROOT to the project folder.")
  root <- normalizePath(root, winslash = "/")
  source(file.path(root, "utils", "figures.R"), local = TRUE, encoding = "UTF-8")
  P <- panel_paths("1", "Fig1A")

  # 1. Prepare the data
  # Count C>T and G>A calls together. The denominator is all SNVs in each tumor.
  d <- read_lai(1L)
  snv <- d[d$Variant_Type == "SNP", ]
  changes <- paste0(snv$Reference_Allele, ">", snv$Tumor_Seq_Allele2)
  counts <- table(factor(snv$Tumor_Sample_Barcode, levels = tumors),
                  factor(changes %in% c("C>T", "G>A"), levels = c(FALSE, TRUE)))
  stopifnot(sum(counts) == nrow(snv), all(rowSums(counts) > 0))
  d <- data.frame(tumor = tumors, total = rowSums(counts), CT_or_GA = counts[, 2],
                  fraction = counts[, 2] / rowSums(counts))
  save_data(d, P)

  # 2. Draw the panel
  # Draw a 100% background for each tumor, then overlay its observed fraction.
  d$tumor <- top_first(d$tumor)
  p <- ggplot(d, aes(y = tumor)) +
    geom_col(aes(x = 100), fill = rule, width = 0.74, orientation = "y") +
    geom_col(aes(x = 100 * fraction), fill = teal, width = 0.74, orientation = "y") +
    geom_text(aes(x = 100 * fraction, label = sprintf("%.1f%%", 100 * fraction)),
              colour = "white", hjust = 1.2, size = 3.4) +
    scale_x_continuous(breaks = seq(0, 100, 20), expand = expansion(mult = c(0, 0.04))) +
    labs(title = "Substitution spectrum", x = "C>T / G>A (% of SNVs)", y = NULL) +
    theme_afx()

  # 3. Save the PDF. Width and height are in inches.
  save_panel(p, w = 6, h = 4.6)
})
