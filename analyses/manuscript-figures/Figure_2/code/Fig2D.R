# Selected metabolic genes. Source this script to update its PDF and CSV.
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
  P <- panel_paths("2", "Fig2D")

  # 1. Prepare the data
  # Read the paired differential expression estimates in the specified gene order.
  d <- gene_table(c("PPARGC1A", "TFAM", "ACADM", "SLC2A1", "PDK1", "LDHA"))
  save_data(d, P)

  # 2. Draw the panel
  # A bar extends from zero to the observed log2 fold change.
  d$Gene <- top_first(d$Gene)
  d$colour <- effect_colour(d$log2FoldChange, d$padj)
  p <- ggplot(d, aes(x = log2FoldChange, y = Gene)) +
    geom_col(aes(fill = colour), width = 0.62, orientation = "y") +
    geom_vline(xintercept = 0, colour = grey, linewidth = 0.4) +
    scale_fill_identity() +
    labs(title = "Selected metabolic genes", x = fold_axis, y = NULL,
         caption = "Grey indicates FDR of 0.05 or higher.") +
    theme_afx() + gene_axis("y")  # The displayed y axis contains gene symbols.

  # 3. Save the PDF. Width and height are in inches.
  save_panel(p, w = 6, h = 4.6)
})
