# Selected comparator contrasts. Source this script to update its PDF and CSV.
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
  P <- panel_paths("3", "Fig3C")

  # 1. Prepare the data
  # Match the paired skin contrast and both published Lai S3 contrasts by gene name.
  genes <- c("ACADVL", "ETFA", "MTAP", "SOD3", "SOD2", "COL3A1", "COL6A1", "MMP2", "PLAUR")
  other <- select_rows(read_lai(3L), "Gene", genes)
  d <- cbind(gene_table(genes)[, c("Gene", "log2FoldChange", "padj")], other[, -1])
  save_data(d, P)

  # 2. Draw the panel
  # Show each comparator separately. The CSV retains the adjusted P values.
  p <- heatmap_plot(
    d, row_id = "Gene", columns = c("log2FoldChange", "vs_keratinocytes", "vs_fibroblasts"),
    labels = c("Skin", "Keratinocytes", "Fibroblasts"),
    title = "Selected comparator contrasts",
    x_title = expression(log[2]~"fold change vs. comparator"), limit = 5.25, digits = 2, italic_genes = TRUE
  )

  # 3. Save the PDF. Width and height are in inches.
  save_panel(p, w = 6, h = 4.6)
})
