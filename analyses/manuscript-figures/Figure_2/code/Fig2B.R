# Mitochondrial transcripts. Source this script to update its PDF and CSV.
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
  P <- panel_paths("2", "Fig2B")

  # 1. Prepare the data
  # Select 13 mitochondrial protein-coding transcripts and two mitochondrial rRNAs.
  genes <- c("MT-ND1", "MT-ND2", "MT-ND3", "MT-ND4", "MT-ND4L", "MT-ND5", "MT-ND6",
             "MT-CYB", "MT-CO1", "MT-CO2", "MT-CO3", "MT-ATP6", "MT-ATP8", "MT-RNR1", "MT-RNR2")
  d <- intervals(gene_table(genes))
  save_data(d, P)

  # 2. Draw the panel
  # Lines show the 95% Wald interval for each paired expression estimate.
  p <- forest_plot(d, "Mitochondrial transcripts")

  # 3. Save the PDF. Width and height are in inches.
  save_panel(p, w = 6, h = 5.6)
})
