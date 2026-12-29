# Sensitivity to gene exclusion. Source this script to update its PDF and CSV.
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
  P <- panel_paths("3", "Fig3B")

  # 1. Prepare the data
  # Refit the signed regulon models and verify the full model against CollecTRI results.
  d <- regulon_sensitivity()
  save_data(d, P)

  # 2. Draw the panel
  # The last two columns exclude leading-edge genes from ECM alone or all three sets.
  # Regulators represent inferred TF activities, so their labels stay upright.
  p <- heatmap_plot(
    d, row_id = "source", columns = c("full_score", "no_matrix_score", "no_three_score"),
    labels = c("Full", "Minus ECM", "Minus all three"),
    title = "Sensitivity to gene exclusion", x_title = "Wald-based regulon score",
    limit = 8.2, digits = 2,
    caption = "The three gene sets are ECM, OXPHOS and selected HIF targets."
  )

  # 3. Save the PDF. Width and height are in inches.
  save_panel(p, w = 6, h = 4.6)
})
