# xCell scores in paired tissues. Source this script to update its PDF and CSV.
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
  P <- panel_paths("S1", "FigS1C")

  # 1. Prepare the data
  # Read the three selected xCell scores for the eight paired samples per condition.
  x <- read_data("AFX_xCell_paired_results.csv")
  d <- select_rows(x, "cell_type", c("Epithelial cells", "Fibroblasts", "ImmuneScore"))
  stopifnot(all(d$n_pairs == 8))
  save_data(d, P)

  # 2. Draw the panel
  # Each line connects two group medians. xCell enrichment scores are unitless.
  p <- paired_plot(d$cell_type, d$Normal_median, d$AFX_median,
                   title = "xCell scores in paired tissues", x_title = "Median enrichment score")

  # 3. Save the PDF. Width and height are in inches.
  save_panel(p, w = 6, h = 3.6)
})
