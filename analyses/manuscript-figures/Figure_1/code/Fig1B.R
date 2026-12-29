# Reported copy-number losses. Source this script to update its PDF and CSV.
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
  P <- panel_paths("1", "Fig1B")

  # 1. Prepare the data
  # Read Lai S2 and retain the five genes in the order defined in utils/data.R.
  cn <- read_lai(2L)
  d <- select_rows(cn, "Gene", loci)[, c("Gene", tumors)]
  save_data(d, P)

  # 2. Draw the panel
  # Leave unlisted calls blank in the source data and display them as dots.
  p <- heatmap_plot(
    d, row_id = "Gene", columns = tumors, labels = as.character(seq_along(tumors)),
    title = "Reported copy-number losses", x_title = "Tumor number",
    limit = 1.75, digits = 2, text_size = 3.1, italic_genes = TRUE,
    caption = "Values show log2 copy ratios. Dots indicate unlisted calls."
  )

  # 3. Save the PDF. Width and height are in inches.
  save_panel(p, w = 6, h = 4.6)
})
