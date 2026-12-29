# Inferred activity change within each tumor-skin pair. Source this script to update its PDF and CSV.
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
  P <- panel_paths("3", "Fig3A")

  # 1. Prepare the data
  # Subtract each patient's skin activity score from the matched AFX score for each TF.
  d <- paired_activity()
  save_data(d, P)

  # 2. Draw the panel
  # Show signed score differences. The same color scale applies across all patients.
  # Regulators represent inferred TF activities, so their labels stay upright.
  p <- heatmap_plot(
    d, row_id = "source", columns = patients, labels = patients,
    title = "Inferred transcription factor activity within each tumor-skin pair",
    x_title = "Patient", limit = 21.3, digits = 1,
    caption = "Values show the AFX score minus the matched skin score."
  )

  # 3. Save the PDF. Width and height are in inches.
  save_panel(p, w = 10, h = 4.8)
})
