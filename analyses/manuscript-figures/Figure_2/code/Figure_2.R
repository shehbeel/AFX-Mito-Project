# Assemble Figure 2 and save the full page as a vector PDF.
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
  P <- panel_paths("2", "Figure_2")

  # Rebuild the individual panels from the inputs, in reading order.
  panels <- load_panels(P, c("Fig2A", "Fig2B", "Fig2C", "Fig2D"))

  # Arrange two panels per row. Adjust the PDF dimensions below in inches.
  figure <- patchwork::wrap_plots(panels, ncol = 2, heights = c(1.5, 1))
  # Add capital panel labels to the combined figure (never to standalone PDFs).
  figure <- label_figure(figure)
  save_panel(figure, w = 11.6, h = 9.6)
})
