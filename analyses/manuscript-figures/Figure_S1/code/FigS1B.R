# Mutation burden in AFX. Source this script to update its PDF and CSV.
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
  P <- panel_paths("S1", "FigS1B")

  # 1. Prepare the data
  # Select completed AFX specimens in Ak S6, verify one per patient and rank by TMB.
  d <- read_data("Ak_S6.csv", "Ak")
  keep <- d[["MTP Status"]] == "Completed" & d$Disease == "Skin atypical fibroxanthoma"
  z <- d[keep, ]
  z <- z[order(z[["TMB (Mut/Mb)"]], z[["Study ID"]]), ]
  stopifnot(nrow(z) == 10, !anyDuplicated(sub("_[0-9]+$", "", z[["Study ID"]])))
  d <- data.frame(specimen = z[["Study ID"]], rank = seq_len(nrow(z)), TMB = z[["TMB (Mut/Mb)"]])
  stopifnot(all(is.finite(d$TMB)), all(d$TMB >= 0))
  save_data(d, P)

  # 2. Draw the panel
  # Use the observed median so the reference line and its label always agree.
  mid <- median(d$TMB)
  p <- ggplot(d, aes(x = TMB, y = rank)) +
    geom_vline(xintercept = mid, colour = grey, linetype = "dashed") +
    geom_point(size = 3.2, colour = teal) +
    annotate("text", x = mid + 2, y = 2, label = sprintf("Median %.2f", mid),
             hjust = 0, size = 3.6, colour = ink) +
    scale_y_continuous(breaks = d$rank) +
    scale_x_continuous(limits = c(0, max(100, d$TMB))) +
    labs(title = "Mutation burden in AFX", x = "Mutations per megabase", y = "Patient rank") +
    theme_afx()

  # 3. Save the PDF. Width and height are in inches.
  save_panel(p, w = 6, h = 4.6)
})
