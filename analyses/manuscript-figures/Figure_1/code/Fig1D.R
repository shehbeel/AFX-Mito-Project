# Mitoribosomal gene ranking. Source this script to update its PDF and CSV.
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
  P <- panel_paths("1", "Fig1D")

  # 1. Prepare the data
  # Rank MRPS and MRPL genes by increasing Wald statistic. Break ties by gene name.
  d <- expression_table()
  d <- d[grepl("^MRP[SL][0-9]+$", d$Gene) & is.finite(d$stat), ]
  d <- d[order(d$stat, d$Gene), ]
  d$rank <- seq_len(nrow(d))
  save_data(d, P)

  # 2. Draw the panel
  # Rank 1 is the most negative statistic. Highlight MRPS31 at its observed rank.
  highlight <- select_rows(d, "Gene", "MRPS31")
  p <- ggplot(d, aes(x = stat, y = rank)) +
    geom_vline(xintercept = 0, colour = grey, linewidth = 0.4) +
    geom_point(colour = grey, size = 1.9) +
    geom_point(data = highlight, colour = blue, size = 3.1) +
    geom_text(data = highlight, aes(label = Gene), colour = blue, size = 3.5,
              hjust = 0, nudge_y = -7, fontface = "bold.italic") +
    scale_y_reverse(breaks = unique(c(1, 25, 50, nrow(d)))) +
    labs(title = "Mitoribosomal gene ranking", x = "Wald statistic", y = "Gene rank") +
    theme_afx()

  # 3. Save the PDF. Width and height are in inches.
  save_panel(p, w = 6, h = 4.6)
})
