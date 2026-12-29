# Nuclear respiratory subunits. Source this script to update its PDF and CSV.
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
  P <- panel_paths("2", "Fig2C")

  # 1. Prepare the data
  # Keep nuclear respiratory subunits with finite Wald statistics. Preserve raw effects.
  subunits <- read_data("nuclear_OXPHOS_subunits.csv", "genesets")
  de <- expression_table()
  subunits <- subunits[subunits$Gene %in% de$Gene[is.finite(de$stat)], ]
  d <- cbind(subunits["complex"], select_rows(de, "Gene", subunits$Gene))
  # Limit the displayed coordinate only. The CSV includes both values.
  d$plotted_value <- pmax(-3.55, d$log2FoldChange)
  save_data(d, P)

  # 2. Draw the panel
  # Report the number with a negative estimate, irrespective of statistical significance.
  d$complex <- factor(d$complex, levels = c("V", "IV", "III", "II", "I"))
  d$colour <- effect_colour(d$log2FoldChange, d$padj)
  counts <- as.data.frame(table(d$complex), responseName = "total")
  names(counts)[1] <- "complex"
  counts$lower <- as.integer(table(d$complex[d$log2FoldChange < 0]))
  counts$label <- sprintf("%d/%d lower", counts$lower, counts$total)

  # Compress only the far left tail. Identify each clipped point by its true value.
  out <- d[d$plotted_value != d$log2FoldChange, ]
  note <- if (nrow(out)) {
    gene_value_caption(out$Gene, out$log2FoldChange)
  }
  # Seed the vertical jitter so points stay in place on repeated runs.
  p <- ggplot(d, aes(x = plotted_value, y = complex)) +
    geom_vline(xintercept = 0, colour = grey, linewidth = 0.4) +
    geom_point(aes(colour = colour), size = 2.1, alpha = 0.88,
               position = position_jitter(width = 0, height = 0.20, seed = 42)) +
    geom_text(data = counts, aes(x = 1.85, label = label), hjust = 1, size = 3.3, colour = ink) +
    scale_colour_identity() +
    scale_x_continuous(breaks = -3:0,
                       expand = expansion(mult = c(0.04, 0.02))) +
    labs(title = "Nuclear respiratory subunits", x = fold_axis, y = "Complex",
         caption = note) +
    theme_afx()

  # 3. Save the PDF. Width and height are in inches.
  save_panel(p, w = 6, h = 4.6)
})
