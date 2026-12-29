# Panel alterations by patient. Source this script to update its PDF and CSV.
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
  P <- panel_paths("S1", "FigS1A")

  # 1. Prepare the data
  # Use the Ak S3 patient denominators of 10 AFX and 13 PDS for each gene.
  d <- select_rows(read_data("Supplemental_Table_S3_Analysis_known_and_likely_genes.xlsx", "Ak_et_al_2021_supplementary_data"), "Gene", c("TP53", "CDKN2A", "TERT", "NOTCH1", "RB1"))
  d <- data.frame(Gene = d$Gene, AFX = d$n1, PDS = d$n2, AFX_total = 10, PDS_total = 13,
                  AFX_pct = 100 * d$n1 / 10, PDS_pct = 100 * d$n2 / 13, FDR = d$FDR)
  save_data(d, P)

  # 2. Draw the panel
  # Keep both percentages and patient counts visible for these small cohorts.
  bars <- rbind(
    data.frame(Gene = d$Gene, cohort = "AFX", pct = d$AFX_pct, n = d$AFX, total = d$AFX_total),
    data.frame(Gene = d$Gene, cohort = "PDS", pct = d$PDS_pct, n = d$PDS, total = d$PDS_total)
  )
  bars$Gene <- top_first(bars$Gene)
  bars$cohort <- factor(bars$cohort, levels = c("PDS", "AFX"))
  dodge <- position_dodge(width = 0.8)
  p <- ggplot(bars, aes(x = Gene, y = pct, fill = cohort)) +
    geom_col(position = dodge, width = 0.70) +
    geom_text(aes(label = paste0(n, "/", total)), position = dodge,
              colour = ink, hjust = -0.15, size = 3.2) +
    scale_fill_manual(NULL, values = c(AFX = teal, PDS = grey), breaks = c("AFX", "PDS")) +
    scale_y_continuous(breaks = seq(0, 100, 25), limits = c(0, 120), expand = c(0, 0)) +
    coord_flip() +
    labs(title = "Panel alterations by patient", x = NULL, y = "Patients (%)") +
    theme_afx() + gene_axis("y")  # The displayed y axis contains gene symbols.

  # 3. Save the PDF. Width and height are in inches.
  save_panel(p, w = 6, h = 5)
})
