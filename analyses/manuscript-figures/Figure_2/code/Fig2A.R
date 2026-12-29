# Metabolic and stress pathways. Source this script to update its PDF and CSV.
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
  P <- panel_paths("2", "Fig2A")

  # 1. Prepare the data
  # Select prespecified pathways by full name and assign shorter display labels.
  keys <- c("Extracellular Matrix", "HIF: Selected HIF Target",
            "UPR MT/ER: Target-Gene: UPR ER", "Metabolism: Nucleotide Synthesis",
            "Metabolism: Glycolysis", "Mitophagy", "UPR MT/ER: Target-Gene: UPR MT",
            "OXPHOS: Complex II", "OXPHOS: MT-Ribosome Subunits: Small",
            "Metabolism: Fatty Acid Oxidation", "Metabolism: TCA Cycle", "OXPHOS",
            "Cyto-Ribosome: Subunits")
  d <- select_rows(read_data("ALL_fgsea_merged_results.csv"), "pathway", keys)
  d$label <- c("Extracellular matrix", "Selected HIF targets", "ER stress targets",
               "Nucleotide synthesis", "Glycolysis", "Mitophagy", "Mitochondrial UPR",
               "Complex II", "Small mitoribosome", "Fatty acid oxidation", "TCA cycle",
               "OXPHOS", "Cytosolic ribosome")
  d <- d[, c("pathway", "label", "NES", "size", "padj_global", "leadingEdge")]
  save_data(d, P)

  # 2. Draw the panel
  # Positive scores indicate enrichment in AFX. Use the global adjusted P value.
  d$label <- top_first(d$label)
  d$colour <- effect_colour(d$NES, d$padj_global)
  p <- ggplot(d, aes(x = NES, y = label, colour = colour)) +
    geom_vline(xintercept = 0, colour = grey, linewidth = 0.4) +
    geom_segment(aes(x = 0, xend = NES, yend = label), linewidth = 0.85) +
    geom_point(size = 3) +
    scale_colour_identity() +
    scale_x_continuous(breaks = -3:3) +
    labs(title = "Metabolic and stress pathways", x = "Normalized enrichment score",
         y = NULL, caption = "Grey indicates global FDR of 0.05 or higher.") +
    theme_afx()

  # 3. Save the PDF. Width and height are in inches.
  save_panel(p, w = 6, h = 5.6)
})
