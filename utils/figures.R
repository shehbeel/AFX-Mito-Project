# Shared setup for all manuscript panels. Each script supplies the project root.
# Paths are absolute after setup, so running a script never changes getwd().
if (!requireNamespace("ggplot2", quietly = TRUE) ||
    packageVersion("ggplot2") < "3.4.0") {
  stop("Install ggplot2 >= 3.4.0 with install.packages('ggplot2').")
}
suppressPackageStartupMessages(library(ggplot2))
source(file.path(root, "utils", "data.R"), local = TRUE, encoding = "UTF-8")
source(file.path(root, "utils", "graphics.R"), local = TRUE, encoding = "UTF-8")

# A panel and its assembled figure share a plots directory and a results directory.
panel_paths <- function(figure, id) {
  folder <- file.path(root, "analyses", "manuscript-figures", paste0("Figure_", figure))
  paths <- list(id = id, code = file.path(folder, "code"),
                plots = file.path(folder, "plots"), results = file.path(folder, "results"))
  for (path in c(paths$plots, paths$results)) {
    dir.create(path, recursive = TRUE, showWarnings = FALSE)
    if (!dir.exists(path)) stop("Unable to create ", path)
  }
  paths
}

# Preserve the data in manuscript order before applying display-only formatting.
save_data <- function(data, P) {
  stopifnot(is.data.frame(data), nrow(data) > 0L)
  path <- file.path(P$results, paste0(P$id, "_data.csv"))
  write.csv(data, path, row.names = FALSE, na = "", fileEncoding = "UTF-8")
}

# P is the local panel_paths() result. Returning the plot lets the figure
# scripts assemble the same objects that were used for individual PDFs.
save_panel <- function(p, w = 8, h = 5, name = P$id) {
  path <- file.path(P$plots, paste0(name, ".pdf"))
  ggplot2::ggsave(filename = path, plot = p, width = w, height = h,
                  units = "in", device = grDevices::pdf, limitsize = FALSE,
                  family = "Helvetica", useDingbats = FALSE, bg = "white")
  message("Saved ", path)
  invisible(p)
}

# Read each script once. Its last expression returns the saved ggplot.
load_panels <- function(P, ids) {
  if (!requireNamespace("patchwork", quietly = TRUE)) {
    stop("Install patchwork to assemble full figures: install.packages('patchwork')")
  }
  lapply(ids, function(id) {
    path <- file.path(P$code, paste0(id, ".R"))
    source(path, local = TRUE, encoding = "UTF-8")$value
  })
}

# Label the assembled figure only. Standalone panel PDFs are unchanged.
# patchwork assigns uppercase letters in the same order as load_panels().
label_figure <- function(figure) {
  figure + patchwork::plot_annotation(tag_levels = "A") &
    ggplot2::theme(
      plot.tag = ggplot2::element_text(
        family = "Helvetica", face = "bold", size = 16, colour = ink
      ),
      plot.tag.position = "topleft"
    )
}
