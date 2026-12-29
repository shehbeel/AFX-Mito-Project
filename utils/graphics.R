# Change the palette and text settings here to update every panel.
ink <- "#172C42"
blue <- "#315A9A"
red <- "#B9363E"
grey <- "#8391A1"
teal <- "#137B76"
rule <- "#DFE6EB"
fdr_cutoff <- 0.05

# Use the built-in PDF font and plotmath for subscripts on all platforms.
fold_axis <- expression(log[2]~"fold change")
theme_afx <- function() {
  theme_minimal(base_family = "Helvetica", base_size = 11) +
    theme(
      text = element_text(colour = ink),
      axis.text = element_text(colour = ink, size = 10),
      axis.title = element_text(size = 11),
      axis.title.x = element_text(margin = margin(t = 7)),
      axis.title.y = element_text(margin = margin(r = 7)),
      panel.grid.minor = element_blank(),
      panel.grid.major.y = element_blank(),
      panel.grid.major.x = element_line(colour = rule, linewidth = 0.35),
      plot.title.position = "plot",
      plot.title = element_text(size = 13, face = "bold", margin = margin(b = 11)),
      plot.caption = element_text(size = 9, hjust = 0, margin = margin(t = 8)),
      plot.caption.position = "plot",
      legend.position = "bottom",
      plot.margin = margin(12, 16, 12, 12)
    )
}

# Italicize labels on the displayed gene axis only. The same function works
# for flipped bar charts because axis refers to the displayed plot axis.
# All other text inherits the normal (nonitalic) style from theme_afx().
gene_axis <- function(axis = c("y", "x")) {
  axis <- match.arg(axis)
  if (axis == "y") {
    theme(axis.text.y = element_text(face = "italic"))
  } else {
    theme(axis.text.x = element_text(face = "italic"))
  }
}

# Return a mixed-style plotmath caption: gene symbols in italics, values and
# explanatory text in upright type. Quoted symbols preserve hyphens, digits,
# and any other characters without treating them as mathematical operators.
gene_value_caption <- function(genes, values, suffix = " shown at the left edge.") {
  stopifnot(length(genes) == length(values), length(genes) > 0L)
  parts <- list(quote(paste))
  for (i in seq_along(genes)) {
    if (i > 1L) parts <- c(parts, list(", "))
    symbol <- as.character(genes[i])
    value <- sprintf(" (%.2f)", values[i])
    parts <- c(parts, list(bquote(italic(.(symbol))), value))
  }
  as.expression(as.call(c(parts, list(suffix))))
}

# Discrete y axes run upward. Reverse their levels to show the first row on top.
top_first <- function(x) factor(x, levels = rev(unique(as.character(x))))

# Color significant results by direction. Grey includes missing adjusted P values.
effect_colour <- function(effect, q) {
  ifelse(is.na(q) | q >= fdr_cutoff, grey, ifelse(effect < 0, blue, red))
}

# Intervals are precomputed from the coefficients and standard errors in data.R.
# Color describes the direction of the coefficient on these two forest plots.
forest_plot <- function(d, title) {
  d$Gene <- top_first(d$Gene)
  d$colour <- ifelse(d$log2FoldChange < 0, blue, red)
  ggplot(d, aes(x = log2FoldChange, y = Gene, colour = colour)) +
    geom_vline(xintercept = 0, colour = grey, linewidth = 0.4) +
    geom_errorbar(aes(xmin = lower, xmax = upper), orientation = "y",
                  width = 0.20, linewidth = 0.65) +
    geom_point(size = 2.6) +
    scale_colour_identity() +
    labs(title = title, x = expression(log[2]~"fold change (95% CI)"), y = NULL) +
    theme_afx() + gene_axis("y")
}

# Convert selected numeric columns to one row per tile, preserving sample order.
# Printed values use the original data. Only the color is capped at +/- limit.
heatmap_plot <- function(d, row_id, columns, labels, title, x_title, limit, digits,
                         caption = NULL, text_size = 3.4, italic_genes = FALSE) {
  values <- as.matrix(d[, columns, drop = FALSE])
  stopifnot(is.numeric(values), length(labels) == ncol(values), limit > 0)
  tiles <- data.frame(
    row = top_first(rep(d[[row_id]], times = ncol(values))),
    column = factor(rep(labels, each = nrow(d)), levels = labels),
    value = as.vector(values)
  )
  tiles$fill <- pmax(-limit, pmin(limit, tiles$value))
  tiles$label <- ifelse(is.na(tiles$value), ".", sprintf("%.*f", digits, tiles$value))
  tiles$ink <- ifelse(abs(tiles$fill) > 0.62 * limit & !is.na(tiles$fill), "white", ink)

  p <- ggplot(tiles, aes(x = column, y = row)) +
    geom_tile(aes(fill = fill), colour = "white", linewidth = 0.65) +
    geom_text(aes(label = label, colour = ink), family = "Helvetica", size = text_size) +
    scale_fill_gradient2(low = blue, mid = "#FAFBFC", high = red, midpoint = 0,
                         limits = c(-limit, limit), na.value = "#F1F4F7", guide = "none") +
    scale_colour_identity() +
    scale_x_discrete(expand = c(0, 0)) +
    scale_y_discrete(expand = c(0, 0)) +
    labs(title = title, x = x_title, y = NULL, caption = caption) +
    theme_afx() + theme(panel.grid = element_blank())

  # Opt in only for gene-expression or genomic alteration heatmaps.
  # TF activity heatmaps keep the regulator symbols upright.
  if (italic_genes) p <- p + gene_axis("y")
  p
}

# Each row connects two group medians or two measurements from one patient.
paired_plot <- function(labels, normal, tumor, title, x_title) {
  pairs <- data.frame(label = top_first(labels), skin = normal, tumor = tumor)
  ggplot(pairs, aes(y = label)) +
    geom_segment(aes(x = skin, xend = tumor, yend = label), colour = rule, linewidth = 1.4) +
    geom_point(aes(x = skin, colour = "Skin"), size = 2.9) +
    geom_point(aes(x = tumor, colour = "AFX"), size = 2.9) +
    scale_colour_manual(NULL, values = c(Skin = blue, AFX = red), breaks = c("Skin", "AFX")) +
    labs(title = title, x = x_title, y = NULL) +
    theme_afx() + theme(panel.grid = element_blank())
}
