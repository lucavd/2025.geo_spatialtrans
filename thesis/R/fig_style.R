# fig_style.R — figure style of the thesis. Look taken from Pierangela's scCIK manuscript figure
# (ink-blue text and lines, thin 0.25 axes, light panel
# borders, filled points with a thin ink outline, Arial; facet bars in a light blue per tissue),
# with sizes inside the Nature Portfolio
# figure specifications (research-figure-guide.nature.com, read 2026-12-09): width 89 mm (single
# column) or 183 mm (double column), height at most 170 mm; Arial or Helvetica; text 5–7 pt;
# panel labels 8 pt bold, upright, lowercase; vector PDF with embedded fonts, RGB; colour-blind-safe
# palette (Okabe–Ito, Wong 2011, Nat Methods 8:441), no red/green pairs. Nature gives no line width.
# Colours: pastel fills (Okabe–Ito mixed with white) with the full colour for lines and error bars.
# Needs ggplot2 loaded before sourcing.

fig_font <- "Arial"                    # on the server fontconfig maps it to Liberation Sans (same metrics)
fig_width <- c(single = 89, double = 183)
fig_max_height <- 170
fs_s <- 6; fs_m <- 7; fs_tag <- 8      # dense labels / other text / panel letters (pt)
ink <- "#1f2a44"; gray <- "#8a929b"; light <- "#e6e9ed"   # as in the scCIK figures

okabe_ito <- c(orange = "#E69F00", sky = "#56B4E9", green = "#009E73", yellow = "#F0E442",
               blue = "#0072B2", vermillion = "#D55E00", purple = "#CC79A7", grey = "#999999")

# Tissues: fixed names and facet-bar colours (light blues, one per tissue), the same in every figure
tissues <- c("colon", "lymphoid", "brain")
tissue_lab <- c(colon = "Colon", lymphoid = "Lymph node", brain = "Brain")
tissue_col <- c(colon = "#8CC4E8", lymphoid = "#A3B5EC", brain = "#7FCBDC")

# Pastel version of a colour: mix with white (amount = share of white)
pastel <- function(col, amount = 0.3) {
  m <- grDevices::col2rgb(col)
  setNames(grDevices::rgb(t(m + (255 - m) * amount), maxColorValue = 255), names(col))
}

theme_fig <- function() {
  theme_classic(base_size = fs_m, base_family = fig_font) +
    theme(text = element_text(colour = ink),
          axis.text = element_text(colour = ink, size = fs_s),
          axis.title = element_text(colour = ink, size = fs_m),
          axis.line = element_line(colour = ink, linewidth = 0.25),
          axis.ticks = element_line(colour = ink, linewidth = 0.25),
          axis.ticks.length = unit(0.8, "mm"),
          strip.background = element_rect(fill = "grey80", colour = NA),   # recoloured per tissue
          strip.text = element_text(colour = ink, face = "bold", size = fs_m,
                                    margin = margin(0.6, 0, 0.6, 0, "mm")),
          plot.tag = element_text(size = fs_tag, face = "bold", family = fig_font, colour = "black"),
          plot.tag.position = "topleft",
          panel.border = element_rect(colour = light, fill = NA, linewidth = 0.3),
          panel.spacing = unit(1.5, "mm"),
          plot.title = element_text(face = "bold", size = fs_m, colour = ink, margin = margin(0, 0, 1, 0, "mm")),
          legend.title = element_blank(),
          legend.text = element_text(size = fs_s, colour = ink),
          legend.key.size = unit(3, "mm"),
          legend.position = "top",
          legend.margin = margin(0, 0, 0, 0),
          plot.margin = margin(1, 1, 1, 1, "mm"),
          plot.background = element_rect(fill = "white", colour = NA),
          panel.background = element_rect(fill = "white", colour = NA))
}

# One row of a figure: one plot per tissue (named list, in tissue order), side by side, each with
# its own facet-bar colour; same y range in all; y axis labels only on the first; panel letter
# (8 pt bold lowercase) on the first.
tissue_row <- function(plots, tag, ylim, widths = rep(1, length(plots))) {
  for (i in seq_along(plots)) {
    p <- plots[[i]] + coord_cartesian(ylim = ylim) +
      theme(strip.background = element_rect(fill = tissue_col[[names(plots)[i]]], colour = NA))
    if (i == 1) p <- p + labs(tag = tag)
    else p <- p + theme(axis.title.y = element_blank(), axis.text.y = element_blank(),
                        axis.ticks.y = element_blank())
    plots[[i]] <- p
  }
  wrap_plots(plots, nrow = 1, widths = widths)
}

# Rows stacked, one shared legend on top
stack_rows <- function(...) {
  wrap_plots(list(...), ncol = 1) + plot_layout(guides = "collect") & theme(legend.position = "top")
}

# Display names of the cell types (plots/source_data/cell_type_labels.csv: original and display
# name of every type, also when unchanged); types not in the table keep their name
type_label <- function(tissue, cell_type, file = "plots/source_data/cell_type_labels.csv") {
  lab <- read.csv(file)
  k <- match(paste(tissue, cell_type), paste(lab$tissue, lab$cell_type))
  ifelse(is.na(k), cell_type, lab$label[k])
}

save_fig <- function(p, file, height, width = fig_width[["double"]]) {
  stopifnot("Height above the Nature maximum (170 mm)" = height <= fig_max_height)
  ggsave(file, p, width = width, height = height, units = "mm", device = grDevices::cairo_pdf,
         bg = "white")
  png_file <- sub("\\.pdf$", ".png", file)           # preview only (Nature takes the vector PDF)
  ggsave(png_file, p, width = width, height = height, units = "mm", dpi = 300, type = "cairo",
         bg = "white")
  cat("Written:", file, "and", basename(png_file), sprintf("(%g x %g mm)", width, height), "\n")
}
