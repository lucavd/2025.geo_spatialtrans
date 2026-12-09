# fig_style.R — figure style of the thesis. Look taken from Pierangela's scCIK manuscript figure
# (ink-blue text and lines, thin 0.25 axes, grey facet bars with white bold text, light panel
# borders, filled points with a thin ink outline, Arial), with sizes inside the Nature Portfolio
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

# Pastel version of a colour: mix with white (amount = share of white)
pastel <- function(col, amount = 0.45) {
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
          strip.background = element_rect(fill = "grey50", colour = NA),
          strip.text = element_text(colour = "white", face = "bold", size = fs_m,
                                    margin = margin(0.6, 0, 0.6, 0, "mm")),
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

# Panel letters a, b, c… (8 pt bold, lowercase, black) and one shared legend on top, for a patchwork
add_tags <- function(p) {
  p + plot_layout(guides = "collect") + plot_annotation(tag_levels = "a") &
    theme(plot.tag = element_text(size = fs_tag, face = "bold", family = fig_font, colour = "black"),
          legend.position = "top")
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
