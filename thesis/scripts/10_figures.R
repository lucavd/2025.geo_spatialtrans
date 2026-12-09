# 10_figures.R — results figures of the thesis, one PDF per figure in plots/ (style: R/fig_style.R).
# Descriptive figures of the pre-registered measures (ADEMP §5); no new analysis.
#   fig1  Aim 1 fidelity: (a) Pearson correlation of the log-profiles with the held-out donors, per
#         cell type, against the noise ceiling; (b) Jaccard overlap of the top-100 markers.
#         Points = mean over the held-out donors (E′: over the donor pairs), lines = range.
#   fig4  Aim 2 error: mean RMSE ± 2 MCSE per method and arm, (a) 2 and (b) 10 cells per spot;
#         grey dash = null baseline of the same arm. CPU methods; cell2location added when done.
# Inputs (TESI_DATA): derived/aim1/<tissue>_main_aim1_{summary,ceiling}.csv (07_aim1.R),
#                     sim/main/<tissue>_deconv_metrics.csv (05_deconvolve.R).
# Usage (working directory = thesis/):
#   Rscript scripts/10_figures.R [fig1,fig4]      (default: all figures)

args <- commandArgs(trailingOnly = TRUE)
figs <- if (length(args) >= 1) strsplit(args[1], ",")[[1]] else c("fig1", "fig4")
data_dir <- Sys.getenv("TESI_DATA")
stopifnot("TESI_DATA non impostata" = nzchar(data_dir), dir.exists(data_dir))
stopifnot("Run from the thesis/ folder" = file.exists("thesis.Rproj"))
suppressPackageStartupMessages({ library(ggplot2); library(patchwork) })
source("R/fig_style.R")
dir.create("plots", showWarnings = FALSE)
fm <- tryCatch(system(paste("fc-match", shQuote(fig_font)), intern = TRUE), error = function(e) "fc-match not found")
cat("Font", fig_font, "->", fm, "\n")

tissues <- c("colon", "lymphoid", "brain")
tissue_lab <- c(colon = "Colon", lymphoid = "Lymph node", brain = "Brain")
read_t <- function(sub, suffix) do.call(rbind, lapply(tissues, function(t) {
  x <- read.csv(file.path(data_dir, sub, paste0(t, suffix)))
  x$tissue <- t
  x
}))
tissue_factor <- function(x) factor(tissue_lab[x], levels = tissue_lab[tissues])
pd <- position_dodge(width = 0.7)

# ---- Figure 1: Aim 1 fidelity --------------------------------------------------------------
fig1 <- function() {
  s <- read_t("derived/aim1", "_main_aim1_summary.csv")
  ce <- read_t("derived/aim1", "_main_aim1_ceiling.csv")
  arm_lab <- c(E = "E (training donors)", Eprime = "E′ (another donor)", Cminus = "C− (permuted genes)")
  pal <- c(E = okabe_ito[["blue"]], Eprime = okabe_ito[["orange"]], Cminus = okabe_ito[["grey"]])
  s <- s[s$arm %in% names(arm_lab), ]
  stopifnot(nrow(s) > 0, !anyNA(s$pearson), !anyNA(s$jaccard_k100))

  # Mean and range over the held-out donors (and over the source donors for E′)
  long <- rbind(data.frame(s[c("tissue", "arm", "cell_type")], metric = "pearson", value = s$pearson),
                data.frame(s[c("tissue", "arm", "cell_type")], metric = "jaccard", value = s$jaccard_k100))
  agg <- do.call(data.frame, aggregate(value ~ tissue + arm + cell_type + metric, long,
                                       function(v) c(mean = mean(v), lo = min(v), hi = max(v))))
  cei <- aggregate(ceiling_pearson ~ tissue + cell_type, ce, mean)

  # One x position per tissue × cell type, ordered by the correlation of E (highest first)
  oe <- agg[agg$arm == "E" & agg$metric == "pearson", ]
  oe <- oe[order(match(oe$tissue, tissues), -oe$value.mean), ]
  lev <- paste(oe$tissue, oe$cell_type, sep = "|")
  prep <- function(d) {
    d$key <- factor(paste(d$tissue, d$cell_type, sep = "|"), levels = lev)
    d$tissue <- tissue_factor(d$tissue)
    d[!is.na(d$key), ]
  }
  agg <- prep(agg)
  agg$arm <- factor(agg$arm, levels = names(arm_lab))
  cei <- prep(cei)
  cat("Fig 1: cell types per tissue:", tapply(oe$cell_type, oe$tissue, length)[tissues], "\n")

  panel <- function(met, arms, ylab) {
    d <- agg[agg$metric == met & agg$arm %in% arms, ]
    ggplot(d, aes(key, value.mean)) +
      geom_linerange(aes(ymin = value.lo, ymax = value.hi, colour = arm), linewidth = 0.35,
                     position = pd) +
      geom_point(aes(fill = arm), colour = ink, shape = 21, size = 1.6, stroke = 0.15, position = pd) +
      facet_grid(. ~ tissue, scales = "free_x", space = "free_x") +
      scale_x_discrete(labels = function(x) sub(".*\\|", "", x)) +
      scale_fill_manual(values = pastel(pal), labels = arm_lab, breaks = names(arm_lab), drop = FALSE) +
      scale_colour_manual(values = pal, labels = arm_lab, breaks = names(arm_lab), drop = FALSE) +
      labs(x = NULL, y = ylab) +
      theme_fig() +
      theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 5.5))
  }
  # (a) Pearson: E and E′ against the ceiling (C− is about 0 in every type and would flatten the scale)
  pa <- panel("pearson", c("E", "Eprime"), "Pearson correlation with held-out") +
    geom_errorbar(data = cei, aes(key, ymin = ceiling_pearson, ymax = ceiling_pearson),
                  inherit.aes = FALSE, width = 0.8, linewidth = 0.35, colour = ink) +
    guides(fill = "none", colour = "none")          # one legend, from (b), which has all three arms
  # (b) Jaccard of the top-100 markers: all three arms
  pb <- panel("jaccard", names(arm_lab), "Jaccard index, top-100 markers") +
    scale_y_continuous(limits = c(0, 1))
  p <- add_tags(pa / pb)
  save_fig(p, "plots/fig1_aim1_fidelity.pdf", height = 125)
}

# ---- Figure 4: Aim 2 error -----------------------------------------------------------------
fig4 <- function() {
  m <- read_t("sim/main", "_deconv_metrics.csv")
  stopifnot(!anyNA(m$rmse))
  meth <- c("RCTD", "spatialDWLS", "MuSiC", "NNLS")
  pal <- c(RCTD = okabe_ito[["green"]], spatialDWLS = okabe_ito[["orange"]],
           MuSiC = okabe_ito[["blue"]], NNLS = okabe_ito[["purple"]])
  shp <- c(RCTD = 21, spatialDWLS = 24, MuSiC = 22, NNLS = 23)
  arm_lev <- c("anchor", "O", "Eprime", "E", "P", "Cminus")
  arm_lab <- c(anchor = "Anchor", O = "O", Eprime = "E′", E = "E", P = "P", Cminus = "C−")
  s <- do.call(data.frame, aggregate(rmse ~ tissue + n_cells + dataset + method, m,
                                     function(v) c(mean = mean(v), mcse = sd(v) / sqrt(length(v)), n = length(v))))
  cat("Fig 4: replicates per cell:", range(s$rmse.n), "\n")
  s$tissue <- tissue_factor(s$tissue)
  s$arm <- factor(arm_lab[s$dataset], levels = arm_lab[arm_lev])
  nb <- s[s$method == "null baseline", ]
  s <- s[s$method %in% meth, ]
  s$method <- factor(s$method, levels = meth)

  panel <- function(nc) {
    d <- s[s$n_cells == nc, ]
    ggplot(d, aes(arm, rmse.mean)) +
      geom_errorbar(data = nb[nb$n_cells == nc, ], aes(arm, ymin = rmse.mean, ymax = rmse.mean),
                    inherit.aes = FALSE, width = 0.85, linewidth = 0.35, colour = gray) +
      geom_errorbar(aes(ymin = rmse.mean - 2 * rmse.mcse, ymax = rmse.mean + 2 * rmse.mcse,
                        colour = method), width = 0, linewidth = 0.35, position = pd) +
      geom_point(aes(fill = method, shape = method), colour = ink, size = 1.6, stroke = 0.15,
                 position = pd) +
      facet_grid(. ~ tissue) +
      scale_fill_manual(values = pastel(pal)) +
      scale_colour_manual(values = pal) +
      scale_shape_manual(values = shp) +
      labs(x = NULL, y = paste0("RMSE, ", nc, " cells per spot")) +
      theme_fig()
  }
  p <- add_tags(panel(2) / panel(10))
  save_fig(p, "plots/fig4_aim2_rmse.pdf", height = 115)
}

for (f in figs) get(f)()
