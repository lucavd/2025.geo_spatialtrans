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

read_t <- function(sub, suffix) do.call(rbind, lapply(tissues, function(t) {
  x <- read.csv(file.path(data_dir, sub, paste0(t, suffix)))
  x$tissue <- t
  x
}))
tissue_factor <- function(x) factor(tissue_lab[x], levels = tissue_lab[tissues])
pd <- position_dodge(width = 0.7)

# ---- Stage 1: small tables behind the figures (plots/source_data/, in git), from the result files
# The figures are drawn only from these tables, so they can also be drawn where the result files
# are not available (e.g. the PC, after a pull). Summary numbers only, no raw data.
tab_dir <- "plots/source_data"
tab <- function(f) file.path(tab_dir, f)
raw <- c(file.path(data_dir, "derived/aim1", paste0(tissues, "_main_aim1_summary.csv")),
         file.path(data_dir, "derived/aim1", paste0(tissues, "_main_aim1_ceiling.csv")),
         file.path(data_dir, "sim/main", paste0(tissues, "_deconv_metrics.csv")))
make_tables <- function() {
  dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)
  # Fig 1: mean and range over the held-out donors (E′: over the donor pairs)
  s <- read_t("derived/aim1", "_main_aim1_summary.csv")
  s <- s[s$arm %in% c("E", "Eprime", "Cminus"), ]
  stopifnot(nrow(s) > 0, !anyNA(s$pearson), !anyNA(s$jaccard_k100))
  long <- rbind(data.frame(s[c("tissue", "arm", "cell_type")], metric = "pearson", value = s$pearson),
                data.frame(s[c("tissue", "arm", "cell_type")], metric = "jaccard", value = s$jaccard_k100))
  agg <- do.call(data.frame, aggregate(value ~ tissue + arm + cell_type + metric, long,
                                       function(v) round(c(mean = mean(v), lo = min(v), hi = max(v)), 5)))
  write.csv(agg, tab("fig1_points.csv"), row.names = FALSE)
  ce <- read_t("derived/aim1", "_main_aim1_ceiling.csv")
  cei <- aggregate(ceiling_pearson ~ tissue + cell_type, ce, function(v) round(mean(v), 5))
  write.csv(cei, tab("fig1_ceiling.csv"), row.names = FALSE)
  # Fig 4: mean RMSE, MCSE, number of replicates and the 2.5th and 97.5th percentiles of the RMSE
  # across replicates (spread of a single replicate, not an uncertainty of the mean) per
  # tissue × cells × arm × method
  m <- read_t("sim/main", "_deconv_metrics.csv")
  stopifnot(!anyNA(m$rmse))
  f4 <- do.call(data.frame, aggregate(rmse ~ tissue + n_cells + dataset + method, m, function(v)
    round(c(mean = mean(v), mcse = sd(v) / sqrt(length(v)), n = length(v),
            q025 = unname(quantile(v, 0.025)), q975 = unname(quantile(v, 0.975))), 5)))
  write.csv(f4, tab("fig4_rmse.csv"), row.names = FALSE)
  cat("Tables written in", tab_dir, "\n")
}
if (all(file.exists(raw))) make_tables() else cat("Result files not found: figures drawn from", tab_dir, "\n")

# ---- Figure 1: Aim 1 fidelity --------------------------------------------------------------
fig1 <- function() {
  agg <- read.csv(tab("fig1_points.csv"))
  cei <- read.csv(tab("fig1_ceiling.csv"))
  arm_lab <- c(E = "E (training donors)", Eprime = "E′ (another donor)", Cminus = "C− (permuted genes)")
  pal <- c(E = okabe_ito[["blue"]], Eprime = okabe_ito[["orange"]], Cminus = okabe_ito[["grey"]])
  agg$arm <- factor(agg$arm, levels = names(arm_lab))

  # x order within each tissue: correlation of E, highest first; display names from the table
  oe <- agg[agg$arm == "E" & agg$metric == "pearson", ]
  oe <- oe[order(match(oe$tissue, tissues), -oe$value.mean), ]
  n_types <- table(factor(oe$tissue, levels = tissues))
  cat("Fig 1: cell types per tissue:", n_types, "\n")
  lev <- function(t) type_label(t, oe$cell_type[oe$tissue == t])
  y2 <- scales::label_number(accuracy = 0.01)

  one <- function(t, met, arms, ylab, ceiling = FALSE) {
    d <- agg[agg$tissue == t & agg$metric == met & agg$arm %in% arms, ]
    d$x <- factor(type_label(t, d$cell_type), levels = lev(t))
    d$tissue <- tissue_lab[[t]]
    p <- ggplot(d, aes(x, value.mean))
    if (ceiling) {
      ce <- cei[cei$tissue == t, ]
      ce$x <- factor(type_label(t, ce$cell_type), levels = lev(t))
      ce <- ce[!is.na(ce$x), ]
      ce$tissue <- tissue_lab[[t]]
      p <- p + geom_errorbar(data = ce, aes(x, ymin = ceiling_pearson, ymax = ceiling_pearson),
                             inherit.aes = FALSE, width = 0.8, linewidth = 0.35, colour = ink)
    }
    p + geom_linerange(aes(ymin = value.lo, ymax = value.hi, colour = arm), linewidth = 0.35,
                       position = pd) +
      geom_point(aes(fill = arm), colour = ink, shape = 21, size = 1.6, stroke = 0.15, position = pd) +
      facet_grid(. ~ tissue) +
      scale_y_continuous(labels = y2,          # ticks every 0.02 so that two decimals are exact
                         breaks = if (met == "pearson") seq(0, 1, 0.02) else waiver()) +
      scale_fill_manual(values = pastel(pal), labels = arm_lab, breaks = names(arm_lab), drop = FALSE) +
      scale_colour_manual(values = pal, labels = arm_lab, breaks = names(arm_lab), drop = FALSE) +
      labs(x = NULL, y = ylab) +
      theme_fig() +
      theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 5.5))
  }
  # (a) Pearson: E and E′ against the noise ceiling (C− is about 0 in every type and would
  # flatten the scale; reported in the legend)
  pa <- setNames(lapply(tissues, one, met = "pearson", arms = c("E", "Eprime"),
                        ylab = "Pearson correlation with held-out", ceiling = TRUE), tissues)
  ra <- range(c(agg$value.lo[agg$metric == "pearson" & agg$arm != "Cminus"], cei$ceiling_pearson))
  pa <- lapply(pa, function(p) p + guides(fill = "none", colour = "none"))   # legend from (b)
  # (b) Jaccard of the top-100 markers: all three arms
  pb <- setNames(lapply(tissues, one, met = "jaccard", arms = names(arm_lab),
                        ylab = "Jaccard index, top-100 markers"), tissues)
  p <- stack_rows(tissue_row(pa, "a", ra, widths = n_types),
                  tissue_row(pb, "b", c(0, 1), widths = n_types))
  save_fig(p, "plots/fig1_aim1_fidelity.pdf", height = 125)
}

# ---- Figure 4: Aim 2 error -----------------------------------------------------------------
fig4 <- function() {
  s <- read.csv(tab("fig4_rmse.csv"))
  if (!"rmse.q025" %in% names(s)) {                  # table from before the percentiles were added
    s$rmse.q025 <- s$rmse.mean; s$rmse.q975 <- s$rmse.mean
    cat("Fig 4: no percentiles in the table, spread not drawn\n")
  }
  meth <- c("RCTD", "spatialDWLS", "MuSiC", "NNLS")
  pal <- c(RCTD = okabe_ito[["green"]], spatialDWLS = okabe_ito[["orange"]],
           MuSiC = okabe_ito[["blue"]], NNLS = okabe_ito[["vermillion"]])
  shp <- c(RCTD = 21, spatialDWLS = 24, MuSiC = 22, NNLS = 23)
  arm_lev <- c("anchor", "O", "Eprime", "E", "P", "Cminus")
  arm_lab <- c(anchor = "Anchor", O = "O", Eprime = "E′", E = "E", P = "P", Cminus = "C−")
  cat("Fig 4: replicates per cell:", range(s$rmse.n), "\n")
  s$arm <- factor(arm_lab[s$dataset], levels = arm_lab[arm_lev])
  nb <- aggregate(rmse.mean ~ tissue + n_cells, s[s$method == "null baseline", ], mean)
  s <- s[s$method %in% meth, ]
  s$method <- factor(s$method, levels = meth)

  one <- function(t, nc) {
    d <- s[s$tissue == t & s$n_cells == nc, ]
    d$tissue <- tissue_lab[[t]]
    ggplot(d, aes(arm, rmse.mean)) +
      geom_hline(yintercept = nb$rmse.mean[nb$tissue == t & nb$n_cells == nc], linetype = "dashed",
                 linewidth = 0.35, colour = gray) +
      # spread across replicates (2.5th–97.5th percentile): wide, light line behind the point
      geom_linerange(aes(ymin = rmse.q025, ymax = rmse.q975, colour = method), linewidth = 0.9,
                     alpha = 0.35, position = pd) +
      # mean ± 2 MCSE: thin, full colour (usually hidden by the point: 118 replicates)
      geom_errorbar(aes(ymin = rmse.mean - 2 * rmse.mcse, ymax = rmse.mean + 2 * rmse.mcse,
                        colour = method), width = 0, linewidth = 0.35, position = pd) +
      geom_point(aes(fill = method, shape = method), colour = ink, size = 1.6, stroke = 0.15,
                 position = pd) +
      facet_grid(. ~ tissue) +
      scale_fill_manual(values = pastel(pal)) +
      scale_colour_manual(values = pal) +
      scale_shape_manual(values = shp) +
      labs(x = NULL, y = paste0("RMSE, ", nc, " cells per spot")) +
      theme_fig() +
      theme(axis.text.x = element_text(face = "bold"))
  }
  row <- function(nc, tag) {
    d <- s[s$n_cells == nc, ]
    r <- range(c(d$rmse.q025, d$rmse.q975, nb$rmse.mean[nb$n_cells == nc]))
    tissue_row(setNames(lapply(tissues, one, nc = nc), tissues), tag, r)
  }
  p <- stack_rows(row(2, "a"), row(10, "b"))
  save_fig(p, "plots/fig4_aim2_rmse.pdf", height = 115)
}

for (f in figs) get(f)()
