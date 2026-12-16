# 10_figures.R — results figures of the thesis, one PDF per figure in plots/ (style: R/fig_style.R).
# Descriptive figures of the pre-registered measures (ADEMP §5); no new analysis.
#   fig1  Aim 1 fidelity: (a) Pearson correlation of the log-profiles with the held-out donors, per
#         cell type, against the noise ceiling; (b) Jaccard overlap of the top-100 markers.
#         Points = mean over the held-out donors (E′: over the donor pairs), lines = range.
#   fig2  Aim 1 marker overlap against the number of markers: Jaccard index of the top-k markers,
#         k = 10–200; thin lines = cell types, thick line = median over types (Results §3.1.2).
#   fig3  Aim 1 separability and arm P: (a) silhouette width per cell type of cells simulated from
#         each arm and of the real held-out cells; (b) percentiles of the gene means and (c) of the
#         log2 fold-changes of the top-100 markers, arm P against held-out donor and arm E (§3.1.3).
#   fig4  Aim 2 error: mean RMSE ± 2 MCSE per method and arm, (a) 2 and (b) 10 cells per spot;
#         grey dash = null baseline of the same arm. CPU methods; cell2location added when done.
#   fig5  Aim 2 failures, heatmap: share of failed spots per method and arm (secondary measure, ADEMP §7.2).
#   figS1 Aim 1 Spearman correlation per cell type (sensitivity of Fig 1a).
#   figS2–S5  Aim 2 sensitivities, S2–S4 in the layout of Fig 4, S5 as a heatmap: JSD; RMSE against the UMI-share truth
#         (DECISIONS 2026-11-03); RMSE on the spots returned by all methods; RMSE relative to the
#         null baseline of the same replicate (DECISIONS 2026-11-04).
# Inputs (TESI_DATA): derived/aim1/<tissue>_main_aim1_{summary,ceiling,fidelity,p_silhouette,p_dist}.csv
#                     (07_aim1.R), sim/main/<tissue>_deconv_metrics.csv (05_deconvolve.R).
# Usage (working directory = thesis/):
#   Rscript scripts/10_figures.R [fig1,fig4,...]      (default: all figures)
#   Rscript scripts/10_figures.R tables               (tables only; on the server)

args <- commandArgs(trailingOnly = TRUE)
all_figs <- c("fig1", "fig2", "fig3", "fig4", "fig5", "figS1", "figS2", "figS3", "figS4", "figS5")
figs <- if (length(args) >= 1) strsplit(args[1], ",")[[1]] else all_figs
figs <- setdiff(figs, "tables")         # "tables": stage 1 only, no figure drawn (server)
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
# Deconvolution methods: names as published (SpatialDWLS, Dong & Yuan 2021; the data use the
# package name spatialDWLS)
meth_lab <- c(RCTD = "RCTD", spatialDWLS = "SpatialDWLS", MuSiC = "MuSiC", NNLS = "NNLS",
              cell2location = "cell2location")
meth_scales <- function(meth, pal, shp) list(
  scale_fill_manual(values = pastel(pal), breaks = meth, labels = meth_lab[meth]),
  scale_colour_manual(values = pal, breaks = meth, labels = meth_lab[meth]),
  scale_shape_manual(values = shp, breaks = meth, labels = meth_lab[meth]))

# ---- Stage 1: small tables behind the figures (plots/source_data/, in git), from the result files
# The figures are drawn only from these tables, so they can also be drawn where the result files
# are not available (e.g. the PC, after a pull). Summary numbers only, no raw data.
tab_dir <- "plots/source_data"
tab <- function(f) file.path(tab_dir, f)
aim1_files <- c("summary", "ceiling", "fidelity", "p_silhouette", "p_dist")
raw <- c(file.path(data_dir, "derived/aim1", paste0(rep(tissues, each = length(aim1_files)),
                                                    "_main_aim1_", aim1_files, ".csv")),
         file.path(data_dir, "sim/main", paste0(tissues, "_deconv_metrics.csv")))
make_tables <- function() {
  dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)
  # Fig 1 and Fig S1: mean and range over the held-out donors (E′: over the donor pairs)
  s <- read_t("derived/aim1", "_main_aim1_summary.csv")
  s <- s[s$arm %in% c("E", "Eprime", "Cminus"), ]
  stopifnot(nrow(s) > 0, !anyNA(s$pearson), !anyNA(s$jaccard_k100), !anyNA(s$spearman))
  long <- rbind(data.frame(s[c("tissue", "arm", "cell_type")], metric = "pearson", value = s$pearson),
                data.frame(s[c("tissue", "arm", "cell_type")], metric = "spearman", value = s$spearman),
                data.frame(s[c("tissue", "arm", "cell_type")], metric = "jaccard", value = s$jaccard_k100))
  agg <- do.call(data.frame, aggregate(value ~ tissue + arm + cell_type + metric, long,
                                       function(v) round(c(mean = mean(v), lo = min(v), hi = max(v)), 5)))
  write.csv(agg, tab("fig1_points.csv"), row.names = FALSE)
  ce <- read_t("derived/aim1", "_main_aim1_ceiling.csv")
  cei <- aggregate(ceiling_pearson ~ tissue + cell_type, ce, function(v) round(mean(v), 5))
  write.csv(cei, tab("fig1_ceiling.csv"), row.names = FALSE)
  # Fig 2: Jaccard index of the top-k markers per cell type, mean over held-out donors, donor pairs
  # (E′) and repetitions (C−), as in scripts/11_results_numbers.R; the median over types is taken
  # when drawing
  x <- read_t("derived/aim1", "_main_aim1_fidelity.csv")
  x <- x[x$arm %in% c("E", "Eprime", "Cminus"), ]
  kc <- grep("^jaccard_k", names(x), value = TRUE)
  stopifnot(length(kc) > 0, !anyNA(x[kc]))
  y <- aggregate(x[kc], x[c("tissue", "arm", "cell_type")], mean)
  kl <- do.call(rbind, lapply(kc, function(k) data.frame(y[c("tissue", "arm", "cell_type")],
    k = as.integer(sub("jaccard_k", "", k)), value = round(y[[k]], 5))))
  write.csv(kl, tab("fig2_kcurve.csv"), row.names = FALSE)
  # Fig 3a: silhouette width per cell type of the simulated cells (sim) and of the real held-out
  # cells (real, computed on the same set of types), mean over repetitions within a held-out donor,
  # then mean and range over the held-out donors (E′: donor pairs)
  p <- read_t("derived/aim1", "_main_aim1_p_silhouette.csv")
  p <- aggregate(cbind(silhouette, silhouette_target) ~ tissue + target + cell_type, p, mean)
  sl <- rbind(data.frame(s[c("tissue", "arm", "cell_type")], sim = s$silhouette, real = s$silhouette_target),
              data.frame(p[c("tissue", "cell_type")], arm = "P", sim = p$silhouette, real = p$silhouette_target))
  sl <- do.call(data.frame, aggregate(cbind(sim, real) ~ tissue + arm + cell_type, sl,
                                      function(v) round(c(mean = mean(v), lo = min(v), hi = max(v)), 5)))
  write.csv(sl, tab("fig3_silhouette.csv"), row.names = FALSE)
  # Fig 3b–c: percentiles of the gene means, log(1 + 10^4 μ), and of the log2 fold-changes of the
  # top-100 markers, for P, the held-out donor (target) and E. value = mean over cell types, held-out
  # donors and repetitions (= Table 3.1, scripts/11_results_numbers.R); lo/hi = range over cell types
  # of the per-type means
  d <- read_t("derived/aim1", "_main_aim1_p_dist.csv")
  q <- grep("^(mean|fc)_(P|target|E)_q", names(d), value = TRUE)
  stopifnot(length(q) == 30, !anyNA(d[q]))
  pt <- aggregate(d[q], d[c("tissue", "cell_type")], mean)
  pq <- do.call(rbind, lapply(tissues, function(t) do.call(rbind, lapply(q, function(v) data.frame(
    tissue = t, quantity = sub("_.*", "", v), source = sub("^[a-z]+_([A-Za-z]+)_q.*", "\\1", v),
    percentile = as.numeric(sub(".*_q", "", v)), value = round(mean(d[d$tissue == t, v]), 5),
    lo = round(min(pt[pt$tissue == t, v]), 5), hi = round(max(pt[pt$tissue == t, v]), 5))))))
  write.csv(pq, tab("fig3_pdist.csv"), row.names = FALSE)
  # Fig 4: mean RMSE, MCSE, number of replicates and the 2.5th and 97.5th percentiles of the RMSE
  # across replicates (spread of a single replicate, not an uncertainty of the mean) per
  # tissue × cells × arm × method
  m <- read_t("sim/main", "_deconv_metrics.csv")
  stopifnot(!anyNA(m$rmse))
  f4 <- do.call(data.frame, aggregate(rmse ~ tissue + n_cells + dataset + method, m, function(v)
    round(c(mean = mean(v), mcse = sd(v) / sqrt(length(v)), n = length(v),
            q025 = unname(quantile(v, 0.025)), q975 = unname(quantile(v, 0.975))), 5)))
  write.csv(f4, tab("fig4_rmse.csv"), row.names = FALSE)
  # Fig 5 and Fig S2–S5: the same summaries for the other measures of 05_deconvolve.R, long format.
  # rmse_rel = RMSE divided by that of the null baseline on the same dataset of the same replicate.
  # rmse_common is missing where no spot is common to all methods (and for the null baseline).
  m$key <- paste(m$tissue, m$rep, m$n_cells, m$dataset)
  nb <- m[m$method == "null baseline", ]
  m$rmse_rel <- m$rmse / nb$rmse[match(m$key, nb$key)]
  mets <- c("rmse", "jsd", "rmse_umi", "rmse_common", "rmse_rel", "fail_rate", "fail_rate_1e5")
  stopifnot(all(mets %in% names(m)))
  a2 <- do.call(rbind, lapply(mets, function(v) {
    z <- m[!is.na(m[[v]]), ]
    r <- do.call(data.frame, aggregate(z[v], z[c("tissue", "n_cells", "dataset", "method")], function(x)
      round(c(mean = mean(x), mcse = sd(x) / sqrt(length(x)), n = length(x),
              q025 = unname(quantile(x, 0.025)), q975 = unname(quantile(x, 0.975))), 5)))
    names(r) <- sub(paste0("^", v, "\\."), "", names(r))
    data.frame(metric = v, r)
  }))
  write.csv(a2, tab("aim2_metrics.csv"), row.names = FALSE)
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
      # grey area = above the noise ceiling, out of reach for any source
      p <- p + geom_blank() +
        geom_rect(data = ce, aes(xmin = as.numeric(x) - 0.5, xmax = as.numeric(x) + 0.5,
                                 ymin = ceiling_pearson, ymax = Inf), inherit.aes = FALSE, fill = light) +
        geom_errorbar(data = ce, aes(x, ymin = ceiling_pearson, ymax = ceiling_pearson),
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
      meth_scales(meth, pal, shp) +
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

# ---- Helpers of Fig 2, 3, 5 and S1–S5 ------------------------------------------------------
has_tab <- function(f) {
  ok <- file.exists(tab(f))
  if (!ok) cat("Table", f, "not found: run stage 1 where the result files are (server)\n")
  ok
}
y2 <- scales::label_number(accuracy = 0.01)
# Aim 1 arms and sources: one fixed colour each (E, E′, C− as in Fig 1). The legend comes from the
# points only, so it is the same in every row and patchwork shows it once.
a1_arms <- c("real", "E", "Eprime", "Cminus", "P")
a1_lab <- c(real = "Held-out donor (real)", E = "E (training donors)", Eprime = "E′ (another donor)",
            Cminus = "C− (permuted genes)", P = "P (parametric)")
a1_pal <- c(real = ink, E = okabe_ito[["blue"]], Eprime = okabe_ito[["orange"]],
            Cminus = okabe_ito[["grey"]], P = okabe_ito[["green"]])
a1_scales <- function(arms) list(
  scale_fill_manual(values = pastel(a1_pal[arms]), labels = a1_lab[arms], breaks = arms, drop = FALSE),
  scale_colour_manual(values = a1_pal[arms], labels = a1_lab[arms], breaks = arms, drop = FALSE,
                      guide = "none"))
# Cell types in the order of Fig 1 (correlation of E, highest first, within each tissue)
type_order <- function() {
  agg <- read.csv(tab("fig1_points.csv"))
  oe <- agg[agg$arm == "E" & agg$metric == "pearson", ]
  oe[order(match(oe$tissue, tissues), -oe$value.mean), c("tissue", "cell_type")]
}
# One tissue panel of per-cell-type points (mean over held-out donors) and lines (range); d has
# columns tissue, arm, cell_type, mean, lo, hi
type_panel <- function(d, t, ord, arms, ylab, breaks = waiver()) {
  d <- d[d$tissue == t & d$arm %in% arms, ]
  d$x <- factor(type_label(t, d$cell_type), levels = type_label(t, ord$cell_type[ord$tissue == t]))
  d <- d[!is.na(d$x), ]
  d$arm <- factor(d$arm, levels = arms)
  d$tissue <- tissue_lab[[t]]
  dg <- position_dodge(width = 0.75)
  ggplot(d, aes(x, mean)) +
    geom_linerange(aes(ymin = lo, ymax = hi, colour = arm), linewidth = 0.35, position = dg) +
    geom_point(aes(fill = arm), colour = ink, shape = 21, size = 1.4, stroke = 0.15, position = dg) +
    facet_grid(. ~ tissue) +
    scale_y_continuous(labels = y2, breaks = breaks) +
    a1_scales(arms) +
    labs(x = NULL, y = ylab) +
    theme_fig() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 5.5))
}

# ---- Figure 2: Jaccard index against the number of markers ---------------------------------
fig2 <- function() {
  if (!has_tab("fig2_kcurve.csv")) return(invisible())
  kl <- read.csv(tab("fig2_kcurve.csv"))
  arms <- c("E", "Eprime", "Cminus")
  kl$arm <- factor(kl$arm, levels = arms)
  med <- aggregate(value ~ tissue + arm + k, kl, median)
  one <- function(t) {
    d <- kl[kl$tissue == t, ]; md <- med[med$tissue == t, ]
    d$tissue <- tissue_lab[[t]]; md$tissue <- tissue_lab[[t]]
    ggplot(d, aes(k, value, colour = arm)) +
      geom_line(aes(group = interaction(arm, cell_type)), linewidth = 0.2, alpha = 0.3) +
      geom_line(data = md, linewidth = 0.6) +
      geom_point(data = md, aes(fill = arm), colour = ink, shape = 21, size = 1.4, stroke = 0.15) +
      facet_grid(. ~ tissue) +
      scale_x_log10(breaks = sort(unique(kl$k))) +
      scale_y_continuous(labels = y2, breaks = seq(0, 1, 0.2)) +
      a1_scales(arms) +
      labs(x = if (t == "lymphoid") "Number of top markers, k (log scale)" else NULL,
           y = "Jaccard index, top-k markers") +
      theme_fig()
  }
  p <- stack_rows(tissue_row(setNames(lapply(tissues, one), tissues), NULL, c(0, 1)))
  save_fig(p, "plots/fig2_aim1_kcurve.pdf", height = 65)
}

# ---- Figure 3: separability and distributional properties of arm P ------------------------
fig3 <- function() {
  if (!has_tab("fig3_silhouette.csv") || !has_tab("fig3_pdist.csv")) return(invisible())
  sl <- read.csv(tab("fig3_silhouette.csv"))
  ord <- type_order()
  n_types <- table(factor(ord$tissue, levels = tissues))
  # real cells: the silhouette of the held-out cells on the type set of arm E (all evaluated types)
  re <- sl[sl$arm == "E", ]
  d <- rbind(data.frame(sl[c("tissue", "arm", "cell_type")], mean = sl$sim.mean, lo = sl$sim.lo, hi = sl$sim.hi),
             data.frame(re[c("tissue", "cell_type")], arm = "real", mean = re$real.mean, lo = re$real.lo,
                        hi = re$real.hi))
  # (a) real cells as grey bars from 0, with a dark grey line for their range over the held-out donors;
  # simulated cells of each arm as points on top
  bar_grey <- "#c3c9d2"
  dg <- position_dodge(width = 0.75)
  pan_a <- function(t) {
    z <- d[d$tissue == t, ]
    z$x <- factor(type_label(t, z$cell_type), levels = type_label(t, ord$cell_type[ord$tissue == t]))
    z <- z[!is.na(z$x), ]
    z$arm <- factor(z$arm, levels = a1_arms)
    z$tissue <- tissue_lab[[t]]
    r <- z[z$arm == "real", ]; a <- z[z$arm != "real", ]
    ggplot(a, aes(x, mean)) +
      geom_col(data = r, aes(fill = arm), width = 0.85) +
      geom_linerange(data = r, aes(ymin = lo, ymax = hi), colour = "#6b7483", linewidth = 0.6) +
      geom_hline(yintercept = 0, colour = ink, linewidth = 0.25) +
      geom_linerange(aes(ymin = lo, ymax = hi, colour = arm), linewidth = 0.35, position = dg,
                     show.legend = FALSE) +
      geom_point(aes(fill = arm), colour = ink, shape = 21, size = 1.4, stroke = 0.15, position = dg) +
      facet_grid(. ~ tissue) +
      scale_y_continuous(labels = y2, breaks = seq(-1, 1, 0.2)) +
      scale_fill_manual(values = c(real = bar_grey, pastel(a1_pal[a1_arms[-1]])), labels = a1_lab[a1_arms],
                        breaks = a1_arms) +
      scale_colour_manual(values = a1_pal, guide = "none") +
      labs(x = NULL, y = "Silhouette width") +
      theme_fig() +
      theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 5.5))
  }
  # (b, c) percentile curves; shaded = gap between arm P and the held-out donor. The range over cell
  # types (lo, hi) is in the table, not drawn
  pq <- read.csv(tab("fig3_pdist.csv"))
  pq$source[pq$source == "target"] <- "real"
  src <- c("real", "E", "P")
  pc <- sort(unique(pq$percentile))
  pq$i <- match(pq$percentile, pc)
  pan_q <- function(t, qty, ylab) {
    z <- pq[pq$tissue == t & pq$quantity == qty, ]
    z <- z[order(z$i), ]
    g <- data.frame(i = seq_along(pc), real = z$value[z$source == "real"], P = z$value[z$source == "P"])
    z$arm <- factor(z$source, levels = src)
    z$tissue <- tissue_lab[[t]]
    ggplot(z, aes(i, value)) +
      geom_ribbon(data = g, aes(i, ymin = real, ymax = P), inherit.aes = FALSE, fill = a1_pal[["P"]],
                  alpha = 0.18) +
      geom_line(aes(colour = arm, linewidth = arm)) +
      geom_point(aes(colour = arm), size = 0.9) +
      facet_grid(. ~ tissue) +
      scale_x_continuous(breaks = seq_along(pc), labels = paste0(pc, "th"), expand = expansion(add = 0.3)) +
      scale_y_continuous(labels = y2) +
      scale_colour_manual(values = a1_pal[src], labels = a1_lab[src], breaks = src) +
      scale_linewidth_manual(values = c(real = 1.1, E = 0.45, P = 0.6), labels = a1_lab[src], breaks = src) +
      labs(x = if (t == "lymphoid") "Percentile" else NULL, y = ylab) +
      theme_fig()
  }
  row_q <- function(qty, ylab, tag) tissue_row(setNames(lapply(tissues, pan_q, qty = qty, ylab = ylab), tissues),
                                               tag, range(pq$value[pq$quantity == qty]))
  pa <- setNames(lapply(tissues, pan_a), tissues)
  # two legends: arms above (a), curves above (b)
  top <- stack_rows(tissue_row(pa, "a", range(d$lo, d$hi), widths = n_types))
  low <- stack_rows(row_q("mean", "Gene mean, log(1 + 10⁴ μ)", "b"),
                    row_q("fc", "Marker log2 fold-change", "c"))
  save_fig(wrap_plots(top, low, ncol = 1, heights = c(1, 1.9)), "plots/fig3_aim1_separability_p.pdf", height = 160)
}

# ---- Figure S1: Spearman correlation (sensitivity of Fig 1a) -------------------------------
figS1 <- function() {
  agg <- read.csv(tab("fig1_points.csv"))
  if (!"spearman" %in% agg$metric) {
    cat("fig1_points.csv has no Spearman rows: run stage 1 where the result files are (server)\n")
    return(invisible())
  }
  d <- agg[agg$metric == "spearman", ]
  names(d) <- sub("^value\\.", "", names(d))
  ord <- type_order()
  n_types <- table(factor(ord$tissue, levels = tissues))
  arms <- c("E", "Eprime")              # C− is about 0 in every type (given in the legend)
  r <- range(d$lo[d$arm %in% arms], d$hi[d$arm %in% arms])
  pl <- setNames(lapply(tissues, function(t) type_panel(d, t, ord, arms, "Spearman correlation with held-out",
                                                        seq(-1, 1, 0.05))), tissues)
  save_fig(stack_rows(tissue_row(pl, NULL, r, widths = n_types)), "plots/figS1_aim1_spearman.pdf", height = 65)
}

# ---- Figure 5 and S2–S5: Aim 2 measures in the layout of Fig 4 ------------------------------
# ref = "null": dashed line at the null baseline of the same measure (mean over arms, as Fig 4);
# a number: dashed line at that value; NULL: no line
aim2_fig <- function(metric, ylab, file, ref = "null", height = 115) {
  if (!has_tab("aim2_metrics.csv")) return(invisible())
  a <- read.csv(tab("aim2_metrics.csv"))
  a <- a[a$metric == metric, ]
  stopifnot(nrow(a) > 0)
  meth <- c("RCTD", "spatialDWLS", "MuSiC", "NNLS")
  pal <- c(RCTD = okabe_ito[["green"]], spatialDWLS = okabe_ito[["orange"]],
           MuSiC = okabe_ito[["blue"]], NNLS = okabe_ito[["vermillion"]])
  shp <- c(RCTD = 21, spatialDWLS = 24, MuSiC = 22, NNLS = 23)
  arm_lev <- c("anchor", "O", "Eprime", "E", "P", "Cminus")
  arm_lab <- c(anchor = "Anchor", O = "O", Eprime = "E′", E = "E", P = "P", Cminus = "C−")
  a$arm <- factor(arm_lab[a$dataset], levels = arm_lab[arm_lev])
  nb <- if (identical(ref, "null")) aggregate(mean ~ tissue + n_cells, a[a$method == "null baseline", ], mean)
  yref <- function(t, nc) if (is.numeric(ref)) ref else if (!is.null(nb)) nb$mean[nb$tissue == t & nb$n_cells == nc]
  a <- a[a$method %in% meth, ]
  a$method <- factor(a$method, levels = meth)
  cat(sprintf("%s: replicates per cell %s\n", metric, paste(range(a$n), collapse = "-")))
  one <- function(t, nc) {
    d <- a[a$tissue == t & a$n_cells == nc, ]
    d$tissue <- tissue_lab[[t]]
    p <- ggplot(d, aes(arm, mean))
    if (length(yref(t, nc))) p <- p + geom_hline(yintercept = yref(t, nc), linetype = "dashed",
                                                 linewidth = 0.35, colour = gray)
    p + geom_linerange(aes(ymin = q025, ymax = q975, colour = method), linewidth = 0.9, alpha = 0.35,
                       position = pd) +
      geom_errorbar(aes(ymin = mean - 2 * mcse, ymax = mean + 2 * mcse, colour = method), width = 0,
                    linewidth = 0.35, position = pd) +
      geom_point(aes(fill = method, shape = method), colour = ink, size = 1.6, stroke = 0.15, position = pd) +
      facet_grid(. ~ tissue) +
      scale_y_continuous(labels = y2) +
      meth_scales(meth, pal, shp) +
      labs(x = NULL, y = paste0(ylab, ", ", nc, " cells per spot")) +
      theme_fig() +
      theme(axis.text.x = element_text(face = "bold"))
  }
  row <- function(nc, tag) {
    d <- a[a$n_cells == nc, ]
    r <- range(c(d$q025, d$q975, unlist(lapply(tissues, yref, nc = nc))))
    tissue_row(setNames(lapply(tissues, one, nc = nc), tissues), tag, r)
  }
  save_fig(stack_rows(row(2, "a"), row(10, "b")), file, height = height)
}
# Heatmap, method x arm, one panel per tissue; rows of panels (a) 2 and (b) 10 cells per spot.
# Colours blue - white - red. type "share": values in %, white = 50 %; type "ratio": log scale, white = 1.
# The tiles give the mean over replicates; MCSE and percentiles are in aim2_metrics.csv
aim2_heat <- function(metric, type, legend, file, height = 88) {
  if (!has_tab("aim2_metrics.csv")) return(invisible())
  a <- read.csv(tab("aim2_metrics.csv"))
  meth <- c("RCTD", "spatialDWLS", "MuSiC", "NNLS")
  a <- a[a$metric == metric & a$method %in% meth, ]
  stopifnot(nrow(a) > 0)
  cat(sprintf("%s: replicates per cell %s, largest MCSE %.4f\n", metric, paste(range(a$n), collapse = "-"), max(a$mcse)))
  arm_lev <- c("anchor", "O", "Eprime", "E", "P", "Cminus")
  a$arm <- factor(a$dataset, levels = arm_lev, labels = c("Anchor", "O", "E′", "E", "P", "C−"))
  a$method <- factor(meth_lab[a$method], levels = rev(meth_lab[meth]))
  # blue - white - red (ColorBrewer RdBu, colour-blind safe), white at the middle of the scale
  rdbu <- c("#2166AC", "#67A9CF", "#D1E5F0", "#FFFFFF", "#FDDBC7", "#EF8A62", "#B2182B")
  if (type == "share") {
    a$z <- 100 * a$mean
    a$lab <- ifelse(a$z > 0 & a$z < 1, "<1", sprintf("%.0f", a$z))
    lim <- c(0, 100); b <- seq(0, 100, 25); bl <- b
  } else {
    a$z <- log2(a$mean)
    a$lab <- sprintf("%.2f", a$mean)
    lim <- c(-1, 1) * max(abs(a$z)); bl <- c(0.5, 1, 2); b <- log2(bl)
  }
  fill <- scale_fill_gradientn(colours = rdbu, limits = lim, breaks = b, labels = bl, name = legend)
  # white numbers on the dark tiles: where white has the higher contrast (WCAG relative luminance)
  v <- grDevices::col2rgb(scales::gradient_n_pal(rdbu)((a$z - lim[1]) / diff(lim))) / 255
  v <- ifelse(v <= 0.03928, v / 12.92, ((v + 0.055) / 1.055)^2.4)
  a$dark <- colSums(v * c(0.2126, 0.7152, 0.0722)) < 0.22
  one <- function(t, nc) {
    z <- a[a$tissue == t & a$n_cells == nc, ]
    z$tissue <- tissue_lab[[t]]
    ggplot(z, aes(arm, method, fill = z)) +
      geom_tile(colour = "white", linewidth = 0.6) +
      geom_text(aes(label = lab, colour = dark), size = fs_s / .pt, family = fig_font) +
      scale_colour_manual(values = c(`FALSE` = ink, `TRUE` = "white"), guide = "none") +
      fill +
      facet_grid(. ~ tissue) +
      scale_x_discrete(expand = c(0, 0)) + scale_y_discrete(expand = c(0, 0)) +
      labs(x = NULL, y = paste(nc, "cells per spot")) +
      theme_fig() +
      theme(axis.text.x = element_text(face = "bold"), axis.line = element_blank(), axis.ticks = element_blank(),
            panel.grid.major.y = element_blank(), legend.title = element_text(size = fs_s, colour = ink, vjust = 0.8),
            legend.key.width = unit(9, "mm"), legend.key.height = unit(2.2, "mm"))
  }
  row <- function(nc, tag) tissue_row(setNames(lapply(tissues, one, nc = nc), tissues), tag, NULL)
  save_fig(stack_rows(row(2, "a"), row(10, "b")), file, height = height)
}
fig5 <- function() aim2_heat("fail_rate", "share", "Failed spots (%)", "plots/fig5_aim2_failures.pdf")
figS2 <- function() aim2_fig("jsd", "JSD", "plots/figS2_aim2_jsd.pdf")
figS3 <- function() aim2_fig("rmse_umi", "RMSE, UMI-share truth", "plots/figS3_aim2_rmse_umi.pdf")
figS4 <- function() aim2_fig("rmse_common", "RMSE, common spots", "plots/figS4_aim2_rmse_common.pdf", ref = NULL)
figS5 <- function() aim2_heat("rmse_rel", "ratio", "RMSE / null baseline",
                               "plots/figS5_aim2_rmse_relative.pdf")

for (f in figs) get(f)()
