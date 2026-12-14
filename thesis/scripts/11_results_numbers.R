# 11_results_numbers.R — prints the numbers quoted in the Results chapter (writing/03_results.md) that are
# not in the figure tables of plots/source_data/. Read-only on finished result files; no new analysis.
# Summaries per tissue: median [min-max] over cell types of the mean over held-out donors (E′: donor pairs;
# C− and P: also over repetitions), the same aggregation as Fig 1 (scripts/10_figures.R).
# Inputs (TESI_DATA): derived/aim1/<tissue>_main_aim1_{summary,fidelity,p_silhouette,p_dist}.csv (07_aim1.R);
#                     derived/pilot/colon_crule_pilot_rmse_pairs.csv (06b_pilot_nsim.R);
#                     derived/reference/<tissue>_main.rds (03_reference.R; μ^E for the between-type correlation).
# Usage (working directory = thesis/):  Rscript scripts/11_results_numbers.R

data_dir <- Sys.getenv("TESI_DATA")
stopifnot("TESI_DATA non impostata" = nzchar(data_dir), dir.exists(data_dir))
tissues <- c("colon", "lymphoid", "brain")
a <- file.path(data_dir, "derived", "aim1")
rd <- function(t, s) read.csv(file.path(a, sprintf("%s_main_aim1_%s.csv", t, s)))
f <- function(v) sprintf("%.3f [%.3f-%.3f]", median(v), min(v), max(v))

# Methods §2.8.3: share of method pairs (arms E and anchor) whose mean RMSE differs by at least
# δ = 0.02, colon pilot at 175 UMI per cell (lymph node and brain: their *_hd_s100_pilot_nsim.csv)
pp <- read.csv(file.path(data_dir, "derived", "pilot", "colon_crule_pilot_rmse_pairs.csv"))
h <- pp[pp$depth == 175, ]
m <- h$dataset %in% c("E", "anchor")
cat(sprintf("Colon pilot 175 UMI: max SD_upper(D) %.4f; pairs >= 0.02: %.3f of %d\n\n",
            max(h$sd_diff_upper), mean(abs(h$mean_diff[m]) >= 0.02), sum(m)))

for (t in tissues) {
  cat("=====", t, "\n")
  s <- rd(t, "summary")
  x <- rd(t, "fidelity")
  kc <- grep("^jaccard_k", names(x), value = TRUE)
  cat("Largest MCSE of the C− Pearson:", signif(max(s$mcse_pearson[s$arm == "Cminus"], na.rm = TRUE), 2), "\n")
  for (r in c("E", "Eprime", "Cminus")) {
    z <- aggregate(cbind(spearman, silhouette, silhouette_target) ~ cell_type, s[s$arm == r, ], mean)
    cat(sprintf("%-6s n types %2d | Spearman %s | silhouette %s | real held-out cells %s\n", r, nrow(z),
                f(z$spearman), f(z$silhouette), f(z$silhouette_target)))
    y <- aggregate(x[x$arm == r, kc], list(cell_type = x$cell_type[x$arm == r]), mean)
    cat("       Jaccard median over types,", paste(sprintf("%s %.3f", sub("jaccard_", "", kc),
                                                          apply(y[kc], 2, median)), collapse = ", "), "\n")
  }
  p <- aggregate(cbind(silhouette, silhouette_target) ~ cell_type, rd(t, "p_silhouette"), mean)
  cat(sprintf("P      n types %2d | silhouette %s | real held-out cells %s\n", nrow(p), f(p$silhouette),
              f(p$silhouette_target)))
  d <- rd(t, "p_dist")
  k <- c("ks_mean_target", "ks_mean_E", "ks_fc_target", "ks_fc_E")
  cat("P KS distance (mean):", paste(sprintf("%s %.3f", k, colMeans(d[k])), collapse = ", "), "\n")
  for (v in c("mean", "fc")) for (src in c("P", "target", "E")) {
    q <- grep(sprintf("^%s_%s_q", v, src), names(d), value = TRUE)
    cat(sprintf("  %-4s %-6s %s\n", v, src, paste(sprintf("%s %.2f", sub(".*_", "", q), colMeans(d[q])), collapse = ", ")))
  }
  # Similarity between cell types (descriptive, added 2026-12-14 to read the C− silhouette): Pearson
  # correlation of the log-profiles log(1 + 10^4 μ) between the profiles of different types, over the
  # retained genes, for μ^E (all types with ≥ 50 training cells) and for one C− permutation of μ^E
  # (gene labels permuted independently within each type, as in arm C−; seed 42). Reported: median and
  # range over all pairs of types, and per type the correlation with its most similar other type.
  R0 <- readRDS(file.path(data_dir, "derived", "reference", sprintf("%s_main.rds", t)))
  muE <- as.matrix(R0$mu_E[, R0$types_ref])
  set.seed(42)
  muC <- apply(muE, 2, sample)
  for (src in c("E", "Cminus")) {
    cc <- cor(log1p(1e4 * if (src == "E") muE else muC))
    off <- cc[upper.tri(cc)]
    diag(cc) <- NA
    cat(sprintf("Between-type correlation %-6s (%d types): all pairs %s | most similar other type %s\n",
                src, ncol(cc), f(off), f(apply(cc, 1, max, na.rm = TRUE))))
  }
  rm(R0); invisible(gc())
}
