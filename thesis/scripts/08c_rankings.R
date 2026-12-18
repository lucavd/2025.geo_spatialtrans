# 08c_rankings.R — Aim 2: scores of cell2location and agreement of the method rankings with the anchor
# (ADEMP §5.2, §5.3, §5.4, §7.2; DECISIONS 2026-10-30, 2026-11-03, 2026-11-04, 2026-12-07).
# Written 2026-12-17, before any estimate of cell2location was examined.
#
# Question    Does the ranking of the methods in arm P differ from the anchor more than in O and E′ (H3)?
# Unit (N)    Monte Carlo replicate: 118 for the CPU methods, the first 20 for cell2location (14 with alpha 20).
# Structure   Paired: all methods run on the same datasets of a replicate, all arms share its compositions.
#             One held-out donor per tissue, so the replicates do not describe other donors.
# Rule        Sign change of a pair = opposite signs in arm and anchor, both differences beyond 2 x MCSE.
#             H3 holds if the sign changes of P exceed those of O and those of E′. No P values.
# Family      10 pairs at 10 cells and 6 at 2 cells (no cell2location), 3 tissues = 48 comparisons per arm.
# Status      H3 confirmatory (rule fixed in ADEMP §5.4); sensitivity analyses descriptive.
#
# Details of the computation
#   - Each pair of methods uses the replicates that both have: 118 for CPU pairs, 20 for pairs with
#     cell2location. The order of a pair is the sign of its mean paired difference.
#   - tau = mean over pairs of the product of the two signs (Kendall); rank of a method = 1 + number of
#     methods with a lower error. A non-transitive order is reported, not corrected.
#   - W over the five arms E, P, C−, E′, O (the anchor is not an arm).
#   - MCSE of tau and W: bootstrap over replicates, B = 1,000, seed 42; the same replicates are sampled for
#     all arms, methods and conditions of a tissue, separately within and outside the cell2location replicates.
#
# Stages (working directory = thesis/):
#   Rscript scripts/08c_rankings.R score   numerical residues of cell2location (pre-registered check, stops
#                                          if above 1e-4), then its scores
#   Rscript scripts/08c_rankings.R rank    rankings, tau, W, sign changes, H3, sensitivity analyses
# Output: <TESI_DATA>/sim/main/<tissue>_c2l_metrics.csv, <tissue>_common5.csv;
#         plots/source_data/aim2_c2l_metrics.csv, aim2_c2l_null.csv, aim2_rank_{pairs,tau,ranks,h3}.csv

args <- commandArgs(trailingOnly = TRUE)
stage <- if (length(args) >= 1) args[1] else stop("stage: score or rank")
stopifnot(stage %in% c("score", "rank"))
data_dir <- Sys.getenv("TESI_DATA")
stopifnot("TESI_DATA non impostata" = nzchar(data_dir), dir.exists(data_dir))
stopifnot("Run from the thesis/ folder" = file.exists("thesis.Rproj"))
source("R/pilot_metrics.R")
tissues <- c("colon", "lymphoid", "brain")
hd_depth <- c(colon = 174, lymphoid = 62, brain = 121)
datasets <- c("anchor", "O", "Eprime", "E", "P", "Cminus")
arms <- datasets[-1]
cpu <- c("RCTD", "spatialDWLS", "MuSiC", "NNLS")
n_c2l <- c(`200` = 20L, `20` = 14L)
tol <- 1e-4
sim <- file.path(data_dir, "sim", "main"); out <- file.path("plots", "source_data")

# ---- score ------------------------------------------------------------------------------------------
read_props <- function(t, i, d, a, spots, types) {
  f <- file.path(data_dir, "c2l", "main", t, sprintf("r%03d", i), sprintf("c10_d%04d", hd_depth[[t]]), d,
                 sprintf("props_a%d.csv", a))
  if (!file.exists(f)) stop("missing ", f)
  p <- as.matrix(read.csv(f, row.names = 1, check.names = FALSE))
  if (!identical(rownames(p), spots) || !setequal(colnames(p), types)) stop("spots or types differ: ", f)
  p[, types, drop = FALSE]
}

if (stage == "score") {
  todo <- do.call(rbind, lapply(names(n_c2l), function(a) expand.grid(a = as.integer(a), d = datasets,
                                rep = seq_len(n_c2l[[a]]), tissue = tissues, stringsAsFactors = FALSE)))
  P <- vector("list", nrow(todo)); X <- list()
  for (t in tissues) for (i in seq_len(max(n_c2l))) {
    x <- readRDS(file.path(sim, t, sprintf("r%03d", i), sprintf("c10_d%04d.rds", hd_depth[[t]])))
    if (!all(datasets %in% names(x$truth_umi)) || x$meta$n_cells != 10) stop("unexpected dataset ", t, " ", i)
    X[[paste(t, i)]] <- x[c("truth", "truth_umi")]
  }
  for (k in seq_len(nrow(todo))) with(todo[k, ], {
    tr <- X[[paste(tissue, rep)]]$truth
    P[[k]] <<- read_props(tissue, rep, d, a, rownames(tr), colnames(tr))
  })
  # Pre-registered check of the numerical residues, before any score (ADEMP §7.2)
  res <- t(vapply(P, function(p) c(min(p, na.rm = TRUE), max(abs(rowSums(p) - 1), na.rm = TRUE), sum(!is.finite(p))), numeric(3)))
  cat(sprintf("cell2location: %d datasets; smallest proportion %.2e; largest |sum - 1| %.2e; missing values %d\n",
              nrow(todo), min(res[, 1]), max(res[, 2]), sum(res[, 3])))
  if (min(res[, 1]) < -tol || max(res[, 2]) > tol) stop("residue check FAILED: amendment needed before any result (ADEMP §7.2)")
  cat("Residue check PASS (tolerance 1e-4)\n")

  for (t in tissues) {
    R0 <- readRDS(file.path(data_dir, "derived", "reference", paste0(t, "_main.rds")))
    types <- R0$types_ref
    p_null <- null_props(lengths(R0$L_by_type))[types]
    p_umi <- vapply(R0$L_by_type, sum, numeric(1)); p_umi <- (p_umi / sum(p_umi))[types]
    rm(R0); invisible(gc())
    rows <- list(); com <- list()
    for (k in which(todo$tissue == t)) {
      i <- todo$rep[k]; d <- todo$d[k]; a <- todo$a[k]
      tr <- X[[paste(t, i)]]$truth; tu <- X[[paste(t, i)]]$truth_umi[[d]][, types]
      stopifnot(identical(colnames(tr), types))
      p <- clean_props(P[[k]], tol)
      fl <- fill_failed(p, p_null)
      rows[[length(rows) + 1]] <- data.frame(tissue = t, rep = i, n_cells = 10, dataset = d,
        method = if (a == 200) "cell2location" else "cell2location_a20", fail_rate = mean(failed_spots(p)),
        rmse = rmse(fl, tr), jsd = jsd(fl, tr), rmse_umi = rmse(fill_failed(p, p_umi), tu))
      if (a == 200) {   # sensitivity (a): spots returned by all five methods (rule of 05_deconvolve.R)
        est <- readRDS(file.path(sim, t, sprintf("r%03d", i), sprintf("est_c10_d%04d.rds", hd_depth[[t]])))$props[[d]]
        est <- c(est[cpu], list(cell2location = p))
        fs <- lapply(est, failed_spots); fs <- fs[!vapply(fs, all, logical(1))]
        ok <- !Reduce(`|`, fs)
        com[[length(com) + 1]] <- data.frame(tissue = t, rep = i, n_cells = 10, dataset = d, method = names(est),
          rmse_common = vapply(est, function(e) if (any(ok)) rmse(e[ok, ], tr[ok, ]) else NA_real_, numeric(1)))
      }
    }
    write.csv(do.call(rbind, rows), file.path(sim, paste0(t, "_c2l_metrics.csv")), row.names = FALSE)
    write.csv(do.call(rbind, com), file.path(sim, paste0(t, "_common5.csv")), row.names = FALSE)
  }
  cat("Scores written\n")
  quit(save = "no")
}

# ---- rank -------------------------------------------------------------------------------------------
rd <- function(suffix) do.call(rbind, lapply(tissues, function(t) {
  f <- file.path(sim, paste0(t, suffix)); if (file.exists(f)) read.csv(f) }))
m <- rd("_deconv_metrics.csv"); c2 <- rd("_c2l_metrics.csv"); co <- rd("_common5.csv"); d50 <- rd("_dwls50_metrics.csv")
stopifnot("run the score stage first" = !is.null(c2) && !is.null(co))
id <- c("tissue", "rep", "n_cells", "dataset", "method")
nb <- m[m$method == "null baseline", ]; m <- m[m$method %in% cpu, ]
n_rep <- max(m$rep)
stopifnot(n_rep == 118, nrow(m) == 118 * 3 * 2 * 6 * 4, !anyDuplicated(m[id]), !anyDuplicated(c2[id]),
          nrow(c2) == sum(n_c2l) * 3 * 6, !anyNA(c2$rmse), !anyNA(m$rmse))

take <- function(x, v, method = x$method) data.frame(x[id[1:4]], method = method, value = x[[v]])
c200 <- c2[c2$method == "cell2location", ]; c20 <- c2[c2$method == "cell2location_a20", ]
umi_out <- m$method %in% c("RCTD", "spatialDWLS")   # methods whose output is a share of UMI (ADEMP §3)
own <- take(m, "rmse"); own$value[umi_out] <- m$rmse_umi[umi_out]
in5 <- paste(m$n_cells, m$rep) %in% paste(10, seq_len(n_c2l[["200"]]))
L <- list(main = rbind(take(m, "rmse"), take(c200, "rmse")),
          jsd = rbind(take(m, "jsd"), take(c200, "jsd")),
          common_spots = rbind(take(m[!in5, ], "rmse_common"), take(co, "rmse_common")),
          own_truth = rbind(own, take(c200, "rmse")),
          alpha20 = rbind(take(m, "rmse"), take(c20, "rmse", "cell2location")))
L$first20 <- L$main[L$main$rep <= n_c2l[["200"]], ]
if (!is.null(d50)) L$dwls_ncell50 <- rbind(take(m[m$method != "spatialDWLS", ], "rmse"), take(d50, "rmse", "spatialDWLS"),
                                           take(c200, "rmse")) else cat("No results of 05c: n_cell = 50 left out\n")

kendall_w <- function(R) {   # R: methods x arms, ranks
  k <- nrow(R); a <- ncol(R); 12 * sum((rowSums(R) - a * (k + 1) / 2)^2) / (a^2 * (k^3 - k))
}
ranks <- function(s, pr, meth) vapply(meth, function(u) 1 + sum(s[pr[1, ] == u] > 0) + sum(s[pr[2, ] == u] < 0), numeric(1))
B <- 1000
out_p <- out_t <- out_r <- list()
for (an in names(L)) {
  z <- L[[an]]
  set.seed(42)
  for (t in tissues) {
    n_in <- if (an == "alpha20") n_c2l[["20"]] else n_c2l[["200"]]
    reps <- sort(unique(z$rep[z$tissue == t])); hi <- reps[reps > n_in]
    boot <- replicate(B, c(sample(n_in, replace = TRUE), hi[sample.int(length(hi), replace = TRUE)]))
    for (nc in c(2, 10)) {
      meth <- if (nc == 10) c(cpu, "cell2location") else cpu
      pr <- combn(meth, 2)
      D <- V <- list()
      for (d in datasets) {
        q <- z[z$tissue == t & z$n_cells == nc & z$dataset == d, ]
        v <- matrix(NA_real_, n_rep, length(meth), dimnames = list(NULL, meth))
        v[cbind(q$rep, match(q$method, meth))] <- q$value
        V[[d]] <- v; D[[d]] <- v[, pr[1, ], drop = FALSE] - v[, pr[2, ], drop = FALSE]
      }
      mD <- lapply(D, colMeans, na.rm = TRUE); nD <- lapply(D, function(x) colSums(!is.na(x)))
      se <- Map(function(x, n) apply(x, 2, sd, na.rm = TRUE) / sqrt(n), D, nD)
      stopifnot(all(is.finite(unlist(mD))), all(is.finite(unlist(se))))
      tau <- vapply(arms, function(d) mean(sign(mD[[d]]) * sign(mD$anchor)), numeric(1))
      R <- vapply(datasets, function(d) ranks(sign(mD[[d]]), pr, meth), numeric(length(meth)))
      bs <- apply(boot, 2, function(ix) {
        s <- lapply(D, function(x) sign(colMeans(x[ix, , drop = FALSE], na.rm = TRUE)))
        c(vapply(arms, function(d) mean(s[[d]] * s$anchor), numeric(1)),
          W = kendall_w(vapply(arms, function(d) ranks(s[[d]], pr, meth), numeric(length(meth)))))
      })
      for (d in datasets) {
        sc <- mD[[d]] * mD$anchor < 0 & abs(mD[[d]]) > 2 * se[[d]] & abs(mD$anchor) > 2 * se$anchor
        out_p[[length(out_p) + 1]] <- data.frame(analysis = an, tissue = t, n_cells = nc, dataset = d, method_1 = pr[1, ],
          method_2 = pr[2, ], n = nD[[d]], diff = mD[[d]], mcse = se[[d]], diff_anchor = mD$anchor, mcse_anchor = se$anchor,
          sign_change = unname(sc))
        out_r[[length(out_r) + 1]] <- data.frame(analysis = an, tissue = t, n_cells = nc, dataset = d, method = meth,
          rank = R[, d], transitive = !anyDuplicated(R[, d]))
      }
      dist <- vapply(arms, function(d) mean(abs(colMeans(V[[d]] - V$anchor, na.rm = TRUE))), numeric(1))
      qs <- apply(bs, 1, quantile, c(0.025, 0.975))
      out_t[[length(out_t) + 1]] <- data.frame(analysis = an, tissue = t, n_cells = nc, measure = c(rep("tau", 5), "W"),
        dataset = c(arms, "all arms"), value = c(tau, kendall_w(R[, arms])), mcse = apply(bs, 1, sd), q025 = qs[1, ], q975 = qs[2, ],
        mean_abs_diff = c(dist, NA))
    }
  }
}
pa <- do.call(rbind, out_p); ta <- do.call(rbind, out_t); ra <- do.call(rbind, out_r)
h3 <- aggregate(sign_change ~ dataset + analysis, pa[pa$dataset != "anchor", ], sum)
h3$n_pairs <- aggregate(sign_change ~ dataset + analysis, pa[pa$dataset != "anchor", ], length)$sign_change
num <- function(x) { i <- vapply(x, is.double, logical(1)); x[i] <- lapply(x[i], signif, 5); x }

# cell2location: means for the figures and paired difference from the null baseline (first 20 replicates)
mets <- c("rmse", "jsd", "rmse_umi", "fail_rate")
s <- do.call(rbind, lapply(mets, function(v) { g <- c2[c("tissue", "n_cells", "dataset", "method")]
  r <- do.call(data.frame, aggregate(c2[v], g, function(u) c(mean(u), sd(u) / sqrt(length(u)), length(u), quantile(u, c(0.025, 0.975)))))
  names(r)[5:9] <- c("mean", "mcse", "n", "q025", "q975"); cbind(metric = v, r) }))
k <- match(do.call(paste, c2[id[1:4]]), do.call(paste, nb[id[1:4]])); stopifnot(!anyNA(k))
nl <- do.call(rbind, lapply(split(seq_len(nrow(c2)), interaction(c2$tissue, c2$dataset, c2$method, drop = TRUE)), function(j)
  do.call(rbind, lapply(c("rmse", "rmse_umi"), function(v) { a <- c2[[v]][j]; b <- nb[[v]][k[j]]
    data.frame(truth = if (v == "rmse") "cells" else "UMI", c2[j[1], c("tissue", "n_cells", "dataset", "method")], n = length(j),
               rmse = mean(a), rmse_null = mean(b), ratio = mean(a) / mean(b), diff = mean(a - b), mcse = sd(a - b) / sqrt(length(j))) }))))
w <- function(x, f) write.csv(num(x), file.path(out, f), row.names = FALSE, quote = FALSE)
w(s, "aim2_c2l_metrics.csv"); w(nl, "aim2_c2l_null.csv")
w(pa[pa$dataset != "anchor", ], "aim2_rank_pairs.csv"); w(ta, "aim2_rank_tau.csv"); w(ra, "aim2_rank_ranks.csv"); w(h3, "aim2_rank_h3.csv")

cat("Sign changes against the anchor (of", unique(h3$n_pairs), "pairs):\n")
print(xtabs(sign_change ~ analysis + dataset, h3)[names(L), arms])
h <- with(h3[h3$analysis == "main", ], setNames(sign_change, dataset))
cat(sprintf("H3 (P above both O and E'): %s\n", if (h[["P"]] > h[["O"]] && h[["P"]] > h[["Eprime"]]) "supported" else "not supported"))
cat("Non-transitive orders:", sum(!ra$transitive[ra$method == "RCTD"]), "\n\nKendall tau with the anchor and W, main analysis:\n")
q <- ta[ta$analysis == "main", ]; q$txt <- sprintf("%.2f (%.2f)", q$value, q$mcse)
print(with(q, tapply(txt, list(paste(tissue, n_cells), dataset), c))[, c(arms, "all arms")], quote = FALSE)
