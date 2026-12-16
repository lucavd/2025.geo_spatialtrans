# 08b_null_differences.R — RMSE of every method against the null baseline (ADEMP §5.2, DECISIONS 2026-11-04):
# paired difference RMSE(method) − RMSE(null baseline) within each replicate, with its MCSE = SD / sqrt(n),
# and the ratio of the two mean RMSE. On the share of cells (main) and on the share of UMI (sensitivity).
# Read-only on the finished results of 05_deconvolve.R; spatialDWLS with n_cell = 50 is added where
# 05c_dwls_ncell50.R has been run. Takes seconds and little memory.
# Usage (working directory = thesis/):  Rscript scripts/08b_null_differences.R
# Output: plots/source_data/aim2_null_differences.csv

data_dir <- Sys.getenv("TESI_DATA")
stopifnot("TESI_DATA non impostata" = nzchar(data_dir), dir.exists(data_dir))
stopifnot("Run from the thesis/ folder" = file.exists("thesis.Rproj"))
cols <- c("tissue", "rep", "n_cells", "dataset", "method", "rmse", "rmse_umi")
rd <- function(t) {
  f <- file.path(data_dir, "sim", "main", paste0(t, c("_deconv_metrics.csv", "_dwls50_metrics.csv")))
  do.call(rbind, lapply(f[file.exists(f)], function(x) read.csv(x)[cols]))
}
m <- do.call(rbind, lapply(c("colon", "lymphoid", "brain"), rd))
key <- function(z) paste(z$tissue, z$rep, z$n_cells, z$dataset)
nb <- m[m$method == "null baseline", ]; m <- m[m$method != "null baseline", ]
stopifnot(!anyDuplicated(key(nb)), all(key(m) %in% key(nb)), !anyNA(m$rmse), !anyNA(m$rmse_umi))
i <- match(key(m), key(nb))
g <- interaction(m$tissue, m$n_cells, m$dataset, m$method, drop = TRUE)
one <- function(v, truth) do.call(rbind, lapply(split(seq_len(nrow(m)), g), function(k) {
  a <- m[[v]][k]; b <- nb[[v]][i[k]]; D <- a - b
  data.frame(truth = truth, m[k[1], c("tissue", "n_cells", "dataset", "method")], n = length(k),
             rmse = mean(a), rmse_null = mean(b), ratio = mean(a) / mean(b), diff = mean(D), mcse = sd(D) / sqrt(length(k)))
}))
r <- rbind(one("rmse", "cells"), one("rmse_umi", "UMI")); rownames(r) <- NULL
r$beyond_2mcse <- abs(r$diff) > 2 * r$mcse
num <- c("rmse", "rmse_null", "ratio", "diff", "mcse"); r[num] <- lapply(r[num], signif, 5)
write.csv(r, file.path("plots", "source_data", "aim2_null_differences.csv"), row.names = FALSE, quote = FALSE)
cat(sprintf("%d rows; replicates %s; largest MCSE %.4f\n", nrow(r), paste(range(r$n), collapse = "-"), max(r$mcse)))
cat("Better than the null baseline beyond 2 MCSE (share of cells), by dataset:\n")
z <- r[r$truth == "cells", ]; print(table(z$dataset, factor(ifelse(!z$beyond_2mcse, "tie", ifelse(z$diff < 0, "better", "worse")))))
cat("Ties:\n"); print(z[!z$beyond_2mcse, c("tissue", "n_cells", "dataset", "method", "ratio", "diff", "mcse")], row.names = FALSE)
