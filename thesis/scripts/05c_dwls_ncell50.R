# 05c_dwls_ncell50.R — sensitivity analysis (b) of ADEMP §7.2 point 5 (DECISIONS 2026-11-03): spatialDWLS
# with n_cell = 50 (Giotto default) on the datasets of the main run. The main analysis (n_cell = true
# cells per spot, 05_deconvolve.R) does not change. Written 2026-12-16, after the main results.
#
# Same datasets, references, cleaning, fill and truths as 05_deconvolve.R, and the same RNG sub-stream
# of the main spatialDWLS run, so the spot clusters are identical and only n_cell differs.
#
# Checks (the job stops if one fails):
#   N1. in replicate 1 the method is also rerun with the true n_cell, and must return the proportions
#       stored by 05_deconvolve.R (same failed spots, differences below 1e-8), for every dataset;
#   N2. spots have the genes of their reference; N3. cleaned rows have no negative value and sum to 1.
#
# Usage (working directory = thesis/; finished jobs are skipped, so the same command resumes):
#   Rscript scripts/05c_dwls_ncell50.R <tissue> [main|pilot] [n_rep] [workers]
# Output: <TESI_DATA>/sim/<mode>/<tissue>/r<rep>/dwls50_c<cells>_d<depth>.rds,
#         <TESI_DATA>/sim/<mode>/<tissue>_dwls50_metrics.csv and plots/source_data/dwls50_<tissue>.csv (main).

args <- commandArgs(trailingOnly = TRUE)
tissue <- if (length(args) >= 1) args[1] else "colon"
ref_mode <- if (length(args) >= 2) args[2] else "main"
n_rep <- if (length(args) >= 3) as.integer(args[3]) else 118L
workers <- if (length(args) >= 4) as.integer(args[4]) else 4L
stopifnot(tissue %in% c("colon", "lymphoid", "brain"), ref_mode %in% c("pilot", "main"))
data_dir <- Sys.getenv("TESI_DATA")
stopifnot("TESI_DATA non impostata" = nzchar(data_dir), dir.exists(data_dir))
stopifnot("Run from the thesis/ folder" = file.exists("thesis.Rproj"))

src <- c("R/simulate_spots.R", "R/arm_p.R", "R/deconvolve.R", "R/pilot_metrics.R")
suppressPackageStartupMessages(library(Matrix)); for (f in src) source(f)
R0 <- readRDS(file.path(data_dir, "derived", "reference", sprintf("%s_%s.rds", tissue, ref_mode)))
sim_dir <- file.path(data_dir, "sim", ref_mode, tissue)
types <- R0$types_ref
p_null <- null_props(lengths(R0$L_by_type))[types]
p_null_umi <- vapply(R0$L_by_type, sum, numeric(1)); p_null_umi <- (p_null_umi / sum(p_null_umi))[types]
L_ref <- Matrix::colSums(R0$ref)
R0 <- R0[c("ref", "ref_meta")]; invisible(gc())   # only what the workers need
# As in 05_deconvolve.R: dataset slots, condition order and method number set the RNG sub-stream
slot <- c(anchor = 1, E = 2, Cminus = 3, Eprime = 4, O = 5, P = 6, G = 7)
mi_dwls <- 4
hd_depth <- c(colon = 174, lymphoid = 62, brain = 121)
cond_keys <- sprintf("c%02d_d%04d", c(2, 10), hd_depth[[tissue]])
jobs <- expand.grid(cond = cond_keys, rep = seq_len(n_rep), stringsAsFactors = FALSE)
need <- file.path(sim_dir, sprintf("r%03d", jobs$rep), paste0("est_", jobs$cond, ".rds"))
if (!all(file.exists(need))) stop(sum(!file.exists(need)), " results of 05_deconvolve.R are missing")

substream <- function(seed, k) { for (j in seq_len(k)) seed <- parallel::nextRNGSubStream(seed); seed }

run_job <- function(r) {
  key <- jobs$cond[r]; i <- jobs$rep[r]
  rd <- file.path(sim_dir, sprintf("r%03d", i))
  f_out <- file.path(rd, paste0("dwls50_", key, ".rds"))
  if (file.exists(f_out)) return(readRDS(f_out)$metrics)
  x <- readRDS(file.path(rd, paste0(key, ".rds")))
  main <- readRDS(file.path(rd, paste0("est_", key, ".rds")))
  sp <- rownames(x$truth); nc <- x$meta$n_cells; ci <- match(key, cond_keys)
  rows <- list(); props <- list()
  for (d in names(x$counts)) {
    if (d == "P") {
      RP <- reference_p_from_world(readRDS(file.path(rd, "world_p.rds")), R0$ref_meta, L_ref, colnames(R0$ref))
      ref <- RP$ref; meta <- RP$ref_meta
    } else { ref <- R0$ref; meta <- R0$ref_meta }
    spots <- x$counts[[d]]
    if (!identical(rownames(spots), rownames(ref))) stop("N2: ", d)
    run <- function(n_cell) {
      assign(".Random.seed", substream(x$meta$rep_seed, 1000 + 100 * ci + 10 * slot[[d]] + mi_dwls), envir = .GlobalEnv)
      out <- tryCatch(run_dwls(spots, ref, meta$cell_type, n_cell = n_cell),
                      error = function(e) list(prop = NULL, seconds = NA, error = conditionMessage(e)))
      p <- if (is.null(out$prop)) matrix(NA_real_, length(sp), length(types), dimnames = list(sp, types))
           else complete_prop(out$prop, sp, types)
      list(p = clean_props(p), seconds = out$seconds, error = if (is.null(out$error)) NA else out$error)
    }
    p_main <- main$props[[d]]$spatialDWLS
    if (i == 1) {
      chk <- run(nc)$p
      if (!identical(unname(is.na(chk)), unname(is.na(p_main)))) stop("N1 failed spots: ", d)
      dif <- abs(chk - p_main)
      if (any(dif > 1e-8, na.rm = TRUE)) stop("N1 values: ", d, ", max difference ", signif(max(dif, na.rm = TRUE), 2))
    }
    o <- run(50); p <- o$p; okr <- !failed_spots(p)
    if (any(okr) && (any(p[okr, ] < 0) || any(abs(rowSums(p[okr, , drop = FALSE]) - 1) > 1e-12))) stop("N3: ", d)
    fl <- fill_failed(p, p_null); tu <- x$truth_umi[[d]][, types]
    mm <- main$metrics[main$metrics$dataset == d & main$metrics$method == "spatialDWLS", ]
    rows[[d]] <- data.frame(tissue = tissue, rep = i, n_cells = nc, dataset = d, method = "spatialDWLS_n50",
      seconds = o$seconds, error = o$error, fail_rate = mean(!okr), rmse = rmse(fl, x$truth), jsd = jsd(fl, x$truth),
      rmse_umi = rmse(fill_failed(p, p_null_umi), tu), rmse_main = mm$rmse, fail_main = mm$fail_rate,
      checked = i == 1, stringsAsFactors = FALSE)
    props[[d]] <- p
  }
  met <- do.call(rbind, rows); rownames(met) <- NULL
  tmp <- paste0(f_out, ".tmp"); saveRDS(list(metrics = met, props = props), tmp); file.rename(tmp, f_out)
  met
}

cat(sprintf("[%s, %s] %d jobs, %d workers, %s\n", tissue, ref_mode, nrow(jobs), workers, format(Sys.time())))
t0 <- proc.time()[["elapsed"]]
Sys.setenv(OPENBLAS_NUM_THREADS = "1", OMP_NUM_THREADS = "1")
cl <- parallel::makeCluster(workers, setup_strategy = "sequential")
lib <- .libPaths()
invisible(parallel::clusterCall(cl, function(lib) { .libPaths(lib); RNGkind("L'Ecuyer-CMRG"); NULL }, lib))
parallel::clusterExport(cl, c("R0", "sim_dir", "slot", "mi_dwls", "types", "p_null", "p_null_umi", "L_ref",
                              "cond_keys", "jobs", "substream", "run_job", "tissue", "src"))
invisible(parallel::clusterEvalQ(cl, { suppressPackageStartupMessages(library(Matrix)); for (f in src) source(f); NULL }))
safe <- function(r) tryCatch(run_job(r), error = function(e) paste("ERROR job", r, conditionMessage(e)))
# Replicate 1 first: if the rerun with the true n_cell differs from the main run, stop before the rest
first <- parallel::parLapplyLB(cl, which(jobs$rep == 1), safe, chunk.size = 1)
e1 <- unlist(Filter(is.character, first))
if (length(e1)) { cat(e1, sep = "\n"); parallel::stopCluster(cl); stop("replicate 1 failed a check") }
cat(sprintf("N1 passed: main run reproduced in replicate 1 (%.1f min)\n", (proc.time()[["elapsed"]] - t0) / 60))
rest <- parallel::parLapplyLB(cl, which(jobs$rep > 1), safe, chunk.size = 1)
parallel::stopCluster(cl)
errs <- unlist(Filter(is.character, rest))
if (length(errs)) { cat(head(errs, 10), sep = "\n"); stop(length(errs), " jobs failed") }
m <- do.call(rbind, c(first, rest))
m <- m[order(m$rep, m$n_cells), ]
write.csv(m, file.path(dirname(sim_dir), paste0(tissue, "_dwls50_metrics.csv")), row.names = FALSE)

# Summary: mean RMSE and failure rate with the true n_cell and with 50, and the paired difference
g <- interaction(m$dataset, m$n_cells, drop = TRUE)
s <- do.call(rbind, lapply(split(m, g), function(z) { D <- z$rmse - z$rmse_main; n <- nrow(z)
  data.frame(tissue = tissue, n_cells = z$n_cells[1], dataset = z$dataset[1], n = n,
    rmse_true_n = mean(z$rmse_main), rmse_50 = mean(z$rmse), mcse_50 = sd(z$rmse) / sqrt(n),
    diff = mean(D), mcse_diff = sd(D) / sqrt(n), jsd_50 = mean(z$jsd), rmse_umi_50 = mean(z$rmse_umi),
    fail_true_n = mean(z$fail_main), fail_50 = mean(z$fail_rate)) }))
s <- s[order(s$n_cells, match(s$dataset, names(slot))), ]; rownames(s) <- NULL
if (ref_mode == "main") write.csv(format(s, digits = 5), file.path("plots", "source_data", paste0("dwls50_", tissue, ".csv")),
                                  row.names = FALSE, quote = FALSE)
s[5:13] <- round(s[5:13], 4); print(s[c(2:6, 8, 9, 12, 13)], row.names = FALSE)
cat(sprintf("Runs with an error: %d of %d. Done in %.1f min\n", sum(!is.na(m$error)), nrow(m), (proc.time()[["elapsed"]] - t0) / 60))
