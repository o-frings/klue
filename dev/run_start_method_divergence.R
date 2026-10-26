# =============================================================================
# START-METHOD DIVERGENCE: the six clustering starts fitted separately
# =============================================================================
# Purpose. The workflow keeps the best of six clustering starts. This script
# fits each of the six starts separately, at full precision, on the 36
# starting-value (H1) conditions under both designs and records every method's
# log-likelihood, so that the paper can say how often the methods agree, which
# of them reach the best solution, and how far apart they land.
#
# Data. The same conditions, seeds and designs as the H1 convergence test
# (studies/klue_studies.R, klue_study_convergence): .h1_conditions(40) gives
# the 36 conditions (K* in {3,4,5} x kappa in {0.50,0.75,1.00} x sigma in
# {0.15,0.25} x 2 replications), the data seed is .cond_seed(K, kappa, sigma,
# rep), the blocked design is klue_design(48, 4) at its default seed 20240601
# and the randomised design has T = 20 tasks (design = NULL). Check: the best
# of the six log-likelihoods is compared with the multistart log-likelihood
# that the H1 ablation stored for the same condition (rp_LL in
# output/init_ablation_blocked.csv and output/init_ablation.rds); the
# discrepancies are reported in the summary.
#
# Starts and fits. get_all_starts(screen = FALSE): k-means (25 restarts under
# klue's internal seed 123), mclust at its defaults, PAM and the three
# linkages on Euclidean distances. Each start is fitted with
# estimate_lcmnl(maxit = 500, reltol = 1e-10, vcov = FALSE), the full-
# precision path of the published results (options(klue.screen = FALSE)).
#
# Output. output/start_method_divergence.csv, one row per design x condition x
# method (LL, converged, seconds), and output/start_method_divergence_summary.txt
# (per-method success and win shares, agreement and spread, by design and
# design factor). Same output at any KLUE_CORES (conditions are independent).
#
# Run from the repository root:  KLUE_CORES=4 Rscript dev/run_start_method_divergence.R
# Runtime: about ten minutes on 4 cores (72 conditions x 6 fits).
#
# Author: Oliver Frings, 2026-10-26
# =============================================================================

suppressMessages(suppressWarnings(pkgload::load_all("klue", quiet = TRUE)))
source("studies/klue_studies.R")
options(klue.screen = FALSE)
options(klue.cores = 1L)   # no nested parallelism inside the fits
n_cores <- if (nzchar(Sys.getenv("KLUE_CORES"))) as.integer(Sys.getenv("KLUE_CORES")) else 4L
OUT <- "output"
dgp <- DGP_DEFAULT
TOL_AGREE <- 0.1      # the paper's "at the global maximum" tolerance (LL)
TOL_TIE   <- 1e-4     # klue's n_same_optimum tolerance

conds  <- .h1_conditions(40)
DESIGN <- klue_design(n_cards = 48L, n_blocks = 4L, dgp = dgp)
grid   <- expand.grid(cond = seq_len(nrow(conds)), design = c("blocked", "randomised"),
                      stringsAsFactors = FALSE)

run_one <- function(j) {
  i <- grid$cond[j]; dn <- grid$design[j]
  tK <- conds$true_K[i]; kap <- conds$kappa[i]; sig <- conds$sigma[i]; rp <- conds$rep[i]
  seed <- .cond_seed(tK, kap, sig, rp)
  data <- klue_simulate(N_per_class = 150, T_tasks = 20L, true_K = tK,
                        separation = kap, heterogeneity = sig, seed = seed,
                        dgp = dgp, design = if (dn == "blocked") DESIGN else NULL)
  starts <- get_all_starts(data$database, tK, dgp = dgp, screen = FALSE)
  rows <- lapply(KLUE_CLUSTER_METHODS, function(m) {
    st <- starts[[m]]
    if (is.null(st)) return(data.frame(method = m, LL = NA_real_, converged = FALSE, secs = NA_real_))
    t <- system.time(fit <- tryCatch(
      estimate_lcmnl(data$database, tK, start_betas = st$betas, start_shares = st$shares,
                     dgp = dgp, maxit = MAX_ITER, reltol = 1e-10, vcov = FALSE),
      error = function(e) NULL))[3]
    data.frame(method = m,
               LL = if (is.null(fit)) NA_real_ else fit$LL,
               converged = if (is.null(fit)) FALSE else isTRUE(fit$converged),
               secs = unname(t))
  })
  cbind(design = dn, cond = i, true_K = tK, kappa = kap, sigma = sig, rep = rp,
        seed = seed, do.call(rbind, rows))
}

t0 <- Sys.time()
res <- parallel::mclapply(seq_len(nrow(grid)), run_one, mc.cores = n_cores)
bad <- vapply(res, inherits, TRUE, "try-error")
if (any(bad)) stop("failed conditions: ", paste(which(bad), collapse = ", "))
df <- do.call(rbind, res)
write.csv(df, file.path(OUT, "start_method_divergence.csv"), row.names = FALSE)
saveRDS(df, file.path(OUT, "start_method_divergence.rds"))

# ---- summary ----------------------------------------------------------------
ref <- list(blocked = read.csv(file.path(OUT, "init_ablation_blocked.csv")),
            randomised = readRDS(file.path(OUT, "init_ablation.rds")))
sink(file.path(OUT, "start_method_divergence_summary.txt"))
cat("=== START-METHOD DIVERGENCE (", format(Sys.time(), "%Y-%m-%d %H:%M"), ") ===\n", sep = "")
cat(sprintf("72 design x condition cells, %d fits, %.1f min on %d cores\n\n",
            nrow(df), as.numeric(difftime(Sys.time(), t0, units = "mins")), n_cores))
for (dn in c("blocked", "randomised")) {
  d <- df[df$design == dn, ]
  byc <- split(d, d$cond)
  best <- sapply(byc, function(x) max(x$LL, na.rm = TRUE))
  # data check against the stored multistart LL (same row order as .h1_conditions)
  r <- ref[[dn]]; stopifnot(nrow(r) == 36)
  chk <- data.frame(cond = as.integer(names(byc)), best = best,
                    ref = r$rp_LL[as.integer(names(byc))],
                    K_ok = conds$true_K[as.integer(names(byc))] == r$K[as.integer(names(byc))])
  chk$diff <- chk$best - chk$ref
  cat(sprintf("---- %s design ----\n", dn))
  cat(sprintf("check vs stored multistart LL (rp_LL): K matches in %d/36; best-of-six minus stored: min %.4f, median %.4f, max %.4f; |diff| > 0.01 in %d conditions\n",
              sum(chk$K_ok), min(chk$diff), median(chk$diff), max(chk$diff), sum(abs(chk$diff) > 0.01)))
  at_best <- t(sapply(byc, function(x) { b <- max(x$LL, na.rm = TRUE); setNames(!is.na(x$LL) & x$LL >= b - TOL_AGREE, x$method) }))
  tie     <- t(sapply(byc, function(x) { b <- max(x$LL, na.rm = TRUE); setNames(!is.na(x$LL) & x$LL >= b - TOL_TIE, x$method) }))
  first_max <- sapply(byc, function(x) x$method[which.max(x$LL)])
  unique_best <- sapply(byc, function(x) { o <- sort(x$LL, decreasing = TRUE); if (length(o) > 1 && o[1] - o[2] > TOL_AGREE) x$method[which.max(x$LL)] else NA })
  spread <- sapply(byc, function(x) max(x$LL, na.rm = TRUE) - min(x$LL, na.rm = TRUE))
  n_at_best <- rowSums(at_best)
  cat("\nper method: share of the 36 conditions at the best of six (within 0.1 LL), unique best (ahead by > 0.1), and first-max win share\n")
  print(data.frame(at_best = round(100 * colMeans(at_best), 1),
                   unique_best = round(100 * sapply(KLUE_CLUSTER_METHODS, function(m) mean(!is.na(unique_best) & unique_best == m)), 1),
                   first_max_win = round(100 * sapply(KLUE_CLUSTER_METHODS, function(m) mean(first_max == m)), 1),
                   converged = round(100 * sapply(KLUE_CLUSTER_METHODS, function(m) mean(d$converged[d$method == m])), 1)))
  cat(sprintf("\nagreement: all six within 0.1 LL in %d/36 conditions; mean methods at best %.2f; at least two methods tied within 1e-4 in %d/36\n",
              sum(n_at_best == 6), mean(n_at_best), sum(rowSums(tie) >= 2)))
  cat(sprintf("spread (best minus worst LL): median %.2f, mean %.2f, max %.2f; conditions with spread > 1 LL: %d, > 10 LL: %d\n",
              median(spread), mean(spread), max(spread), sum(spread > 1), sum(spread > 10)))
  cat("\nby design factor: mean methods at best (of 6), mean spread, share of conditions with all six at best\n")
  for (f in c("true_K", "kappa", "sigma")) {
    v <- conds[[f]][as.integer(names(byc))]
    tab <- data.frame(level = sort(unique(v)),
                      methods_at_best = round(tapply(n_at_best, v, mean), 2),
                      mean_spread = round(tapply(spread, v, mean), 2),
                      all_six = round(100 * tapply(n_at_best == 6, v, mean), 0))
    cat(f, ":\n"); print(tab, row.names = FALSE)
  }
  cat("\nper method at-best share by K*:\n")
  print(round(100 * apply(at_best, 2, function(col) tapply(col, conds$true_K[as.integer(names(byc))], mean)), 0))
  cat("\n")
}
sink()
cat(readLines(file.path(OUT, "start_method_divergence_summary.txt")), sep = "\n")
