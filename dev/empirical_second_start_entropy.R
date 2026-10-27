#!/usr/bin/env Rscript
# =============================================================================
# dev/empirical_second_start_entropy.R
#
# Why. Where the LCMNL side of the second-start rule (dev/check_empirical_
# lcmnl_maxima.R) beats the clustering fit at a dataset's BIC-best C, that
# random-partition fit becomes the BIC-best LCMNL of Table tab:emp_summary
# (2026-10-27: Swiss route C = 6, Electricity C = 12, Swissmetro C = 12). The
# check stores its log-likelihood but not its posteriors, so the table's
# normalised entropy E of that fit is computed here.
#
# Design. From output/empirical_lcmnl_maxima.csv, take each dataset's BIC-best
# C after the check (C_best_checked) and, where the best admissible random-
# partition fit there is above the stored clustering fit by more than 0.01 LL,
# refit that start (rp_adm_start) exactly as the check drew and fitted it:
# get_random_partition_starts(db, C, n_starts = R_target, seed = SPECS seed + C),
# then estimate_lcmnl() by BFGS with RP_MAXIT = 2000 and no covariance. The
# refit must reproduce the stored LL to 1e-4, or the script stops. Datasets,
# adapters and loaders as in dev/check_empirical_lcmnl_maxima.R.
#
# Seeds. The same as the check (Mode 100, SwissRoute 200, Vittel 300,
# Electricity 400, Swissmetro 500, plus C). Deterministic.
#
# Run from the repository root, one core, about two minutes:
#   OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 \
#     nice -n 15 Rscript dev/empirical_second_start_entropy.R
# Writes: output/empirical_second_start_entropy.csv (dataset, C, start, LL,
#   LL in the check, BIC, ICL, normalised entropy E = 1 - H / (N ln C),
#   smallest class share, converged)
# =============================================================================

if (!file.exists("dev/empirical_second_start_entropy.R")) stop("run from the repository root")
suppressWarnings(suppressMessages(pkgload::load_all("klue", quiet = TRUE)))

SPECS <- list(
  Mode        = list(script = "R/empirical_mode_choice.R", skip = "mode.skip",
                     loader = "load_mode_choice_database", dgp = "MODE_DGP", seed = 100L),
  SwissRoute  = list(script = "R/empirical_swiss_route.R", skip = "swiss.skip",
                     loader = "load_swiss_database",       dgp = "SWISS_DGP", seed = 200L),
  Vittel      = list(script = "R/empirical_application.R", skip = "empirical.skip",
                     loader = "load_empirical_database",   dgp = "EMP_DGP",   seed = 300L),
  Electricity = list(script = "R/empirical_electricity.R", skip = "elec.skip",
                     loader = "load_electricity_database", dgp = "ELEC_DGP",  seed = 400L),
  Swissmetro  = list(script = "R/empirical_swissmetro.R",  skip = "sm.skip",
                     loader = "load_swissmetro_database",  dgp = "SM_DGP",    seed = 500L))
RP_MAXIT <- 2000L
TOL      <- 0.01

chk <- read.csv("output/empirical_lcmnl_maxima.csv", stringsAsFactors = FALSE)
rows <- chk[chk$C == chk$C_best_checked & is.finite(chk$LL_rp_adm) &
            chk$LL_rp_adm > chk$LL_stored + TOL, ]
out <- NULL
for (i in seq_len(nrow(rows))) {
  r <- rows[i, ]; s <- SPECS[[r$dataset]]
  options(structure(list(TRUE), names = s$skip))     # load the adapter, skip its autorun
  suppressWarnings(suppressMessages(source(s$script, local = FALSE)))
  db <- get(s$loader)(); dgp <- get(s$dgp)
  st <- get_random_partition_starts(db, r$C, n_starts = r$R_target, seed = s$seed + r$C, dgp = dgp)
  f  <- estimate_lcmnl(db, r$C, start_betas = st[[r$rp_adm_start]]$betas,
                       start_shares = st[[r$rp_adm_start]]$shares, dgp = dgp,
                       maxit = RP_MAXIT, vcov = FALSE)
  if (abs(f$LL - r$LL_rp_adm) > 1e-4)
    stop(sprintf("%s C = %d start %d: refit LL %.6f does not reproduce %.6f",
                 r$dataset, r$C, r$rp_adm_start, f$LL, r$LL_rp_adm))
  out <- rbind(out, data.frame(dataset = r$dataset, C = r$C, start = r$rp_adm_start,
                               LL = f$LL, LL_check = r$LL_rp_adm, BIC = f$BIC, ICL = f$ICL,
                               E = f$entropy_norm, min_share = min(f$class_probs),
                               converged = isTRUE(f$converged)))
  cat(sprintf("%-11s C = %2d: LL %.4f, BIC %.3f, ICL %.3f, E %.4f\n",
              r$dataset, r$C, f$LL, f$BIC, f$ICL, f$entropy_norm))
}
write.csv(out, "output/empirical_second_start_entropy.csv", row.names = FALSE)
cat("wrote output/empirical_second_start_entropy.csv\n")
