# klue_rule, klue_select_rule, the admissibility checks and klue_select.

# A candidate table: latent class models C = 1..length(lc_bic), then mixed logits
.cands <- function(lc_bic, mm_bic = numeric(0), entropy = NA, admissible = TRUE, k_lc = NULL, k_mm = NULL) {
  C <- seq_along(lc_bic)
  lc <- data.frame(model = "lcmnl", name = paste0("C", C), C = C, start = "clustering", converged = !is.na(lc_bic),
                   LL = NA_real_, k = if (is.null(k_lc)) 5L * C else k_lc, BIC = lc_bic,
                   entropy = rep_len(entropy, length(C)), admissible = rep_len(admissible, length(C)),
                   failed_checks = "", stringsAsFactors = FALSE)
  if (!length(mm_bic)) return(lc)
  mm <- data.frame(model = "mmnl", name = paste0("m", seq_along(mm_bic)), C = NA_integer_, start = "default",
                   converged = !is.na(mm_bic), LL = NA_real_, k = if (is.null(k_mm)) 10L else k_mm, BIC = mm_bic,
                   entropy = NA_real_, admissible = NA, failed_checks = "", stringsAsFactors = FALSE)
  rbind(lc, mm)
}

test_that("klue_rule checks its settings", {
  r <- klue_rule()
  expect_s3_class(r, "klue_rule"); expect_equal(r$C, 1:6); expect_equal(r$margin, 6); expect_equal(r$tie, "both")
  expect_error(klue_rule(C = 0:3), "whole numbers")
  expect_error(klue_rule(C = 1:6, C_cap = 4), "C_cap")
  expect_error(klue_rule(benchmarks = list(list())), "named list")
  expect_error(klue_rule(admissible = list(cost = 1)), "named list of functions")
  expect_error(klue_rule(starts = 60), "two numbers")
  expect_error(klue_rule(entropy_drop = 2), "between 0 and 1")
})

test_that("the reading and the model to report", {
  r <- klue_rule()
  d <- klue_select_rule(.cands(c(1000, 950, 940), 960), r)          # latent classes 20 points ahead
  expect_equal(c(d$C_bic, d$C_admissible, d$C), c(3, 3, 3)); expect_equal(d$reading, "discrete"); expect_equal(d$model, "lcmnl")
  expect_equal(d$lead, -20)
  d <- klue_select_rule(.cands(c(1000, 950, 940), c(990, 930)), r)   # the best mixed logit 10 points ahead
  expect_equal(d$reading, "continuous"); expect_equal(d$model, "mmnl"); expect_equal(d$benchmark, "m2"); expect_true(is.na(d$C))
  d <- klue_select_rule(.cands(c(900, 950), 920), r)                 # the MNL wins
  expect_equal(d$reading, "none"); expect_equal(d$model, "lcmnl"); expect_equal(d$C, 1L)
  d <- klue_select_rule(.cands(c(1000, 950), 953), r)                # within six points
  expect_equal(d$reading, "tie"); expect_equal(d$model, "both")
  r_k <- klue_rule(tie = "fewer_parameters")
  expect_equal(klue_select_rule(.cands(c(1000, 950), 953, k_mm = 8L), r_k)$model, "mmnl")    # 8 < 10 parameters
  expect_equal(klue_select_rule(.cands(c(1000, 950), 953, k_mm = 20L), r_k)$model, "lcmnl")
  d <- klue_select_rule(.cands(c(1000, 950)), r)                     # no benchmark
  expect_true(is.na(d$reading)); expect_equal(d$model, "lcmnl"); expect_equal(d$C, 2L)
  d <- klue_select_rule(.cands(c(1000, 950), NA), r)                 # the benchmark did not converge
  expect_equal(d$reading, "mmnl_failed"); expect_equal(d$model, "lcmnl")
})

test_that("the entropy and admissibility steps", {
  r <- klue_rule(entropy_drop = 0.1)
  d <- klue_select_rule(.cands(c(1000, 950, 940, 935), entropy = c(NA, 0.9, 0.85, 0.6)), r)   # falls 0.25 from 3 to 4
  expect_equal(c(d$C_bic, d$C_entropy, d$C), c(4, 3, 3))
  d <- klue_select_rule(.cands(c(1000, 950, 940, 935), entropy = c(NA, 0.9, 0.7, 0.5)), r)    # falls 0.2, then 0.2
  expect_equal(d$C_entropy, 2L)
  d <- klue_select_rule(.cands(c(1000, 950, 940, 935), admissible = c(TRUE, TRUE, FALSE, FALSE)), klue_rule())
  expect_equal(c(d$C_bic, d$C_admissible, d$C), c(4, 2, 2))
  expect_true(any(grepl("admissibility: C = 2", d$decided_by)))
  d <- klue_select_rule(.cands(c(1000, 950), admissible = FALSE), klue_rule())
  expect_true(is.na(d$C_admissible)); expect_equal(d$model, "none_admissible")
  expect_error(klue_select_rule(.cands(c(NA, NA)), klue_rule()), "no latent class model converged")
})

test_that("the extension starts at the top and stops after two failures or at the cap", {
  ext <- klue:::.extend_next
  r <- klue_rule(C = 1:3, C_cap = 6)
  expect_null(ext(c(`1` = 30, `2` = 20, `3` = 25), r))                     # lowest inside the range
  expect_equal(ext(c(`1` = 30, `2` = 20, `3` = 10), r), 4L)                # lowest at the top
  expect_equal(ext(c(`1` = 30, `2` = 20, `3` = 10, `4` = 12), r), 5L)      # one failure
  expect_null(ext(c(`1` = 30, `2` = 20, `3` = 10, `4` = 12, `5` = 11), r)) # two failures
  expect_null(ext(c(`1` = 6, `2` = 5, `3` = 4, `4` = 3, `5` = 2, `6` = 1), r))   # the cap
  expect_null(ext(c(`1` = 30, `2` = 20, `3` = 10), klue_rule(C = 1:3, C_cap = NULL)))
})

test_that("the admissibility checks", {
  p <- c(a_class1 = 1, a_class2 = -0.5, cost_class1 = -1, cost_class2 = -0.01, delta1 = 0)
  V <- diag(0.01, 5); dimnames(V) <- list(names(p), names(p))
  fit <- list(par = p, robust_vcov = V, vcov = V, C = 2L, model_type = "LCMNL", class_probs = c(0.96, 0.04),
              price = c("cost_class1", "cost_class2"))
  expect_false(klue_admit_cost()(fit))                                 # class 2: z = -0.1
  expect_true(klue_admit_cost(alpha = 0.5)(fit))
  expect_false(klue_admit_signs(c(a = 1))(fit))                        # class 2: a significantly negative
  expect_true(klue_admit_signs(c(a = -1, cost = -1), alpha = 1e-30)(fit))   # z = 10 is not beyond qnorm(1e-30) = -11.4
  expect_false(klue_admit_share(0.05)(fit)); expect_true(klue_admit_share(0.04)(fit))
  expect_error(klue_admit_signs(c(a = 2)), "1 and -1")
})

.sim_db <- function() klue_simulate(N_per_class = 150, T_tasks = 8, true_K = 2, separation = 2, heterogeneity = 0.1,
                                    seed = 9, dgp = klue_dgp(2, 3))$database

test_that("klue_select on simulated data: candidates, second starts, admissibility", {
  dgp <- klue_dgp(2, 3)
  rule <- klue_rule(C = 1:3, C_cap = NULL, benchmarks = list(), starts = c(3L, 2L),
                    admissible = list(cost = klue_admit_cost(), share = klue_admit_share(0.05)))
  s <- klue_select(.sim_db(), dgp, rule, verbose = FALSE)
  expect_equal(s$candidates$C, 1:3)
  expect_true(all(s$candidates$start %in% c("clustering", "random partition")))
  expect_equal(s$decision$C_bic, s$candidates$C[which.min(s$candidates$BIC)])
  expect_equal(s$decision$C_bic, 2L)                                   # two true classes, well separated
  expect_true(all(s$candidates$admissible[s$candidates$C <= 2]))
  expect_equal(s$decision$model, "lcmnl"); expect_true(is.na(s$decision$reading))
  expect_identical(klue_select_rule(s$candidates, rule), s$decision)   # the decision reruns from the table
})

test_that("klue_select extends C while the BIC falls at the top", {
  dgp <- klue_dgp(2, 3)
  s <- klue_select(.sim_db(), dgp, klue_rule(C = 1, C_cap = 4, benchmarks = list(), second_starts = FALSE), verbose = FALSE)
  bic <- stats::setNames(s$candidates$BIC, s$candidates$C)
  expect_true(max(s$candidates$C) >= 2)
  expect_null(klue:::.extend_next(bic, klue_rule(C = 1, C_cap = 4)))   # it stopped where the rule stops
})

test_that("klue_select with a mixed logit benchmark (Apollo)", {
  skip_on_cran(); skip_if_not_installed("apollo")
  dgp <- klue_dgp(2, 3)
  s <- klue_select(.sim_db(), dgp, klue_rule(C = 1:3, C_cap = NULL, starts = c(2L, 1L),
                                             benchmarks = list(independent = list(n_draws = 200))), verbose = FALSE)
  expect_equal(sum(s$candidates$model == "mmnl"), 1L)
  expect_true(s$decision$reading %in% c("discrete", "continuous", "none", "tie", "mmnl_failed"))
})

test_that("checks built in a loop keep their own settings", {
  p <- c(a_class1 = 1, a_class2 = -0.5, cost_class1 = -1, cost_class2 = -0.2, delta1 = 0)
  V <- diag(0.01, 5); dimnames(V) <- list(names(p), names(p))
  fit <- list(par = p, robust_vcov = V, vcov = V, C = 2L, model_type = "LCMNL", class_probs = c(0.5, 0.5),
              price = c("cost_class1", "cost_class2"))                 # class 2: z = -2
  checks <- list()
  for (a in c(0.5, 1e-6)) checks[[as.character(a)]] <- klue_admit_cost(alpha = a)
  expect_true(checks[["0.5"]](fit)); expect_false(checks[["1e-06"]](fit))
  shares <- list(); for (m in c(0.4, 0.6)) shares[[as.character(m)]] <- klue_admit_share(m)
  expect_true(shares[["0.4"]](fit)); expect_false(shares[["0.6"]](fit))
})

test_that("an inadmissible latent class side is never reported", {
  d <- klue_select_rule(.cands(c(900, 950), 920, admissible = FALSE), klue_rule())     # the MNL wins but fails
  expect_equal(d$reading, "none"); expect_equal(d$model, "none_admissible"); expect_true(is.na(d$C))
  d <- klue_select_rule(.cands(c(1000, 950), 953, admissible = FALSE), klue_rule())    # a tie, no admissible LC
  expect_equal(d$reading, "tie"); expect_equal(d$model, "mmnl")
  expect_true(any(grepl("so the mixed logit", d$decided_by)))
})

test_that("the extension continues when second starts move the BIC-best C to the top", {
  bic <- c(100, 90, 95, 88, 89, 91)                                   # clustering fits, by C
  fake_fit <- function(C) list(converged = TRUE, C = C, LL = -bic[C] / 2, k = 5L * C, BIC = bic[C])
  testthat::local_mocked_bindings(
    .check_database = function(...) invisible(TRUE),                    # the data are a stand-in: the fits are mocked
    klue_lcmnl = function(database, C, ...) fake_fit(C),
    .lcmnl_second_starts = function(database, dgp, lcmnl, rule, seed, say) {
      if (!is.null(lcmnl[["3"]]) && lcmnl[["3"]]$BIC == 95) lcmnl[["3"]]$BIC <- 85   # a better optimum at C = 3
      lcmnl
    })
  s <- klue_select(data.frame(), klue_dgp(2, 3), klue_rule(C = 1:3, C_cap = 6, benchmarks = list()), verbose = FALSE)
  expect_equal(s$candidates$C, 1:5)                                   # 4 and 5 fitted after C = 3 became the top minimum
  expect_equal(s$decision$C_bic, 3L)
})

test_that("a failing covariance refit leaves the fit as it was", {
  base <- list(converged = TRUE, C = 2L, LL = -500, k = 10L, BIC = 1000, start = "clustering")
  testthat::local_mocked_bindings(
    get_random_partition_starts = function(database, C, n_starts, seed, dgp, which = seq_len(n_starts))
      rep(list(list(betas = NULL, shares = NULL)), length(which)),
    estimate_lcmnl = function(database, C, start_betas = NULL, start_shares = NULL, dgp, start_par = NULL, vcov = TRUE, ...) {
      if (!is.null(start_par)) stop("singular")                          # the refit with the covariance
      list(converged = TRUE, C = C, LL = -400, par = c(a = 1), BIC = 800)
    })
  expect_warning(
    out <- klue:::.lcmnl_second_starts(data.frame(), klue_dgp(2, 3), list(`1` = modifyList(base, list(C = 1L, BIC = 1100)), `2` = base),
                                       klue_rule(starts = c(2L, 1L)), seed = 1, say = function(...) NULL),
    "failed in its covariance refit")
  expect_equal(out[["2"]]$LL, -500); expect_equal(out[["2"]]$start, "clustering")
  expect_equal(out[["2"]]$random_starts, 2L)
})

test_that("a subset of random-partition starts equals the same starts from the full set", {
  db <- .sim_db(); dgp <- klue_dgp(2, 3)
  full <- get_random_partition_starts(db, 2, n_starts = 5, seed = 3, dgp = dgp)
  expect_equal(get_random_partition_starts(db, 2, n_starts = 5, seed = 3, dgp = dgp, which = 4:5), full[4:5])
})
