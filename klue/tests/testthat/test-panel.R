# The panel layout the likelihood relies on (each respondent's tasks in
# consecutive rows, the same number for everyone), and starts that all fail.

.panel_data <- function() {
  dgp <- klue_dgp(n_generic = 2, n_alternatives = 3, labels = c("a1", "a2", "cost"))
  set.seed(3); db <- klue:::.build_attr_database(120, 5, dgp)$database
  db <- klue_simulate_choices(db, klue_population(rbind(c(1, .5, -1), c(-.5, 1, -.3)), shares = c(.6, .4))(120), dgp)
  list(db = db, dgp = dgp)
}

test_that("rows not grouped by respondent stop, for the latent class model, the MNL and EM", {
  p <- .panel_data(); tm <- p$db[order(p$db$TASK, p$db$ID), ]
  for (C in 1:2) expect_error(suppressMessages(klue_lcmnl(tm, C, dgp = p$dgp)), "consecutive rows")
  expect_error(suppressMessages(klue_lcmnl(tm, 2, dgp = p$dgp, estimator = "em")), "consecutive rows")
  expect_error(klue:::compute_rp_features(tm, p$dgp), "consecutive rows")
})

test_that("an unbalanced panel stops and names the range of tasks", {
  p <- .panel_data(); set.seed(4); ub <- p$db[sort(sample(nrow(p$db), 500)), ]
  expect_error(suppressMessages(klue_lcmnl(ub, 2, dgp = p$dgp)), "same number of tasks \\(here [0-9]+ to 5\\)")
  expect_error(klue:::compute_onehot_features(ub, p$dgp), "same number of tasks")
})

test_that("IDs need not be 1..N", {
  p <- .panel_data()
  a <- suppressMessages(klue_lcmnl(p$db, 2, dgp = p$dgp))
  b <- suppressMessages(klue_lcmnl(transform(p$db, ID = ID * 3L + 7L), 2, dgp = p$dgp))
  expect_equal(b$LL, a$LL); expect_equal(b$par, a$par)
})

test_that("a chosen alternative marked unavailable stops before the starts, at any C", {
  p <- .panel_data(); db <- p$db
  for (j in 1:3) db[[paste0("av_", j)]] <- 1L
  db$av_1[db$CHOICE == 1][1:2] <- 0L
  for (C in 1:3) expect_error(suppressMessages(klue_lcmnl(db, C, dgp = p$dgp)), "chosen alternative marked unavailable")
})

test_that("starts that all fail give a warning with the first error", {
  p <- .panel_data()
  starts <- klue:::get_all_starts(p$db, 2, dgp = p$dgp)
  failing <- function(...) stop("no luck here")
  expect_warning(fit <- suppressMessages(klue:::.lcmnl_multistart(p$db, 2, p$dgp, starts, failing, "ml", "rp", 1L, TRUE, FALSE, 100L, 1e-8)),
                 "no start reached a finite log-likelihood at C = 2.*no luck here")
  expect_equal(fit$LL, -Inf)
})

test_that("a fit without estimates stops every function of a fit with one message", {
  p <- .panel_data()
  starts <- klue:::get_all_starts(p$db, 2, dgp = p$dgp)
  fit <- suppressWarnings(suppressMessages(klue:::.lcmnl_multistart(p$db, 2, p$dgp, starts, function(...) stop("x"), "ml", "rp", 1L, TRUE, FALSE, 100L, 1e-8)))
  msg <- "the fit has no estimates"
  expect_error(klue_cost_check(fit), msg)
  expect_error(klue_wtp_fn(fit, "a1"), msg)
  expect_error(klue_nlcom(fit, function(q) q[1]), msg)
  expect_error(klue_overshoot(fit, p$db), msg)
  expect_error(klue_priors(fit, n_draws = 2), msg)
  expect_error(klue_predict(fit, p$db, p$dgp), msg)
  expect_error(klue_wald(fit, terms = "a1_class1"), msg)
})

test_that("klue_mmnl needs each respondent's rows together, not equal panels", {
  skip_on_cran(); skip_if_not_installed("apollo")
  p <- .panel_data()
  expect_error(klue_mmnl(p$db[order(p$db$TASK, p$db$ID), ], dgp = p$dgp, n_draws = 20, start = "zero", quiet = TRUE), "consecutive rows")
  expect_silent(klue:::.check_database(p$db[-1, ], p$dgp, balanced = FALSE))
})
