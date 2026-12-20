# Malformed data and arguments stop with a message that names the problem,
# before any start is fitted; valid data in any data-frame class pass.

.inputs_data <- function() {
  dgp <- klue_dgp(n_generic = 2, n_alternatives = 3, labels = c("a1", "a2", "cost"))
  set.seed(3); db <- klue:::.build_attr_database(60, 4, dgp)$database
  db <- klue_simulate_choices(db, klue_population(rbind(c(1, .5, -1), c(-.5, 1, -.3)), shares = c(.6, .4))(60), dgp)
  list(db = db, dgp = dgp)
}

test_that("malformed data stop klue_lcmnl with the problem named", {
  p <- .inputs_data(); db <- p$db
  bad <- list(
    "x1_2" = within(db, x1_2[7] <- NA), "x2_3" = within(db, x2_3[9] <- Inf), "x1_1" = within(db, x1_1 <- factor(round(x1_1))),
    "whole number from 1 to 3" = within(db, CHOICE[4] <- 0L), "whole number from 1 to 3" = within(db, CHOICE[4] <- 4L),
    "whole number from 1 to 3" = within(db, CHOICE[4] <- 1.5), "it is a factor" = within(db, CHOICE <- factor(CHOICE, labels = c("A", "B", "C"))),
    "lacks the column\\(s\\) price_2" = within(db, rm(price_2)), "lacks the column\\(s\\) CHOICE" = within(db, rm(CHOICE)),
    "ID is missing in 4 row" = within(db, ID[ID == 3] <- NA), "\\(ID, TASK\\) pairs" = { d <- rbind(db, db); d[order(d$ID), ] },
    "has no rows" = db[0, ], "must be a data frame" = as.matrix(db))
  for (i in seq_along(bad)) expect_error(suppressMessages(klue_lcmnl(bad[[i]], 2, dgp = p$dgp)), names(bad)[i], info = names(bad)[i])
  av <- db; for (j in 1:3) av[[paste0("av_", j)]] <- 1L; av$av_2[5] <- NA
  expect_error(suppressMessages(klue_lcmnl(av, 2, dgp = p$dgp)), "must be 0 or 1")
  for (C in list(0, 2.5, c(2, 3), NA)) expect_error(klue_lcmnl(db, C, dgp = p$dgp), "C must be one whole number")
})

test_that("klue_select and klue() stop on bad data instead of reporting no converged model", {
  p <- .inputs_data(); d <- within(p$db, CHOICE[1] <- 7L)
  rule <- klue_rule(C = 1:2, C_cap = NULL, benchmarks = list(), starts = c(4L, 2L))
  expect_error(klue_select(d, p$dgp, rule, verbose = FALSE), "CHOICE must be")
  expect_error(klue(database = d, C_cands = 1:2, run_mmnl = FALSE, write_csv = FALSE, verbose = FALSE), "CHOICE must be")
})

test_that("argument checks of the welfare, prior and design functions", {
  p <- .inputs_data(); fit <- suppressMessages(klue_lcmnl(p$db, 1, dgp = p$dgp))
  expect_error(klue_nlcom(fit, function(q) q[1], level = 1.5), "level must be")
  expect_error(klue_priors(fit, n_draws = 0), "n_draws must be"); expect_error(klue_priors(fit, n_draws = -3), "n_draws must be")
  d <- p$db; d$price_1[1] <- NA
  expect_error(klue_overshoot(fit, d), "NA in price_<j>")
  expect_error(klue_population(rbind(c(1, 1, -1)), sd = -1), "must not be negative")
  expect_error(klue_dgp(n_generic = 2, n_alternatives = 1), "n_alternatives must be")
  expect_error(klue_dgp(n_generic = 1.5), "n_generic must be")
  expect_error(klue_design(n_cards = 10, n_blocks = 3, dgp = p$dgp), "multiple of n_blocks")
})

test_that("a Wald test of terms with a singular covariance stops and points to fn", {
  p <- .inputs_data(); fit <- suppressMessages(klue_lcmnl(p$db, 1, dgp = p$dgp))
  fit$robust_vcov["a1", ] <- fit$robust_vcov["a2", ]; fit$robust_vcov[, "a1"] <- fit$robust_vcov[, "a2"]   # two terms the data cannot tell apart
  expect_error(klue_wald(fit, terms = c("a1", "a2")), "is singular.*fn = function")
  expect_equal(unname(klue_wald(fit, fn = function(q) q[c("a1", "a2")])["df"]), 1)
})

test_that("klue() writes CSVs only to a folder it is given", {
  dgp <- klue_dgp(n_generic = 2, n_alternatives = 3)
  db  <- klue_simulate(N_per_class = 30, T_tasks = 5, true_K = 1, seed = 4, dgp = dgp)$database
  wd <- tempfile("klue_wd_"); dir.create(wd); old <- setwd(wd); on.exit(setwd(old), add = TRUE)
  res <- klue(database = db, C_cands = 1, run_mmnl = FALSE, verbose = FALSE)
  expect_identical(list.files(wd, recursive = TRUE, all.files = TRUE), character(0))
  expect_error(klue(database = db, C_cands = 1, run_mmnl = FALSE, verbose = FALSE, write_csv = TRUE),
               "write_csv = TRUE needs output_dir")
  out <- file.path(wd, "res")
  klue(database = db, C_cands = 1, run_mmnl = FALSE, verbose = FALSE, output_dir = out)
  expect_setequal(list.files(out), c("workflow_summary.csv", "workflow_class_betas.csv"))
})

test_that("n_cores = 2 gives the fit of one core, with a warning on Windows", {
  dgp <- klue_dgp(n_generic = 2, n_alternatives = 3)
  db  <- klue_simulate(N_per_class = 40, T_tasks = 5, true_K = 2, seed = 6, dgp = dgp)$database
  one <- suppressMessages(klue_lcmnl(db, C = 2, dgp = dgp, n_cores = 1))
  if (.Platform$OS.type == "windows") {
    expect_warning(two <- suppressMessages(klue_lcmnl(db, C = 2, dgp = dgp, n_cores = 2)), "Windows")
  } else {
    expect_no_warning(two <- suppressMessages(klue_lcmnl(db, C = 2, dgp = dgp, n_cores = 2)))
  }
  expect_identical(two$par, one$par)
  expect_identical(two$LL, one$LL)
})
