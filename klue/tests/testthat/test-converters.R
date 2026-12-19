# The long and wide converters, the klue() workflow on them, and the recovery
# metrics: the same data in any input format give the same database and fit.

.conv_data <- function(N = 40, Tt = 4, seed = 5) {
  dgp <- klue_dgp(n_generic = 2, n_alternatives = 3, labels = c("time", "qual", "cost"))
  set.seed(seed); can <- klue:::.build_attr_database(N, Tt, dgp)$database
  can <- klue_simulate_choices(can, klue_population(rbind(c(-1, .5, -1), c(.5, 1, -.3)), shares = c(.6, .4))(N), dgp)
  ids <- sample(1000:9999, N)
  wide <- data.frame(resp = ids[can$ID], tk = can$TASK, ch = can$CHOICE)
  for (j in 1:3) { wide[[paste0("time_", j)]] <- can[[paste0("x1_", j)]]; wide[[paste0("qual_", j)]] <- can[[paste0("x2_", j)]]
                   wide[[paste0("cost_", j)]] <- can[[paste0("price_", j)]] }
  long <- do.call(rbind, lapply(1:3, function(j) data.frame(resp = ids[can$ID], tk = can$TASK, alt = j, chosen = as.integer(can$CHOICE == j),
                  time = can[[paste0("x1_", j)]], qual = can[[paste0("x2_", j)]], cost = can[[paste0("price_", j)]])))
  can$orig <- ids[can$ID]
  list(dgp = dgp, can = can[order(can$orig, can$TASK), ], wide = wide[sample(nrow(wide)), ], long = long[sample(nrow(long)), ])
}
.wide_args <- list(format = "wide", id_col = "resp", task_col = "tk", choice_col = "ch",
                   attribute_cols = list(time = paste0("time_", 1:3), qual = paste0("qual_", 1:3)), price_col = paste0("cost_", 1:3), verbose = FALSE)
.long_args <- list(format = "long", id_col = "resp", task_col = "tk", alt_col = "alt", choice_col = "chosen",
                   attribute_cols = c("time", "qual"), price_col = "cost", verbose = FALSE)
.cols <- c(paste0(c("x1_", "x2_", "price_"), rep(1:3, each = 3)), "CHOICE")

test_that("wide and long input give the canonical database, in klue's layout, and the same fit", {
  d <- .conv_data()
  w <- do.call(klue_database, c(list(d$wide), .wide_args)); l <- do.call(klue_database, c(list(d$long), .long_args))
  expect_equal(as.matrix(w[.cols]), as.matrix(d$can[.cols]), check.attributes = FALSE)
  expect_equal(as.matrix(l[.cols]), as.matrix(d$can[.cols]), check.attributes = FALSE)
  expect_silent(klue:::.check_database(w, d$dgp)); expect_silent(klue:::.check_database(l, d$dgp))
  fw <- suppressMessages(klue_lcmnl(w, 2, dgp = d$dgp)); fl <- suppressMessages(klue_lcmnl(l, 2, dgp = d$dgp))
  expect_equal(fw$LL, fl$LL, tolerance = 1e-8)
})

test_that("an NA attribute slot is a structural zero; tasks are numbered when task_col is NULL", {
  d <- .conv_data(); a <- .wide_args; a$task_col <- NULL; a$attribute_cols$qual <- c("qual_1", "qual_2", NA)
  w <- do.call(klue_database, c(list(d$wide[order(d$wide$resp, d$wide$tk), ]), a))
  expect_true(all(w$x2_3 == 0))
  expect_true(all(tapply(w$TASK, w$ID, function(t) identical(sort(as.integer(t)), 1:4))))
})

test_that("a respondent with a missing task is dropped, so the panel stays balanced", {
  d <- .conv_data(); gone <- d$wide$resp[1]
  wide <- d$wide[-which(d$wide$resp == gone)[1], ]
  w <- suppressMessages(do.call(klue_database, c(list(wide), .wide_args)))
  expect_equal(length(unique(w$ID)), 39L)
  expect_silent(klue:::.check_database(w, d$dgp))
})

test_that("klue() runs on wide and long input alike and writes its tables", {
  skip_on_cran()
  d <- .conv_data(); dir <- tempfile()
  rw <- suppressMessages(do.call(klue, c(list(data = d$wide, C_cands = 1:2, run_mmnl = FALSE, output_dir = dir, output_prefix = "w"), .wide_args)))
  rl <- suppressMessages(do.call(klue, c(list(data = d$long, C_cands = 1:2, run_mmnl = FALSE, write_csv = FALSE), .long_args)))
  expect_true(all(file.exists(file.path(dir, c("w_summary.csv", "w_class_betas.csv")))))
  expect_equal(rw$summary$LL, rl$summary$LL, tolerance = 1e-8)
  expect_true(rw$best_C %in% 1:2)
})

test_that("compute_ari is the adjusted Rand index; compute_recovery ignores class labels", {
  set.seed(9)
  for (k in 1:5) { a <- sample(1:3, 200, TRUE); b <- ifelse(runif(200) < .7, a, sample(1:4, 200, TRUE))
    expect_equal(klue:::compute_ari(a, b), mclust::adjustedRandIndex(a, b)) }
  a <- sample(1:3, 50, TRUE); expect_equal(klue:::compute_ari(a, c(3, 1, 2)[a]), 1)
  tb <- rbind(c(1, 2), c(-1, 0), c(3, 3))
  expect_equal(klue:::compute_recovery(tb, tb[c(3, 1, 2), ])$rmse, 0)
  expect_equal(klue:::compute_recovery(tb, tb[c(3, 1, 2), ] + 0.5)$bias, -0.5)
  expect_true(is.na(klue:::compute_recovery(tb, tb[1:2, ])$rmse))
})

test_that("klue_demo runs", {
  skip_on_cran()
  invisible(capture.output(d <- suppressMessages(klue_demo())))
  expect_true(d$best_C >= 1)
})
