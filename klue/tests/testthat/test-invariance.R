# Changes to the data that leave the model the same must leave the fit the same:
# the order of tasks and of respondents, the numbering of alternatives, the
# units of an attribute or of the cost, and a constant added to an attribute.

.inv_data <- function(N = 120, Tt = 6, seed = 11) {
  dgp <- klue_dgp(n_generic = 2, n_alternatives = 3, labels = c("a1", "a2", "cost"))
  set.seed(seed); db <- klue:::.build_attr_database(N, Tt, dgp)$database
  db <- klue_simulate_choices(db, klue_population(rbind(c(1.5, .5, -1.2), c(-.8, 1.4, -.4)), shares = c(.6, .4))(N), dgp)
  list(db = db, dgp = dgp)
}
.inv_fit <- function(db, dgp, C) suppressMessages(klue_lcmnl(db, C, dgp = dgp))
# Class-specific coefficients of a fit as a C x k matrix, classes ordered by their first coefficient
.inv_classes <- function(fit, labs) {
  m <- t(sapply(seq_len(fit$C), function(c) fit$par[sapply(labs, function(l) klue_par(fit, l, class = if (fit$C == 1) NULL else c))]))
  unname(m[order(m[, 1]), , drop = FALSE])
}

test_that("the order of tasks within respondents and the order of respondents leave the fit the same", {
  d <- .inv_data(); labs <- c("a1", "a2", "cost", "asc1", "asc2")
  set.seed(1)
  within <- do.call(rbind, lapply(split(d$db, d$db$ID), function(x) x[sample(nrow(x)), ]))
  blocks <- do.call(rbind, split(d$db, d$db$ID)[sample(unique(d$db$ID))])
  for (C in 1:2) {
    a <- .inv_fit(d$db, d$dgp, C)
    for (alt in list(within, blocks)) {
      b <- .inv_fit(alt, d$dgp, C)
      expect_equal(b$LL, a$LL, tolerance = 1e-6)
      expect_equal(.inv_classes(b, labs), .inv_classes(a, labs), tolerance = 1e-4)
    }
  }
})

test_that("numbering the alternatives differently swaps their constants and nothing else", {
  d <- .inv_data(); db <- d$db; sw <- db
  for (v in c("x1_", "x2_", "price_")) { sw[[paste0(v, 1)]] <- db[[paste0(v, 2)]]; sw[[paste0(v, 2)]] <- db[[paste0(v, 1)]] }
  sw$CHOICE <- c(2L, 1L, 3L)[db$CHOICE]
  for (C in 1:2) {
    a <- .inv_fit(db, d$dgp, C); b <- .inv_fit(sw, d$dgp, C)
    expect_equal(b$LL, a$LL, tolerance = 1e-6)
    expect_equal(.inv_classes(b, c("a1", "a2", "cost", "asc2", "asc1")), .inv_classes(a, c("a1", "a2", "cost", "asc1", "asc2")), tolerance = 1e-4)
  }
})

test_that("units of an attribute and of the cost rescale coefficients and willingness to pay, not the fit", {
  d <- .inv_data(); db <- d$db; labs <- c("a1", "a2", "cost")
  x10 <- db; for (j in 1:3) x10[[paste0("x1_", j)]] <- 10 * db[[paste0("x1_", j)]]
  p10 <- db; for (j in 1:3) p10[[paste0("price_", j)]] <- 10 * db[[paste0("price_", j)]]
  for (C in 1:2) {
    a <- .inv_fit(db, d$dgp, C); bx <- .inv_fit(x10, d$dgp, C); bp <- .inv_fit(p10, d$dgp, C)
    expect_equal(bx$LL, a$LL, tolerance = 1e-6); expect_equal(bp$LL, a$LL, tolerance = 1e-6)
    expect_equal(.inv_classes(bx, labs), .inv_classes(a, labs) %*% diag(c(0.1, 1, 1)), tolerance = 1e-4)
    expect_equal(.inv_classes(bp, labs), .inv_classes(a, labs) %*% diag(c(1, 1, 0.1)), tolerance = 1e-4)
    w <- function(f) klue_nlcom(f, klue_wtp_fn(f, "a1"))[["estimate"]]
    expect_equal(w(bx), w(a) / 10, tolerance = 1e-4); expect_equal(w(bp), w(a) * 10, tolerance = 1e-4)
  }
})

test_that("a constant added to an attribute of every alternative leaves the fit the same", {
  d <- .inv_data(); sh <- d$db; for (j in 1:3) sh[[paste0("x2_", j)]] <- sh[[paste0("x2_", j)]] + 5
  for (C in 1:2) {
    a <- .inv_fit(d$db, d$dgp, C); b <- .inv_fit(sh, d$dgp, C)
    expect_equal(b$LL, a$LL, tolerance = 1e-6)
    expect_equal(.inv_classes(b, c("a1", "a2", "cost")), .inv_classes(a, c("a1", "a2", "cost")), tolerance = 1e-4)
  }
})

test_that("a tibble or a data.table gives the fit of the data frame", {
  d <- .inv_data(); a <- .inv_fit(d$db, d$dgp, 2)
  skip_if_not_installed("tibble"); expect_equal(.inv_fit(tibble::as_tibble(d$db), d$dgp, 2)$LL, a$LL)
  skip_if_not_installed("data.table"); expect_equal(.inv_fit(data.table::as.data.table(d$db), d$dgp, 2)$LL, a$LL)
})
