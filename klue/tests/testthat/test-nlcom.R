# Delta-method inference on functions of the parameters (0.11.0): klue_nlcom,
# klue_wald(fn = ), klue_fieller and klue_tost with functions, and the population
# means of klue_mean_fn and klue_wtp_fn.

.lab_fits <- function() {
  dgp <- klue_dgp(2, 3, labels = c("a", "b", "cost"), asc_labels = c("k1", "k2"))
  d <- klue_simulate(N_per_class = 150, T_tasks = 8, true_K = 2, separation = 2, heterogeneity = 0.1,
                     seed = 9, dgp = klue_dgp(2, 3))
  list(mnl = estimate_lcmnl(d$database, 1, dgp = dgp),
       lc = estimate_lcmnl(d$database, 2, start_betas = rbind(c(1, 1, -1), c(0, 0, -2)), dgp = dgp),
       lcc = estimate_lcmnl(d$database, 2, start_betas = rbind(c(1, 1, -1), c(0, 0, -2)),
                            dgp = klue:::.with_common(dgp, "cost")))
}

test_that("a linear function reproduces the linear tests", {
  f <- .lab_fits()$lc
  w <- c(a_class1 = 1, b_class2 = -0.5)
  lin <- function(p) sum(w * p[names(w)])
  expect_equal(klue_nlcom(f, lin)[c("estimate", "se", "z", "p")], klue_lincom(f, w), tolerance = 1e-8)
  expect_equal(klue_tost(f, lin, 0.5), klue_tost(f, w, 0.5), tolerance = 1e-8)
  expect_equal(klue_wald(f, fn = function(p) p[c("a_class1", "b_class1")]),
               klue_wald(f, c("a_class1", "b_class1")), tolerance = 1e-7)
  num <- c(a_class1 = 1); den <- c(cost_class1 = 1)
  expect_equal(klue_fieller(f, function(p) p[["a_class1"]], function(p) p[["cost_class1"]]),
               klue_fieller(f, num, den), tolerance = 1e-7)
  expect_equal(klue_fieller(f, num, function(p) p[["cost_class1"]]), klue_fieller(f, num, den), tolerance = 1e-7)
})

test_that("a nonlinear function matches its closed-form delta method", {
  f <- .lab_fits()$mnl
  r <- klue_nlcom(f, function(p) exp(p[["a"]]))
  expect_equal(unname(r["estimate"]), exp(unname(f$par["a"])))
  expect_equal(unname(r["se"]), exp(unname(f$par["a"])) * sqrt(f$robust_vcov["a", "a"]), tolerance = 1e-6)
  expect_error(klue_nlcom(f, function(p) p[1:2]), "one number")
})

test_that("a Wald test on a redundant vector has the covariance's rank as df", {
  f <- .lab_fits()$mnl
  w3 <- klue_wald(f, fn = function(p) c(p[["a"]], p[["a"]], p[["b"]]))
  w2 <- klue_wald(f, c("a", "b"))
  expect_equal(unname(w3["df"]), 2)
  expect_equal(unname(w3["chisq"]), unname(w2["chisq"]), tolerance = 1e-6)
})

test_that("population means: shares times class values, and the MNL as the C = 1 case", {
  F <- .lab_fits(); f <- F$lc; m <- F$mnl
  p <- f$par; pi <- klue:::.klue_shares(p, grep("^delta", names(p)))
  expect_equal(klue_mean_fn(f, "a")(p), sum(pi * p[c("a_class1", "a_class2")]))
  expect_equal(klue_mean_fn(m, "a")(m$par), unname(m$par["a"]))
  ratio <- -100 * p[c("a_class1", "a_class2")] / p[c("cost_class1", "cost_class2")]
  expect_equal(klue_wtp_fn(f, c(a = 1), scale = 100)(p), sum(pi * ratio))
  expect_equal(klue_wtp_fn(f, c(a = 1), scale = 100, class = 2)(p), unname(ratio[2]))
  expect_equal(klue_nlcom(m, klue_wtp_fn(m, c(a = 1)))[c("estimate", "se")],
               setNames(klue_wtp(m, c(a = 1), c(cost = 1))[c("wtp", "se")], c("estimate", "se")), tolerance = 1e-7)
  s2 <- klue_wtp_fn(f, c(k2 = 1, k1 = -1))(p)
  expect_equal(s2, sum(pi * -(p[c("k2_class1", "k2_class2")] - p[c("k1_class1", "k1_class2")]) /
                        p[c("cost_class1", "cost_class2")]))
})

test_that("a common price enters every class with its one value; a ratio of means takes Fieller", {
  f <- .lab_fits()$lcc; p <- f$par
  expect_equal(unname(p["cost_class1"]), unname(p["cost_class2"]))
  pi <- klue:::.klue_shares(p, grep("^delta", names(p)))
  expect_equal(klue_wtp_fn(f, c(b = 1))(p), sum(pi * -p[c("b_class1", "b_class2")] / p[["cost_class1"]]))
  r <- klue_fieller(f, klue_mean_fn(f, "a"), klue_mean_fn(f, "cost"))
  expect_equal(unname(r["ratio"]), klue_mean_fn(f, "a")(p) / klue_mean_fn(f, "cost")(p))
  expect_true(all(is.finite(r)) && r["lo"] < r["ratio"] && r["ratio"] < r["hi"])
})

test_that("keep averages over the kept classes, their shares rescaled to sum to one", {
  # A hand-made three-class fit: no estimation needed to check the arithmetic
  p <- c(a_class1 = 1, a_class2 = 2, a_class3 = 3,
         cost_class1 = -1, cost_class2 = -0.01, cost_class3 = -2,
         delta1 = 0.5, delta2 = -0.5)
  fit <- list(par = p, model_type = "LCMNL", C = 3L, price = "cost_class1")
  shares <- klue:::.klue_shares(p, 7:8)
  wtp <- c(1, 200, 1.5)                                  # -a / cost, class by class

  expect_equal(klue_wtp_fn(fit, c(a = 1))(p), sum(shares * wtp))
  expect_equal(klue_wtp_fn(fit, c(a = 1), keep = 1:3)(p), sum(shares * wtp))
  expect_equal(klue_wtp_fn(fit, c(a = 1), keep = c(1, 3))(p),
               sum(shares[c(1, 3)] * wtp[c(1, 3)]) / sum(shares[c(1, 3)]))
  expect_equal(klue_wtp_fn(fit, c(a = 1), keep = 2)(p), wtp[2])
  expect_equal(klue_wtp_fn(fit, c(a = 1), class = 3)(p), wtp[3])

  expect_error(klue_wtp_fn(fit, c(a = 1), keep = 4), "keep must list")
  expect_error(klue_wtp_fn(fit, c(a = 1), keep = c(1, 1)), "keep must list")
  expect_error(klue_wtp_fn(fit, c(a = 1), keep = integer(0)), "keep must list")
  expect_error(klue_wtp_fn(fit, c(a = 1), class = 1, keep = 2), "either class or keep")
  expect_error(klue_wtp_fn(fit, c(a = 1), class = 4), "class must be")

  # left_out = "zero": the left-out classes count with zero willingness to pay
  expect_equal(klue_wtp_fn(fit, c(a = 1), keep = c(1, 3), left_out = "zero")(p),
               sum(shares[c(1, 3)] * wtp[c(1, 3)]))
  expect_equal(klue_wtp_fn(fit, c(a = 1), left_out = "zero")(p), sum(shares * wtp))
  expect_error(klue_wtp_fn(fit, c(a = 1), class = 1, left_out = "zero"), "left_out applies")
  expect_error(klue_wtp_fn(fit, c(a = 1), left_out = "drop"), "should be one of")
})

test_that("keep works on an estimated fit and through klue_nlcom", {
  F <- .lab_fits(); f <- F$lc; m <- F$mnl
  expect_equal(klue_nlcom(f, klue_wtp_fn(f, c(a = 1), keep = 2))[c("estimate", "se")],
               klue_nlcom(f, klue_wtp_fn(f, c(a = 1), class = 2))[c("estimate", "se")], tolerance = 1e-8)
  expect_equal(klue_wtp_fn(m, c(a = 1), keep = 1)(m$par), klue_wtp_fn(m, c(a = 1))(m$par))
})

test_that("num as labels; a fit without fit$price; a singular fit", {
  F <- .lab_fits(); f <- F$lc
  expect_equal(klue_wtp_fn(f, "a")(f$par), klue_wtp_fn(f, c(a = 1))(f$par))
  expect_equal(klue_wtp_fn(f, c("a", "b"), keep = 2)(f$par), klue_wtp_fn(f, c(a = 1, b = 1), keep = 2)(f$par))
  expect_equal(klue_wtp_fn(F$mnl, "a")(F$mnl$par), klue_wtp_fn(F$mnl, c(a = 1))(F$mnl$par))
  expect_error(klue_wtp_fn(f, c(1, 2)), "num must be named weights")

  # A fit without the labels of its cost coefficient stops with how to set them
  old <- f; old$price <- NULL
  expect_error(klue_cost_check(old), "no fit\\$price")
  expect_error(klue_wtp_fn(old, "a"), "no fit\\$price")
  expect_error(klue_priors(old, 2), "no fit\\$price")
  expect_equal(klue_wtp_fn(old, "a", den = "cost")(f$par), klue_wtp_fn(f, "a")(f$par))   # den given: no price needed
  old$price <- paste0("cost_class", 1:2)
  expect_equal(klue_cost_check(old), klue_cost_check(f))

  # A singular fit says so, with the parameters that are not identified
  s <- f; s$singular <- TRUE; s$aliased <- c("a_class2", "b_class2"); s$vcov[] <- NA; s$robust_vcov[] <- NA
  expect_error(klue_nlcom(s, klue_wtp_fn(s, "a")), "singular.*not separately identified: a_class2, b_class2")
  s$singular <- FALSE
  expect_error(klue_nlcom(s, klue_wtp_fn(s, "a")), "refit with vcov = TRUE")
})

test_that("klue_cost_check tests each class's cost coefficient one-sided", {
  # A hand-made three-class fit: clearly negative, near zero, positive
  p <- c(a_class1 = 1, a_class2 = 2, a_class3 = 3,
         cost_class1 = -1, cost_class2 = -0.01, cost_class3 = 0.5,
         delta1 = 0.5, delta2 = -0.5)
  V <- diag(0.01, length(p)); dimnames(V) <- list(names(p), names(p))   # every se 0.1
  fit <- list(par = p, robust_vcov = V, vcov = V, C = 3L, model_type = "LCMNL",
              class_probs = c(0.5, 0.3, 0.2), price = paste0("cost_class", 1:3))

  check <- klue_cost_check(fit)
  expect_equal(check$class, 1:3)
  expect_equal(check$share, c(0.5, 0.3, 0.2))
  expect_equal(check$cost, c(-1, -0.01, 0.5))
  expect_equal(check$se, rep(0.1, 3))
  expect_equal(check$z, c(-10, -0.1, 5))
  expect_equal(check$p, pnorm(c(-10, -0.1, 5)))
  expect_equal(check$negative, c(TRUE, FALSE, FALSE))
  expect_equal(klue_cost_check(fit, alpha = 0.5)$negative, c(TRUE, TRUE, FALSE))   # p of class 2 is 0.46

  # The kept classes go straight into klue_wtp_fn
  keep <- check$class[check$negative]
  expect_equal(klue_wtp_fn(fit, c(a = 1), keep = keep)(p), 1)

  fit_none <- fit; fit_none$par[c("cost_class1", "cost_class2")] <- 0.2
  expect_warning(klue_cost_check(fit_none), "no class has a significantly negative")
  fit_model <- fit; fit_model$robust_vcov <- NULL
  expect_warning(klue_cost_check(fit_model), "no robust covariance")
  expect_silent(klue_cost_check(fit_model, robust = FALSE))
  expect_error(klue_cost_check(fit, alpha = 1.5), "alpha must be")
  expect_error(klue_cost_check(fit, price = "price"), "unknown parameter")
})

test_that("klue_cost_check on estimated fits: z from the robust covariance, MNL, common price", {
  F <- .lab_fits()
  f <- F$lc; b <- c("cost_class1", "cost_class2")
  check <- klue_cost_check(f)
  expect_equal(check$z, unname(f$par[b] / sqrt(diag(f$robust_vcov)[b])))
  expect_equal(check$negative, unname(f$par[b] / sqrt(diag(f$robust_vcov)[b]) < qnorm(0.05)))
  expect_equal(check$share, f$class_probs)

  m <- klue_cost_check(F$mnl)
  expect_equal(nrow(m), 1L); expect_equal(m$share, 1); expect_equal(m$cost, unname(F$mnl$par["cost"]))

  cc <- klue_cost_check(F$lcc)                                    # one price for both classes
  expect_equal(cc$cost[1], cc$cost[2]); expect_equal(cc$z[1], cc$z[2])
})

test_that("klue_overshoot follows the steps of Glenk et al. (2024, Box A1) on an MNL", {
  # Two attributes: a (0 to 3, positive) and b (dummy, negative); alternative 2 is the status quo at cost 0
  p <- c(a = 0.5, b = -1, cost = -0.5, k1 = 0.2)
  V <- diag(0.01, length(p)); dimnames(V) <- list(names(p), names(p))
  fit <- list(par = p, robust_vcov = V, vcov = V, C = 1L, model_type = "MNL", class_probs = 1, price = "cost")
  db <- data.frame(x1_1 = c(1, 2, 3), x2_1 = c(0, 1, 1), price_1 = c(1, 2, 5),
                   x1_2 = 0, x2_2 = 0, price_2 = 0)

  r <- klue_overshoot(fit, db)
  expect_equal(r$bundle$attribute, c("a", "b"))
  expect_equal(r$bundle$wtp, c(1, -2))              # -beta / cost
  expect_equal(r$bundle$level, c(3, 0))             # a at its highest level, b at its lowest
  expect_equal(r$bundle$contribution, c(3, 0))
  expect_equal(r$check$threshold, 4)                # 5 minus the lowest non-zero cost, 1
  expect_equal(r$check$wtp, 3)
  expect_equal(r$check$ratio, 0.75)
  expect_false(r$check$overshoots)

  r100 <- klue_overshoot(fit, db, scale = 100)
  expect_equal(c(r100$check$threshold, r100$check$wtp), c(400, 300))

  # from = "worst": each attribute from its level with the least WTP
  expect_equal(r$bundle$from, c(0, 0))
  w <- klue_overshoot(fit, db, from = "worst")
  expect_equal(w$bundle$from, c(0, 1))              # a from its lowest level, b from its highest
  expect_equal(w$bundle$level, c(3, 0))
  expect_equal(w$bundle$contribution, c(3, 2))      # 1 x (3 - 0) and -2 x (0 - 1)
  expect_equal(w$check$wtp, 5)
  expect_true(w$check$overshoots)
  expect_error(klue_overshoot(fit, db, from = "best"), "should be one of")
  no_price <- fit; no_price$price <- NULL
  expect_error(klue_overshoot(no_price, db), "no fit\\$price")

  db_negative <- db; db_negative$price_1 <- c(-2, 1, 3)
  expect_equal(klue_overshoot(fit, db_negative)$check$threshold, 3)   # highest level minus zero

  db_av <- rbind(db, data.frame(x1_1 = 100, x2_1 = 0, price_1 = 50, x1_2 = 0, x2_2 = 0, price_2 = 0))
  db_av$av_1 <- c(1, 1, 1, 0); db_av$av_2 <- 1
  expect_equal(klue_overshoot(fit, db_av)$check, r$check)            # the unavailable row is ignored

  expect_error(klue_overshoot(fit, data.frame(a = 1)), "canonical format")
  expect_error(klue_overshoot(fit, data.frame(x1_1 = 1, price_1 = 1)), "was the fit estimated on this database")
})

test_that("klue_overshoot with classes left out", {
  # Class 2's cost coefficient is near zero (WTP 200), class 3's positive (WTP -6)
  p <- c(a_class1 = 1, a_class2 = 2, a_class3 = 3,
         cost_class1 = -1, cost_class2 = -0.01, cost_class3 = 0.5,
         delta1 = 0.5, delta2 = -0.5)
  V <- diag(0.01, length(p)); dimnames(V) <- list(names(p), names(p))
  fit <- list(par = p, robust_vcov = V, vcov = V, C = 3L, model_type = "LCMNL",
              class_probs = klue:::.klue_shares(p, 7:8), price = paste0("cost_class", 1:3))
  db <- data.frame(x1_1 = 0:3, price_1 = c(1, 4, 7, 10), x1_2 = 0, price_2 = 0)

  all_classes <- klue_overshoot(fit, db)
  expect_equal(all_classes$check$threshold, 9)
  expect_equal(all_classes$check$wtp, 3 * klue_wtp_fn(fit, c(a = 1))(p))
  expect_true(all_classes$check$overshoots)

  keep <- klue_cost_check(fit)$class[klue_cost_check(fit)$negative]
  expect_equal(keep, 1L)
  kept <- klue_overshoot(fit, db, keep = keep)
  expect_equal(kept$check$wtp, 3)
  expect_false(kept$check$overshoots)
  zero <- klue_overshoot(fit, db, keep = keep, left_out = "zero")
  expect_equal(zero$check$wtp, 3 * klue:::.klue_shares(p, 7:8)[1])
})

test_that("klue_overshoot on an estimated fit: levels from the data, total = sum of contributions", {
  d <- klue_simulate(N_per_class = 150, T_tasks = 8, true_K = 2, separation = 2, heterogeneity = 0.1,
                     seed = 9, dgp = klue_dgp(2, 3))
  f <- .lab_fits()$lc
  r <- klue_overshoot(f, d$database, scale = 100)
  expect_equal(r$bundle$attribute, c("a", "b"))
  for (a in 1:2) {
    v <- unlist(d$database[paste0("x", a, "_", 1:3)])
    expect_equal(r$bundle$level[a], if (r$bundle$wtp[a] >= 0) max(v) else min(v))
  }
  expect_equal(r$check$wtp, sum(r$bundle$contribution), tolerance = 1e-10)
  expect_true(is.finite(r$check$se) && r$check$se > 0)
})
