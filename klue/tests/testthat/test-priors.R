# klue_priors: design priors from a fitted model.

.with_vcov <- function(fit, v) {
  V <- diag(v, length(fit$par)); dimnames(V) <- list(names(fit$par), names(fit$par))
  fit$vcov <- fit$robust_vcov <- V; fit
}
# An MNL with two attributes, the cost and a constant
.mnl <- function() .with_vcov(list(par = c(a = 1, b = -0.5, cost = -2, k1 = 0.3), C = 1L, model_type = "MNL",
                                   class_probs = 1, price = "cost"), c(0.04, 0.01, 0.09, 0.01))
# Two classes with shares 0.75 and 0.25
.lc <- function() .with_vcov(list(
  par = c(a_class1 = 1, b_class1 = 1, cost_class1 = -1, k1_class1 = 0,
          a_class2 = 3, b_class2 = -1, cost_class2 = -0.5, k1_class2 = 0, delta1 = log(3)),
  C = 2L, model_type = "LCMNL", class_probs = c(0.75, 0.25), price = c("cost_class1", "cost_class2")), 1e-4)

test_that("at the estimates: the taste coefficients of a class drawn by its share", {
  m <- klue_priors(.mnl(), n_draws = 5, parameter_uncertainty = FALSE)
  expect_equal(colnames(m), c("a", "b", "cost"))            # the constant is left out
  expect_equal(unname(m[1, ]), c(1, -0.5, -2)); expect_equal(nrow(unique(m)), 1L)

  set.seed(1)
  p <- klue_priors(.lc(), n_draws = 20000, parameter_uncertainty = FALSE)
  cls <- attr(p, "class_draw")
  expect_equal(unname(p[cls == 1, ][1, ]), c(1, 1, -1))
  expect_equal(unname(p[cls == 2, ][1, ]), c(3, -1, -0.5))
  expect_equal(mean(cls == 1), 0.75, tolerance = 0.02)
})

test_that("with parameter uncertainty: draws around the estimates with their standard errors", {
  set.seed(2)
  m <- klue_priors(.mnl(), n_draws = 20000)
  expect_equal(unname(colMeans(m)), c(1, -0.5, -2), tolerance = 0.01)
  expect_equal(unname(apply(m, 2, sd)), c(0.2, 0.1, 0.3), tolerance = 0.03)
  set.seed(3); a <- klue_priors(.lc(), n_draws = 50); set.seed(3); b <- klue_priors(.lc(), n_draws = 50)
  expect_identical(a, b)                                     # the caller's RNG
})

test_that("the covariance root: duplicate rows (a common coefficient) and rounding", {
  V <- matrix(c(4, 2, 2, 2, 4, 4, 2, 4, 4), 3)               # rows 2 and 3 identical
  R <- klue:::.cov_root(V)
  expect_equal(R %*% t(R), V)
  expect_equal(R[2, ], R[3, ])                               # so draws of the two are equal
  expect_warning(klue:::.cov_root(matrix(c(1, 2, 2, 1), 2)), "not positive semi-definite")
})

test_that("warnings, errors and the hand-off to klue_design", {
  f <- .mnl(); f$robust_vcov <- NULL
  expect_warning(klue_priors(f, n_draws = 3), "no robust covariance")
  f$vcov <- NULL
  expect_error(suppressWarnings(klue_priors(f, n_draws = 3)), "no usable covariance")
  expect_silent(klue_priors(f, n_draws = 3, parameter_uncertainty = FALSE))

  set.seed(4)
  p <- klue_priors(.lc(), n_draws = 20)
  d <- klue_design(n_cards = 12L, n_blocks = 2L, dgp = klue_dgp(2, 2), priors = p, algorithm = "swap",
                   n_start = 2L, n_iter = 4000L, seed = 7L)
  expect_true(is.finite(d$Derror))
  expect_equal(klue_audit_design(d, prior = p)$summary$identical, 0)
})
