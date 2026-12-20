# Post-estimation inference on a klue fit (estimate_lcmnl / estimate_lcmnl_cov).
# These operate on the fit's parameter vector and covariance (robust by default),
# so downstream code never hand-rolls Wald / Delta / Fieller / TOST on klue
# output. Parameters are referenced by the names on `fit$par` (and the dimnames
# of the covariance): e.g. "b1".."b{n_beta}", "asc1".., or for C >= 2 the
# per-class "b{k}_class{c}" / concomitant "{cov}_class{c}" labels (the labels of
# klue_dgp(labels = ) when set; klue_par() resolves a label). Nonlinear functions of
# the parameter vector go through the delta method (klue_nlcom) with a central-
# difference Jacobian; klue_mean_fn and klue_wtp_fn build the population means of
# a latent class fit as such functions.

# The placeholder klue_lcmnl returns when no start reached a finite
# log-likelihood has no estimates; every function of a fit stops on it.
.check_estimated <- function(fit) {
  if (is.list(fit) && is.null(fit$par) && identical(fit$LL, -Inf))
    stop("the fit has no estimates: no start reached a finite log-likelihood (see the warning from klue_lcmnl)", call. = FALSE)
  invisible(TRUE)
}

# Pull the estimate vector and a usable covariance (robust unless robust=FALSE).
.klue_estV <- function(fit, robust = TRUE) {
  .check_estimated(fit)
  est <- fit$par
  if (is.null(est)) stop("fit has no $par (is this a klue fit?)")
  if (is.null(names(est))) stop("fit$par is unnamed; refit with vcov = TRUE for labelled parameters")
  V <- if (isTRUE(robust) && !is.null(fit$robust_vcov)) fit$robust_vcov else fit$vcov
  if ((is.null(V) || anyNA(V)) && isTRUE(fit$singular))
    stop("fit has no usable covariance: its information matrix is singular, so vcov = TRUE gives none either",
         if (length(fit$aliased)) paste0("; not separately identified: ", paste(fit$aliased, collapse = ", ")))
  if (is.null(V) || anyNA(V)) stop("fit has no usable covariance (refit with vcov = TRUE)")
  list(est = est, V = V)
}

# The labels of the fit's cost coefficient, one per class, and the label
# without its class suffix. A fit without them stops with how to set them.
.fit_price <- function(fit) {
  .check_estimated(fit)
  if (!length(fit$price))
    stop("the fit has no fit$price, the labels of its cost coefficient; set it, one label per class, ",
         "e.g. fit$price <- paste0(\"b5_class\", seq_len(fit$C)) when the cost is b5, or fit$price <- \"b5\" in an MNL")
  fit$price
}
.price_label <- function(fit) sub("_class1$", "", .fit_price(fit)[1])

# Expand a weight spec into a full-length weight vector over all parameters.
# `w` is a named numeric vector (parameter -> weight) or a character vector of
# parameter names (unit weights).
.klue_wvec <- function(w, nm) {
  if (is.character(w)) w <- stats::setNames(rep(1, length(w)), w)
  if (is.null(names(w))) stop("weights must be named by parameter")
  bad <- setdiff(names(w), nm)
  if (length(bad)) stop("unknown parameter(s): ", paste(bad, collapse = ", "))
  full <- stats::setNames(numeric(length(nm)), nm); full[names(w)] <- as.numeric(w); full
}

#' Linear combination of coefficients from a klue fit
#'
#' @param fit A klue fit (from \code{\link{estimate_lcmnl}} /
#'   \code{\link{estimate_lcmnl_cov}}) carrying \code{par} and a covariance.
#' @param weights Named numeric vector \code{c(param = weight, ...)} (or a
#'   character vector of parameter names for unit weights) defining \eqn{c'\beta}.
#' @param robust Use the cluster-robust covariance (default \code{TRUE}).
#' @return Named vector: \code{estimate}, \code{se}, \code{z}, two-sided \code{p}.
#' @examples
#' dgp <- klue_dgp(n_generic = 2, labels = c("quality", "access", "cost"))
#' db  <- klue_simulate(N_per_class = 50, T_tasks = 8, true_K = 2, seed = 1, dgp = dgp)$database
#' fit <- klue_lcmnl(db, C = 2, dgp = dgp)
#' klue_lincom(fit, c(quality_class1 = 1, quality_class2 = -1))
#' @export
klue_lincom <- function(fit, weights, robust = TRUE) {
  cv <- .klue_estV(fit, robust); w <- .klue_wvec(weights, names(cv$est))
  val <- sum(w * cv$est); se <- sqrt(as.numeric(t(w) %*% cv$V %*% w))
  c(estimate = val, se = se, z = val / se, p = 2 * stats::pnorm(-abs(val / se)))
}

#' Joint Wald test that a set of coefficients equals a value
#'
#' @param fit A klue fit.
#' @param terms Character vector of parameter names to test jointly.
#' @param value Null value(s) (recycled). Default \code{0}.
#' @param robust Use the cluster-robust covariance (default \code{TRUE}).
#' @param fn Optional function of the parameter vector returning the vector
#'   tested against \code{value} (delta method). The statistic then uses a
#'   generalised inverse of its covariance, and \code{df} is that
#'   covariance's rank (eigenvalues above \code{tol} times the largest).
#'   \code{terms} is ignored.
#' @param tol Relative eigenvalue tolerance of the rank (with \code{fn}).
#' @return Named vector: \code{chisq}, \code{df}, \code{p}.
#' @examples
#' dgp <- klue_dgp(n_generic = 2, labels = c("quality", "access", "cost"))
#' db  <- klue_simulate(N_per_class = 50, T_tasks = 8, true_K = 2, seed = 1, dgp = dgp)$database
#' fit <- klue_lcmnl(db, C = 2, dgp = dgp)
#' klue_wald(fit, terms = c("access_class1", "access_class2"))
#' klue_wald(fit, fn = function(p) p[["quality_class1"]] - p[["quality_class2"]])
#' @export
klue_wald <- function(fit, terms = NULL, value = 0, robust = TRUE, fn = NULL, tol = 1e-8) {
  if (!is.null(fn)) {
    cv <- .klue_estV(fit, robust); g <- fn(cv$est) - value; J <- .klue_jacobian(fn, cv$est)
    S <- J %*% cv$V %*% t(J); e <- eigen((S + t(S)) / 2, symmetric = TRUE)
    keep <- e$values > tol * max(e$values)
    W <- sum(drop(crossprod(e$vectors[, keep, drop = FALSE], g))^2 / e$values[keep]); df <- sum(keep)
    return(c(chisq = W, df = df, p = stats::pchisq(W, df, lower.tail = FALSE)))
  }
  cv <- .klue_estV(fit, robust); i <- match(terms, names(cv$est))
  if (anyNA(i)) stop("unknown parameter(s): ", paste(terms[is.na(i)], collapse = ", "))
  d <- cv$est[i] - value
  Vi <- tryCatch(solve(cv$V[i, i, drop = FALSE]), error = function(e)
    stop("the covariance of ", paste(terms, collapse = ", "), " is singular, so they have no joint Wald test; ",
         "fn = function(p) p[c(\"", paste(terms, collapse = "\", \""), "\")] tests the directions the data identify", call. = FALSE))
  W <- as.numeric(t(d) %*% Vi %*% d)
  c(chisq = W, df = length(i), p = stats::pchisq(W, length(i), lower.tail = FALSE))
}

#' Delta-method willingness-to-pay (ratio of linear combinations)
#'
#' Returns \eqn{-\,\mathrm{scale}\times (a'\beta)/(b'\beta)} with a Delta-method
#' standard error and 95\% interval. For a plain WTP pass \code{num = c(attr = 1)},
#' \code{den = c(cost = 1)}.
#' @param fit A klue fit.
#' @param num,den Named weight vectors for the numerator and denominator.
#' @param scale Multiplier (e.g. currency scaling). Default \code{1}.
#' @param robust Use the cluster-robust covariance (default \code{TRUE}).
#' @return Named vector: \code{wtp}, \code{se}, \code{lo}, \code{hi}.
#' @examples
#' dgp <- klue_dgp(n_generic = 2, labels = c("quality", "access", "cost"))
#' db  <- klue_simulate(N_per_class = 50, T_tasks = 8, true_K = 2, seed = 1, dgp = dgp)$database
#' fit <- klue_lcmnl(db, C = 2, dgp = dgp)
#' klue_wtp(fit, num = c(quality_class1 = 1), den = c(cost_class1 = 1))
#' @export
klue_wtp <- function(fit, num, den, scale = 1, robust = TRUE) {
  cv <- .klue_estV(fit, robust)
  a <- .klue_wvec(num, names(cv$est)); b <- .klue_wvec(den, names(cv$est))
  A <- sum(a * cv$est); B <- sum(b * cv$est); wtp <- -scale * A / B
  grad <- scale * (-a / B + b * A / B^2)                 # d(-A/B)/dbeta
  use <- which(grad != 0)
  se <- sqrt(as.numeric(t(grad[use]) %*% cv$V[use, use] %*% grad[use]))
  c(wtp = wtp, se = se, lo = wtp - stats::qnorm(.975) * se, hi = wtp + stats::qnorm(.975) * se)
}

#' Fieller confidence interval for a ratio of linear combinations
#'
#' 95\%-by-default CI for \eqn{(a'\beta)/(b'\beta)}. Returns \code{NA} bounds when
#' the denominator is not significantly different from zero (unbounded CI).
#' @param fit A klue fit.
#' @param num,den Named weight vectors for the numerator and denominator, or
#'   functions of the parameter vector (a generalised Fieller interval from
#'   their delta-method covariance), e.g. from \code{\link{klue_mean_fn}}.
#' @param level Confidence level. Default \code{0.95}.
#' @param robust Use the cluster-robust covariance (default \code{TRUE}).
#' @return Named vector: \code{ratio}, \code{lo}, \code{hi}.
#' @examples
#' dgp <- klue_dgp(n_generic = 2, labels = c("quality", "access", "cost"))
#' db  <- klue_simulate(N_per_class = 50, T_tasks = 8, true_K = 2, seed = 1, dgp = dgp)$database
#' fit <- klue_lcmnl(db, C = 2, dgp = dgp)
#' klue_fieller(fit, klue_mean_fn(fit, "quality"), klue_mean_fn(fit, "cost"))
#' klue_fieller(fit, c(quality_class1 = 1), c(cost_class1 = -1))
#' @export
klue_fieller <- function(fit, num, den, level = 0.95, robust = TRUE) {
  cv <- .klue_estV(fit, robust)
  if (is.function(num) || is.function(den)) {
    lin <- function(w) { a <- .klue_wvec(w, names(cv$est)); function(p) sum(a * p) }
    fa <- if (is.function(num)) num else lin(num); fb <- if (is.function(den)) den else lin(den)
    A <- fa(cv$est); B <- fb(cv$est)
    J <- .klue_jacobian(function(p) c(fa(p), fb(p)), cv$est); S <- J %*% cv$V %*% t(J)
    vAA <- S[1, 1]; vBB <- S[2, 2]; vAB <- S[1, 2]
  } else {
    a <- .klue_wvec(num, names(cv$est)); b <- .klue_wvec(den, names(cv$est))
    A <- sum(a * cv$est); B <- sum(b * cv$est)
    vAA <- as.numeric(t(a) %*% cv$V %*% a); vBB <- as.numeric(t(b) %*% cv$V %*% b)
    vAB <- as.numeric(t(a) %*% cv$V %*% b)
  }
  z2 <- stats::qnorm(1 - (1 - level) / 2)^2
  qa <- B^2 - z2 * vBB; qb <- -2 * (A * B - z2 * vAB); qc <- A^2 - z2 * vAA
  if (qa <= 0) return(c(ratio = A / B, lo = NA, hi = NA))   # denominator ~ 0: unbounded
  disc <- qb^2 - 4 * qa * qc
  if (disc < 0) return(c(ratio = A / B, lo = NA, hi = NA))
  r <- sort(c((-qb - sqrt(disc)) / (2 * qa), (-qb + sqrt(disc)) / (2 * qa)))
  c(ratio = A / B, lo = r[1], hi = r[2])
}

#' Two-one-sided-tests (TOST) equivalence test for a contrast
#'
#' Tests whether \eqn{c'\beta} lies within \eqn{\pm}\code{margin}. A small
#' \code{p_tost} rejects non-equivalence (i.e. supports equivalence).
#' @param fit A klue fit.
#' @param weights Named weight vector defining the contrast \eqn{c'\beta}, or a
#'   function of the parameter vector (delta method, \code{\link{klue_nlcom}}).
#' @param margin Positive equivalence margin.
#' @param robust Use the cluster-robust covariance (default \code{TRUE}).
#' @return Named vector: \code{estimate}, \code{se}, \code{margin}, \code{p_tost}.
#' @examples
#' dgp <- klue_dgp(n_generic = 2, labels = c("quality", "access", "cost"))
#' db  <- klue_simulate(N_per_class = 50, T_tasks = 8, true_K = 2, seed = 1, dgp = dgp)$database
#' fit <- klue_lcmnl(db, C = 2, dgp = dgp)
#' klue_tost(fit, c(access_class1 = 1, access_class2 = -1), margin = 0.5)
#' @export
klue_tost <- function(fit, weights, margin, robust = TRUE) {
  lc <- if (is.function(weights)) klue_nlcom(fit, weights, robust) else klue_lincom(fit, weights, robust)
  est <- unname(lc["estimate"]); se <- unname(lc["se"])
  p_lo <- stats::pnorm((est + margin) / se, lower.tail = FALSE)   # H0: c'b <= -margin
  p_hi <- stats::pnorm((est - margin) / se)                       # H0: c'b >=  margin
  c(estimate = est, se = se, margin = margin, p_tost = max(p_lo, p_hi))
}

#' Parameter name of a labelled coefficient in a klue fit
#'
#' Resolves a coefficient label (see the \code{labels} of \code{\link{klue_dgp}})
#' to the name it carries in \code{fit$par}: the label itself in an MNL, and
#' \code{<label>_class<c>} in a latent class fit. A coefficient common to all
#' classes resolves to its class-1 entry when \code{class} is not given (every
#' class holds the same value). Use the result as weight names in
#' \code{\link{klue_lincom}}, \code{\link{klue_wtp}} and the other tests.
#' @param fit A klue fit.
#' @param label Coefficient label.
#' @param class Optional class number(s) for a latent class fit.
#' @return Character vector of parameter names.
#' @examples
#' dgp <- klue_dgp(n_generic = 2, labels = c("quality", "access", "cost"))
#' db  <- klue_simulate(N_per_class = 50, T_tasks = 8, true_K = 2, seed = 1, dgp = dgp)$database
#' fit <- klue_lcmnl(db, C = 2, dgp = dgp)
#' klue_par(fit, "cost", class = 1:2)
#' fit$par[klue_par(fit, "cost", class = 1:2)]
#' @export
klue_par <- function(fit, label, class = NULL) {
  nm <- names(fit$par)
  if (is.null(class) && label %in% nm) return(label)
  if (is.null(class)) {
    if (!label %in% fit$common) stop("give the class of class-specific coefficient '", label, "'")
    class <- 1L
  }
  out <- paste0(label, "_class", class)
  if (!all(out %in% nm)) stop("unknown parameter(s): ", paste(setdiff(out, nm), collapse = ", "))
  out
}

# Central-difference Jacobian (rows = outputs of fn) with step 1e-6 * max(|x_i|, 1).
.klue_jacobian <- function(fn, x) {
  m <- length(fn(x)); J <- matrix(0, m, length(x))
  for (i in seq_along(x)) {
    h <- 1e-6 * max(abs(x[i]), 1); e <- replace(numeric(length(x)), i, h)
    J[, i] <- (fn(x + e) - fn(x - e)) / (2 * h)
  }
  J
}

#' Delta-method inference on a function of a klue fit's parameters
#'
#' @param fit A klue fit carrying \code{par} and a covariance.
#' @param fn Function of the full parameter vector returning one number, e.g.
#'   from \code{\link{klue_wtp_fn}} or \code{\link{klue_mean_fn}}.
#' @param robust Use the cluster-robust covariance (default \code{TRUE}).
#' @param level Confidence level of \code{lo} and \code{hi}. Default \code{0.95}.
#' @return Named vector: \code{estimate}, \code{se}, \code{z}, two-sided
#'   \code{p}, \code{lo}, \code{hi}. The gradient is a central difference with
#'   step \code{1e-6 * max(|par_i|, 1)}.
#' @examples
#' dgp <- klue_dgp(n_generic = 2, labels = c("quality", "access", "cost"))
#' db  <- klue_simulate(N_per_class = 50, T_tasks = 8, true_K = 2, seed = 1, dgp = dgp)$database
#' fit <- klue_lcmnl(db, C = 2, dgp = dgp)
#' klue_nlcom(fit, function(p) p[["quality_class1"]] / -p[["cost_class1"]])
#' @export
klue_nlcom <- function(fit, fn, robust = TRUE, level = 0.95) {
  if (!(is.numeric(level) && length(level) == 1L && level > 0 && level < 1)) stop("level must be one number between 0 and 1")
  cv <- .klue_estV(fit, robust); est <- fn(cv$est)
  if (length(est) != 1L) stop("fn must return one number; use klue_wald(fn = ) for a vector")
  J <- .klue_jacobian(fn, cv$est); se <- sqrt(drop(J %*% cv$V %*% t(J)))
  q <- stats::qnorm(1 - (1 - level) / 2)
  c(estimate = est, se = se, z = est / se, p = 2 * stats::pnorm(-abs(est / se)),
    lo = est - q * se, hi = est + q * se)
}

# Class layout of an MNL or constant-share LCMNL fit from its parameter names.
.fit_layout <- function(fit) {
  .check_estimated(fit)
  nm <- names(fit$par)
  if (is.null(nm)) stop("fit$par is unnamed; refit with vcov = TRUE")
  if (!fit$model_type %in% c("MNL", "LCMNL"))
    stop("population means are implemented for MNL and constant-share LCMNL fits")
  list(nm = nm, C = as.integer(fit$C), delta = grep("^delta[0-9]+$", nm))
}
.klue_idx <- function(L, labels, class) {
  key <- if (L$C == 1L) labels else paste0(labels, "_class", class)
  i <- match(key, L$nm)
  if (anyNA(i)) stop("unknown parameter(s): ", paste(key[is.na(i)], collapse = ", "))
  i
}
.klue_shares <- function(p, delta) { d <- c(unname(p[delta]), 0); e <- exp(d - max(d)); e / sum(e) }

#' Population mean of a coefficient as a function of the parameters
#'
#' Returns \code{function(par)} giving the share-weighted mean of a labelled
#' coefficient over the latent classes, \eqn{\sum_c \pi_c \beta_c} (the
#' coefficient itself in an MNL). Pass it to \code{\link{klue_nlcom}}, or as
#' numerator and denominator to \code{\link{klue_fieller}} for a ratio of means.
#' @param fit An MNL or constant-share LCMNL klue fit.
#' @param label Coefficient label.
#' @return A function of the parameter vector (\code{fit$par}) returning one number, the population mean of the coefficient.
#' @examples
#' dgp <- klue_dgp(n_generic = 2, labels = c("quality", "access", "cost"))
#' db  <- klue_simulate(N_per_class = 50, T_tasks = 8, true_K = 2, seed = 1, dgp = dgp)$database
#' fit <- klue_lcmnl(db, C = 2, dgp = dgp)
#' klue_nlcom(fit, klue_mean_fn(fit, "quality"))
#' @export
klue_mean_fn <- function(fit, label) {
  L <- .fit_layout(fit); i <- .klue_idx(L, label, seq_len(L$C))
  if (L$C == 1L) function(p) p[[i]] else function(p) sum(.klue_shares(p, L$delta) * p[i])
}

#' Willingness to pay as a function of the parameters
#'
#' Returns \code{function(par)} giving \eqn{-\mathrm{scale}\, a'\beta / \beta_{den}}:
#' in an MNL the ratio, in an LCMNL its share-weighted mean over the classes
#' (the population mean), or one class's ratio with \code{class}. Common
#' coefficients enter every class with the same value.
#'
#' \code{keep} averages over some classes only, for example those whose cost
#' coefficient is significantly negative. A class whose cost coefficient is
#' near zero has a very large willingness to pay, and one positive gives it the
#' wrong sign; either can dominate the population mean. \code{left_out} says
#' what the mean does with the classes left out. With \code{"rescale"} (the
#' default) the kept classes' shares are rescaled to sum to one, so the mean
#' describes the respondents of those classes. With \code{"zero"} the left-out
#' classes count with a willingness to pay of zero, so the mean still describes
#' the whole sample.
#' @param fit An MNL or constant-share LCMNL klue fit.
#' @param num Named weights over coefficient labels (constants included), e.g.
#'   \code{c(forest = 1)}, or labels, each with weight 1.
#' @param den Label of the denominator; default the fit's price coefficient.
#' @param scale Multiplier (e.g. currency units). Default \code{1}.
#' @param class Optional class number for that class's ratio.
#' @param keep Optional class numbers to average over; default all classes.
#'   Not together with \code{class}.
#' @param left_out \code{"rescale"} (default) or \code{"zero"}: how the mean
#'   treats the classes not in \code{keep}.
#' @return A function of the parameter vector (\code{fit$par}) returning one number, the willingness to pay; pass it to \code{\link{klue_nlcom}} for its standard error and interval.
#' @examples
#' dgp <- klue_dgp(n_generic = 2, labels = c("quality", "access", "cost"))
#' db  <- klue_simulate(N_per_class = 50, T_tasks = 8, true_K = 2, seed = 1, dgp = dgp)$database
#' fit <- klue_lcmnl(db, C = 2, dgp = dgp)
#' klue_nlcom(fit, klue_wtp_fn(fit, c(quality = 1)))
#' # Over class 1 only, and with class 2 counted at zero willingness to pay
#' klue_nlcom(fit, klue_wtp_fn(fit, c(quality = 1), keep = 1))
#' klue_nlcom(fit, klue_wtp_fn(fit, c(quality = 1), keep = 1, left_out = "zero"))
#' @export
klue_wtp_fn <- function(fit, num, den = NULL, scale = 1, class = NULL, keep = NULL,
                        left_out = c("rescale", "zero")) {
  L <- .fit_layout(fit)
  # The numerator: named weights, or labels with weight 1
  if (is.character(num)) num <- stats::setNames(rep(1, length(num)), num)
  if (!is.numeric(num) || is.null(names(num)) || any(names(num) == ""))
    stop("num must be named weights, e.g. c(forest = 1), or coefficient labels")
  if (is.null(den)) den <- .price_label(fit)
  all_classes <- seq_len(L$C)
  if (!is.null(class) && !is.null(keep)) stop("give either class or keep, not both")
  if (!is.null(class) && !(length(class) == 1 && class %in% all_classes))
    stop("class must be one class between 1 and ", L$C)
  if (!is.null(class) && !missing(left_out)) stop("left_out applies to a mean over classes, not to one class")
  left_out <- match.arg(left_out)
  if (is.null(keep)) keep <- all_classes
  if (!length(keep) || !all(keep %in% all_classes) || anyDuplicated(keep))
    stop("keep must list distinct classes between 1 and ", L$C)

  # Where each class's coefficients sit in the parameter vector
  num_index <- lapply(all_classes, function(c) .klue_idx(L, names(num), c))
  den_index <- .klue_idx(L, den, all_classes)
  weights <- as.numeric(num)

  # Willingness to pay of one class
  class_wtp <- function(p, c) -scale * sum(weights * p[num_index[[c]]]) / p[[den_index[c]]]

  if (!is.null(class)) return(function(p) class_wtp(p, class))

  # Share-weighted mean over the kept classes
  function(p) {
    shares <- .klue_shares(p, L$delta)[keep]
    wtp <- vapply(keep, function(c) class_wtp(p, c), numeric(1))
    if (left_out == "rescale") sum(shares * wtp) / sum(shares)   # shares of the kept classes sum to one
    else sum(shares * wtp)                                       # left-out classes add zero
  }
}

#' Which classes have a significantly negative cost coefficient
#'
#' Tests each class's cost coefficient against zero, one-sided: the null is that
#' the coefficient is zero or positive. Willingness to pay divides by the cost
#' coefficient, so a class that fails the test has a willingness to pay that is
#' very large or of the wrong sign. Pass the classes that pass to
#' \code{\link{klue_wtp_fn}} as \code{keep} to leave the others out of a
#' population mean.
#' @param fit A klue fit: MNL, latent class, or latent class with membership
#'   covariates.
#' @param price Label of the cost coefficient; default the fit's price.
#' @param alpha Level of the one-sided test. Default \code{0.05}.
#' @param robust Use the cluster-robust covariance (default \code{TRUE}).
#' @return A data frame with one row per class: \code{class}; \code{share}
#'   (with membership covariates, the mean over respondents); the cost
#'   coefficient \code{cost} with its \code{se} and \code{z}; the one-sided
#'   \code{p}; and \code{negative}, \code{TRUE} when \code{p < alpha}.
#' @examples
#' dgp <- klue_dgp(n_generic = 2, labels = c("quality", "access", "cost"))
#' db  <- klue_simulate(N_per_class = 50, T_tasks = 8, true_K = 2, seed = 1, dgp = dgp)$database
#' fit <- klue_lcmnl(db, C = 2, dgp = dgp)
#' check <- klue_cost_check(fit)
#' check
#' keep <- check$class[check$negative]
#' klue_nlcom(fit, klue_wtp_fn(fit, c(quality = 1), keep = keep))
#' @export
klue_cost_check <- function(fit, price = NULL, alpha = 0.05, robust = TRUE) {
  if (!(is.numeric(alpha) && length(alpha) == 1 && alpha > 0 && alpha < 1))
    stop("alpha must be one number between 0 and 1")
  .check_estimated(fit)
  if (robust && is.null(fit$robust_vcov))
    warning("the fit has no robust covariance; the test uses the model-based one")
  if (is.null(price)) price <- .price_label(fit)
  classes <- seq_len(fit$C)
  cost_names <- if (fit$C == 1) klue_par(fit, price) else klue_par(fit, price, class = classes)

  # One test per class of H0: cost >= 0 against H1: cost < 0
  tests <- t(vapply(cost_names, function(name) klue_lincom(fit, stats::setNames(1, name), robust), numeric(4)))
  check <- data.frame(class = classes, share = fit$class_probs,
                      cost = tests[, "estimate"], se = tests[, "se"], z = tests[, "z"],
                      p = stats::pnorm(tests[, "z"]), row.names = NULL)
  check$negative <- check$p < alpha

  if (!any(check$negative)) warning("no class has a significantly negative cost coefficient")
  check
}

#' Overshooting check of willingness to pay (Glenk et al. 2024)
#'
#' Compares the willingness to pay for the best bundle of attributes with the
#' range of costs the respondents saw, the face-validity check of Glenk,
#' Meyerhoff, Colombo and Faccioli (2024, Ecological Economics 221, 108160).
#' Willingness to pay above that range is said to overshoot.
#'
#' The threshold is the highest cost level minus the lowest non-zero one, with a
#' cost of zero taken as the status quo's; when some cost levels are negative,
#' it is the highest level minus zero. The bundle takes, for each attribute, the
#' level that gives the greatest willingness to pay: the highest level when the
#' mean marginal willingness to pay is positive, the lowest when it is negative.
#' With a negative cost coefficient this is the level with the greatest utility.
#' \code{from} sets the level each attribute counts from. With \code{"zero"}
#' (the default) it is zero, the status quo of most designs, so a dummy counts 1
#' and a continuous attribute its value. With \code{"worst"} it is the
#' attribute's level with the least willingness to pay, for designs without a
#' status quo level at zero, such as those of \code{\link{klue_design}}, whose
#' levels run from -1 to 1. Constants are left out. The levels and
#' costs are those of the available alternatives in \code{database}. Each
#' attribute column takes its best level on its own, so with interaction terms,
#' or attributes whose levels are not combined freely, the bundle may be no
#' possible alternative. Then build the bundle as weights for
#' \code{\link{klue_wtp_fn}} and pass that to \code{\link{klue_nlcom}}.
#'
#' Means over classes follow \code{\link{klue_wtp_fn}}, so \code{keep} and
#' \code{left_out} work as there, for example with the classes that pass
#' \code{\link{klue_cost_check}}. The standard error treats the chosen levels
#' as fixed.
#' @param fit An MNL or constant-share LCMNL klue fit.
#' @param database The canonical database the fit was estimated on.
#' @param keep,left_out Classes to average over, and what the mean does with
#'   the others; see \code{\link{klue_wtp_fn}}.
#' @param scale Multiplier for willingness to pay and threshold, e.g. 100 when
#'   the cost column is in hundreds of euros. Default \code{1}.
#' @param from \code{"zero"} (default) or \code{"worst"}: the level each
#'   attribute counts from, zero or its level with the least willingness to
#'   pay.
#' @return A list of two data frames. \code{bundle}: one row per attribute,
#'   with the level it counts \code{from}, its best \code{level}, its mean
#'   marginal \code{wtp} and the \code{contribution} (wtp times level minus
#'   from) to the bundle. \code{check}: the
#'   \code{threshold}, the bundle's \code{wtp} with its \code{se}, \code{lo}
#'   and \code{hi} (95\%), the \code{ratio} of wtp to threshold and
#'   \code{overshoots}, \code{TRUE} when wtp exceeds the threshold.
#' @examples
#' dgp    <- klue_dgp(n_generic = 2, labels = c("quality", "access", "cost"))
#' design <- klue_design(n_cards = 12, n_blocks = 2, dgp = dgp, algorithm = "swap",
#'                       n_start = 1, n_iter = 2000, seed = 1)
#' db     <- klue_simulate(N_per_class = 50, true_K = 2, seed = 2, dgp = dgp, design = design)$database
#' fit    <- klue_lcmnl(db, C = 2, dgp = dgp)
#' check <- klue_cost_check(fit)
#' klue_overshoot(fit, db, keep = check$class[check$negative], from = "worst")$check
#' @export
klue_overshoot <- function(fit, database, keep = NULL, left_out = c("rescale", "zero"), scale = 1,
                           from = c("zero", "worst")) {
  left_out <- match.arg(left_out)
  from <- match.arg(from)
  J <- length(grep("^price_[0-9]+$", names(database)))
  n_attributes <- length(grep("^x[0-9]+_1$", names(database)))
  if (J == 0 || n_attributes == 0) stop("database must be klue's canonical format (columns x<a>_<j> and price_<j>)")

  # Taste labels in the fit's order: the attributes, then the cost
  par_names <- names(fit$par)
  labels <- if (fit$C == 1) par_names else sub("_class1$", "", grep("_class1$", par_names, value = TRUE))
  price <- .price_label(fit)
  if (!identical(labels[n_attributes + 1], price))
    stop("the database has ", n_attributes, " attributes, but the fit's cost coefficient '", price,
         "' is not the next label; was the fit estimated on this database?")
  attributes <- labels[seq_len(n_attributes)]

  # The values an attribute (or the cost) takes on the available alternatives
  values_of <- function(column) {
    v <- unlist(lapply(seq_len(J), function(j) {
      x <- database[[sprintf(column, j)]]
      available <- database[[paste0("av_", j)]]
      if (is.null(available)) x else x[available == 1]
    }))
    if (anyNA(v)) stop("the database has NA in ", sub("_%d$", "", column), "_<j> on available alternatives")
    v
  }

  # The threshold, from the cost levels
  costs <- unique(values_of("price_%d"))
  if (any(costs < 0)) threshold <- max(costs)
  else if (any(costs > 0)) threshold <- max(costs) - min(costs[costs > 0])
  else stop("the cost column holds no non-zero level")

  # The best level of each attribute, from the sign of its mean marginal WTP,
  # and the level it counts from: zero, or the level with the least WTP
  wtp <- vapply(attributes, function(a) klue_wtp_fn(fit, stats::setNames(1, a), keep = keep, left_out = left_out)(fit$par), numeric(1))
  span <- lapply(seq_len(n_attributes), function(a) range(values_of(paste0("x", a, "_%d"))))
  level <- vapply(seq_len(n_attributes), function(a) if (wtp[a] >= 0) span[[a]][2] else span[[a]][1], numeric(1))
  reference <- if (from == "zero") rep(0, n_attributes) else
    vapply(seq_len(n_attributes), function(a) if (wtp[a] >= 0) span[[a]][1] else span[[a]][2], numeric(1))
  bundle <- data.frame(attribute = attributes, from = reference, level = level, wtp = scale * unname(wtp),
                       contribution = scale * unname(wtp) * (level - reference), row.names = NULL)

  # The bundle's WTP with its standard error
  total <- klue_nlcom(fit, klue_wtp_fn(fit, stats::setNames(level - reference, attributes), scale = scale,
                                       keep = keep, left_out = left_out))
  threshold <- scale * threshold
  check <- data.frame(threshold = threshold, wtp = total[["estimate"]], se = total[["se"]],
                      lo = total[["lo"]], hi = total[["hi"]], ratio = total[["estimate"]] / threshold,
                      overshoots = total[["estimate"]] > threshold)
  list(bundle = bundle, check = check)
}

#' Choices by cost level
#'
#' For each cost level in the data, how often the alternatives at that level
#' were chosen: the bid acceptance that Glenk et al. (2024, Ecological
#' Economics 221, 108160, p. 9) ask designers to check in each pilot round.
#' They advise raising the highest cost level when its bid acceptance is
#' relatively high (their example: above 10 to 15\%) and the curve has not
#' flattened at the top, and lowering it when the curve falls only slightly
#' between the two highest levels at low values (their example: below 5\%).
#' Two measures, after Glenk, Meyerhoff, Akaichi and Martin-Ortega (2019,
#' Resource and Energy Economics 57, 135-155): \code{chosen}, the share of the
#' alternatives shown at a cost level that were chosen (their Table 5; the
#' "percentage of alternatives chosen by cost attribute level" of Glenk et al.
#' 2024, p. 3), and \code{at_least}, the share of tasks whose chosen
#' alternative costs that level or more, which is 1 at the lowest level and
#' falls as the cost rises (their Fig. 2). Whether a share calls for other cost
#' levels is left to the researcher.
#'
#' With a fit, each respondent's tasks are also weighted by their posterior
#' class probabilities, which gives the same measures class by class. The
#' shares mix the cost with the other attributes on the cards; the test of
#' a class's cost coefficient is \code{\link{klue_cost_check}}.
#' @param database Canonical database with \code{CHOICE}; unavailable
#'   alternatives (\code{av_j == 0}) are left out.
#' @param fit Optional klue fit estimated on \code{database}, for the measures
#'   by class.
#' @param scale Multiplier for the cost levels, e.g. 100 when the cost column
#'   is in hundreds of euros. Default \code{1}.
#' @return A data frame with one row per group and cost level: \code{class}
#'   (\code{"all"}, then the class numbers), \code{cost}, \code{shown} (the
#'   alternatives shown at that cost, weighted by the class probabilities for
#'   a class), \code{chosen} and \code{at_least}.
#' @examples
#' dgp    <- klue_dgp(n_generic = 2, labels = c("quality", "access", "cost"))
#' design <- klue_design(n_cards = 12, n_blocks = 2, dgp = dgp, algorithm = "swap",
#'                       n_start = 1, n_iter = 2000, seed = 1)
#' db     <- klue_simulate(N_per_class = 50, true_K = 2, seed = 2, dgp = dgp, design = design)$database
#' fit    <- klue_lcmnl(db, C = 2, dgp = dgp)
#' klue_cost_response(db, fit)
#' @export
klue_cost_response <- function(database, fit = NULL, scale = 1) {
  J <- length(grep("^price_[0-9]+$", names(database)))
  if (J == 0) stop("database must be klue's canonical format (columns price_<j>)")
  if (!"CHOICE" %in% names(database)) stop("database has no CHOICE column")
  n <- nrow(database)

  # One row per task and available alternative: its cost and whether it was chosen
  shown <- do.call(rbind, lapply(seq_len(J), function(j) {
    available <- if (is.null(database[[paste0("av_", j)]])) rep(TRUE, n) else database[[paste0("av_", j)]] == 1
    data.frame(task = seq_len(n), cost = database[[paste0("price_", j)]], chosen = database$CHOICE == j)[available, ]
  }))
  shown <- shown[!is.na(shown$cost), ]
  chosen_cost <- shown$cost[shown$chosen][order(shown$task[shown$chosen])]   # one per task
  if (length(chosen_cost) != n) stop("every task needs one chosen, available alternative")

  # Weights of each task: 1 for the whole sample, the posterior class probabilities for each class
  weights <- matrix(1, n, 1, dimnames = list(NULL, "all"))
  if (!is.null(fit) && fit$C > 1) {
    respondents <- unique(database$ID)                    # the order of the posteriors' rows
    if (nrow(fit$posteriors) != length(respondents)) stop("fit has ", nrow(fit$posteriors),
      " respondents and database ", length(respondents), "; was the fit estimated on this database?")
    posterior <- fit$posteriors[match(database$ID, respondents), , drop = FALSE]
    weights <- cbind(weights, posterior)
    colnames(weights) <- c("all", seq_len(fit$C))
  }

  levels <- sort(unique(shown$cost))
  out <- do.call(rbind, lapply(colnames(weights), function(g) {
    w_shown <- weights[shown$task, g]; w_task <- weights[, g]
    do.call(rbind, lapply(levels, function(l) {
      at_level <- shown$cost == l
      data.frame(class = g, cost = scale * l, shown = sum(w_shown[at_level]),
                 chosen = sum(w_shown[at_level & shown$chosen]) / sum(w_shown[at_level]),
                 at_least = sum(w_task[chosen_cost >= l]) / sum(w_task))
    }))
  }))
  rownames(out) <- NULL
  out
}
