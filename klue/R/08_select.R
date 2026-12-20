# klue_select(): the selection rule as one function, its settings in
# klue_rule(), its decision in klue_select_rule(). klue() is unchanged.

#' Settings of the selection rule
#'
#' Collects what \code{\link{klue_select}} does, so that the settings can be
#' fixed, and registered, before the data are seen. The steps:
#' \enumerate{
#'   \item Latent class models for every \code{C} in \code{C}. When the BIC is
#'     lowest at the largest of them, \code{C} is extended until two successive
#'     values fail to lower the minimum, or to \code{C_cap}. The BIC-best
#'     \code{C} follows.
#'   \item The mixed logit benchmarks in \code{benchmarks}, each a list of
#'     arguments for \code{\link{klue_mmnl}}.
#'   \item Second starts, unless a side already leads by \code{second_margin}
#'     BIC points: random-partition starts for the latent class model at the
#'     BIC-best \code{C} (\code{starts[1]}) and its neighbours
#'     (\code{starts[2]}), following the BIC-best \code{C} if it moves, and a
#'     neutral start for the best mixed logit. A local maximum on one side
#'     favours the other side; one on the leading side could only widen its
#'     lead. When the second starts make the largest fitted \code{C} the
#'     BIC-best, the extension of step 1 continues, with second starts at each
#'     new \code{C}.
#'   \item The reading: continuous when the best mixed logit's BIC is at least
#'     \code{margin} points below the BIC-best latent class model's; discrete
#'     when that model has two or more classes and its BIC is at least
#'     \code{margin} points below; none when it is the one-class MNL and wins by
#'     that margin; a tie otherwise. Kass and Raftery (1995, Journal of the
#'     American Statistical Association 90, 773-795) call a BIC difference of 6
#'     to 10 strong evidence and one above 10 very strong.
#'   \item Optional entropy step: from the BIC-best \code{C} down, the smaller
#'     model is preferred while the normalised entropy falls by more than
#'     \code{entropy_drop} as a class is added.
#'   \item Optional admissibility: the largest \code{C} up to that point whose
#'     fit passes every check in \code{admissible}, for example
#'     \code{\link{klue_admit_cost}}.
#' }
#' The model to report: the best mixed logit when the reading is continuous;
#' the latent class model of the last two steps when it is discrete, or when
#' there is no benchmark; the MNL when it is none; and for a tie both
#' (\code{tie = "both"}) or the one with fewer parameters. When the
#' admissibility step leaves no latent class model, the decision says so
#' (\code{"none_admissible"}), and a tie goes to the mixed logit.
#' @param C Numbers of classes fitted first. Default \code{1:6}.
#' @param C_cap Largest \code{C} of the extension; \code{NULL} for none.
#'   Default \code{12}.
#' @param benchmarks Named list of mixed logit benchmarks, each a list of
#'   arguments for \code{klue_mmnl}; \code{list()} for none. Default one
#'   benchmark with \code{klue_mmnl}'s defaults.
#' @param margin BIC points for the reading. Default \code{6}.
#' @param second_starts Run the second starts. Default \code{TRUE}.
#' @param second_margin Lead in BIC points that spares a side its second start.
#'   Default \code{10}.
#' @param starts Random-partition starts at the BIC-best \code{C} and at each
#'   neighbour. Default \code{c(60, 20)}.
#' @param entropy_drop Fall in normalised entropy that prefers the smaller
#'   model; \code{NULL} (default) for no entropy step.
#' @param admissible Named list of checks, each a function of a fit returning
#'   \code{TRUE} or \code{FALSE}; \code{list()} (default) for none.
#' @param tie \code{"both"} (default) or \code{"fewer_parameters"}.
#' @return A \code{klue_rule} object.
#' @examples
#' klue_rule(C = 1:4, admissible = list(cost = klue_admit_cost()))
#' @export
klue_rule <- function(C = 1:6, C_cap = 12L, benchmarks = list(independent = list()), margin = 6,
                      second_starts = TRUE, second_margin = 10, starts = c(60L, 20L),
                      entropy_drop = NULL, admissible = list(), tie = c("both", "fewer_parameters")) {
  tie <- match.arg(tie)
  C <- sort(unique(as.integer(C)))
  if (!length(C) || any(C < 1L)) stop("C must hold whole numbers of 1 or more")
  if (!is.null(C_cap) && C_cap < max(C)) stop("C_cap must be at least max(C)")
  if (!is.list(benchmarks) || (length(benchmarks) && (is.null(names(benchmarks)) || any(names(benchmarks) == ""))))
    stop("benchmarks must be a named list of argument lists for klue_mmnl")
  if (!is.list(admissible) || (length(admissible) && (is.null(names(admissible)) || any(names(admissible) == "") ||
                                                       !all(vapply(admissible, is.function, logical(1))))))
    stop("admissible must be a named list of functions of a fit")
  if (length(starts) != 2L || any(starts < 1)) stop("starts must give two numbers of starts, e.g. c(60, 20)")
  if (!is.null(entropy_drop) && !(entropy_drop > 0 && entropy_drop < 1)) stop("entropy_drop must lie between 0 and 1")
  structure(list(C = C, C_cap = C_cap, benchmarks = benchmarks, margin = margin, second_starts = second_starts,
                 second_margin = second_margin, starts = as.integer(starts), entropy_drop = entropy_drop,
                 admissible = admissible, tie = tie), class = "klue_rule")
}

#' Admissibility checks for the selection rule
#'
#' Checks for \code{klue_rule(admissible = )}, each a function of a fit that
#' returns \code{TRUE} when the fit passes. \code{klue_admit_cost}: every
#' class has a significantly negative cost coefficient
#' (\code{\link{klue_cost_check}}). \code{klue_admit_signs}: no class has a
#' coefficient significantly of the sign opposite to the one expected
#' (one-sided at \code{alpha}, robust standard errors); a coefficient that is
#' not significant passes. \code{klue_admit_share}: every class holds at least
#' \code{min_share} of the respondents. A fit without a usable covariance does
#' not pass a check that needs one.
#' @param alpha Level of the one-sided tests. Default \code{0.05}.
#' @param price Label of the cost coefficient; default the fit's price.
#' @param signs Named vector of expected signs (\code{1} or \code{-1}) by
#'   coefficient label.
#' @param min_share Smallest class share.
#' @return A function of a fit returning \code{TRUE} or \code{FALSE}.
#' @examples
#' klue_rule(admissible = list(cost = klue_admit_cost(), signs = klue_admit_signs(c(x1 = 1)),
#'                             share = klue_admit_share(0.05)))
#' @name klue_admit
NULL

#' @rdname klue_admit
#' @export
klue_admit_cost <- function(alpha = 0.05, price = NULL) {
  force(alpha); force(price)
  function(fit) all(suppressWarnings(klue_cost_check(fit, price = price, alpha = alpha))$negative)
}

#' @rdname klue_admit
#' @export
klue_admit_signs <- function(signs, alpha = 0.05) {
  if (is.null(names(signs)) || !all(signs %in% c(-1, 1))) stop("signs must be a named vector of 1 and -1")
  force(alpha)
  function(fit) {
    cv <- .klue_estV(fit, robust = TRUE)
    for (label in names(signs)) {
      names_c <- if (fit$C == 1L) klue_par(fit, label) else klue_par(fit, label, class = seq_len(fit$C))
      z <- cv$est[names_c] / sqrt(diag(cv$V)[names_c])
      if (any(signs[[label]] * z < stats::qnorm(alpha))) return(FALSE)   # significantly of the wrong sign
    }
    TRUE
  }
}

#' @rdname klue_admit
#' @export
klue_admit_share <- function(min_share) {
  force(min_share)
  function(fit) all(fit$class_probs >= min_share)
}

#' Select a model by the selection rule
#'
#' Fits the candidates that \code{rule} asks for and applies it; see
#' \code{\link{klue_rule}} for the steps. The decision comes from
#' \code{\link{klue_select_rule}}, which can be rerun on the returned
#' candidates under other settings without refitting.
#' @param database Canonical database.
#' @param dgp Its dgp (\code{\link{klue_dgp}}); default built from the
#'   database's columns, with the attribute labels it carries.
#' @param rule Settings from \code{\link{klue_rule}}.
#' @param n_cores Cores for the latent class starts. Default \code{1}.
#' @param seed Seed of the random-partition starts. Default \code{1}.
#' @param verbose Print a line per step. Default \code{TRUE}.
#' @return A list: \code{decision} (from \code{klue_select_rule}),
#'   \code{candidates} (one row per fitted model: \code{model}, \code{name},
#'   \code{C}, \code{start}, \code{converged}, \code{LL}, \code{k}, \code{BIC},
#'   \code{entropy}, \code{admissible}, \code{failed_checks}), the fits
#'   \code{lcmnl} (by \code{C}) and \code{mmnl} (by benchmark), and the
#'   \code{rule}.
#' @examples
#' dgp <- klue_dgp(n_generic = 2, labels = c("quality", "access", "cost"))
#' db  <- klue_simulate(N_per_class = 50, T_tasks = 8, true_K = 2, seed = 1, dgp = dgp)$database
#' rule <- klue_rule(C = 1:3, C_cap = NULL, benchmarks = list(), starts = c(10, 5))
#' sel  <- klue_select(db, dgp, rule, verbose = FALSE)
#' sel$decision$C
#' sel$candidates
#' @export
klue_select <- function(database, dgp = NULL, rule = klue_rule(), n_cores = 1L, seed = 1L, verbose = TRUE) {
  if (!inherits(rule, "klue_rule")) stop("rule must come from klue_rule()")
  if (is.null(dgp)) dgp <- .dgp_of_database(database)
  .check_database(database, dgp)   # a data error stops here, not as a model that did not converge
  say <- function(...) if (verbose) message(sprintf(...))

  # Latent class models, extended while the BIC keeps falling at the top
  quiet_starts <- function(m) if (grepl("^  \\[klue C=", conditionMessage(m))) invokeRestart("muffleMessage")
  fit_lc <- function(C) {
    fit <- tryCatch(withCallingHandlers(klue_lcmnl(database, C, dgp = dgp, n_cores = n_cores), message = quiet_starts),
                    error = function(e) list(converged = FALSE, C = C, LL = NA_real_, k = NA_integer_, BIC = NA_real_))
    fit$start <- "clustering"
    say("latent classes, C = %d: BIC %.1f", C, fit$BIC)
    fit
  }
  lcmnl <- list()
  for (C in rule$C) lcmnl[[as.character(C)]] <- fit_lc(C)
  while (!is.null(nxt <- .extend_next(.bic_of(lcmnl), rule))) lcmnl[[as.character(nxt)]] <- fit_lc(nxt)

  # Mixed logit benchmarks
  fit_mm <- function(args) {
    fit <- tryCatch(do.call(klue_mmnl, c(list(database = database, dgp = dgp), utils::modifyList(list(quiet = !verbose), args))),
                    error = function(e) list(converged = FALSE, LL = NA_real_, k = NA_integer_, BIC = NA_real_))
    fit$start <- if (is.null(args$start)) "default" else args$start
    fit
  }
  mmnl <- lapply(rule$benchmarks, fit_mm)
  for (nm in names(mmnl)) say("mixed logit %s: BIC %.1f", nm, mmnl[[nm]]$BIC)

  # Second starts, for each side that does not already lead by second_margin. When
  # they move the BIC-best C to the top, the extension continues, with second
  # starts at the new C, until both settle.
  if (rule$second_starts) {
    lead <- .mmnl_lead(lcmnl, mmnl)            # LCMNL's BIC minus the mixed logit's: positive when the mixed logit leads
    if (is.na(lead) || lead > -rule$second_margin) repeat {
      lcmnl <- .lcmnl_second_starts(database, dgp, lcmnl, rule, seed, say)
      if (is.null(nxt <- .extend_next(.bic_of(lcmnl), rule))) break
      while (!is.null(nxt)) {
        lcmnl[[as.character(nxt)]] <- fit_lc(nxt)
        nxt <- .extend_next(.bic_of(lcmnl), rule)
      }
    }
    if (!is.na(lead) && lead < rule$second_margin) {
      best <- names(mmnl)[which.min(.bic_of(mmnl))]
      refit <- fit_mm(utils::modifyList(rule$benchmarks[[best]], list(start = "zero", warm_start = NULL)))
      if (isTRUE(refit$converged) && refit$LL > mmnl[[best]]$LL + 1e-6) {
        say("mixed logit %s: a neutral start raises the log-likelihood by %.2f", best, refit$LL - mmnl[[best]]$LL)
        refit$start <- "neutral"; mmnl[[best]] <- refit
      }
    }
  }

  candidates <- .candidate_table(lcmnl, mmnl, rule$admissible)
  decision <- klue_select_rule(candidates, rule)
  say("decision: %s", paste(decision$decided_by, collapse = "; "))
  list(decision = decision, candidates = candidates, lcmnl = lcmnl, mmnl = mmnl, rule = rule)
}

#' The decision of the selection rule from fitted candidates
#'
#' Applies \code{rule} to a candidate table as \code{\link{klue_select}}
#' returns it. It fits nothing, so it can rerun the decision under other
#' settings (\code{margin}, \code{entropy_drop}, \code{tie}); the admissibility
#' column comes from the fits, so other checks need \code{klue_select} again.
#' @param candidates Candidate table from \code{klue_select}.
#' @param rule Settings from \code{\link{klue_rule}}.
#' @return A list: \code{C_bic} (BIC-best number of classes),
#'   \code{C_entropy}, \code{C_admissible} (\code{NA} when no fit is
#'   admissible), \code{benchmark} (the best mixed logit), \code{lead} (the
#'   latent class model's BIC minus the mixed logit's), \code{reading},
#'   \code{model} (\code{"lcmnl"}, \code{"mmnl"}, \code{"both"} or
#'   \code{"none_admissible"}), \code{C} (classes of the model to report, 1 for
#'   the MNL) and \code{decided_by} (the steps that applied).
#' @examples
#' dgp <- klue_dgp(n_generic = 2, labels = c("quality", "access", "cost"))
#' db  <- klue_simulate(N_per_class = 50, T_tasks = 8, true_K = 2, seed = 1, dgp = dgp)$database
#' rule <- klue_rule(C = 1:3, C_cap = NULL, benchmarks = list(), starts = c(10, 5))
#' sel  <- klue_select(db, dgp, rule, verbose = FALSE)
#' klue_select_rule(sel$candidates, rule)$C_bic
#' @export
klue_select_rule <- function(candidates, rule) {
  if (!inherits(rule, "klue_rule")) stop("rule must come from klue_rule()")
  lc <- candidates[candidates$model == "lcmnl" & candidates$converged %in% TRUE, , drop = FALSE]
  if (!nrow(lc)) stop("no latent class model converged")
  lc <- lc[order(lc$C), , drop = FALSE]
  C_bic <- lc$C[which.min(lc$BIC)]
  steps <- sprintf("BIC: C = %d", C_bic)

  # Entropy step
  C_entropy <- C_bic
  if (!is.null(rule$entropy_drop)) {
    E <- stats::setNames(lc$entropy, lc$C)
    falls <- function(C) {
      e_now <- E[as.character(C)]; e_less <- E[as.character(C - 1L)]
      !is.na(e_now) && !is.na(e_less) && e_less - e_now > rule$entropy_drop
    }
    while (C_entropy >= 3L && falls(C_entropy)) C_entropy <- C_entropy - 1L
    if (C_entropy < C_bic) steps <- c(steps, sprintf("entropy: C = %d", C_entropy))
  }

  # Admissibility
  ok <- lc$C[lc$admissible %in% TRUE & lc$C <= C_entropy]
  C_admissible <- if (length(ok)) max(ok) else NA_integer_
  if (is.na(C_admissible)) steps <- c(steps, "admissibility: no admissible latent class model")
  else if (C_admissible < C_entropy) steps <- c(steps, sprintf("admissibility: C = %d", C_admissible))

  # The reading against the best mixed logit
  mm_all <- candidates[candidates$model == "mmnl", , drop = FALSE]
  mm <- mm_all[mm_all$converged %in% TRUE, , drop = FALSE]
  benchmark <- NA_character_; lead <- NA_real_; reading <- NA_character_
  if (nrow(mm_all)) {
    if (nrow(mm)) {
      benchmark <- mm$name[which.min(mm$BIC)]
      lead <- min(lc$BIC) - min(mm$BIC)
    }
    reading <- .heterogeneity_reading(min(lc$BIC), C_bic, if (nrow(mm)) min(mm$BIC) else NA_real_, rule$margin)
    steps <- c(steps, if (is.na(lead)) "benchmark: no mixed logit converged"
                      else sprintf("benchmark %s: %s (latent classes %+.1f BIC points against it)", benchmark, reading, lead))
  }

  lc_choice <- if (is.na(C_admissible)) "none_admissible" else "lcmnl"
  mnl_admissible <- isTRUE(lc$admissible[lc$C == 1L])
  model <- switch(if (is.na(reading)) "no_benchmark" else reading,
    continuous  = "mmnl",
    none        = if (mnl_admissible) "lcmnl" else "none_admissible",
    tie         = if (lc_choice == "none_admissible") "mmnl"          # only the mixed logit is admissible
                  else if (rule$tie == "both") "both" else {
      k_lc <- lc$k[lc$C == C_bic]; k_mm <- mm$k[mm$name == benchmark]
      if (k_mm < k_lc) "mmnl" else lc_choice
    },
    lc_choice)                                  # discrete, no benchmark, or no mixed logit converged
  if (identical(reading, "tie") && lc_choice == "none_admissible")
    steps <- c(steps, "tie: no admissible latent class model, so the mixed logit")
  C <- switch(model, mmnl = NA_integer_, none_admissible = NA_integer_,
              if (identical(reading, "none")) 1L else C_admissible)
  list(C_bic = C_bic, C_entropy = C_entropy, C_admissible = C_admissible, benchmark = benchmark, lead = lead,
       reading = reading, model = model, C = C, decided_by = steps)
}

# The reading of the heterogeneity by a BIC margin (threshold, 6 points by default)
.heterogeneity_reading <- function(lc_bic, lc_C, mmnl_bic, threshold = 6) {
  if (is.na(mmnl_bic)) return("mmnl_failed")
  if (mmnl_bic <= lc_bic - threshold) return("continuous")
  if (lc_bic <= mmnl_bic - threshold) return(if (lc_C >= 2) "discrete" else "none")
  "tie"
}

# The next C of the extension, or NULL: it starts when the BIC is lowest at the
# largest C of the rule and stops when two successive C fail to lower the minimum
.extend_next <- function(bic, rule) {
  if (is.null(rule$C_cap)) return(NULL)
  C_fit <- as.integer(names(bic)); top <- max(C_fit)
  if (all(is.na(bic))) return(NULL)
  C_min <- C_fit[which.min(bic)]
  started <- C_min == max(rule$C) || top > max(rule$C)
  if (!started || top >= rule$C_cap || top - C_min >= 2L) return(NULL)
  top + 1L
}

.bic_of <- function(fits) vapply(fits, function(f) if (isTRUE(f$converged)) f$BIC else NA_real_, numeric(1))

# The BIC-best latent class model's BIC minus the best mixed logit's; NA without a converged mixed logit
.mmnl_lead <- function(lcmnl, mmnl) {
  mm <- .bic_of(mmnl)
  if (!length(mm) || all(is.na(mm))) return(NA_real_)
  min(.bic_of(lcmnl), na.rm = TRUE) - min(mm, na.rm = TRUE)
}

# Random-partition starts at the BIC-best C (rule$starts[1]) and its neighbours
# (rule$starts[2]), following the BIC-best C until it stays; a start replaces a
# fit when it reaches a higher log-likelihood. Each fit records the random
# starts run at its C (random_starts), so a later call runs only the missing ones.
.lcmnl_second_starts <- function(database, dgp, lcmnl, rule, seed, say) {
  run <- vapply(lcmnl, function(f) if (is.null(f$random_starts)) 0L else as.integer(f$random_starts), integer(1))
  repeat {
    bic <- .bic_of(lcmnl); C_best <- as.integer(names(bic))[which.min(bic)]
    targets <- intersect(c(C_best - 1L, C_best, C_best + 1L), as.integer(names(lcmnl)))
    targets <- targets[targets >= 2L]
    want <- ifelse(targets == C_best, rule$starts[1], rule$starts[2])
    todo <- targets[want > run[as.character(targets)]]
    if (!length(todo)) break
    for (C in todo) {
      key <- as.character(C); n <- if (C == C_best) rule$starts[1] else rule$starts[2]
      new <- seq.int(run[key] + 1L, n)
      starts <- get_random_partition_starts(database, C, n_starts = n, seed = seed, dgp = dgp, which = new)
      fits <- lapply(starts, function(s) tryCatch(
        estimate_lcmnl(database, C, start_betas = s$betas, start_shares = s$shares, dgp = dgp, vcov = FALSE),
        error = function(e) NULL))
      LL <- vapply(fits, function(f) if (!is.null(f) && isTRUE(f$converged)) f$LL else -Inf, numeric(1))
      run[key] <- n
      current <- if (isTRUE(lcmnl[[key]]$converged)) lcmnl[[key]]$LL else -Inf
      if (max(LL) > current + 1e-6) {
        best <- tryCatch(estimate_lcmnl(database, C, dgp = dgp, start_par = fits[[which.max(LL)]]$par),   # with its covariance
                         error = function(e) NULL)
        if (is.null(best)) warning(sprintf(paste("latent classes, C = %d: the best random-partition start (log-likelihood",
                                                 "%.2f higher) failed in its covariance refit; the fit keeps its earlier optimum"),
                                           C, max(LL) - current), call. = FALSE)
        else if (isTRUE(best$converged) && best$LL > current + 1e-6) {
          say("latent classes, C = %d: a random-partition start raises the log-likelihood by %.2f", C, best$LL - current)
          best$start <- "random partition"; lcmnl[[key]] <- best
        }
      }
      lcmnl[[key]]$random_starts <- n
    }
  }
  lcmnl
}

# One row per fitted model, with the admissibility checks of the latent class fits
.candidate_table <- function(lcmnl, mmnl, checks) {
  row <- function(model, name, C, f, admissible, failed)
    data.frame(model = model, name = name, C = C, start = if (is.null(f$start)) NA_character_ else f$start,
               converged = isTRUE(f$converged), LL = f$LL, k = f$k, BIC = if (isTRUE(f$converged)) f$BIC else NA_real_,
               entropy = if (is.null(f$entropy_norm)) NA_real_ else f$entropy_norm,
               admissible = admissible, failed_checks = failed, stringsAsFactors = FALSE)
  lc_rows <- lapply(names(lcmnl), function(key) {
    f <- lcmnl[[key]]
    passed <- if (!isTRUE(f$converged)) logical(0)
              else vapply(checks, function(chk) isTRUE(tryCatch(chk(f), error = function(e) FALSE)), logical(1))
    admissible <- if (!isTRUE(f$converged)) NA else all(passed)
    row("lcmnl", paste0("C", key), as.integer(key), f, admissible, paste(names(passed)[!passed], collapse = ", "))
  })
  mm_rows <- lapply(names(mmnl), function(nm) row("mmnl", nm, NA_integer_, mmnl[[nm]], NA, ""))
  do.call(rbind, c(lc_rows, mm_rows))
}

# A dgp from a canonical database: its alternatives, attributes and attribute labels
.dgp_of_database <- function(database) {
  J <- attr(database, "n_alternatives"); n_generic <- attr(database, "n_generic")
  if (is.null(J)) J <- length(grep("^price_[0-9]+$", names(database)))
  if (is.null(n_generic)) n_generic <- length(grep("^x[0-9]+_1$", names(database)))
  if (J < 2 || n_generic < 1) stop("database must be klue's canonical format; or pass dgp")
  labels <- attr(database, "attr_labels")
  if (!is.null(labels) && length(labels) == n_generic + 1L && !anyDuplicated(labels))
    klue_dgp(n_generic, J, labels = labels) else klue_dgp(n_generic, J)
}
