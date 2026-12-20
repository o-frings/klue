# klue_check_design(): simulate a design under the preferences a study allows
# for and apply the selection rule (klue_select) to each simulated dataset.

#' Check a design with the selection rule before fielding
#'
#' For each population and replication, simulates the choices of \code{N}
#' respondents on the design, with the blocks assigned at random in equal
#' numbers, and applies \code{\link{klue_select}} with \code{rule}, so the
#' check runs the same rule as the analysis. Every population in one
#' replication uses the seed \code{seed + rep}, for the data and for the
#' random-partition starts, so populations are compared on the same block
#' assignment and draws.
#'
#' With \code{dir}, the three tables are saved there after every replication,
#' with the settings, and a rerun skips the replications already saved, so a
#' long check can stop and resume. The settings are \code{N}, \code{seed},
#' the rule, the design (cards, blocks and the dgp's model structure) and the
#' populations; a function in the rule or among the populations counts by its
#' code and the values it uses. A rerun with other settings in the same folder
#' stops; a rerun may add populations under new names. Processes that run at
#' the same time need folders of their own; their tables can be joined with
#' \code{rbind}.
#' @param design A design from \code{\link{klue_design}} or
#'   \code{\link{klue_read_ngene}}.
#' @param populations A named list of \code{\link{klue_population}} results
#'   (or functions of \code{N} returning coefficient rows).
#' @param N Respondents per replication.
#' @param rule Settings from \code{\link{klue_rule}}.
#' @param reps Replication numbers. Default \code{1:20}.
#' @param seed Base seed: replication \code{r} uses \code{seed + r}. Default
#'   \code{1}. The caller's random-number stream is left as it was.
#' @param n_cores Cores for the latent class starts. Default \code{1}.
#' @param dir Optional folder that keeps the results between runs.
#' @param verbose Print one line per replication. Default \code{TRUE}.
#' @return A list of four data frames. \code{results}: one row per population
#'   and replication, with \code{truth} and \code{n_classes} from the
#'   population, the \code{seed}, the decision of \code{klue_select_rule}
#'   (\code{C_bic}, \code{C_entropy}, \code{C_admissible}, \code{benchmark},
#'   \code{lead}, \code{reading}, \code{model}, \code{C}, \code{decided_by}),
#'   the fits that did not converge and the \code{seconds}. \code{candidates}:
#'   the candidate table of every replication. \code{classes}: for every
#'   fitted latent class model, one row per class with its share and each
#'   coefficient with its standard error (\code{se_} columns; robust when
#'   available). \code{summary}: one row per population, with the mean
#'   \code{C_bic} and \code{C}, the share of replications in which
#'   \code{C_bic} equals the true number of classes (\code{correct_C}, for
#'   discrete populations), the shares of each reading, the share in which the
#'   admissibility step lowered \code{C} or found no admissible model, and the
#'   fits that failed.
#' @examples
#' \donttest{
#' dgp    <- klue_dgp(n_generic = 2)
#' design <- klue_design(n_cards = 12, n_blocks = 2, dgp = dgp, algorithm = "swap",
#'                       n_start = 1, n_iter = 2000, seed = 1)
#' pops <- list(
#'   two_classes = klue_population(rbind(c(1, -1, -1.5), c(-1, 1, -1.5)), sd = 0.2),
#'   continuous  = klue_population(c(0, 0, -1.5), sd = 0.8))
#' rule  <- klue_rule(C = 1:2, C_cap = NULL, benchmarks = list(), starts = c(10, 5))
#' check <- klue_check_design(design, pops, N = 100, rule = rule, reps = 1:2, verbose = FALSE)
#' check$summary
#' }
#' @export
klue_check_design <- function(design, populations, N, rule = klue_rule(), reps = 1:20, seed = 1L,
                              n_cores = 1L, dir = NULL, verbose = TRUE) {
  rng <- .rng_get(); on.exit(.rng_set(rng), add = TRUE)   # the caller's stream is left as it was
  dgp <- design$dgp
  if (is.null(design$cards) || is.null(design$T) || is.null(dgp))
    stop("design must come from klue_design() or klue_read_ngene()")
  if (!is.list(populations) || is.null(names(populations)) || any(names(populations) == ""))
    stop("populations must be a named list of klue_population() results")
  if (!inherits(rule, "klue_rule")) stop("rule must come from klue_rule()")
  clash <- intersect(.par_labels(dgp), c("population", "rep", "C", "class", "share"))
  if (length(clash)) stop("coefficient label(s) ", paste(clash, collapse = ", "), " clash with columns of the class table; rename them in the dgp")

  tables <- .check_load(dir, .check_settings(N, rule, seed, design, populations))
  done <- paste(tables$results$population, tables$results$rep)

  for (p in names(populations)) for (r in reps) {
    if (paste(p, r) %in% done) next
    t0 <- Sys.time()
    pop <- populations[[p]]
    set.seed(seed + r)
    database <- .build_attr_database(N, design$T, dgp, design)$database
    database <- klue_simulate_choices(database, pop(N), dgp)
    sel <- klue_select(database, dgp, rule, n_cores = n_cores, seed = seed + r, verbose = FALSE)

    id <- data.frame(population = p, rep = r, stringsAsFactors = FALSE)
    d <- sel$decision
    result <- cbind(id, truth = if (is.null(attr(pop, "truth"))) NA_character_ else attr(pop, "truth"),
                    n_classes = if (is.null(attr(pop, "n_classes"))) NA_integer_ else attr(pop, "n_classes"),
                    seed = seed + r, C_bic = d$C_bic, C_entropy = d$C_entropy, C_admissible = d$C_admissible,
                    benchmark = d$benchmark, lead = d$lead, reading = d$reading, model = d$model, C = d$C,
                    decided_by = paste(d$decided_by, collapse = "; "),
                    failed_fits = sum(!sel$candidates$converged),
                    seconds = as.numeric(difftime(Sys.time(), t0, units = "secs")), stringsAsFactors = FALSE)
    classes <- do.call(rbind, lapply(names(sel$lcmnl), function(key) .class_rows(sel$lcmnl[[key]], as.integer(key))))
    tables$results <- rbind(tables$results, result)
    tables$candidates <- rbind(tables$candidates, cbind(id, sel$candidates))
    if (!is.null(classes)) tables$classes <- rbind(tables$classes, cbind(id, classes))
    .check_save(dir, tables)
    if (verbose) message(sprintf("%s, rep %d: BIC-best C %d, report %s%s, reading %s (%.0f s)", p, r, d$C_bic, d$model,
                                 if (is.na(d$C)) "" else sprintf(" with C = %d", d$C), d$reading, result$seconds))
  }

  keep <- function(x) {
    if (is.null(x)) return(NULL)
    x <- x[x$population %in% names(populations) & x$rep %in% reps, , drop = FALSE]
    x <- x[order(match(x$population, names(populations)), x$rep), , drop = FALSE]
    rownames(x) <- NULL
    x
  }
  results <- keep(tables$results)
  if (sum(results$failed_fits) > 0) warning(sum(results$failed_fits), " fits did not converge")
  list(results = results, candidates = keep(tables$candidates), classes = keep(tables$classes),
       summary = .check_summary(results, names(populations)))
}

# One row per class of a latent class fit: share, coefficients and standard errors
.class_rows <- function(fit, C) {
  if (!isTRUE(fit$converged)) return(NULL)
  V <- if (!is.null(fit$robust_vcov)) fit$robust_vcov else fit$vcov
  se <- if (is.null(V) || anyNA(V)) rep(NA_real_, length(fit$par)) else sqrt(pmax(diag(V), 0))
  names(se) <- names(fit$par)
  labels <- if (C == 1L) names(fit$par) else sub("_class1$", "", grep("_class1$", names(fit$par), value = TRUE))
  do.call(rbind, lapply(seq_len(C), function(c) {
    nm <- if (C == 1L) labels else paste0(labels, "_class", c)
    row <- data.frame(C = C, class = c, share = fit$class_probs[c])
    for (i in seq_along(labels)) {
      row[[labels[i]]] <- unname(fit$par[nm[i]])
      row[[paste0("se_", labels[i])]] <- unname(se[nm[i]])
    }
    row
  }))
}

# The settings a saved check must share with a rerun: N, seed, the rule, the
# design (cards, blocks, the dgp's model structure) and the populations, each
# function by its code and values, the populations also by draws under a fixed
# seed (the caller's RNG is left as it was)
.check_settings <- function(N, rule, seed, design, populations) {
  r <- unclass(rule)
  r$admissible <- lapply(r$admissible, .fn_fingerprint)
  dgp <- design$dgp
  list(N = N, seed = seed, rule = r,
       design = list(cards = design$cards, blocks = design$blocks,
                     dgp = dgp[intersect(c("n_generic", "n_alternatives", "asc_map", "common", "par_labels"), names(dgp))]),
       populations = lapply(populations, function(pop) list(code = .fn_fingerprint(pop), draws = .with_seed(1L, pop(20L)))))
}

# A function by its code and the values of its free variables (those its body
# uses without defining them, e.g. alpha in a klue_admit_cost check or a global
# threshold), looked up from its environment; functions among them are left out
.fn_fingerprint <- function(f) {
  free <- codetools::findGlobals(f, merge = FALSE)$variables
  values <- mget(free, envir = environment(f), inherits = TRUE, ifnotfound = list(NULL))
  list(code = deparse(body(f)), values = Filter(function(v) !is.null(v) && !is.function(v), values))
}

.save_rds_atomic <- function(object, file) {
  saveRDS(object, paste0(file, ".tmp"))
  if (!file.rename(paste0(file, ".tmp"), file)) stop("could not write ", file)
}

# The saved tables of a folder, without the rows of a replication that stopped
# before its result was saved; stops when the folder holds other settings
.check_load <- function(dir, settings) {
  empty <- list(results = NULL, candidates = NULL, classes = NULL)
  if (is.null(dir)) return(empty)
  if (!dir.exists(dir)) dir.create(dir, recursive = TRUE)
  file_settings <- file.path(dir, "settings.rds")
  if (!file.exists(file_settings)) { .save_rds_atomic(settings, file_settings); return(empty) }
  saved <- readRDS(file_settings)
  same_pops <- intersect(names(saved$populations), names(settings$populations))
  fixed <- c("N", "seed", "rule", "design")
  if (!isTRUE(all.equal(saved[fixed], settings[fixed])) ||
      !isTRUE(all.equal(saved$populations[same_pops], settings$populations[same_pops])))
    stop(dir, " holds a check with other settings (N, seed, rule, design or a population of the same name); use another folder")
  new_pops <- setdiff(names(settings$populations), names(saved$populations))
  if (length(new_pops)) {                                        # populations added under new names
    saved$populations <- c(saved$populations, settings$populations[new_pops])
    .save_rds_atomic(saved, file_settings)
  }
  # Column types: the results and candidates by name; in the class table every
  # column after the identifiers is a coefficient or a standard error
  types <- list(
    character = c("population", "truth", "benchmark", "reading", "model", "decided_by", "name", "start", "failed_checks"),
    logical = c("converged", "admissible"),
    integer = c("rep", "n_classes", "seed", "C_bic", "C_entropy", "C_admissible", "C", "failed_fits", "k", "class"),
    numeric = c("lead", "seconds", "LL", "BIC", "entropy", "share"))
  read <- function(name) {
    f <- file.path(dir, paste0(name, ".csv"))
    if (!file.exists(f)) return(NULL)
    header <- names(utils::read.csv(f, nrows = 1L, check.names = FALSE))
    classes <- stats::setNames(rep("numeric", length(header)), header)
    if (name != "classes") classes[] <- NA_character_
    for (type in names(types)) classes[header %in% types[[type]]] <- type
    if (name == "classes") classes[setdiff(header, c("population", "rep", "C", "class", "share"))] <- "numeric"
    utils::read.csv(f, check.names = FALSE, colClasses = classes[!is.na(classes)], na.strings = "NA",
                    stringsAsFactors = FALSE)
  }
  tables <- list(results = read("results"), candidates = read("candidates"), classes = read("classes"))
  done <- paste(tables$results$population, tables$results$rep)
  for (name in c("candidates", "classes")) if (!is.null(tables[[name]]))
    tables[[name]] <- tables[[name]][paste(tables[[name]]$population, tables[[name]]$rep) %in% done, , drop = FALSE]
  tables
}

# Saves the tables, each through a temporary file; the results last, so a
# replication counts as saved only when all its rows are
.check_save <- function(dir, tables) {
  if (is.null(dir)) return(invisible())
  for (name in c("candidates", "classes", "results")) if (!is.null(tables[[name]])) {
    f <- file.path(dir, paste0(name, ".csv"))
    utils::write.csv(tables[[name]], paste0(f, ".tmp"), row.names = FALSE)
    if (!file.rename(paste0(f, ".tmp"), f))
      warning("could not replace ", f, "; the new table is in ", f, ".tmp, and a resumed check recomputes what ",
              f, " lacks", call. = FALSE)
  }
}

# One row per population: what the rule found over the replications
.check_summary <- function(results, populations) {
  do.call(rbind, lapply(populations, function(p) {
    r <- results[results$population == p, , drop = FALSE]
    if (!nrow(r)) return(NULL)
    reading_share <- function(x) if (all(is.na(r$reading))) NA_real_ else mean(r$reading %in% x)
    data.frame(population = p, truth = r$truth[1], n_classes = r$n_classes[1], reps = nrow(r),
               C_bic = mean(r$C_bic), C = if (all(is.na(r$C))) NA_real_ else mean(r$C, na.rm = TRUE),
               correct_C = if (identical(r$truth[1], "discrete")) mean(r$C_bic == r$n_classes) else NA_real_,
               discrete = reading_share("discrete"), continuous = reading_share("continuous"),
               none = reading_share("none"), tie = reading_share("tie"), mmnl_failed = reading_share("mmnl_failed"),
               admissibility_lowered = mean(is.na(r$C_admissible) | r$C_admissible < r$C_entropy),
               failed_fits = sum(r$failed_fits), stringsAsFactors = FALSE)
  }))
}
