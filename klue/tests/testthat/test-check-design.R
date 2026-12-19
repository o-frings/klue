# klue_check_design: klue_select on data simulated from a design.

.small_design <- function() klue_design(n_cards = 12L, n_blocks = 2L, dgp = klue_dgp(2, 2), algorithm = "swap",
                                        n_start = 2L, n_iter = 4000L, seed = 7L)
.pops <- function() list(
  two = klue_population(rbind(c(1.5, -1.5, -1), c(-1.5, 1.5, -1)), sd = 0.1),
  one = klue_population(c(1, 1, -1)))
.fast_rule <- function(...) klue_rule(C = 1:2, C_cap = NULL, benchmarks = list(), second_starts = FALSE, ...)

test_that("one klue_select per population and replication, from a shared seed", {
  d <- .small_design()
  ch <- klue_check_design(d, .pops(), N = 200, rule = .fast_rule(), reps = 1:2, verbose = FALSE)
  expect_equal(ch$results$population, c("two", "two", "one", "one"))
  expect_equal(ch$results$seed, c(2, 3, 2, 3))
  expect_equal(ch$results$truth, c("discrete", "discrete", "none", "none"))

  # The same as klue_select on the data of that replication
  set.seed(3)
  db <- klue:::.build_attr_database(200, d$T, d$dgp, d)$database
  db <- klue_simulate_choices(db, .pops()$two(200), d$dgp)
  sel <- klue_select(db, d$dgp, .fast_rule(), seed = 3, verbose = FALSE)
  got <- ch$candidates[ch$candidates$population == "two" & ch$candidates$rep == 2, names(sel$candidates)]
  rownames(got) <- NULL
  expect_equal(got, sel$candidates)
  expect_equal(ch$results$C_bic[2], sel$decision$C_bic)

  again <- klue_check_design(d, .pops(), N = 200, rule = .fast_rule(), reps = 1:2, verbose = FALSE)
  expect_equal(again$candidates, ch$candidates)
})

test_that("klue_simulate leaves the stream of its seed: draws after it depend on the seed only", {
  saved <- klue:::.rng_get(); on.exit(klue:::.rng_set(saved))
  after <- function(start) {
    set.seed(start)
    klue_simulate(N_per_class = 10, T_tasks = 4, true_K = 2, seed = 5, dgp = klue_dgp(2, 2))
    runif(3)
  }
  expect_identical(after(1), after(2))
  set.seed(5); fresh <- runif(3)
  expect_false(identical(after(1), fresh))   # the draws come after the simulation's own
})

test_that("klue_design and klue_check_design leave the caller's random-number stream as it was", {
  calls <- list(
    design = function() .small_design(),
    check =function() klue_check_design(.small_design(), .pops()["one"], N = 60, rule = .fast_rule(), reps = 1,
                                         verbose = FALSE))
  saved <- klue:::.rng_get(); on.exit(klue:::.rng_set(saved))
  for (name in names(calls)) {
    set.seed(42); before <- get(".Random.seed", envir = globalenv())
    calls[[name]]()
    expect_identical(get(".Random.seed", envir = globalenv()), before, info = name)
    rm(".Random.seed", envir = globalenv())                 # no stream yet: none is left behind
    calls[[name]]()
    expect_false(exists(".Random.seed", envir = globalenv(), inherits = FALSE), info = name)
  }
})

test_that("a table that cannot be replaced gives a warning", {
  dir <- tempfile(); dir.create(dir); dir.create(file.path(dir, "results.csv"))   # a folder where the table goes
  expect_warning(klue:::.check_save(dir, list(results = data.frame(a = 1))), "could not replace")
})

test_that("the class table: shares, coefficients and standard errors of every fitted C", {
  d <- .small_design()
  ch <- klue_check_design(d, .pops()["two"], N = 200, rule = .fast_rule(), reps = 1, verbose = FALSE)
  cl <- ch$classes
  expect_equal(cl$C, c(1L, 2L, 2L)); expect_equal(cl$class, c(1L, 1L, 2L))
  expect_equal(sum(cl$share[cl$C == 2]), 1)
  expect_true(all(c("b1", "se_b1", "b3", "se_b3", "asc1") %in% names(cl)))
  expect_true(all(cl$se_b1 > 0))
})

test_that("summary: the true number of classes and the admissibility step", {
  d <- .small_design()
  ch <- klue_check_design(d, .pops(), N = 200, rule = .fast_rule(admissible = list(cost = klue_admit_cost())),
                          reps = 1:2, verbose = FALSE)
  s <- ch$summary
  expect_equal(s$population, c("two", "one"))
  expect_equal(s$correct_C[1], mean(ch$results$C_bic[1:2] == 2))
  expect_true(is.na(s$correct_C[2]))
  expect_true(all(is.na(s$discrete)))                        # no benchmark
  lowered <- is.na(ch$results$C_admissible) | ch$results$C_admissible < ch$results$C_entropy
  expect_equal(s$admissibility_lowered, as.vector(tapply(lowered, ch$results$population, mean)[c("two", "one")]))
})

test_that("a folder keeps the tables; a rerun adds what is missing and drops a cut-off replication", {
  d <- .small_design(); f <- file.path(tempdir(), "klue_check_test"); unlink(f, recursive = TRUE)
  first <- klue_check_design(d, .pops(), N = 200, rule = .fast_rule(), reps = 1, dir = f, verbose = FALSE)
  expect_true(all(file.exists(file.path(f, c("results.csv", "candidates.csv", "classes.csv", "settings.rds")))))

  # A replication cut off after its candidates were written: those rows are dropped on resume
  cand <- read.csv(file.path(f, "candidates.csv"), stringsAsFactors = FALSE)
  extra <- cand[cand$population == "two", ]; extra$rep <- 2
  write.csv(rbind(cand, extra), file.path(f, "candidates.csv"), row.names = FALSE)

  both <- klue_check_design(d, .pops(), N = 200, rule = .fast_rule(), reps = 1:2, dir = f, verbose = FALSE)
  expect_equal(both$results$seconds[both$results$rep == 1], first$results$seconds)   # read back, not refitted
  expect_equal(nrow(both$candidates), 2L * nrow(first$candidates))
  expect_equal(nrow(read.csv(file.path(f, "candidates.csv"))), nrow(both$candidates))

  expect_error(klue_check_design(d, .pops(), N = 300, rule = .fast_rule(), reps = 1, dir = f), "other settings")
  expect_error(klue_check_design(d, .pops(), N = 200, rule = .fast_rule(margin = 10), reps = 1, dir = f), "other settings")
  expect_silent(klue_check_design(d, .pops(), N = 200, rule = .fast_rule(), reps = 1, seed = 1, dir = f, verbose = FALSE))
})

test_that("wrong inputs stop", {
  d <- .small_design()
  expect_error(klue_check_design(list(), .pops(), N = 10), "klue_design")
  expect_error(klue_check_design(d, list(klue_population(c(1, 1, -1))), N = 10), "named list")
  expect_error(klue_check_design(d, .pops(), N = 10, rule = list()), "klue_rule")
})

test_that("with a mixed logit benchmark (Apollo)", {
  skip_on_cran(); skip_if_not_installed("apollo")
  d <- .small_design()
  rule <- klue_rule(C = 1:2, C_cap = NULL, starts = c(2L, 1L), benchmarks = list(independent = list(n_draws = 200)))
  ch <- klue_check_design(d, .pops()["two"], N = 200, rule = rule, reps = 1, verbose = FALSE)
  expect_true(ch$results$reading %in% c("discrete", "continuous", "none", "tie", "mmnl_failed"))
  expect_equal(sum(ch$candidates$model == "mmnl"), 1L)
})

test_that("a rerun on another design, population or check stops; a new population is added", {
  d <- .small_design(); f <- file.path(tempdir(), "klue_check_settings"); unlink(f, recursive = TRUE)
  klue_check_design(d, .pops(), N = 200, rule = .fast_rule(), reps = 1, dir = f, verbose = FALSE)
  d2 <- d; d2$cards[1, 1, 1] <- d2$cards[1, 1, 1] + 1
  expect_error(klue_check_design(d2, .pops(), N = 200, rule = .fast_rule(), reps = 1, dir = f), "other settings")
  pops2 <- .pops(); pops2$two <- klue_population(rbind(c(1, -1, -1), c(-1, 1, -1)), sd = 0.1)
  expect_error(klue_check_design(d, pops2, N = 200, rule = .fast_rule(), reps = 1, dir = f), "other settings")
  expect_error(klue_check_design(d, .pops(), N = 200, reps = 1, dir = f,
                                 rule = .fast_rule(admissible = list(cost = klue_admit_cost(alpha = 0.01)))), "other settings")
  more <- c(.pops(), list(three = klue_population(c(0, 1, -1))))
  r <- klue_check_design(d, more, N = 200, rule = .fast_rule(), reps = 1, dir = f, verbose = FALSE)
  expect_equal(r$results$population, c("two", "one", "three"))
})

test_that("resuming keeps labels that are not R names, and the column types", {
  dgp <- klue_dgp(2, 2, labels = c("walk time", "x2", "cost (EUR)"))
  d <- klue_design(n_cards = 12L, n_blocks = 2L, dgp = dgp, algorithm = "swap", n_start = 2L, n_iter = 4000L, seed = 7L)
  pops <- list(two = klue_population(rbind(c(1.5, -1.5, -1), c(-1.5, 1.5, -1)), sd = 0.1))
  f <- file.path(tempdir(), "klue_check_labels"); unlink(f, recursive = TRUE)
  klue_check_design(d, pops, N = 200, rule = .fast_rule(), reps = 1, dir = f, verbose = FALSE)
  resumed <- klue_check_design(d, pops, N = 200, rule = .fast_rule(), reps = 1:2, dir = f, verbose = FALSE)
  fresh <- klue_check_design(d, pops, N = 200, rule = .fast_rule(), reps = 1:2, verbose = FALSE)
  expect_true(all(c("walk time", "se_cost (EUR)") %in% names(resumed$classes)))
  expect_equal(resumed$candidates, fresh$candidates)
  expect_equal(resumed$classes, fresh$classes)
  expect_equal(resumed$results[names(resumed$results) != "seconds"], fresh$results[names(fresh$results) != "seconds"])
})

test_that("the fingerprint covers the dgp, a population's shares and a global a check reads", {
  d <- .small_design(); f <- file.path(tempdir(), "klue_check_fingerprint"); unlink(f, recursive = TRUE)
  pops <- list(three = klue_population(rbind(c(1, -1, -1), c(-1, 1, -1), c(0, 0, -1)), shares = c(0.2, 0.3, 0.5), sd = 0.1))
  thr <- 0.01
  rule <- .fast_rule(admissible = list(share = function(fit) all(fit$class_probs >= thr)))
  klue_check_design(d, pops, N = 200, rule = rule, reps = 1, dir = f, verbose = FALSE)

  d_common <- d; d_common$dgp <- klue_dgp(2, 2, common = "b3")
  expect_error(klue_check_design(d_common, pops, N = 200, rule = rule, reps = 1, dir = f), "other settings")
  pops2 <- list(three = klue_population(rbind(c(1, -1, -1), c(-1, 1, -1), c(0, 0, -1)), shares = c(0.2, 0.29, 0.51), sd = 0.1))
  expect_equal(klue:::.with_seed(1L, pops2$three(20L)), klue:::.with_seed(1L, pops$three(20L)))   # the draws alone would not tell
  expect_error(klue_check_design(d, pops2, N = 200, rule = rule, reps = 1, dir = f), "other settings")
  thr <- 0.4
  expect_error(klue_check_design(d, pops, N = 200, rule = rule, reps = 1, dir = f), "other settings")
  thr <- 0.01
  expect_silent(klue_check_design(d, pops, N = 200, rule = rule, reps = 1, dir = f, verbose = FALSE))
})

test_that("labels that clash with the class table stop; a label named like another column resumes", {
  dgp <- klue_dgp(2, 2, labels = c("share", "x2", "cost"))
  d <- klue_design(n_cards = 12L, n_blocks = 2L, dgp = dgp, algorithm = "swap", n_start = 2L, n_iter = 4000L, seed = 7L)
  pops <- list(two = klue_population(rbind(c(1.5, -1.5, -1), c(-1.5, 1.5, -1)), sd = 0.1))
  expect_error(klue_check_design(d, pops, N = 200, rule = .fast_rule(), reps = 1), "clash")
  dgp <- klue_dgp(2, 2, labels = c("start", "x2", "cost"))
  d <- klue_design(n_cards = 12L, n_blocks = 2L, dgp = dgp, algorithm = "swap", n_start = 2L, n_iter = 4000L, seed = 7L)
  f <- file.path(tempdir(), "klue_check_start"); unlink(f, recursive = TRUE)
  klue_check_design(d, pops, N = 200, rule = .fast_rule(), reps = 1, dir = f, verbose = FALSE)
  resumed <- klue_check_design(d, pops, N = 200, rule = .fast_rule(), reps = 1:2, dir = f, verbose = FALSE)
  fresh <- klue_check_design(d, pops, N = 200, rule = .fast_rule(), reps = 1:2, verbose = FALSE)
  expect_true(is.numeric(resumed$classes$start))
  expect_equal(resumed$classes, fresh$classes)
})
