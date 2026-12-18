# klue_population: simulated respondents.

test_that("klue_population draws classes by share around their means", {
  set.seed(1)
  pop <- klue_population(rbind(c(1, -1), c(-1, 0)), shares = c(0.25, 0.75), sd = c(0.5, 0))
  B <- pop(20000); cls <- attr(B, "class_draw")
  expect_equal(mean(cls == 1), 0.25, tolerance = 0.02)
  expect_equal(colMeans(B[cls == 2, ]), c(-1, 0), tolerance = 0.02)
  expect_equal(sd(B[cls == 1, 1]), 0.5, tolerance = 0.03)
  expect_equal(unique(B[cls == 2, 2]), 0)                    # no spread on the cost: it is 0 throughout
  expect_equal(attr(pop, "truth"), "discrete"); expect_equal(attr(pop, "n_classes"), 2L)
  expect_equal(attr(klue_population(c(1, -1), sd = 0.3), "truth"), "continuous")
  expect_equal(attr(klue_population(c(1, -1)), "truth"), "none")

  expect_error(klue_population(rbind(c(1, -1), c(0, -1)), shares = c(0.5, 0.6)), "shares must")
  expect_error(klue_population(c(1, -1), sd = c(1, 2, 3)), "sd must be")
  expect_error(klue_population(rbind(c(1, -1), c(0, -1)), sd = matrix(1, 3, 2)), "dimensions of means")
})

test_that("the draws go to klue_simulate_choices", {
  set.seed(2)
  dgp <- klue_dgp(2, 2)
  db <- klue_simulate(N_per_class = 20, T_tasks = 4, true_K = 1, separation = 0, heterogeneity = 0, seed = 3, dgp = dgp)$database
  pop <- klue_population(rbind(c(1, -1, -1), c(-1, 1, 0)))
  out <- klue_simulate_choices(db, pop(max(db$ID)), dgp)
  expect_true(all(out$CHOICE %in% 1:2))
})
