# klue_cost_response: choices by cost level, overall and by class.

# Four tasks of two respondents; alternatives 1 and 2 are programmes, 3 the status quo at cost 0.
# Chosen costs: 10, 0, 30, 30.
.cost_db <- function() data.frame(
  ID = c(1, 1, 2, 2), TASK = c(1, 2, 1, 2),
  price_1 = c(10, 20, 10, 30), price_2 = c(20, 30, 30, 20), price_3 = 0,
  CHOICE = c(1, 3, 2, 1))

test_that("the whole sample: share chosen when shown, and share of tasks at that cost or more", {
  r <- klue_cost_response(.cost_db())
  expect_equal(r$class, rep("all", 4))
  expect_equal(r$cost, c(0, 10, 20, 30))
  expect_equal(r$shown, c(4, 2, 3, 3))
  expect_equal(r$chosen, c(1 / 4, 1 / 2, 0, 2 / 3))
  expect_equal(r$at_least, c(1, 3 / 4, 2 / 4, 2 / 4))
  expect_equal(klue_cost_response(.cost_db(), scale = 100)$cost, c(0, 1000, 2000, 3000))
})

test_that("by class, with the posterior class probabilities as weights", {
  fit <- list(C = 2L, posteriors = rbind(c(1, 0), c(0, 1)))   # respondent 1 in class 1, respondent 2 in class 2
  r <- klue_cost_response(.cost_db(), fit)
  c1 <- r[r$class == "1", ]; c2 <- r[r$class == "2", ]
  expect_equal(c1$shown, c(2, 1, 2, 1)); expect_equal(c1$chosen, c(1 / 2, 1, 0, 0)); expect_equal(c1$at_least, c(1, 1 / 2, 0, 0))
  expect_equal(c2$shown, c(2, 1, 1, 2)); expect_equal(c2$chosen, c(0, 0, 0, 1)); expect_equal(c2$at_least, c(1, 1, 1, 1))
  expect_equal(r[r$class == "all", ], klue_cost_response(.cost_db()))

  # The posteriors' rows follow the respondents' order in the data, not sorted IDs
  db <- .cost_db(); db$ID <- c(7, 7, 3, 3)
  expect_equal(klue_cost_response(db, fit), r)

  expect_equal(unique(klue_cost_response(.cost_db(), list(C = 1L, posteriors = matrix(1, 2, 1)))$class), "all")
})

test_that("unavailable alternatives are left out; wrong inputs stop", {
  db <- .cost_db(); db$av_1 <- 1; db$av_2 <- c(1, 0, 1, 1); db$av_3 <- 1    # alternative 2 of task 2 (cost 30) not shown
  r <- klue_cost_response(db)
  expect_equal(r$shown, c(4, 2, 3, 2))
  expect_equal(r$chosen[r$cost == 30], 1)

  expect_error(klue_cost_response(data.frame(a = 1)), "canonical format")
  expect_error(klue_cost_response(.cost_db()[, names(.cost_db()) != "CHOICE"]), "no CHOICE")
  expect_error(klue_cost_response(.cost_db(), list(C = 2L, posteriors = matrix(0.5, 3, 2))), "was the fit estimated on this database")
})
