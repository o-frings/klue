# klue_read_ngene: Ngene's design table to a klue design.

# Ngene's layout: choice situations (here out of order), blocks, <alternative>.<attribute> columns with
# the cost first, and an interaction column that Ngene computed
.ngene_table <- function() data.frame(
  "Choice situation" = c(2, 1, 4, 3), Block = c(1, 1, 2, 2),
  "alt1.cost" = c(20, 10, 40, 30), "alt1.x" = c(1, 0, 1, 0),
  "alt2.cost" = c(10, 30, 20, 40), "alt2.x" = c(0, 1, 0, 1),
  "alt1.x*alt1.cost" = c(20, 0, 40, 0), check.names = FALSE)

test_that("cards follow the choice situations, the cost comes last, interactions are left out", {
  d <- klue_read_ngene(.ngene_table(), price = "cost")
  expect_equal(dim(d$cards), c(4, 2, 2))
  expect_equal(d$choice_situation, 1:4)
  expect_equal(d$alternatives, c("alt1", "alt2"))
  expect_equal(d$dgp$attr_names, c("x", "cost"))
  expect_equal(d$cards[, 1, 1], c(0, 1, 0, 1))             # alt1.x in choice situations 1 to 4
  expect_equal(d$cards[, 1, 2], c(10, 20, 30, 40))         # alt1.cost
  expect_equal(d$cards[, 2, 2], c(30, 10, 40, 20))         # alt2.cost
  expect_equal(d$blocks, list(c(1L, 2L), c(3L, 4L)))
  expect_equal(c(d$T, d$n_cards, d$n_blocks), c(2, 4, 2))
  expect_null(d$dgp$beta_bar)
  expect_equal(d$dgp$n_alternatives, 2L)
})

test_that("rename, a status quo, no Block column, and a CSV file", {
  t <- .ngene_table(); names(t)[names(t) == "alt2.cost"] <- "alt2.price"
  d <- klue_read_ngene(t, price = "cost", rename = c(price = "cost"))
  expect_equal(d$cards[, 2, 2], c(30, 10, 40, 20))

  sq <- klue_read_ngene(.ngene_table(), price = "cost", add_status_quo = TRUE)
  expect_equal(dim(sq$cards), c(4, 3, 2))
  expect_equal(sq$cards[, 3, ], matrix(0, 4, 2))
  expect_equal(sq$alternatives, c("alt1", "alt2", "status_quo"))

  one <- klue_read_ngene(.ngene_table()[, names(.ngene_table()) != "Block"], price = "cost")
  expect_equal(one$blocks, list(1:4)); expect_equal(one$T, 4L)

  f <- tempfile(fileext = ".csv"); write.csv(.ngene_table(), f, row.names = FALSE)
  expect_equal(klue_read_ngene(f, price = "cost"), klue_read_ngene(.ngene_table(), price = "cost"))
})

test_that("a message names the alternatives without a cost column", {
  t <- .ngene_table(); t$alt2.cost <- NULL; t$alt2.y <- c(1, 2, 3, 4)
  expect_message(d <- klue_read_ngene(t, price = "cost"),
                 "cost 0 for alternative\\(s\\) without a 'cost' column: alt2 \\(its columns: x, y\\)")
  expect_equal(d$dgp$attr_names, c("x", "y", "cost"))
  expect_equal(d$cards[, 2, 3], rep(0, 4))
  expect_silent(klue_read_ngene(.ngene_table(), price = "cost", add_status_quo = TRUE))   # klue's own status quo
})

test_that("an alternative without an attribute gets 0 there, and the design goes to the audit", {
  t <- .ngene_table(); t$alt2.x <- NULL
  d <- klue_read_ngene(t, price = "cost")
  expect_equal(d$cards[, 2, 1], rep(0, 4))
  a <- klue_audit_design(d, prior = c(1, -1))
  expect_equal(a$summary$cards, 4)
  expect_error(klue_audit_design(d), "give prior")
})

test_that("wrong tables stop with a message", {
  expect_error(klue_read_ngene(data.frame(a = 1), price = "cost"), "Choice situation")
  expect_error(klue_read_ngene(.ngene_table(), price = "price"), "no attribute 'price'")
  t <- .ngene_table(); t$Block <- c(1, 1, 1, 2)
  expect_error(klue_read_ngene(t, price = "cost"), "different numbers of cards")
  t <- .ngene_table(); t$Design <- c(1, 1, 2, 2)
  expect_error(klue_read_ngene(t, price = "cost"), "several designs")
  expect_error(klue_read_ngene(.ngene_table(), price = "cost", rename = c(x = "cost")), "two columns of the same attribute")
  t <- .ngene_table(); t$alt1.x[2] <- NA
  expect_error(klue_read_ngene(t, price = "cost"), "empty cells")
  expect_error(klue_read_ngene("design.txt", price = "cost"), "xlsx, .xls or .csv")
})

test_that("an empty Block cell stops; klue_simulate refuses a read design with a clear message", {
  t <- .ngene_table(); t$Block <- c(1, NA, 2, NA)
  expect_error(klue_read_ngene(t, price = "cost"), "Block is empty for choice situation")
  d <- klue_read_ngene(.ngene_table(), price = "cost")
  expect_error(klue_simulate(N_per_class = 10, design = d, dgp = d$dgp), "klue_check_design")
  expect_error(klue_simulate(N_per_class = 10, design = d), "do not match dgp")

  # A design from klue_design with its own dgp still simulates
  dgp <- klue_dgp(3, 3)
  built <- klue_design(n_cards = 12L, n_blocks = 2L, dgp = dgp, algorithm = "swap", n_start = 1L, n_iter = 2000L, seed = 1L)
  sim <- klue_simulate(N_per_class = 10, dgp = dgp, design = built)
  expect_equal(nrow(sim$database), 20 * built$T)
})
