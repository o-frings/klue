# klue_audit_design: Ngene's checks of an unlabelled design.

# Four cards of two alternatives and two attributes (x1, price), with one card of each problem:
# 1 identical alternatives, 2 a dominated alternative, 3 a trade-off, 4 card 3 with its alternatives swapped
.hand_design <- function() {
  cards <- array(0, c(4, 2, 2))
  cards[1, , ] <- rbind(c(1, 0.5), c(1, 0.5))
  cards[2, , ] <- rbind(c(1, 0.1), c(-1, 0.9))
  cards[3, , ] <- rbind(c(1, 0.9), c(-1, 0.1))
  cards[4, , ] <- rbind(c(-1, 0.1), c(1, 0.9))
  list(cards = cards, blocks = list(c(1, 3), c(2, 4)),
       dgp = list(attr_names = c("x1", "price"), beta_bar = c(1, -1)))
}

test_that("the card checks find identical, dominated and repeated cards", {
  a <- klue_audit_design(.hand_design())
  expect_equal(a$cards$block, c(1, 2, 1, 2))
  expect_equal(a$cards$identical, c(TRUE, FALSE, FALSE, FALSE))
  expect_equal(a$cards$dominated, c(FALSE, TRUE, FALSE, FALSE))
  expect_equal(a$cards$repeat_of, c(NA, NA, NA, 3L))
  expect_equal(a$summary$identical, 1); expect_equal(a$summary$dominated, 1); expect_equal(a$summary$repeats, 1)
  expect_equal(a$summary$levels, "x1 2, price 3")
})

test_that("dominance follows the signs of the prior", {
  # With a negative coefficient on x1, card 2 is a trade-off and cards 3 and 4 hold a dominated alternative
  a <- klue_audit_design(.hand_design(), prior = c(-1, -1))
  expect_equal(a$cards$dominated, c(FALSE, FALSE, TRUE, TRUE))
  draws <- rbind(c(-2, -1), c(0, -1))                       # mean (-1, -1)
  expect_equal(klue_audit_design(.hand_design(), prior = draws)$cards, a$cards)

  # A prior of 0 leaves x1's direction unknown: alternatives that differ in x1 do not dominate
  expect_equal(klue_audit_design(.hand_design(), prior = c(0, -1))$cards$dominated, rep(FALSE, 4))
  d <- .hand_design(); d$cards[3, 2, 1] <- 1                 # card 3: (1, 0.9) against (1, 0.1)
  expect_equal(klue_audit_design(d, prior = c(0, -1))$cards$dominated, c(FALSE, FALSE, TRUE, FALSE))
})

test_that("level counts, balance and the correlation with the block number", {
  a <- klue_audit_design(.hand_design())
  x1_alt1 <- a$levels[a$levels$alternative == 1 & a$levels$attribute == "x1", ]
  expect_equal(x1_alt1$level, c(-1, 1))
  expect_equal(x1_alt1$all, c(1L, 3L))                     # x1 of alternative 1: 1, 1, 1, -1
  expect_equal(x1_alt1$block_1, c(0L, 2L))
  expect_equal(x1_alt1$block_2, c(1L, 1L))
  expect_false(a$summary$level_balanced)
  r <- a$blocks$cor[a$blocks$alternative == 1 & a$blocks$attribute == "x1"]
  expect_equal(r, cor(c(1, 2, 1, 2), c(1, 1, 1, -1)))
  expect_equal(a$summary$max_block_cor, max(abs(a$blocks$cor)))

  balanced <- .hand_design(); balanced$cards[1, 1, 1] <- -1   # x1 of alternative 1: -1, 1, 1, -1
  expect_true(klue_audit_design(balanced)$summary$level_balanced)
})

test_that("a constant column has no correlation; wrong inputs stop", {
  d <- .hand_design(); d$cards[, 2, 2] <- 0                 # a status quo price of zero on every card
  a <- klue_audit_design(d)
  expect_true(is.na(a$blocks$cor[a$blocks$alternative == 2 & a$blocks$attribute == "price"]))
  expect_false(any(a$levels$alternative == 2 & a$levels$attribute == "price"))   # not a design column
  expect_equal(a$summary$levels, "x1 2, price 3")                                  # 0 is not a price level
  expect_error(klue_audit_design(.hand_design(), prior = c(1, -1, 1)), "one value per attribute")
  d <- .hand_design(); d$blocks <- list(c(1, 3), 2)
  expect_error(klue_audit_design(d), "every card must be in a block")
  d <- .hand_design(); d$dgp$beta_bar <- NULL
  expect_error(klue_audit_design(d), "give prior")
})

test_that("a swap design passes the checks it was built to satisfy", {
  skip_if_not_installed("idefix")
  d <- klue_design(n_cards = 12L, n_blocks = 2L, dgp = klue_dgp(2, 2), algorithm = "swap",
                   n_start = 2L, n_iter = 4000L, seed = 7L)
  s <- klue_audit_design(d)$summary
  expect_equal(c(s$identical, s$dominated, s$repeats), c(0, 0, 0))
  expect_true(s$level_balanced)
})

test_that("labelled alternatives with their own levels; the design's priors; missing priors", {
  cards <- array(0, c(4, 2, 1))
  cards[, 1, 1] <- c(10, 20, 10, 20); cards[, 2, 1] <- c(1, 2, 2, 1)   # car cost {10, 20}, bus cost {1, 2}
  d <- list(cards = cards, blocks = list(1:4), dgp = list(attr_names = "cost", beta_bar = -1))
  a <- klue_audit_design(d)
  expect_true(a$summary$level_balanced)
  expect_false(any(a$levels$all == 0))
  expect_equal(a$summary$levels, "cost 4")                            # levels over the alternatives

  d <- .hand_design(); d$priors <- matrix(c(-1, -1), 1)               # built on a negative prior for x1
  expect_equal(klue_audit_design(d)$cards, klue_audit_design(.hand_design(), prior = c(-1, -1))$cards)
  expect_error(klue_audit_design(.hand_design(), prior = c(NA, -1)), "missing values")
  expect_true(!is.null(klue_design(n_cards = 12L, n_blocks = 2L, dgp = klue_dgp(2, 2), algorithm = "swap",
                                   n_start = 2L, n_iter = 4000L, seed = 7L)$priors))
})

test_that("an unlabelled column that never shows a level counts it as 0", {
  cards <- array(0, c(12, 2, 1))
  cards[, 1, 1] <- rep(1:4, 3); cards[, 2, 1] <- rep(1:3, 4)          # level 4 never in alternative 2
  a <- klue_audit_design(list(cards = cards, blocks = list(1:12), dgp = list(attr_names = "x", beta_bar = 1)))
  expect_false(a$summary$level_balanced)
  expect_equal(a$levels$all[a$levels$alternative == 2 & a$levels$level == 4], 0L)
})
