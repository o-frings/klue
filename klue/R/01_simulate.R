# Data generation: blocked D-efficient design + one simulator covering the
# plain, concomitant-covariate, and legacy fake-D-efficient DGPs.
#
# RNG discipline: every code path consumes the random number stream in exactly
# the same order as klue 0.6.x, so seeded datasets are bit-identical.

# Class deviation matrix using equally-rotated cosines: deviations at equal
# angular spacing on all n_beta attributes (including price), equal norm
# sqrt(n_beta/2). Avoids confounding cluster type with number of classes.
generate_segment_deviations <- function(K_classes, n_beta = 5L) {
  dev <- matrix(0, nrow = K_classes, ncol = n_beta)
  for (c_idx in 1:K_classes) {
    theta <- 2 * pi * (c_idx - 1) / K_classes
    for (k in 1:n_beta) {
      dev[c_idx, k] <- cos(theta + 2 * pi * (k - 1) / n_beta)
    }
  }
  dev
}

# Gaussian-copula attribute draws in [-1, 1]: Z ~ MVN(0, R) -> U = pnorm(Z) ->
# X = 2U - 1. Marginals stay symmetric (mean 0); only cross-attribute
# dependence changes. R must have unit diagonal.
.draw_correlated_attrs <- function(n_obs, n_generic, R) {
  L <- chol(R)
  Z <- matrix(rnorm(n_obs * n_generic), n_obs, n_generic) %*% L
  2 * pnorm(Z) - 1
}

# attr_corr may be NULL (independent), a scalar rho (equicorrelation), or a
# full correlation matrix.
.attr_corr_matrix <- function(attr_corr, n_generic) {
  if (is.null(attr_corr)) return(NULL)
  if (length(attr_corr) == 1L) {
    R <- matrix(attr_corr, n_generic, n_generic); diag(R) <- 1
    return(R)
  }
  R <- as.matrix(attr_corr)
  stopifnot(nrow(R) == n_generic, ncol(R) == n_generic)
  R
}

#' Blocked D-efficient design from a population-mean prior
#'
#' One locally-D-efficient design is constructed for the whole study (the
#' analyst designs around population means, NOT the unknown latent classes),
#' then split into blocks. Each respondent answers one block, so all
#' respondents in a block face identical cards. This is the realistic-DCE
#' baseline. Requires the idefix package.
#'
#' \code{algorithm = "modfed"} (the default) runs idefix's modified Federov
#' search, which keeps no attribute level balance and can return cards with
#' identical or dominated alternatives, and splits the cards into blocks at
#' random. \code{algorithm = "swap"} builds the design the way the Ngene manual
#' describes an unlabelled design: every alternative's attribute column is level
#' balanced; no card holds identical alternatives, an alternative weakly
#' dominated under the signs of the prior mean, or a repeat of another card; the
#' D-error is lowered by swapping two levels within one column; and the blocks
#' come from the blocking column with the smallest summed absolute correlation
#' with the attribute columns (Ngene's \code{;block = minsum}).
#'
#' @param n_cards Total number of choice cards (sets) in the design. Must be a
#'   multiple of \code{n_blocks}.
#' @param n_blocks Number of blocks the cards are split into. Each respondent
#'   answers one block.
#' @param dgp Data-generating-process specification supplying
#'   \code{n_alternatives}, \code{n_beta}, \code{n_generic}, and
#'   \code{beta_bar}.
#' @param priors Prior coefficients: a numeric vector gives a locally
#'   D-efficient design at that point; a matrix (rows = prior draws, columns =
#'   coefficients) gives a Bayesian D-efficient design with the D-error
#'   averaged over the draws. Defaults to \code{dgp$beta_bar} when \code{NULL}.
#' @param n_lvls Number of attribute levels per attribute.
#' @param n_start Number of random starting designs for the search.
#' @param seed Integer seed for reproducible design construction and blocking.
#'   The caller's random-number stream is left as it was.
#' @param algorithm \code{"modfed"} or \code{"swap"}; see Details.
#' @param n_iter Swap proposals per start (\code{algorithm = "swap"} only).
#' @return A list with elements \code{cards} (an \code{n_cards} by
#'   \code{n_alternatives} by \code{n_beta} array of attribute values),
#'   \code{blocks} (a list mapping each block to its card indices), \code{T}
#'   (cards per block), \code{n_cards}, \code{n_blocks}, \code{dgp}, and
#'   \code{Derror} (the D-error of the chosen design: Bayesian when
#'   \code{priors} is a matrix of draws, local otherwise). With
#'   \code{algorithm = "swap"} also \code{algorithm} and \code{block_cor}, the
#'   largest absolute correlation between the blocking column and an attribute
#'   column. \code{priors} holds the priors as a matrix of draws (one row for a
#'   vector), the default prior of \code{\link{klue_audit_design}}.
#' @examples
#' dgp    <- klue_dgp(n_generic = 2)
#' design <- klue_design(n_cards = 12, n_blocks = 2, dgp = dgp, algorithm = "swap",
#'                       n_start = 1, n_iter = 2000, seed = 1)
#' dim(design$cards)
#' design$blocks
#' @export
klue_design <- function(n_cards = 48L, n_blocks = 4L,
                        dgp = DGP_DEFAULT, priors = NULL,
                        n_lvls = 4L, n_start = 8L, seed = 20240601L,
                        algorithm = c("modfed", "swap"), n_iter = 60000L) {
  rng <- .rng_get(); on.exit(.rng_set(rng), add = TRUE)   # the caller's stream is left as it was
  algorithm <- match.arg(algorithm)
  if (n_cards %% n_blocks != 0L) stop("n_cards (", n_cards, ") must be a multiple of n_blocks (", n_blocks, ")")
  if (algorithm == "swap") {
    if (is.null(priors)) priors <- dgp$beta_bar
    pd <- if (is.matrix(priors)) priors else matrix(priors, nrow = 1)
    if (ncol(pd) != dgp$n_beta)
      stop("klue_design: priors must have ", dgp$n_beta,
           " columns (n_beta); got ", ncol(pd))
    set.seed(seed)
    return(.design_swap(n_cards, n_blocks, dgp, pd, n_lvls, n_start, n_iter))
  }
  if (!requireNamespace("idefix", quietly = TRUE))
    stop("Package 'idefix' is required for the blocked D-efficient design (klue_design).")
  if (is.null(priors)) priors <- dgp$beta_bar
  J <- dgp$n_alternatives; n_beta <- dgp$n_beta; n_generic <- dgp$n_generic
  pd <- if (is.matrix(priors)) priors else matrix(priors, nrow = 1)
  if (ncol(pd) != n_beta)
    stop("klue_design: priors must have ", n_beta,
         " columns (n_beta); got ", ncol(pd))
  set.seed(seed)
  lvl_g  <- seq(-1, 1, length.out = n_lvls)
  lvl_p  <- seq(0.1, 0.9, length.out = n_lvls)
  c.lvls <- c(rep(list(lvl_g), n_generic), list(lvl_p))
  cs <- idefix::Profiles(lvls = rep(n_lvls, n_beta),
                         coding = rep("C", n_beta), c.lvls = c.lvls)
  D  <- idefix::Modfed(cand.set = cs, n.sets = n_cards, n.alts = J,
                       alt.cte = rep(0, J),
                       par.draws = pd, n.start = n_start,
                       parallel = FALSE)  # idefix's default spawns detectCores() - 1 workers;
                                          # the design is identical either way
  des <- D$BestDesign$design          # (n_cards*J) x n_beta, rows stacked set.alt
  cards <- array(0, dim = c(n_cards, J, n_beta))
  for (s in 1:n_cards) for (j in 1:J) cards[s, j, ] <- des[(s - 1) * J + j, ]
  perm   <- sample(n_cards)
  blocks <- split(perm, rep(1:n_blocks, each = n_cards %/% n_blocks))
  list(cards = cards, blocks = blocks, T = n_cards %/% n_blocks,
       n_cards = n_cards, n_blocks = n_blocks, dgp = dgp,
       Derror = D$BestDesign$DB.error, priors = pd)
}

# Card rules shared by klue_design(algorithm = "swap") and klue_audit_design().
# A card X is a J x K matrix (alternatives x attributes); `signs` holds the sign
# of each attribute's prior coefficient (0: its direction is unknown).

# Alternative a weakly dominates b: at least as good on every attribute with a
# known direction, and equal on every attribute without one
.dominates <- function(a, b, signs)
  all((signs * (a - b))[signs != 0] >= 0) && all((a == b)[signs == 0])

# Pairs of alternatives where one weakly dominates the other (identical pairs too)
.card_rule_breaks <- function(X, signs) {
  J <- nrow(X); breaks <- 0L
  for (a in 1:(J - 1L)) for (b in (a + 1L):J)
    if (.dominates(X[a, ], X[b, ], signs) || .dominates(X[b, ], X[a, ], signs)) breaks <- breaks + 1L
  breaks
}

# The card as text, the same whatever the order of its alternatives
.card_key <- function(X) paste(sort(apply(X, 1L, paste, collapse = ",")), collapse = "|")

# klue_design(algorithm = "swap"). Levels as in the modfed path; the D-error is
# idefix's (det of the summed MNL information)^(-1/n_beta), averaged over the
# prior draws. A swap that breaks a card rule is never accepted once the rules
# hold, because each broken rule costs 1 and a D-error change is far smaller.
.design_swap <- function(n_cards, n_blocks, dgp, pd, n_lvls, n_start, n_iter) {
  J <- dgp$n_alternatives; K <- dgp$n_beta; S <- n_cards; R <- nrow(pd)
  lv <- c(rep(list(seq(-1, 1, length.out = n_lvls)), dgp$n_generic),
          list(seq(0.1, 0.9, length.out = n_lvls)))
  sg <- sign(colMeans(pd))
  X_of <- function(idx, s) vapply(seq_len(K), function(k) lv[[k]][idx[s, , k]], numeric(J))
  info_of <- function(X) lapply(seq_len(R), function(q) {
    v <- drop(X %*% pd[q, ]); p <- exp(v - max(v)); p <- p / sum(p)
    Xc <- sweep(X, 2L, colSums(p * X)); crossprod(Xc, p * Xc)
  })
  rules_of <- function(X) .card_rule_breaks(X, sg)   # identical alternatives count here too
  key_of <- .card_key
  db_of <- function(It) {
    d <- vapply(It, det, numeric(1))
    if (any(!is.finite(d) | d <= 0)) Inf else mean(d^(-1 / K))
  }
  one_start <- function() {
    idx <- array(0L, c(S, J, K))
    for (j in 1:J) for (k in 1:K) idx[, j, k] <- sample(rep_len(seq_len(n_lvls), S))
    Xs <- lapply(seq_len(S), function(s) X_of(idx, s))
    Is <- lapply(Xs, info_of)
    It <- lapply(seq_len(R), function(q) Reduce(`+`, lapply(Is, `[[`, q)))
    vs <- vapply(Xs, rules_of, integer(1)); ks <- vapply(Xs, key_of, character(1))
    broken <- function(vs, ks) sum(vs) + (S - length(unique(ks)))
    obj <- db_of(It) + broken(vs, ks)
    for (it in seq_len(n_iter)) {
      j <- sample.int(J, 1L); k <- sample.int(K, 1L); r <- sample.int(S, 2L)
      if (idx[r[1], j, k] == idx[r[2], j, k]) next
      nidx <- idx
      nidx[r[1], j, k] <- idx[r[2], j, k]; nidx[r[2], j, k] <- idx[r[1], j, k]
      nX <- lapply(r, function(s) X_of(nidx, s)); nI <- lapply(nX, info_of)
      nIt <- lapply(seq_len(R), function(q)
        It[[q]] - Is[[r[1]]][[q]] - Is[[r[2]]][[q]] + nI[[1]][[q]] + nI[[2]][[q]])
      nvs <- vs; nvs[r] <- vapply(nX, rules_of, integer(1))
      nks <- ks; nks[r] <- vapply(nX, key_of, character(1))
      nobj <- db_of(nIt) + broken(nvs, nks)
      if (nobj < obj) { idx <- nidx; Is[r] <- nI; It <- nIt; vs <- nvs; ks <- nks; obj <- nobj }
    }
    list(idx = idx, db = db_of(It), broken = broken(vs, ks))
  }
  starts <- lapply(seq_len(n_start), function(i) one_start())
  ok <- vapply(starts, function(x) x$broken == 0 && is.finite(x$db), logical(1))
  if (!any(ok))
    stop("klue_design(algorithm = \"swap\"): no start reached a design without identical, ",
         "dominated or repeated cards; raise n_iter or n_start")
  best <- starts[ok][[which.min(vapply(starts[ok], function(x) x$db, numeric(1)))]]
  cards <- array(0, dim = c(S, J, K))
  for (s in seq_len(S)) cards[s, , ] <- X_of(best$idx, s)
  # Blocks: the blocking column with the smallest summed |correlation| with the
  # J * K attribute columns, best of 10 swap searches.
  cols  <- do.call(cbind, lapply(seq_len(J), function(j) cards[, j, ]))
  score <- function(b) sum(abs(stats::cor(b, cols)))
  blk <- NULL; best_sc <- Inf
  for (st in 1:10) {
    b <- sample(rep(seq_len(n_blocks), S %/% n_blocks)); sc <- score(b)
    for (it in 1:20000) {
      r <- sample.int(S, 2L); if (b[r[1]] == b[r[2]]) next
      nb <- b; nb[r] <- b[rev(r)]; ns <- score(nb)
      if (ns < sc) { b <- nb; sc <- ns }
    }
    if (sc < best_sc) { blk <- b; best_sc <- sc }
  }
  blocks <- lapply(seq_len(n_blocks), function(g) {
    ids <- which(blk == g); ids[sample.int(length(ids))]
  })
  list(cards = cards, blocks = blocks, T = S %/% n_blocks,
       n_cards = S, n_blocks = n_blocks, dgp = dgp, Derror = best$db,
       algorithm = "swap", block_cor = max(abs(stats::cor(blk, cols))), priors = pd)
}

#' Check a choice design the way Ngene checks an unlabelled design
#'
#' Reports, for a design from \code{\link{klue_design}} or
#' \code{\link{klue_read_ngene}} (or any list with the same \code{cards},
#' \code{blocks} and \code{dgp}), the checks the Ngene manual describes for
#' unlabelled designs: cards with two identical alternatives, cards with an
#' alternative that another weakly dominates under the signs of the prior,
#' cards that repeat an earlier card (alternatives in any order),
#' how often each level appears in each attribute column, overall and per
#' block, and the correlation of each attribute column with the block number
#' (what Ngene's \code{;block = minsum} keeps small). Each column is counted
#' over the levels of the columns that share a level with it: in an unlabelled
#' design over all the attribute's levels, so a level that a column never shows
#' counts 0, and for a labelled alternative with levels of its own over those.
#' Columns that never vary, such as an attribute an alternative does not have
#' or a status quo fixed at 0, are left out of the level counts. A dominated
#' alternative can be intended, for example to test whether respondents read
#' the cards.
#' @param design A design: \code{cards} (cards x alternatives x attributes),
#'   \code{blocks} (card indices per block) and \code{dgp}.
#' @param prior Prior coefficients for the dominance check: a vector over the
#'   attributes (price last) or a matrix of draws (their mean is used). Default
#'   the priors the design was built with (\code{design$priors}), else its
#'   \code{dgp$beta_bar}. A prior of 0 leaves the attribute's
#'   direction unknown: alternatives that differ in it do not dominate each
#'   other. Give 0 to a categorical attribute coded as levels, and to the
#'   attributes of labelled alternatives, which Ngene leaves out of its check.
#' @return A list of data frames. \code{summary}: one row with the number of
#'   cards and blocks, the cards with identical alternatives, with a dominated
#'   alternative and that repeat another card, the number of levels per
#'   attribute, whether every attribute column is level balanced (counts
#'   differ by at most one), and the largest absolute correlation with the
#'   block number. \code{cards}: one row per card with its block and the three
#'   flags (\code{repeat_of} is the first earlier card it repeats). \code{levels}:
#'   one row per attribute column and level, with the count over all cards and
#'   per block. \code{blocks}: one row per attribute column with its
#'   correlation with the block number (\code{NA} for a constant column).
#' @examples
#' dgp    <- klue_dgp(n_generic = 2)
#' design <- klue_design(n_cards = 12, n_blocks = 2, dgp = dgp, algorithm = "swap",
#'                       n_start = 1, n_iter = 2000, seed = 1)
#' klue_audit_design(design, prior = c(0.5, 0.5, -1))$summary
#' @export
klue_audit_design <- function(design, prior = NULL) {
  cards <- design$cards; dgp <- design$dgp
  if (is.null(cards) || length(dim(cards)) != 3L) stop("design$cards must be an array: cards x alternatives x attributes")
  S <- dim(cards)[1]; J <- dim(cards)[2]; K <- dim(cards)[3]
  if (is.null(prior)) prior <- if (!is.null(design$priors)) design$priors else dgp$beta_bar
  if (is.null(prior)) stop("give prior: the design has no priors and no dgp$beta_bar")
  signs <- sign(if (is.matrix(prior)) colMeans(prior) else prior)
  if (length(signs) != K) stop("prior must have one value per attribute (", K, ")")
  if (anyNA(signs)) stop("prior has missing values")
  attribute <- if (!is.null(dgp$attr_names)) dgp$attr_names else paste0("x", seq_len(K))

  # The block of each card
  block <- integer(S)
  for (g in seq_along(design$blocks)) block[design$blocks[[g]]] <- g
  if (any(block == 0L)) stop("every card must be in a block")

  # Card checks; each card as a J x K matrix, also with one attribute or alternative
  card_of <- function(s) matrix(cards[s, , ], J, K)
  same <- function(a, b) all(a == b)
  card_flags <- t(vapply(seq_len(S), function(s) {
    X <- card_of(s)
    pairs <- utils::combn(J, 2)
    identical_alt <- any(apply(pairs, 2, function(p) same(X[p[1], ], X[p[2], ])))
    dominated_alt <- any(apply(pairs, 2, function(p) {
      a <- X[p[1], ]; b <- X[p[2], ]
      !same(a, b) && (.dominates(a, b, signs) || .dominates(b, a, signs))
    }))
    c(identical_alt, dominated_alt)
  }, logical(2)))
  keys <- vapply(seq_len(S), function(s) .card_key(card_of(s)), character(1))
  first <- match(keys, keys)
  card_table <- data.frame(card = seq_len(S), block = block,
                           identical = card_flags[, 1], dominated = card_flags[, 2],
                           repeat_of = ifelse(first < seq_len(S), first, NA_integer_))

  # Level counts per attribute column (alternative j, attribute k), overall and per block,
  # over the levels of the columns sharing a level with it; only columns that vary
  varies <- function(j, k) length(unique(cards[, j, k])) > 1
  level_rows <- list(); n_levels <- integer(K)
  for (k in seq_len(K)) {
    design_columns <- Filter(function(j) varies(j, k), seq_len(J))
    n_levels[k] <- length(unique(as.vector(cards[, design_columns, k])))   # over the alternatives
    own <- lapply(design_columns, function(j) unique(cards[, j, k]))
    for (i in seq_along(design_columns)) {
      j <- design_columns[i]; v <- cards[, j, k]
      sharing <- vapply(own, function(l) length(intersect(l, own[[i]])) > 0, logical(1))
      levels_jk <- sort(unique(unlist(own[sharing])))
      row <- data.frame(alternative = j, attribute = attribute[k], level = levels_jk,
                        all = vapply(levels_jk, function(l) sum(v == l), integer(1)))
      for (g in seq_along(design$blocks))
        row[[paste0("block_", g)]] <- vapply(levels_jk, function(l) sum(v[block == g] == l), integer(1))
      level_rows[[length(level_rows) + 1L]] <- row
    }
  }
  level_table <- do.call(rbind, level_rows)
  balanced <- all(tapply(level_table$all, paste(level_table$alternative, level_table$attribute),
                         function(n) max(n) - min(n) <= 1))

  # Correlation of each attribute column with the block number
  block_table <- do.call(rbind, lapply(seq_len(K), function(k) do.call(rbind, lapply(seq_len(J), function(j) {
    v <- cards[, j, k]
    r <- if (stats::sd(v) == 0 || length(design$blocks) < 2) NA_real_ else stats::cor(block, v)
    data.frame(alternative = j, attribute = attribute[k], cor = r)
  }))))

  summary <- data.frame(cards = S, blocks = length(design$blocks),
                        identical = sum(card_table$identical), dominated = sum(card_table$dominated),
                        repeats = sum(!is.na(card_table$repeat_of)),
                        levels = paste(sprintf("%s %d", attribute, n_levels), collapse = ", "),
                        level_balanced = balanced,
                        max_block_cor = suppressWarnings(max(abs(block_table$cor), na.rm = TRUE)))
  if (!is.finite(summary$max_block_cor)) summary$max_block_cor <- NA_real_
  list(summary = summary, cards = card_table, levels = level_table, blocks = block_table)
}

#' Read a design exported from Ngene
#'
#' Turns Ngene's table of a design into a klue design, the object
#' \code{\link{klue_design}} returns, for \code{\link{klue_audit_design}} and
#' \code{\link{klue_check_design}}. The table is the sheet "Design | Choice
#' Tasks" of Ngene's Excel export, the same table saved as a CSV file, or that
#' table read as a data frame. Columns named \code{<alternative>.<attribute>}
#' become the cards, in the order of the "Choice situation" column; a "Block"
#' column, when present, gives the blocks. Columns of interactions that Ngene
#' computed (names with \code{*}) are left out.
#'
#' A klue design gives every alternative the same attributes, the cost last.
#' An alternative without one of the attributes gets 0 there, as a status quo
#' or a labelled alternative usually has; a message names the alternatives
#' whose cost is 0 this way. When one attribute has different
#' names in different alternatives, \code{rename} gives them one name. The
#' design's \code{dgp} names the attributes and has no prior, so pass one to
#' \code{\link{klue_audit_design}}.
#' @param file A path to an .xlsx or .xls file (needs the readxl package) or
#'   a .csv file, or a data frame.
#' @param price Name of the cost attribute (after \code{rename}).
#' @param sheet Sheet of an Excel file. Default \code{"Design | Choice Tasks"}.
#' @param rename Optional named character vector, old name = new name, e.g.
#'   \code{c(cdir = "cost")}.
#' @param add_status_quo \code{TRUE} adds a last alternative with every
#'   attribute at 0, for an opt-out that Ngene's table leaves out because it
#'   has no attributes. Default \code{FALSE}.
#' @return A design: \code{cards} (cards x alternatives x attributes),
#'   \code{blocks}, \code{T}, \code{n_cards}, \code{n_blocks}, \code{dgp},
#'   \code{alternatives} (the names, in the order of the cards' rows) and
#'   \code{choice_situation} (Ngene's number of each card).
#' @examples
#' # A table in Ngene's layout: choice situations, blocks and <alternative>.<attribute> columns
#' ngene <- data.frame(
#'   "Choice situation" = 1:4, Block = c(1, 1, 2, 2),
#'   "alt1.quality" = c(0, 1, 0, 1), "alt1.cost" = c(10, 20, 30, 40),
#'   "alt2.quality" = c(1, 0, 1, 0), "alt2.cost" = c(30, 10, 40, 20),
#'   check.names = FALSE)
#' design <- klue_read_ngene(ngene, price = "cost")
#' design$cards
#' klue_audit_design(design, prior = c(0.5, -0.05))$summary
#' @export
klue_read_ngene <- function(file, price, sheet = "Design | Choice Tasks", rename = NULL,
                            add_status_quo = FALSE) {
  # The table
  if (is.data.frame(file)) {
    table <- file
  } else if (grepl("\\.xlsx?$", file, ignore.case = TRUE)) {
    if (!requireNamespace("readxl", quietly = TRUE)) stop("reading an Excel file needs the readxl package")
    table <- as.data.frame(readxl::read_excel(file, sheet = sheet))
  } else if (grepl("\\.csv$", file, ignore.case = TRUE)) {
    table <- utils::read.csv(file, check.names = FALSE)
  } else stop("file must be an .xlsx, .xls or .csv file, or a data frame")
  if (!"Choice situation" %in% names(table)) stop("no 'Choice situation' column: is this Ngene's design table?")
  if ("Design" %in% names(table) && length(unique(table$Design)) > 1)
    stop("the table holds several designs; pass the rows of one")
  table <- table[order(table[["Choice situation"]]), , drop = FALSE]

  # Columns <alternative>.<attribute>; interactions hold "*"
  columns <- grep("^[^*]+\\.[^*]+$", names(table), value = TRUE)
  if (!length(columns)) stop("no column named <alternative>.<attribute>")
  alternative <- sub("\\..*$", "", columns)
  attribute <- sub("^[^.]*\\.", "", columns)
  renamed <- attribute %in% names(rename)
  attribute[renamed] <- rename[attribute[renamed]]
  if (anyDuplicated(paste(alternative, attribute)))
    stop("an alternative has two columns of the same attribute (after rename)")
  if (!price %in% attribute)
    stop("no attribute '", price, "'; the attributes are ", paste(unique(attribute), collapse = ", "))

  # The cards: every alternative gets every attribute, 0 where it has none; the cost last
  alternatives <- unique(alternative)
  attributes <- c(setdiff(unique(attribute), price), price)
  S <- nrow(table); J <- length(alternatives) + add_status_quo; K <- length(attributes)
  cards <- array(0, c(S, J, K))
  for (i in seq_along(columns))
    cards[, match(alternative[i], alternatives), match(attribute[i], attributes)] <- as.numeric(table[[columns[i]]])
  if (anyNA(cards)) stop("the design has empty cells")
  no_cost <- setdiff(alternatives, alternative[attribute == price])
  if (length(no_cost)) {
    columns_of <- vapply(no_cost, function(a) {
      own <- attribute[alternative == a]
      if (length(own)) paste0(" (its columns: ", paste(own, collapse = ", "), ")") else ""
    }, character(1))
    message("cost 0 for alternative(s) without a '", price, "' column: ", paste0(no_cost, columns_of, collapse = ", "),
            ". A cost under another name goes in with rename = c(<name> = \"", price, "\").")
  }

  # The blocks
  block <- if ("Block" %in% names(table)) table$Block else rep(1L, S)
  if (anyNA(block)) stop("Block is empty for choice situation(s) ",
                         paste(table[["Choice situation"]][is.na(block)], collapse = ", "))
  blocks <- lapply(sort(unique(block)), function(g) which(block == g))
  sizes <- lengths(blocks)
  if (length(unique(sizes)) > 1) stop("the blocks hold different numbers of cards: ", paste(sizes, collapse = ", "))

  dgp <- klue_dgp(n_generic = K - 1L, n_alternatives = J, labels = attributes)
  dgp$beta_bar <- NULL
  list(cards = cards, blocks = blocks, T = sizes[1], n_cards = S, n_blocks = length(blocks), dgp = dgp,
       alternatives = c(alternatives, if (add_status_quo) "status_quo"),
       choice_situation = table[["Choice situation"]])
}

# Individual betas around the class means; price truncated at -0.1.
.draw_individual_betas <- function(true_class, true_betas, heterogeneity, dgp) {
  N <- length(true_class); n_beta <- dgp$n_beta
  sigma_vec <- c(rep(heterogeneity, dgp$n_generic), heterogeneity * 0.3)
  ib <- matrix(0, nrow = N, ncol = n_beta)
  for (n in 1:N) {
    ib[n, ] <- rnorm(n_beta, true_betas[true_class[n], ], sigma_vec)
    ib[n, n_beta] <- min(ib[n, n_beta], -0.1)
  }
  ib
}

# Attribute columns: blocked-design path (respondents share their block's
# cards; consumes one sample(N) call) or random path (fresh draws per row,
# optionally copula-correlated). Returns the database skeleton and T_tasks
# (which the design overrides with its block size).
.build_attr_database <- function(N, T_tasks, dgp, design = NULL, attr_corr = NULL) {
  J <- dgp$n_alternatives; n_generic <- dgp$n_generic; n_beta <- dgp$n_beta
  if (!is.null(design)) {
    T_tasks <- design$T
    n_obs   <- N * T_tasks
    resp_block <- rep(1:design$n_blocks, length.out = N)[sample(N)]  # balanced
    database <- data.frame(ID = rep(1:N, each = T_tasks),
                           TASK = rep(1:T_tasks, times = N))
    for (j in 1:J) {
      for (a in 1:n_generic) database[[paste0("x", a, "_", j)]] <- numeric(n_obs)
      database[[paste0("price_", j)]] <- numeric(n_obs)
    }
    for (n in 1:N) {
      cardset <- design$blocks[[resp_block[n]]]
      rows    <- ((n - 1) * T_tasks + 1):(n * T_tasks)
      for (j in 1:J) {
        for (a in 1:n_generic)
          database[[paste0("x", a, "_", j)]][rows] <- design$cards[cardset, j, a]
        database[[paste0("price_", j)]][rows] <- design$cards[cardset, j, n_beta]
      }
    }
  } else {
    n_obs <- N * T_tasks
    database <- data.frame(ID = rep(1:N, each = T_tasks),
                           TASK = rep(1:T_tasks, times = N))
    R <- .attr_corr_matrix(attr_corr, n_generic)
    for (j in 1:J) {
      if (is.null(R)) {
        for (a in 1:n_generic) database[[paste0("x", a, "_", j)]] <- runif(n_obs, -1, 1)
      } else {
        Xc <- .draw_correlated_attrs(n_obs, n_generic, R)
        for (a in 1:n_generic) database[[paste0("x", a, "_", j)]] <- Xc[, a]
      }
      database[[paste0("price_", j)]] <- runif(n_obs, 0.1, 0.9)
    }
  }
  list(database = database, T_tasks = T_tasks)
}

# Type-1-EV choice simulation via matrix multiply; adds CHOICE in place.
.simulate_choices <- function(database, individual_betas, dgp) {
  J <- dgp$n_alternatives; n_beta <- dgp$n_beta; n_generic <- dgp$n_generic
  n_obs <- nrow(database)
  beta_rows <- individual_betas[database$ID, ]
  V_mat <- matrix(0, nrow = n_obs, ncol = J)
  for (j in 1:J) {
    Xj <- matrix(0, nrow = n_obs, ncol = n_beta)
    for (a in 1:n_generic) Xj[, a] <- database[[paste0("x", a, "_", j)]]
    Xj[, n_beta] <- database[[paste0("price_", j)]]
    V_mat[, j] <- rowSums(beta_rows * Xj)
  }
  U_mat <- V_mat - log(-log(matrix(runif(n_obs * J), nrow = n_obs, ncol = J)))
  database$CHOICE <- max.col(U_mat)
  database
}

#' Simulate choices for a canonical database from given coefficients
#'
#' Draws type-1 extreme-value choices for every (respondent, task) row of a
#' canonical wide database from the utilities \eqn{V_j = x_j'\beta}. There is
#' no separate ASC block: alternative-specific constants and framing shifts are
#' carried as indicator attributes of the database.
#'
#' @param database Canonical wide database (e.g. from
#'   \code{\link{klue_database_long}}); an existing \code{CHOICE} column is
#'   replaced.
#' @param betas Numeric vector of length \code{dgp$n_beta} (generic attributes
#'   in order, then price), or an N x \code{n_beta} matrix of respondent-specific
#'   coefficients whose row k belongs to \code{ID == k}.
#' @param dgp Data-generating-process specification giving
#'   \code{n_alternatives}, \code{n_generic} and \code{n_beta}
#'   (\code{\link{klue_dgp}}).
#' @return The database with a simulated \code{CHOICE} column.
#' @examples
#' dgp <- klue_dgp(n_generic = 2, labels = c("quality", "access", "cost"))
#' db  <- klue_simulate(N_per_class = 50, T_tasks = 8, true_K = 2, seed = 1, dgp = dgp)$database
#' fit <- klue_lcmnl(db, C = 2, dgp = dgp)
#' set.seed(2)
#' betas <- klue_draw_betas(fit, N = length(unique(db$ID)))
#' db2   <- klue_simulate_choices(db, betas, dgp)
#' table(db2$CHOICE)
#' @export
klue_simulate_choices <- function(database, betas, dgp) {
  N <- max(database$ID); k <- if (is.matrix(betas)) ncol(betas) else length(betas)
  ib <- if (is.matrix(betas)) betas else matrix(betas, nrow = N, ncol = k, byrow = TRUE)
  if (nrow(ib) != N || !k %in% c(dgp$n_beta, dgp$npc))
    stop(sprintf("betas must have %d columns (taste) or %d (taste and constants), one row per respondent (%d)",
                 dgp$n_beta, dgp$npc, N))
  if (k == dgp$n_beta) return(.simulate_choices(database, ib, dgp))
  V <- .row_utilities(.design_full(database, dgp), ib[database$ID, , drop = FALSE])
  U <- V - log(-log(matrix(runif(length(V)), nrow = nrow(V))))
  database$CHOICE <- max.col(U)
  database
}

#' Draw respondent coefficients from a fitted model
#'
#' Returns an \code{N} x \code{npc} matrix of coefficients (taste
#' coefficients, then constants, named by label) for
#' \code{\link{klue_simulate_choices}}: the MNL vector repeated, or for a
#' latent class fit each row the coefficients of a class drawn with the class
#' shares (common coefficients share their one value). Uses the caller's RNG;
#' the drawn classes are in \code{attr(, "class_draw")}.
#' @param fit An MNL or constant-share LCMNL klue fit.
#' @param N Number of respondents.
#' @return An \code{N} x \code{npc} numeric matrix with one row per respondent and columns named by coefficient label; a latent class fit adds the attribute \code{class_draw}, the class drawn for each respondent.
#' @examples
#' dgp <- klue_dgp(n_generic = 2, labels = c("quality", "access", "cost"))
#' db  <- klue_simulate(N_per_class = 50, T_tasks = 8, true_K = 2, seed = 1, dgp = dgp)$database
#' fit <- klue_lcmnl(db, C = 2, dgp = dgp)
#' set.seed(2)
#' head(klue_draw_betas(fit, N = 5))
#' @export
klue_draw_betas <- function(fit, N) {
  if (fit$model_type == "MNL")
    return(matrix(fit$par, N, length(fit$par), byrow = TRUE, dimnames = list(NULL, names(fit$par))))
  L <- .fit_layout(fit); nm <- names(fit$par)
  lab <- sub("_class1$", "", nm[grepl("_class1$", nm)])
  B <- t(vapply(seq_len(L$C), function(c) fit$par[paste0(lab, "_class", c)], numeric(length(lab))))
  cls <- sample.int(L$C, N, replace = TRUE, prob = .klue_shares(fit$par, L$delta))
  out <- B[cls, , drop = FALSE]; dimnames(out) <- list(NULL, lab); attr(out, "class_draw") <- cls
  out
}

#' Design priors from a fitted model
#'
#' Returns prior draws for \code{klue_design(priors = )}, for example from a
#' pilot: one row per draw, the taste coefficients (attributes, then the cost)
#' as columns. Each draw picks a class with the class shares and takes that
#' class's coefficients, so a design built on the draws is efficient over the
#' classes' coefficients. With
#' \code{parameter_uncertainty = TRUE} each draw first draws the whole
#' parameter vector, shares included, from the normal approximation of the
#' estimates, so the design also allows for the pilot's sampling error.
#' Constants are left out, since the design model of \code{klue_design} has
#' none. Uses the caller's RNG; the drawn classes are in
#' \code{attr(, "class_draw")}. The time of \code{klue_design}'s search grows
#' with the number of draws.
#' @param fit An MNL or constant-share LCMNL klue fit.
#' @param n_draws Number of draws. Default \code{200}.
#' @param parameter_uncertainty Draw the parameters around the estimates.
#'   Default \code{TRUE}.
#' @param robust Use the cluster-robust covariance (default \code{TRUE}).
#' @return An \code{n_draws} x \code{n_beta} matrix named by the taste labels.
#' @examples
#' dgp <- klue_dgp(n_generic = 2, labels = c("quality", "access", "cost"))
#' db  <- klue_simulate(N_per_class = 50, T_tasks = 8, true_K = 2, seed = 1, dgp = dgp)$database
#' fit <- klue_lcmnl(db, C = 2, dgp = dgp)
#' set.seed(2)
#' priors <- klue_priors(fit, n_draws = 20)
#' dim(priors)
#' @export
klue_priors <- function(fit, n_draws = 200L, parameter_uncertainty = TRUE, robust = TRUE) {
  if (!(is.numeric(n_draws) && length(n_draws) == 1L && n_draws >= 1 && n_draws == round(n_draws))) stop("n_draws must be one whole number, 1 or more")
  L <- .fit_layout(fit)
  # The taste labels: the attributes, then the cost; the constants that follow are left out
  labels <- if (L$C == 1L) L$nm else sub("_class1$", "", grep("_class1$", L$nm, value = TRUE))
  taste <- labels[seq_len(match(.price_label(fit), labels))]

  # One parameter vector per draw: the estimates, or a draw around them
  if (parameter_uncertainty) {
    if (robust && is.null(fit$robust_vcov))
      warning("the fit has no robust covariance; the draws use the model-based one")
    cv <- .klue_estV(fit, robust)
    root <- .cov_root(cv$V)                                   # V = root %*% t(root)
    z <- matrix(stats::rnorm(n_draws * ncol(root)), n_draws)
    pars <- sweep(z %*% t(root), 2, cv$est, "+")
  } else {
    pars <- matrix(fit$par, n_draws, length(fit$par), byrow = TRUE)
  }
  colnames(pars) <- L$nm

  # For each draw, a class by that draw's shares, and the class's taste coefficients
  classes <- vapply(seq_len(n_draws), function(r)
    if (L$C == 1L) 1L else sample.int(L$C, 1L, prob = .klue_shares(pars[r, ], L$delta)), integer(1))
  priors <- t(vapply(seq_len(n_draws), function(r) {
    names_r <- if (L$C == 1L) taste else paste0(taste, "_class", classes[r])
    pars[r, names_r]
  }, numeric(length(taste))))
  dimnames(priors) <- list(NULL, taste)
  attr(priors, "class_draw") <- classes
  priors
}

# A square root of a covariance matrix, V = R %*% t(R), from its eigenvalues;
# small negative eigenvalues from rounding count as zero.
.cov_root <- function(V) {
  e <- eigen((V + t(V)) / 2, symmetric = TRUE)
  if (any(e$values < -1e-8 * max(abs(e$values))))
    warning("the covariance matrix is not positive semi-definite; its negative eigenvalues count as zero")
  e$vectors %*% diag(sqrt(pmax(e$values, 0)), length(e$values))
}

#' Simulated respondents
#'
#' Describes respondents whose choices are to be simulated, for example with
#' \code{\link{klue_simulate_choices}} on a design: classes with their mean
#' coefficients and shares, and a normal spread within each class.
#' One class with a spread gives continuous heterogeneity. A class whose cost
#' coefficient is 0 ignores the cost; one whose cost coefficient is positive
#' prefers the dearer alternative, as when price is read as a sign of quality.
#' Coefficients are not truncated.
#' @param means Class means: a matrix with one row per class and one column
#'   per taste coefficient (the attributes, then the cost, in the design's
#'   order; the constants may follow), or a vector for one class.
#' @param shares Class shares; default equal.
#' @param sd Standard deviation within classes: one number, one per column, or
#'   a matrix like \code{means}. Default \code{0}.
#' @return A function of \code{N} that draws the coefficients of \code{N}
#'   respondents (one row each), with their classes in
#'   \code{attr(, "class_draw")}. Its attributes \code{truth} (\code{"discrete"}
#'   for two or more classes, \code{"continuous"} for one class with a spread,
#'   \code{"none"} otherwise) and \code{n_classes} say what the rule should
#'   find when it selects a model.
#' @examples
#' # Two classes, one of which ignores the cost (coefficients: x1, x2, price)
#' pop <- klue_population(rbind(c(1, 1, -1), c(1, 1, 0)), shares = c(0.7, 0.3), sd = 0.2)
#' head(pop(10))
#' @export
klue_population <- function(means, shares = NULL, sd = 0) {
  means <- if (is.matrix(means)) means else matrix(means, nrow = 1)
  C <- nrow(means); K <- ncol(means)
  if (is.null(shares)) shares <- rep(1 / C, C)
  if (length(shares) != C || any(shares < 0) || abs(sum(shares) - 1) > 1e-8)
    stop("shares must give one non-negative share per class, summing to 1")
  if (is.matrix(sd)) {
    if (!identical(dim(sd), dim(means))) stop("a matrix sd must have the dimensions of means")
    sds <- sd
  } else if (length(sd) %in% c(1L, K)) {
    sds <- matrix(sd, C, K, byrow = TRUE)
  } else stop("sd must be one number, one per column of means, or a matrix like means")
  if (anyNA(sds) || any(sds < 0)) stop("sd must not be negative")

  draw <- function(N) {
    classes <- if (C == 1L) rep(1L, N) else sample.int(C, N, replace = TRUE, prob = shares)
    B <- means[classes, , drop = FALSE] + sds[classes, , drop = FALSE] * matrix(stats::rnorm(N * K), N, K)
    attr(B, "class_draw") <- classes
    B
  }
  attr(draw, "truth") <- if (C >= 2L) "discrete" else if (any(sds != 0)) "continuous" else "none"
  attr(draw, "n_classes") <- C
  draw
}

#' Expected choice probabilities from a fitted model
#'
#' Returns the \code{n_obs} x \code{J} matrix of choice probabilities of every
#' task row of \code{database}: the MNL probabilities, or for a latent class
#' fit their mixture over the classes with the class shares.
#' @param fit An MNL or constant-share LCMNL klue fit.
#' @param database Canonical database (\code{CHOICE} is not used).
#' @param dgp The dgp of the fit.
#' @return A numeric matrix with one row per row of \code{database} and one column per alternative; each row sums to one over the available alternatives.
#' @examples
#' dgp <- klue_dgp(n_generic = 2, labels = c("quality", "access", "cost"))
#' db  <- klue_simulate(N_per_class = 50, T_tasks = 8, true_K = 2, seed = 1, dgp = dgp)$database
#' fit <- klue_lcmnl(db, C = 2, dgp = dgp)
#' p <- klue_predict(fit, db, dgp)
#' head(p)
#' mean(max.col(p) == db$CHOICE)
#' @export
klue_predict <- function(fit, database, dgp) {
  .check_estimated(fit)
  Xf <- .design_full(database, dgp); n <- nrow(database); npc <- dgp$npc
  cls <- if (fit$model_type == "MNL") 1L else seq_len(.fit_layout(fit)$C)
  pr <- lapply(cls, function(c) .row_probs(Xf, matrix(fit$par[(c - 1L) * npc + seq_len(npc)], n, npc, byrow = TRUE)))
  if (length(cls) == 1L) return(pr[[1]])
  pi <- .klue_shares(fit$par, .fit_layout(fit)$delta)
  Reduce(`+`, Map(`*`, pr, pi))
}

#' Simulate panel choice data from the Frings (2026) DGP
#'
#' One entry point for the plain DGP and the concomitant-covariate DGP
#' (\code{covariates = TRUE}; class membership driven by Z1 ~ N(0,1) and a
#' binary Z2). With \code{design} from \code{klue_design()}, respondents share
#' their block's cards; otherwise attributes are drawn fresh per row,
#' optionally correlated via \code{attr_corr}.
#'
#' @param N_per_class Number of respondents per latent class.
#' @param T_tasks Number of choice tasks per respondent. Overridden by the
#'   block size when \code{design} is supplied.
#' @param true_K Number of latent classes.
#' @param separation Scalar controlling the distance of class means from the
#'   grand mean \code{beta_bar}.
#' @param heterogeneity Within-class standard deviation of the individual
#'   coefficients.
#' @param seed Integer seed for reproducible simulation, set with
#'   \code{set.seed(seed)}: random numbers drawn after the call continue
#'   from it.
#' @param class_proportions Optional numeric vector of class shares summing to
#'   one. When \code{NULL}, classes are equally sized. Ignored when
#'   \code{covariates = TRUE}.
#' @param dgp Data-generating-process specification supplying \code{n_beta},
#'   \code{beta_bar}, \code{n_alternatives}, and \code{n_generic}.
#' @param sep_profile Optional numeric vector of per-attribute separation
#'   weights. When \code{NULL}, all attributes are weighted equally. Ignored
#'   when \code{covariates = TRUE}.
#' @param attr_corr Optional attribute correlation: \code{NULL} (independent),
#'   a scalar equicorrelation, or a full correlation matrix. Applies only to
#'   the random (non-design) path and is ignored when \code{covariates = TRUE}.
#' @param design Optional blocked design from \code{klue_design()}. When
#'   supplied, respondents share their block's cards.
#' @param seg_scale Optional per-class scale (recycled to length
#'   \code{true_K}) placing segments at unequal distances from the grand mean.
#'   Ignored when \code{covariates = TRUE}.
#' @param covariates Logical; when \code{TRUE}, class membership is driven by
#'   covariates Z1 ~ N(0, 1) and a binary Z2 rather than fixed proportions.
#' @param covariate_strength Scalar scaling the covariate effect on class
#'   membership when \code{covariates = TRUE}.
#' @return A list with elements \code{database} (the simulated panel with a
#'   \code{CHOICE} column), \code{true_betas}, \code{true_class},
#'   \code{individual_betas}, \code{N}, \code{T}, \code{K}, and \code{dgp};
#'   when \code{covariates = TRUE} it also contains \code{Z1} and \code{Z2}
#'   (and adds these columns to \code{database}).
#' @examples
#' dgp <- klue_dgp(n_generic = 2)
#' sim <- klue_simulate(N_per_class = 50, T_tasks = 8, true_K = 2, seed = 1, dgp = dgp)
#' head(sim$database)
#' table(sim$true_class)
#' @export
klue_simulate <- function(N_per_class = 150, T_tasks = 20, true_K = 2,
                          separation = 1.0, heterogeneity = 0.25,
                          seed = 12345, class_proportions = NULL,
                          dgp = DGP_DEFAULT, sep_profile = NULL,
                          attr_corr = NULL, design = NULL, seg_scale = NULL,
                          covariates = FALSE, covariate_strength = 1.0) {
  if (is.null(dgp$beta_bar))
    stop("klue_simulate draws classes around dgp$beta_bar, which this dgp lacks; for a design from ",
         "klue_read_ngene, simulate with klue_check_design() and klue_population()")
  if (!is.null(design) && !all(dim(design$cards)[2:3] == c(dgp$n_alternatives, dgp$n_beta)))
    stop("the design's cards (", dim(design$cards)[2], " alternatives, ", dim(design$cards)[3],
         " attributes) do not match dgp; pass the dgp the design was built with")
  set.seed(seed)
  n_beta <- dgp$n_beta; beta_bar <- dgp$beta_bar
  N <- N_per_class * true_K
  Z1 <- NULL; Z2 <- NULL

  if (covariates) {
    # Covariate DGP ignores sep_profile / seg_scale / class_proportions /
    # attr_corr (as in 0.6.x); class membership comes from the covariates.
    Z1 <- rnorm(N); Z2 <- as.numeric(runif(N) > 0.5)
    true_class <- integer(N)
    for (n in 1:N) {
      if (true_K == 2) {
        p <- 1 / (1 + exp(-covariate_strength * (0.5 * Z1[n] + 0.5 * Z2[n])))
        true_class[n] <- ifelse(runif(1) < p, 2, 1)
      } else {
        lp <- covariate_strength * (0.5 * Z1[n] + 0.3 * Z2[n])
        true_class[n] <- max(1, min(true_K, ceiling((true_K + 1) * pnorm(lp))))
      }
    }
    segment_dev <- generate_segment_deviations(true_K, n_beta)
    true_betas <- matrix(0, nrow = true_K, ncol = n_beta)
    for (cc in 1:true_K) true_betas[cc, ] <- beta_bar + separation * segment_dev[cc, ]
    attr_corr <- NULL
  } else {
    segment_dev <- generate_segment_deviations(true_K, n_beta)
    true_betas <- matrix(0, nrow = true_K, ncol = n_beta)
    sep_weights <- if (is.null(sep_profile)) rep(1, n_beta) else sep_profile
    # seg_scale != 1 places segments at unequal distances from the grand mean
    # (asymmetric geometry), breaking the equal-norm cosine structure.
    sc <- if (is.null(seg_scale)) rep(1, true_K) else rep_len(seg_scale, true_K)
    for (cc in 1:true_K) {
      true_betas[cc, ] <- beta_bar + separation * sc[cc] * sep_weights * segment_dev[cc, ]
    }
    if (is.null(class_proportions)) {
      true_class <- rep(1:true_K, each = N_per_class)
    } else {
      sizes <- round(N * class_proportions)
      sizes[length(sizes)] <- N - sum(sizes[-length(sizes)])
      true_class <- unlist(lapply(1:true_K, function(cc) rep(cc, sizes[cc])))
      N <- length(true_class)
    }
  }

  individual_betas <- .draw_individual_betas(true_class, true_betas,
                                             heterogeneity, dgp)
  ad <- .build_attr_database(N, T_tasks, dgp, design = design,
                             attr_corr = attr_corr)
  database <- .simulate_choices(ad$database, individual_betas, dgp)

  out <- list(database = database, true_betas = true_betas,
              true_class = true_class, individual_betas = individual_betas,
              N = N, T = ad$T_tasks, K = true_K, dgp = dgp)
  if (covariates) {
    out$database$Z1 <- Z1[database$ID]
    out$database$Z2 <- Z2[database$ID]
    out$Z1 <- Z1; out$Z2 <- Z2
  }
  out
}


