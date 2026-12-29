# Tests for the DIF extractors in R/brms_dif.R. The model fits themselves
# are too slow for the test suite, so the extractors get synthetic draws.

# Synthetic threshold draws for a non-uniform DIF model: thresholds
# tau[i, k] for the reference group, the focal group's thresholds shifted
# by -impact (the person distribution has mean 0 in both groups) plus
# dif_raw[i, k] (positive = harder for the focal group).
make_threshold_draws <- function(tau, impact, dif_raw, n_draws = 50) {
  out <- list()
  for (i in seq_len(nrow(tau))) {
    for (k in seq_len(ncol(tau))) {
      out[[sprintf("b_Intercept[i%dg1,%d]", i, k)]] <- rep(tau[i, k], n_draws)
      out[[sprintf("b_Intercept[i%dg2,%d]", i, k)]] <-
        rep(tau[i, k] - impact + dif_raw[i, k], n_draws)
    }
  }
  as.data.frame(out, check.names = FALSE)
}

test_that("threshold DIF separates impact, centres on items and flips sign", {
  tau <- matrix(c(-1, 0.5, -0.5, 1, 0, 1.5), ncol = 2, byrow = TRUE)
  dif_raw <- matrix(0, 3, 2)
  dif_raw[2, ] <- 0.9          # item 2 harder for the focal group
  d <- make_threshold_draws(tau, impact = 0.6, dif_raw = dif_raw)
  res <- .extract_dif_threshold(d, c("a", "b", "c"))
  # Mean item DIF is 0.3, so impact is 0.6 - 0.3 and DIF is relative to it
  expect_equal(unique(res$impact), 0.3)
  est <- colMeans(res$draws_mat)
  expect_equal(unname(est[res$labels$item == "b"]), c(-0.6, -0.6))
  expect_equal(unname(est[res$labels$item != "b"]), rep(0.3, 4))
  # DIF averages zero over items
  expect_equal(mean(tapply(est, res$labels$item, mean)), 0)
  expect_equal(res$labels$threshold, rep(c("1", "2"), 3))
})

test_that("threshold DIF with no DIF returns the impact and zeros", {
  tau <- matrix(c(-1, 0.5, -0.5, 1), ncol = 2, byrow = TRUE)
  d <- make_threshold_draws(tau, impact = 0.8, dif_raw = matrix(0, 2, 2))
  res <- .extract_dif_threshold(d, c("x", "y"))
  expect_equal(unique(res$impact), 0.8)
  expect_true(all(abs(res$draws_mat) < 1e-12))
})

test_that("threshold DIF warns on uneven categories and stops on a missing group", {
  tau <- matrix(c(-1, 0.5, -0.5, 1), ncol = 2, byrow = TRUE)
  d <- make_threshold_draws(tau, impact = 0, dif_raw = matrix(0, 2, 2))
  d[["b_Intercept[i2g2,2]"]] <- NULL
  expect_warning(.extract_dif_threshold(d, c("x", "y")), "same response categories")
  d2 <- make_threshold_draws(tau, impact = 0, dif_raw = matrix(0, 2, 2))
  d2 <- d2[, !grepl("i2g2", names(d2))]
  expect_error(.extract_dif_threshold(d2, c("x", "y")), "no responses in one")
})

test_that("the sum-to-zero basis is orthonormal and orthogonal to ones", {
  for (k in c(2, 3, 9)) {
    b <- .stz_basis(k)
    expect_equal(dim(b), c(k, k - 1))
    expect_equal(crossprod(b), diag(k - 1))
    expect_equal(colSums(b), rep(0, k - 1))
  }
})

test_that("fixed DIF maps the contrasts to centred item DIF in item order", {
  n_draws <- 20
  truth <- c(0.2, -0.5, 0.3)              # sums to zero
  b <- .stz_basis(3)
  beta <- drop(crossprod(b, truth))       # truth = b %*% beta
  fe <- cbind("Intercept[1]" = 0, "Intercept[2]" = 1,
              difgroup = rep(0.7, n_draws),
              difc1 = beta[1], difc2 = beta[2])
  local_mocked_bindings(
    fixef = function(object, summary = TRUE, ...) fe,
    .package = "brms"
  )
  res <- .extract_dif_fixed(NULL, c("Item 2", "Item 1", "Item 3"),
                            c("difc1", "difc2"), b, "difgroup")
  expect_equal(colnames(res$draws_mat), c("Item 2", "Item 1", "Item 3"))
  expect_equal(unname(colMeans(res$draws_mat)), truth)
  expect_equal(unique(res$impact), 0.7)
  expect_error(.extract_dif_fixed(NULL, c("a", "b"), "difc9", .stz_basis(2),
                                  "difgroup"),
               "Could not find")
})

test_that("anchor items move DIF and impact per draw and keep their sum", {
  set.seed(1)
  n_draws <- 40
  # Uniform DIF: items A and B have DIF 0.6, C-E none, true impact 0.2.
  # Centred on all items the mean DIF (0.24) moves into the impact.
  truth <- c(A = 0.6, B = 0.6, C = 0, D = 0, E = 0)
  noise <- matrix(rnorm(n_draws * 5, sd = 0.05), n_draws)
  centred <- sweep(noise, 2, truth - mean(truth), "+")
  colnames(centred) <- names(truth)
  impact <- 0.2 + mean(truth) + rnorm(n_draws, sd = 0.05)
  res <- .apply_dif_anchor(centred, impact, names(truth), c("C", "D", "E"))
  # impact + DIF is unchanged in every draw
  expect_equal(res$draws_mat + res$impact, centred + impact)
  # anchor items average zero in every draw
  expect_equal(rowMeans(res$draws_mat[, c("C", "D", "E")]), rep(0, n_draws))
  est <- colMeans(res$draws_mat)
  expect_equal(unname(est[c("A", "B")]), c(0.6, 0.6), tolerance = 0.05)
  expect_equal(mean(res$impact), 0.2, tolerance = 0.05)
})

test_that("a single anchor item gets exact zeros and the flag Anchor fits", {
  m <- matrix(c(0.1, 0.3, -0.2, 0.15, 0.25, -0.1), ncol = 3, byrow = TRUE,
              dimnames = list(NULL, c("A", "B", "C")))
  res <- .apply_dif_anchor(m, c(0, 0), colnames(m), "B")
  expect_identical(unname(res$draws_mat[, "B"]), c(0, 0))
  expect_equal(res$impact, c(0.3, 0.25))
  s <- .summarise_dif_draws(res$draws_mat, prob = 0.95, rope = 0.5)
  expect_equal(s$sd[2], 0)
})

test_that("threshold-level anchors use each anchor item's mean threshold DIF", {
  tau <- matrix(c(-1, 0.5, -0.5, 1, 0, 1.5), ncol = 2, byrow = TRUE)
  dif_raw <- matrix(0, 3, 2)
  dif_raw[2, ] <- 0.9          # item b harder for the focal group
  d <- make_threshold_draws(tau, impact = 0.6, dif_raw = dif_raw)
  res <- .extract_dif_threshold(d, c("a", "b", "c"))
  anc <- .apply_dif_anchor(res$draws_mat, res$impact, res$labels$item,
                           c("a", "c"))
  est <- colMeans(anc$draws_mat)
  expect_equal(unname(est[res$labels$item == "b"]), c(-0.9, -0.9))
  expect_equal(unname(est[res$labels$item != "b"]), rep(0, 4))
  expect_equal(unique(anc$impact), 0.6)
})

test_that("spacing contrasts are anchor-free and signed focal minus reference", {
  tau <- matrix(c(-1, 0, 1, -0.5, 0.5, 1.5), ncol = 3, byrow = TRUE)
  dif_raw <- matrix(0, 2, 3)
  # Item 2: focal thresholds spread out, distance 1-2 grows by 0.4,
  # distance 2-3 grows by 0.2, plus a uniform shift that must cancel
  dif_raw[2, ] <- c(-0.2, 0.2, 0.4) + 0.7
  d <- make_threshold_draws(tau, impact = 0.5, dif_raw = dif_raw)
  res <- .extract_dif_threshold(d, c("x", "y"))
  expect_equal(res$spacing_labels$item, c("x", "x", "y", "y"))
  expect_equal(res$spacing_labels$thresholds, c("1-2", "2-3", "1-2", "2-3"))
  est <- unname(colMeans(res$spacing_draws))
  expect_equal(est, c(0, 0, 0.4, 0.2))
})

test_that("items with uneven categories give no spacing contrasts", {
  tau <- matrix(c(-1, 0, 1, -0.5, 0.5, 1.5), ncol = 3, byrow = TRUE)
  d <- make_threshold_draws(tau, impact = 0, dif_raw = matrix(0, 2, 3))
  d[["b_Intercept[i2g2,3]"]] <- NULL
  expect_warning(res <- .extract_dif_threshold(d, c("x", "y")),
                 "left out of the spacing")
  expect_equal(res$spacing_labels$item, c("x", "x"))
  expect_equal(res$spacing_labels$thresholds, c("1-2", "2-3"))
})

test_that("items with one threshold give no spacing contrasts", {
  tau <- matrix(c(-1, 0.5), ncol = 1)
  d <- make_threshold_draws(tau, impact = 0, dif_raw = matrix(0, 2, 1))
  res <- .extract_dif_threshold(d, c("x", "y"))
  expect_null(res$spacing_draws)
})

test_that("DIF summaries flag by interval and ROPE", {
  set.seed(2)
  m <- cbind(big = rnorm(400, 1.2, 0.1), small = rnorm(400, 0.2, 0.05),
             zero = rnorm(400, 0, 0.05), wide = rnorm(400, 0.3, 0.5))
  s <- .summarise_dif_draws(m, prob = 0.95, rope = 0.5)
  expect_equal(s$flag, c("DIF detected", "DIF likely", "Negligible",
                         "Inconclusive"))
  s0 <- .summarise_dif_draws(m, prob = 0.95, rope = 0)
  expect_true(all(is.na(s0$rope_pct)))
})

test_that("the Gini index matches its definition, by row too", {
  x <- c(0, 0, 0, 1)
  # sum_ab |x_a - x_b| / (2 k sum x)
  pair <- function(x) sum(abs(outer(x, x, "-"))) / (2 * length(x) * sum(x))
  expect_equal(.gini_index(x), pair(x))
  expect_true(is.na(.gini_index(c(0, 0, 0))))
  set.seed(2)
  m <- matrix(abs(rnorm(40)), 8)
  expect_equal(.gini_rows(m), apply(m, 1, .gini_index))
})

test_that("the Gini criterion picks a DIF-free item and counts picks per draw", {
  set.seed(3)
  n_draws <- 200
  truth <- c(A = 0.8, B = 0.8, C = 0, D = 0, E = 0, F = 0)
  d <- sweep(matrix(rnorm(n_draws * 6, sd = 0.05), n_draws), 2, truth, "+")
  colnames(d) <- names(truth)
  crit <- .gini_criterion_table(d)
  expect_equal(crit$item, names(truth))
  expect_true(crit$item[which.max(crit$gini)] %in% c("C", "D", "E", "F"))
  expect_equal(sum(crit$gini_pick_percentage), 100)
  expect_equal(sum(crit$gini_pick_percentage[1:2]), 0)
  # A common shift does not change the criterion
  expect_equal(.gini_criterion_table(d + 5)$gini, crit$gini)
  p <- .gini_criterion_plot(crit, anchor_item = "C", group_levels = c("r", "f"))
  expect_s3_class(p, "ggplot")
})

test_that("item mean draws average each item's thresholds", {
  m <- matrix(1:8, 2, dimnames = list(NULL, c("a_t1", "a_t2", "b_t1", "b_t2")))
  out <- .item_mean_draws(m, c("a", "a", "b", "b"), c("a", "b"))
  expect_equal(unname(out[, "a"]), c(2, 3))
  expect_equal(unname(out[, "b"]), c(6, 7))
})

# A brmsfit stand-in with what dif_statistic() reads before fitting.
fake_fit <- function(formula, family) {
  structure(list(formula = brms::bf(formula, family = family), family = family),
            class = "brmsfit")
}

test_that("uniform DIF uses item x group effects and the 2-item rule applies", {
  df <- expand.grid(id = 1:20, item = c("q1", "q2", "q3"))
  df$gender <- rep(c("F", "M"), length.out = nrow(df))
  df$response <- 1 + (seq_len(nrow(df)) %% 3)
  fit <- fake_fit(response | thres(gr = item) ~ 1 + (1 | id), brms::acat())
  expect_message(
    res <- dif_statistic(fit, gender, data = df, refit = FALSE),
    "not fitted"
  )
  f <- deparse(res$dif_formula$formula, width.cutoff = 500)
  expect_match(f, "difgroup + difc1 + difc2", fixed = TRUE)
  expect_false(grepl("difc3", f))
  expect_equal(res$anchor, "gini")
  expect_message(
    dif_statistic(fit, gender, data = df[df$item != "q3", ], refit = FALSE),
    "at least three items"
  )
  expect_equal(
    suppressMessages(dif_statistic(fit, gender, data = df,
                                   anchor_items = "q2", refit = FALSE))$anchor,
    "items"
  )
  expect_error(
    dif_statistic(fit, gender, data = df[!(df$item == "q2" & df$gender == "M"), ],
                  refit = FALSE),
    "no responses in one of the groups"
  )
})

test_that("dichotomous DIF has fixed item effects and adds the DIF effects", {
  df <- expand.grid(id = 1:10, item = c("a", "b", "c"))
  df$grp <- rep(c("x", "y"), length.out = nrow(df))
  df$response <- seq_len(nrow(df)) %% 2
  fit <- fake_fit(response ~ 1 + (1 | item) + (1 | id), brms::bernoulli())
  res <- suppressMessages(dif_statistic(fit, grp, data = df, refit = FALSE))
  f <- deparse(res$dif_formula$formula, width.cutoff = 500)
  expect_match(f, "1 + (1 | id) + item + difgroup + difc1 + difc2", fixed = TRUE)
  expect_equal(unname(stats::contrasts(res$dif_data$item)),
               unname(contr_sum_zero(3)))
  pr <- as.data.frame(res$dif_prior)
  expect_equal(pr$prior[match(c("item1", "item2"), pr$coef)],
               rep("normal(0, 5)", 2))
  # The baseline model is returned as it was given
  expect_identical(res$baseline_model, fit)
  # A prior on the item SD goes with the term, the others are kept
  fit$prior <- c(brms::set_prior("normal(0, 3)", class = "sd", group = "item"),
                 brms::set_prior("normal(0, 2)", class = "sd", group = "id"))
  pr <- as.data.frame(suppressMessages(
    dif_statistic(fit, grp, data = df, refit = FALSE))$dif_prior)
  expect_equal(pr$group[pr$class == "sd"], "id")
  # A model with fixed items is not changed
  fit2 <- fake_fit(response ~ 1 + item + (1 | id), brms::bernoulli())
  res2 <- suppressMessages(dif_statistic(fit2, grp, data = df, refit = FALSE))
  expect_match(deparse(res2$dif_formula$formula, width.cutoff = 500),
               "1 + item + (1 | id) + difgroup", fixed = TRUE)
  expect_false("item1" %in% res2$dif_prior$coef)
})

# A dif_statistic()-like result from synthetic draws, built with the same
# internal step that dif_statistic() uses after fitting.
make_dif_result <- function(draws, impact, labels, items, anchor = "gini",
                            anchor_items = NULL) {
  fin <- .dif_finish(draws, impact, labels, NULL, NULL, items, anchor,
                     anchor_items, prob = 0.95, rope = 0.5,
                     group_levels = c("ref", "foc"), dif_type = "uniform")
  c(fin, list(dif_model = NULL, dif_formula = NULL, baseline_model = NULL))
}

test_that("dif_reanchor() matches anchoring from the start, for any start", {
  set.seed(4)
  n_draws <- 200
  truth <- c(A = 0.8, B = 0.8, C = 0, D = 0.02, E = 0, F = 0)
  d <- sweep(matrix(rnorm(n_draws * 6, sd = 0.1), n_draws), 2, truth, "+")
  colnames(d) <- names(truth)
  imp <- 0.3 + rnorm(n_draws, sd = 0.1)
  labs <- data.frame(item = names(truth), stringsAsFactors = FALSE)
  direct <- make_dif_result(d, imp, labs, names(truth), "items", c("C", "E"))
  for (start in list(list("gini", NULL), list("mean", NULL),
                     list("items", "A"))) {
    res0 <- make_dif_result(d, imp, labs, names(truth), start[[1]], start[[2]])
    re <- dif_reanchor(res0, anchor_items = c("C", "E"))
    expect_equal(re$dif_draws, direct$dif_draws)
    expect_equal(re$impact_draws, direct$impact_draws)
    expect_equal(re$summary, direct$summary)
    expect_equal(re$anchor, "items")
    expect_equal(re$anchor_items, c("C", "E"))
  }
  # Back to Gini gives the original Gini result
  g0 <- make_dif_result(d, imp, labs, names(truth))
  g1 <- dif_reanchor(dif_reanchor(g0, anchor = "mean"), anchor = "gini")
  expect_equal(g1$summary, g0$summary)
  expect_equal(g1$anchor_items, g0$anchor_items)
  # impact + DIF is unchanged per draw
  expect_equal(re$dif_draws + re$impact_draws, d + imp)
  # prob and rope default to the original values and can be changed
  expect_equal(dif_reanchor(g0, prob = 0.9)$settings$prob, 0.9)
  expect_equal(dif_reanchor(g0)$settings$rope, 0.5)
  expect_s3_class(re$plot, "ggplot")
})

test_that("dif_reanchor() keeps the original anchor by default", {
  set.seed(6)
  d <- matrix(rnorm(400, sd = 0.1), 100,
              dimnames = list(NULL, c("a", "b", "c", "d")))
  d[, "a"] <- d[, "a"] + 1
  labs <- data.frame(item = colnames(d), stringsAsFactors = FALSE)
  imp <- rnorm(100)
  for (start in list(list("gini", NULL), list("mean", NULL),
                     list("items", c("c", "d")))) {
    res0 <- make_dif_result(d, imp, labs, colnames(d), start[[1]], start[[2]])
    re <- dif_reanchor(res0, prob = 0.9)
    expect_equal(re$anchor, res0$anchor)
    expect_equal(re$anchor_items, res0$anchor_items)
    expect_equal(re$dif_draws, res0$dif_draws)
    expect_equal(re$settings$prob, 0.9)
  }
})

test_that("the Gini anchor falls back to the mean when no item has a Gini value", {
  d <- matrix(0, 10, 3, dimnames = list(NULL, c("a", "b", "c")))
  labs <- data.frame(item = c("a", "b", "c"), stringsAsFactors = FALSE)
  expect_message(
    res <- make_dif_result(d, rep(0.5, 10), labs, c("a", "b", "c")),
    "could not be computed"
  )
  expect_equal(res$anchor, "mean")
  expect_null(res$anchor_plot)
  expect_false(anyNA(res$dif_draws))
  expect_false(anyNA(res$impact_draws))
})

test_that("dif_statistic() drops NA items and needs observed responses per group", {
  df <- expand.grid(id = 1:20, item = c("q1", "q2", "q3"),
                    stringsAsFactors = FALSE)
  df$gender <- rep(c("F", "M"), length.out = nrow(df))
  df$response <- 1 + (seq_len(nrow(df)) %% 3)
  fit <- fake_fit(response | thres(gr = item) ~ 1 + (1 | id), brms::acat())
  # NA item labels do not become an item
  df_na <- df
  df_na$item[1:4] <- NA
  res <- suppressMessages(dif_statistic(fit, gender, data = df_na,
                                        refit = FALSE))
  f <- deparse(res$dif_formula$formula, width.cutoff = 500)
  expect_match(f, "difgroup + difc1 + difc2", fixed = TRUE)
  expect_false(grepl("difc3", f))
  expect_false(anyNA(res$dif_data$item))
  # Rows present but responses missing in one group count as no responses
  df_miss <- df
  df_miss$response[df_miss$item == "q2" & df_miss$gender == "M"] <- NA
  expect_error(
    suppressMessages(dif_statistic(fit, gender, data = df_miss,
                                   refit = FALSE)),
    "no responses in one of the groups"
  )
  # One item: the error comes without the anchor fallback message
  expect_error(
    expect_no_message(
      dif_statistic(fit, gender, data = df[df$item == "q1", ], refit = FALSE)
    ),
    "at least two items"
  )
})

test_that("a group term in the baseline stops the uniform and dichotomous models", {
  df <- expand.grid(id = 1:20, item = c("q1", "q2", "q3"))
  df$gender <- rep(c("F", "M"), length.out = nrow(df))
  df$response <- 1 + (seq_len(nrow(df)) %% 3)
  fit_u <- fake_fit(response | thres(gr = item) ~ 1 + gender + (1 | id),
                    brms::acat())
  expect_error(dif_statistic(fit_u, gender, data = df, refit = FALSE),
               "already contains 'gender'")
  # Non-uniform DIF builds its own formula, so the baseline term is harmless
  expect_no_error(suppressMessages(
    dif_statistic(fit_u, gender, data = df, dif_type = "non-uniform",
                  refit = FALSE)
  ))
  df$response <- df$response %% 2
  fit_d <- fake_fit(response ~ 1 + (1 + gender | item) + (1 | id),
                    brms::bernoulli())
  expect_error(dif_statistic(fit_d, gender, data = df, refit = FALSE),
               "already contains 'gender'")
})

test_that("a class-level b prior gives a message and leaves the DIF priors", {
  df <- expand.grid(id = 1:20, item = c("q1", "q2", "q3"))
  df$gender <- rep(c("F", "M"), length.out = nrow(df))
  df$response <- 1 + (seq_len(nrow(df)) %% 3)
  fit <- fake_fit(response | thres(gr = item) ~ 1 + (1 | id), brms::acat())
  msgs <- testthat::capture_messages(
    res <- dif_statistic(fit, gender, data = df, refit = FALSE,
                         prior = brms::set_prior("normal(0, 0.3)",
                                                 class = "b"))
  )
  expect_true(any(grepl('class "b" does not apply', msgs)))
  pr <- as.data.frame(res$dif_prior)
  expect_equal(pr$prior[pr$coef == "difc1"], "normal(0, 1)")
  # A coefficient-specific prior wins, without the message
  msgs <- testthat::capture_messages(
    res <- dif_statistic(fit, gender, data = df, refit = FALSE,
                         prior = brms::set_prior("normal(0, 0.5)",
                                                 class = "b", coef = "difc1"))
  )
  expect_false(any(grepl('class "b"', msgs)))
  pr <- as.data.frame(res$dif_prior)
  expect_equal(pr$prior[pr$coef == "difc1"], "normal(0, 0.5)")
})

test_that("dif_reanchor() checks its input", {
  expect_error(dif_reanchor(list(a = 1)), "result of dif_statistic")
  set.seed(5)
  d <- matrix(rnorm(30), 10, dimnames = list(NULL, c("a", "b", "c")))
  labs <- data.frame(item = c("a", "b", "c"), stringsAsFactors = FALSE)
  res <- make_dif_result(d, rnorm(10), labs, c("a", "b", "c"))
  expect_error(dif_reanchor(res, anchor_items = "z"), "not found")
})

test_that("dif_reanchor() keeps threshold labels and the spacing", {
  tau <- matrix(c(-1, 0.5, -0.5, 1, 0, 1.5), ncol = 2, byrow = TRUE)
  dif_raw <- matrix(0, 3, 2)
  dif_raw[2, 1] <- 0.9
  info <- .extract_dif_threshold(make_threshold_draws(tau, 0.6, dif_raw),
                                 c("a", "b", "c"))
  fin <- .dif_finish(info$draws_mat, info$impact, info$labels,
                     info$spacing_draws, info$spacing_labels, c("a", "b", "c"),
                     "mean", NULL, 0.95, 0.5, c("r", "f"), "non-uniform")
  res <- c(fin, list(dif_model = NULL, dif_formula = NULL,
                     baseline_model = NULL))
  re <- dif_reanchor(res, anchor_items = c("a", "c"))
  expect_equal(re$summary$threshold, res$summary$threshold)
  expect_equal(re$spacing, res$spacing)
  expect_equal(unname(colMeans(re$dif_draws)[re$summary$item == "b"]),
               c(-0.9, 0))
})

test_that("refit = FALSE returns the data and priors to fit the model", {
  df <- expand.grid(id = 1:20, item = c("q1", "q2", "q3"))
  df$gender <- rep(c("F", "M"), length.out = nrow(df))
  df$response <- 1 + (seq_len(nrow(df)) %% 3)
  fit <- fake_fit(response | thres(gr = item) ~ 1 + (1 | id), brms::acat())
  fit$prior <- c(brms::set_prior("normal(0, 3)", class = "sd", group = "id"),
                 brms::set_prior("normal(0, 9)", class = "b", coef = "nothere"))
  res <- suppressMessages(dif_statistic(
    fit, gender, data = df, refit = FALSE,
    prior = brms::set_prior("normal(0, 0.5)", class = "b", coef = "difc1")
  ))
  expect_true(all(c("difgroup", "difc1", "difc2") %in% names(res$dif_data)))
  expect_equal(res$dif_data$difgroup, as.numeric(df$gender == "M"))
  # each item's focal-group contrasts reproduce the basis rows
  b <- .stz_basis(3)
  foc <- res$dif_data$difgroup == 1
  expect_equal(unname(as.matrix(res$dif_data[foc, c("difc1", "difc2")])),
               b[as.integer(df$item[foc]), ])
  pr <- as.data.frame(res$dif_prior)
  expect_equal(pr$prior[pr$coef == "difc1"], "normal(0, 0.5)")   # user wins
  expect_equal(pr$prior[pr$coef == "difc2"], "normal(0, 1)")
  expect_equal(pr$prior[pr$coef == "difgroup"], "normal(0, 2.08167)")
  expect_true(any(pr$class == "sd" & pr$group == "id"))         # baseline kept
  expect_false("nothere" %in% pr$coef)                           # invalid dropped
})

test_that("a continuous covariate is scaled to the step between two values", {
  set.seed(1)
  age <- sample(20:70, 40, replace = TRUE)
  d <- expand.grid(id = 1:40, item = c("a", "b", "c"),
                   stringsAsFactors = FALSE)
  d$response <- rbinom(120, 1, 0.5)
  d$age <- age[d$id]
  fit <- fake_fit(response ~ 1 + (1 | item) + (1 | id), brms::bernoulli())
  expect_message(
    res <- dif_statistic(fit, covariate_var = age, data = d,
                         covariate_values = c(25, 65), refit = FALSE),
    "not fitted"
  )
  expect_equal(res$dif_data$difvalue, (d$age - mean(age)) / 40)
  b <- .stz_basis(3)
  expect_equal(res$dif_data$difc2,
               res$dif_data$difvalue * b[match(d$item, c("a", "b", "c")), 2])
  expect_true(all(c("difvalue", "difc1", "difc2") %in% res$dif_prior$coef))
  # Default values: 10th and 90th percentiles over persons, not rows
  cv <- .dif_covariate(d$age, d$id, d$item, rep(TRUE, 120), "age")
  expect_equal(cv$values, unname(quantile(age, c(0.1, 0.9))))
  expect_equal(cv$mean, mean(age))
})

test_that("a 0/1 covariate gives the group model apart from centring", {
  d <- expand.grid(id = 1:10, item = c("a", "b", "c"),
                   stringsAsFactors = FALSE)
  d$response <- rep(0:1, 15)
  d$g <- as.numeric(d$id > 6)
  fit <- fake_fit(response ~ 1 + (1 | item) + (1 | id), brms::bernoulli())
  r1 <- suppressMessages(dif_statistic(fit, group_var = g, data = d,
                                       refit = FALSE))
  r2 <- suppressMessages(dif_statistic(fit, covariate_var = g, data = d,
                                       covariate_values = c(0, 1),
                                       refit = FALSE))
  expect_equal(r2$dif_data$difvalue, r1$dif_data$difgroup - 0.4)
  expect_equal(r2$dif_prior$prior, r1$dif_prior$prior)
})

test_that("covariate_var checks its input", {
  d <- expand.grid(id = 1:20, item = c("a", "b", "c"),
                   stringsAsFactors = FALSE)
  d$response <- rep(0:1, 30)
  d$age <- 20 + d$id
  d$sex <- ifelse(d$id > 10, "m", "f")
  fit <- fake_fit(response ~ 1 + (1 | item) + (1 | id), brms::bernoulli())
  run <- function(...) dif_statistic(fit, ..., refit = FALSE)
  expect_error(run(data = d), "either 'group_var' or 'covariate_var'")
  expect_error(run(group_var = sex, covariate_var = age, data = d), "either")
  expect_error(run(group_var = age, data = d), "use 'covariate_var'")
  expect_error(run(group_var = sex, data = d, covariate_values = 1:2),
               "needs 'covariate_var'")
  expect_error(run(covariate_var = sex, data = d), "must be numeric")
  expect_error(run(covariate_var = age, data = d, covariate_values = c(40, 25)),
               "lower one first")
  expect_warning(suppressMessages(
    run(covariate_var = age, data = d, covariate_values = c(10, 30))),
    "extrapolated")
  d2 <- d; d2$age[1] <- 50
  expect_error(run(covariate_var = age, data = d2), "one value per person")
  d3 <- d; d3$age <- 30
  expect_error(run(covariate_var = age, data = d3), "does not vary")
  d4 <- d; d4$age[d4$id == 3] <- NA
  expect_message(r <- run(covariate_var = age, data = d4),
                 "1 of 20 persons have no value")
  expect_equal(nrow(r$dif_data), 57)
  d5 <- d; d5$response[d5$item == "b" & d5$id > 1] <- NA
  expect_error(run(covariate_var = age, data = d5), "Item\\(s\\) b")
  fit_o <- fake_fit(response | thres(gr = item) ~ 1 + (1 | id), brms::acat())
  expect_error(dif_statistic(fit_o, covariate_var = age, data = d,
                             dif_type = "non-uniform"), "uniform")
})

test_that("refit = FALSE returns the covariate values that are compared", {
  d <- expand.grid(id = 1:20, item = c("a", "b", "c"),
                   stringsAsFactors = FALSE)
  d$response <- rep(0:1, 30)
  d$age <- 20 + d$id
  d$sex <- ifelse(d$id > 10, "m", "f")
  fit <- fake_fit(response ~ 1 + (1 | item) + (1 | id), brms::bernoulli())
  res <- suppressMessages(dif_statistic(fit, covariate_var = age, data = d,
                                        refit = FALSE))
  cv <- res$settings$covariate
  expect_equal(cv$name, "age")
  expect_equal(cv$mean, 30.5)
  expect_equal(cv$values, unname(quantile(21:40, c(0.1, 0.9))))
  expect_equal(res$dif_data$difvalue, (d$age - cv$mean) / diff(cv$values))
  res <- suppressMessages(dif_statistic(fit, group_var = sex, data = d,
                                        refit = FALSE))
  expect_null(res$settings)
})

test_that("rows without a person ID are left out of the covariate analysis", {
  d <- expand.grid(id = 1:20, item = c("a", "b", "c"),
                   stringsAsFactors = FALSE)
  d$response <- rep(0:1, 30)
  d$age <- 20 + d$id
  extra <- data.frame(id = NA, item = c("a", "b"), response = 1,
                      age = c(30, 90))
  fit <- fake_fit(response ~ 1 + (1 | item) + (1 | id), brms::bernoulli())
  run <- function(data) dif_statistic(fit, covariate_var = age, data = data,
                                      refit = FALSE)
  expect_message(r <- run(rbind(d, extra)), "2 rows without a person ID")
  ref <- suppressMessages(run(d))
  expect_equal(r$dif_data$difvalue, ref$dif_data$difvalue)
  expect_equal(r$settings$covariate, ref$settings$covariate)
})

test_that("the two comparison values get different labels", {
  lab <- function(values) {
    v <- seq(values[1], values[2], length.out = 10)
    .dif_covariate(rep(v, 2), rep(1:10, 2), rep(c("a", "b"), each = 10),
                   rep(TRUE, 20), "ph", values)$labels
  }
  expect_equal(lab(c(25, 65)), c("ph 25", "ph 65"))
  expect_equal(lab(c(3.121, 3.124)), c("ph 3.121", "ph 3.124"))
  expect_equal(lab(c(2015.1, 2015.4)), c("ph 2015.1", "ph 2015.4"))
})

test_that("a baseline without an intercept gets one, and the item priors", {
  d <- expand.grid(id = 1:20, item = c("a", "b", "c"),
                   stringsAsFactors = FALSE)
  d$g <- rep(c("r", "f"), length.out = 20)[d$id]
  d$cond <- rep(c("u", "v"), each = 10)[d$id]
  set.seed(1)
  d$y <- rbinom(60, 1, 0.5)
  build <- function(f, prior = NULL) {
    m <- suppressMessages(brms::brm(stats::as.formula(f), data = d,
                                    family = brms::bernoulli(), prior = prior,
                                    empty = TRUE))
    r <- suppressMessages(dif_statistic(m, group_var = g, data = d,
                                        refit = FALSE))
    p <- as.data.frame(brms::default_prior(r$dif_formula, data = r$dif_data,
                                           family = brms::bernoulli()))
    list(rhs = paste(deparse(r$dif_formula$formula[[3]], width.cutoff = 500),
                     collapse = ""),
         coef = p$coef[p$class == "b" & p$coef != ""],
         prior = as.data.frame(r$dif_prior))
  }
  has_item_priors <- function(b) {
    pr <- b$prior$prior[match(c("item1", "item2"), b$prior$coef)]
    expect_equal(pr, rep("normal(0, 5)", 2))
    expect_setequal(grep("^item", b$coef, value = TRUE), c("item1", "item2"))
  }
  b <- build("y ~ 0 + (1 | item) + (1 | id)")
  expect_match(b$rhs, "^1 \\+ \\(1 \\| id\\) \\+ item")
  has_item_priors(b)
  b <- build("y ~ (1 | item) + (1 | id) - 1")
  has_item_priors(b)
  # brms already codes the items as contrasts with its Intercept syntax
  b <- build("y ~ 0 + Intercept + (1 | item) + (1 | id)",
             brms::set_prior("normal(0, 3)", class = "b", coef = "Intercept"))
  has_item_priors(b)
  expect_equal(b$prior$prior[b$prior$coef == "Intercept"], "normal(0, 3)")
  # Another factor already takes the place of the intercept: unchanged
  b <- build("y ~ 0 + cond + (1 | item) + (1 | id)")
  has_item_priors(b)
  expect_match(b$rhs, "^0 \\+ cond")
})
