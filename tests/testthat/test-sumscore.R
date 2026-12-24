# Tests for plot_sumscore(). Models are shells without draws, or the internal
# helpers are used directly. No sampling.

test_that("scores are summed per person, for sums and counts", {
  id <- c("b", "a", "b", "a")
  y <- rbind(c(0, 2, 3, 0), c(1, 1, 0, 2))
  s <- .sumscore_persons(y, id, "sum")
  expect_equal(unname(s[, c("a", "b")]), rbind(c(2, 3), c(3, 1)))
  n <- .sumscore_persons(y, id, "count")
  expect_equal(unname(n[, c("a", "b")]), rbind(c(1, 1), c(2, 1)))
})

test_that("the table covers all possible scores and flags those outside", {
  yrep <- matrix(rep(c(0L, 1L, 1L, 2L), 20), nrow = 20, byrow = TRUE)
  d <- .sumscore_table(c(0L, 0L, 0L, 2L), yrep, max_score = 4L, prob = 0.95)
  expect_equal(d$score, 0:4)
  expect_equal(d$observed, c(3, 0, 1, 0, 0))
  expect_equal(d$predicted, c(1, 2, 1, 0, 0))
  expect_equal(d$outside, c(TRUE, TRUE, FALSE, FALSE, FALSE))
})

test_that("counts and intervals agree with bayesplot's discrete rootogram", {
  skip_if_not_installed("bayesplot", "1.12.0")
  set.seed(1)
  y <- rbinom(150, 12, 0.3)
  yrep <- matrix(rbinom(150 * 200, 12, 0.35), nrow = 200)
  d <- .sumscore_table(y, yrep, max_score = 12L, prob = 0.9)
  b <- bayesplot::ppc_rootogram(y, yrep, style = "discrete", prob = 0.9)$data
  m <- d[d$score %in% b$xpos, ]
  expect_equal(m$observed, b$obs)
  expect_equal(m$predicted, unname(b$pred_median))
  expect_equal(m$lower, unname(b$lower))
  expect_equal(m$upper, unname(b$upper))
  # Scores above bayesplot's range are empty in data and predictions
  expect_true(all(d$upper[!d$score %in% b$xpos] == 0))
})

test_that("responses are scored from 0 as brms codes them", {
  expect_equal(.sumscore_response(1:4, "acat"), 0:3)
  expect_equal(.sumscore_response(factor(c("lo", "hi"), c("lo", "hi"),
                                         ordered = TRUE), "acat"), 0:1)
  expect_equal(.sumscore_response(0:3, "hurdle_acat"), 0:3)
  expect_equal(.sumscore_response(c(0, 1), "bernoulli"), 0:1)
  expect_equal(.sumscore_response(c(1, 1), "bernoulli"), c(1L, 1L))
  expect_equal(.sumscore_response(c(FALSE, TRUE), "bernoulli"), 0:1)
  expect_equal(.sumscore_response(c("no", "yes"), "bernoulli"), 0:1)
})

test_that("incomplete persons are left out and repeated items stop", {
  id <- c("a", "a", "b", "c", "c")
  item <- c("i1", "i2", "i1", "i1", "i2")
  expect_message(k <- .sumscore_complete(id, item, 2L, "id"),
                 "1 of 3 persons")
  expect_equal(k, c(TRUE, TRUE, FALSE, TRUE, TRUE))
  expect_no_message(.sumscore_complete(id[-3], item[-3], 2L, "id"))
  expect_error(.sumscore_complete(id[3], item[3], 2L, "id"), "No person")
  expect_error(.sumscore_complete(c("a", "a"), c("i1", "i1"), 1L, "id"),
               "several responses to the same item")
})

test_that("unsupported models and arguments stop", {
  d <- expand.grid(id = 1:4, item = c("i1", "i2"), stringsAsFactors = FALSE)
  d$y <- rep(1:2, 4)
  shell <- function(f, family) suppressMessages(
    brms::brm(f, data = d, family = family, empty = TRUE))
  expect_error(plot_sumscore(list()), "brmsfit")
  expect_error(plot_sumscore(shell(y ~ 1 + (1 | id), brms::cumulative())),
               "supports family")
  m <- shell(y | thres(gr = item) ~ 1 + (1 | id), brms::acat())
  expect_error(plot_sumscore(m, prob = 1), "'prob'")
  expect_error(plot_sumscore(m, ndraws_use = 0), "'ndraws_use'")
  expect_error(plot_sumscore(m, person_var = pp), "'pp' not found")
  expect_error(plot_sumscore(shell(y | thres(gr = item) ~ 1 + id,
                                   brms::acat())), "no random effect")
})

test_that("the plot shows every score and names the score used", {
  d <- .sumscore_table(c(0L, 1L, 2L), matrix(c(0L, 1L, 2L), 5, 3, byrow = TRUE),
                       max_score = 3L, prob = 0.95)
  p <- .sumscore_plot(d, "sum", 0.95)
  expect_equal(nrow(ggplot2::layer_data(p, 1)), 4L)
  expect_equal(p$labels$x, "Sum score")
  expect_match(.sumscore_plot(d, "count", 0.95)$labels$x, "Number of items")
})

# A model shell with mocked draws. posterior_predict() returns `yrep` for
# the rows of `newdata` and keeps the data it was given in `seen`.
sumscore_mock <- function(formula, family, data, n_thres, yrep,
                          env = parent.frame()) {
  m <- suppressMessages(brms::brm(formula, data = data, family = family,
                                  empty = TRUE))
  items <- unique(data$item)
  nm <- if (n_thres == 0L) {
    c("b_Intercept", sprintf("r_item[%s,Intercept]", items))
  } else {
    sprintf("b_Intercept[%s,%d]", rep(items, each = n_thres),
            seq_len(n_thres))
  }
  draws <- as.data.frame(matrix(0, 20, length(nm), dimnames = list(NULL, nm)),
                         check.names = FALSE)
  seen <- new.env()
  testthat::local_mocked_bindings(
    as_draws_df = function(x, ...) draws,
    ndraws = function(x) 20L,
    posterior_predict = function(object, newdata, ndraws, ...) {
      seen$newdata <- newdata
      seen$args <- list(...)
      matrix(yrep(newdata), ndraws, nrow(newdata), byrow = TRUE)
    },
    .package = "brms", .env = env
  )
  list(model = m, seen = seen)
}

test_that("person x testlet effects are also drawn for new persons", {
  d <- expand.grid(id = 1:6, item = c("i1", "i2", "i3", "i4"),
                   stringsAsFactors = FALSE)
  d$testlet <- ifelse(d$item %in% c("i1", "i2"), "t1", "t2")
  d$y <- rep(1:3, 8)
  for (f in c("(1 | id) + (1 | id:testlet)", "(1 | id) + (1 | testlet:id)",
              "(1 | id/testlet)")) {
    mk <- sumscore_mock(
      stats::as.formula(paste("y | thres(gr = item) ~ 1 +", f)),
      brms::acat(), d, 2L, function(nd) rep(1L, nrow(nd))
    )
    plot_sumscore(mk$model)
    # The combined column still has the observed labels here. brms has to
    # rebuild it: new levels get an index above those of the observed ones
    # (6 persons, 12 person x testlet combinations).
    sd <- brms::standata(mk$model, newdata = mk$seen$newdata,
                         allow_new_levels = TRUE, internal = TRUE)
    J <- lapply(c("J_1", "J_2"), function(j) as.vector(sd[[j]]))
    n_new <- vapply(J, function(j) length(unique(j)), integer(1))
    expect_setequal(n_new, c(6L, 12L))
    expect_true(all(J[[which(n_new == 6L)]] > 6))
    expect_true(all(J[[which(n_new == 12L)]] > 12))
  }
})

test_that("predictions are scored from 0 for each family", {
  d <- expand.grid(id = 1:4, item = c("i1", "i2"), stringsAsFactors = FALSE)
  # acat: brms predicts categories 1..3. Observed scores: 0, 0, 2, 4.
  d$y <- c(1, 1, 2, 3, 1, 1, 2, 3)
  mk <- sumscore_mock(y | thres(gr = item) ~ 1 + (1 | id), brms::acat(), d,
                      2L, function(nd) nd$y)
  r <- plot_sumscore(mk$model, output = "data")
  expect_equal(r$score, 0:4)
  expect_equal(r$observed, c(2, 0, 1, 0, 1))
  expect_equal(r$predicted, r$observed)
  expect_true(mk$seen$args$allow_new_levels)
  expect_equal(mk$seen$args$sample_new_levels, "gaussian")
  n <- plot_sumscore(mk$model, score = "count", output = "data")
  expect_equal(n$observed, c(2, 0, 2))
  expect_equal(n$predicted, n$observed)

  # bernoulli: 0/1 is kept
  d$y <- c(0, 0, 1, 1, 0, 1, 1, 1)
  mk <- sumscore_mock(y ~ 1 + (1 | item) + (1 | id), brms::bernoulli(), d,
                      0L, function(nd) nd$y)
  r <- plot_sumscore(mk$model, output = "data")
  expect_equal(r$observed, c(1, 1, 2))
  expect_equal(r$predicted, r$observed)
})

test_that("the hurdle adds one to each item's highest score", {
  d <- expand.grid(id = 1:4, item = c("i1", "i2"), stringsAsFactors = FALSE)
  d$y <- c(0, 1, 2, 3, 0, 1, 2, 3)
  m <- suppressMessages(brms::brm(
    brms::bf(y | thres(gr = item) ~ 1 + (1 | id), hu ~ 1 + (1 | id)),
    data = d, family = hurdle_acat(), stanvars = hurdle_acat_stanvars(),
    empty = TRUE
  ))
  nm <- sprintf("b_Intercept[%s,%d]", rep(c("i1", "i2"), each = 2), 1:2)
  draws <- as.data.frame(matrix(0, 20, 4, dimnames = list(NULL, nm)),
                         check.names = FALSE)
  local_mocked_bindings(
    as_draws_df = function(x, ...) draws,
    ndraws = function(x) 20L,
    posterior_predict = function(object, newdata, ndraws, ...) {
      matrix(newdata$y, ndraws, nrow(newdata), byrow = TRUE)
    },
    .package = "brms"
  )
  r <- plot_sumscore(m, output = "data")
  expect_equal(r$score, 0:6)
  expect_equal(r$observed, c(1, 0, 1, 0, 1, 0, 1))
  expect_equal(r$predicted, r$observed)
})
