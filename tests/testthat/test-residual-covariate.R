# Tests for R/residual_covariate_plot.R. No brms fits.

test_that("the smoother reproduces a line and matches a weighted lm", {
  set.seed(1)
  x <- c(sample(20:70, 80, replace = TRUE), 25, 25)
  grid <- .covariate_grid(x)
  s <- .smoother_matrix(x, grid, 0.6)
  expect_equal(rowSums(s), rep(1, 40))
  expect_equal(drop(s %*% (2 + 0.3 * x)), 2 + 0.3 * grid)
  y <- rnorm(82)
  g <- grid[13]
  d <- abs(x - g)
  h <- sort(d)[ceiling(0.6 * 82)] * (1 + 1e-6)
  w <- pmax(0, 1 - (d / h)^3)^3
  ref <- predict(lm(y ~ x, weights = w), data.frame(x = g))
  expect_equal(drop(s %*% y)[13], unname(ref))
})

test_that("the smoother handles windows without variation", {
  x <- c(rep(1, 9), 5)
  s <- .smoother_matrix(x, c(1, 5), 0.5)
  expect_true(all(is.finite(s)))
  expect_equal(s[1, ], c(rep(1 / 9, 9), 0))
})

test_that("category probabilities average the draws, with weights", {
  ep <- array(c(0.2, 0.4, 0.5, 0.5, 0.8, 0.6, 0.5, 0.5), dim = c(2, 2, 2))
  expect_equal(.category_probs(ep), cbind(c(0.3, 0.5), c(0.7, 0.5)))
  w <- cbind(c(1, 0), c(0.5, 0.5))
  expect_equal(.category_probs(ep, w), cbind(c(0.2, 0.5), c(0.8, 0.5)))
  expect_equal(.category_probs(ep[, , 2], w), cbind(c(0.2, 0.5), c(0.8, 0.5)))
})

test_that("a trend in one item shows in that item only", {
  set.seed(2)
  n <- 800
  x <- rep(runif(n, 20, 70), 2)
  item <- rep(c("a", "b"), each = n)
  P <- matrix(1 / 3, 2 * n, 3)
  shift <- ifelse(item == "b", (x - 45) / 100, 0)
  Q <- P + cbind(-shift, 0, shift)
  u <- runif(2 * n)
  y <- (u > Q[, 1]) + (u > Q[, 1] + Q[, 2])
  d <- .residual_curves(P, y, item, x, c("a", "b"), .covariate_grid(x[1:n]),
                        0.6, 0.95, 500L)
  expect_equal(nrow(d), 80)
  ch <- tapply(d$residual, d$item, function(r) r[40] - r[1])
  expect_equal(unname(ch["b"]), 0.96, tolerance = 0.25)
  expect_lt(abs(ch["a"]), 0.3)
  expect_gt(mean(d$outside[d$item == "b"]), 0.6)
  # The band is centred near 0
  expect_lt(max(abs(d$lower + d$upper) / 2), 0.03)
})

test_that("covariate values are matched by person", {
  d <- data.frame(id = c("p2", "p1", "p2", "p9"), age = c(40, 30, 40, 99))
  expect_equal(.person_covariate(d, "id", "age", c("p1", "p2")),
               c(p1 = 30, p2 = 40))
  expect_message(x <- .person_covariate(d, "id", "age", c("p1", "p2", "p3")),
                 "1 of 3 persons")
  expect_true(is.na(x[["p3"]]))
  expect_error(.person_covariate(d, "id", "size", "p1"), "'size' not found")
  expect_error(.person_covariate(d, "id", "size", "p1", TRUE), "in 'data'")
  expect_error(.person_covariate(d, "id", "age", "zz"), "No person")
  expect_error(.person_covariate(d, "id", "age", "p1"), "does not vary")
  d$age[3] <- 41
  expect_error(.person_covariate(d, "id", "age", c("p1", "p2")),
               "one value per person")
})

test_that("an item's curve stops at the limits of its own data", {
  set.seed(3)
  x <- c(runif(300, 20, 80), runif(150, 20, 40))
  item <- rep(c("a", "b"), c(300, 150))
  P <- matrix(0.5, 450, 2)
  y <- rbinom(450, 1, 0.5)
  grid <- .covariate_grid(x[1:300])
  d <- .residual_curves(P, y, item, x, c("a", "b"), grid, 0.6, 0.95, 200L)
  expect_equal(nrow(d), 80)
  b <- d[d$item == "b", ]
  inside <- b$x >= min(x[item == "b"]) & b$x <= max(x[item == "b"])
  expect_true(any(!inside))
  for (v in c("residual", "lower", "upper", "outside")) {
    expect_equal(is.na(b[[v]]), !inside)
  }
  expect_true(all(abs(b$residual[inside]) < 1))
  expect_false(anyNA(d[d$item == "a", ]))
  # The plot leaves the missing part out without a warning
  names(d)[2] <- "age"
  p <- .residual_covariate_plot(d, "item", "age", NULL, 0.6, 0.95, 200, TRUE)
  expect_no_warning(l <- ggplot2::layer_data(p, 3))
  expect_equal(nrow(l), 40 + sum(inside))
})

test_that("an item answered only outside the grid gets no curve", {
  x <- c(1:100, 99.5, 100)
  item <- rep(c("a", "b"), c(100, 2))
  expect_message(
    d <- .residual_curves(matrix(0.5, 102, 2), rep(0:1, 51), item, x,
                          c("a", "b"), .covariate_grid(1:100), 0.6, 0.95, 50L),
    "No curve for item 'b'"
  )
  expect_true(all(is.na(d$residual[d$item == "b"])))
})

# A model shell whose predictions are the probabilities in `p` in all draws.
residual_mock <- function(env = parent.frame(), n = 120L, S = 200L) {
  set.seed(4)
  age <- round(runif(n, 20, 70), 1)
  d <- expand.grid(id = seq_len(n), item = c("a", "b"),
                   stringsAsFactors = FALSE)
  d$age <- age[d$id]
  p <- rep(0.5, 2 * n)
  # Item b is easier for older persons than the model says
  d$y <- as.integer(runif(2 * n) < p + (d$item == "b") * (d$age - 45) / 60)
  m <- suppressMessages(brms::brm(y ~ 1 + (1 | item) + (1 | id), data = d,
                                  family = brms::bernoulli(), empty = TRUE))
  # Autocorrelated draws of the log likelihood, S / 2 per chain
  ll <- vapply(seq_along(p), function(i) {
    log(0.5) + 0.2 * as.numeric(stats::arima.sim(list(ar = 0.9), S))
  }, numeric(S))
  testthat::local_mocked_bindings(
    ndraws = function(x) S,
    nchains = function(x) 2L,
    posterior_epred = function(object, draw_ids = NULL, ...) {
      matrix(p, length(draw_ids), length(p), byrow = TRUE)
    },
    log_lik = function(object, draw_ids = NULL, ...) ll[draw_ids, ],
    .package = "brms", .env = env
  )
  list(model = m, data = d, ll = ll)
}

test_that("plot_residual_covariate() runs from a model to data and plot", {
  mk <- residual_mock()
  set.seed(5)
  d <- plot_residual_covariate(mk$model, age, data = mk$data, loo = FALSE,
                               B = 200, output = "data")
  expect_named(d, c("item", "age", "residual", "lower", "upper", "outside"))
  expect_equal(as.vector(table(d$item)), c(40, 40))
  ch <- tapply(d$residual, d$item, function(r) r[40] - r[1])
  expect_gt(ch["b"], 0.4)
  expect_lt(abs(ch["a"]), 0.4)
  one <- plot_residual_covariate(mk$model, age, data = mk$data, loo = FALSE,
                                 items = "b", B = 50, output = "data")
  expect_equal(nrow(one), 40)
  p <- plot_residual_covariate(mk$model, age, data = mk$data, loo = FALSE,
                               B = 50)
  expect_s3_class(p, "ggplot")
  expect_error(plot_residual_covariate(mk$model, age), "in 'data'")
})

test_that("LOO weights use the relative ESS only when all draws are used", {
  skip_if_not_installed("loo")
  mk <- residual_mock()
  weights_fun <- .calib_loo_weights
  seen <- NULL
  local_mocked_bindings(.calib_loo_weights = function(log_lik, ..., r_eff = NA) {
    seen <<- r_eff
    weights_fun(log_lik, ..., r_eff = r_eff)
  })
  run <- function(...) suppressMessages(
    plot_residual_covariate(mk$model, age, data = mk$data, B = 20,
                            output = "data", ...))
  expect_false(anyNA(run()$residual))
  ref <- suppressWarnings(loo::relative_eff(exp(mk$ll),
                                            chain_id = rep(1:2, each = 100)))
  expect_equal(as.numeric(seen), as.numeric(ref))
  expect_lt(median(seen), 0.5)
  run(ndraws_use = 150)
  expect_true(is.na(seen))
})
