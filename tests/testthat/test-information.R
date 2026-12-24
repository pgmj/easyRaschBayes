# Tests for plot_information(). Draws are mocked, no sampling.

info_model <- function(n_cat = 3L, env = parent.frame()) {
  d <- expand.grid(id = paste0("p", 1:6), item = c("i1", "i2", "i3"),
                   stringsAsFactors = FALSE)
  d$y <- rep(seq_len(n_cat), length.out = nrow(d))
  m <- suppressMessages(brms::brm(
    y | thres(gr = item) ~ 1 + (1 | id), data = d, family = brms::acat(),
    empty = TRUE))
  set.seed(1)
  tau <- expand.grid(k = seq_len(n_cat - 1L), item = c("i1", "i2", "i3"))
  dr <- as.data.frame(lapply(seq_len(nrow(tau)), function(j)
    rnorm(1000, j / 3 - 0.5, 0.2)))
  names(dr) <- paste0("b_Intercept[", tau$item, ",", tau$k, "]")
  dr$sd_id__Intercept <- abs(rnorm(1000, 1.2, 0.1))
  re <- array(seq(-1, 1, length.out = 6), c(6, 4, 1),
              list(unique(d$id), c("Estimate", "Est.Error", "Q2.5", "Q97.5"),
                   "Intercept"))
  testthat::local_mocked_bindings(
    as_draws_df = function(x, ...) posterior::as_draws_df(dr),
    ranef = function(object, ...) list(id = re),
    .package = "brms", .env = env)
  m
}

test_that("item information agrees with the single-draw formulas", {
  set.seed(1)
  tau <- matrix(rnorm(15), 5)
  for (th in c(-30, -2, 0, 1.3, 30)) {
    expect_equal(.item_info_draws(tau, th),
                 apply(tau, 1, function(x) .pcm_item_info(th, x)))
    p <- plogis(th - tau[, 1])
    expect_equal(.item_info_draws(tau[, 1, drop = FALSE], th), p * (1 - p))
  }
})

test_that("SEM and reliability follow from the information", {
  m <- info_model()
  i <- plot_information(m, output = "data")
  s <- plot_information(m, statistic = "sem", output = "data")
  expect_named(i, c("theta", "estimate", "lower", "upper"))
  expect_equal(range(i$theta), c(-4, 4))
  expect_true(all(i$lower < i$estimate & i$estimate < i$upper))
  # 1000 draws: the quantiles interpolate, so equal up to a small error
  expect_equal(s$estimate, 1 / sqrt(i$estimate), tolerance = 1e-3)
  expect_equal(s$lower, 1 / sqrt(i$upper), tolerance = 1e-3)
  tau <- list(a = matrix(c(0, 0), 2))
  r <- .information_curve(tau, 0, "reliability", 0.95, sigma = c(2, 2))
  expect_equal(r$estimate, 4 / (4 + 1 / 0.25))
})

test_that("center moves the scale, and items keep the scale of all items", {
  m <- info_model()
  raw <- plot_information(m, center = FALSE, xlim = c(-2, 2), output = "data")
  shift <- mean(vapply(.model_tau_draws(m, "item"), mean, numeric(1)))
  cen <- plot_information(m, xlim = c(-2, 2) - shift, output = "data")
  expect_equal(cen$estimate, raw$estimate)
  one <- plot_information(m, items = "i1", output = "data")
  tau <- .model_tau_draws(m, "item")$i1 - shift
  expect_equal(one$estimate[81], median(.item_info_draws(tau, 0)))
})

test_that("ndraws_use uses no random numbers", {
  m <- info_model()
  set.seed(5)
  s <- .Random.seed
  a <- plot_information(m, ndraws_use = 100, output = "data")
  expect_identical(.Random.seed, s)
  expect_equal(a, plot_information(m, ndraws_use = 100, output = "data"))
})

test_that("the plot builds for every statistic", {
  m <- info_model()
  for (st in c("information", "sem", "reliability")) {
    p <- plot_information(m, statistic = st)
    expect_s3_class(p, "ggplot")
    expect_no_warning(ggplot2::ggplot_build(p))
  }
  expect_match(plot_information(m, items = "i1")$labels$caption, "1 of the 3")
  no_persons <- plot_information(m, show_persons = FALSE)
  expect_length(no_persons$layers, 2L)
  expect_no_match(no_persons$labels$caption, "Grey")
})

test_that("unsupported models and arguments stop", {
  m <- info_model()
  expect_error(plot_information(m, items = "zz"), "Not found: zz")
  expect_error(plot_information(m, xlim = c(1, -1)), "increasing")
  expect_error(plot_information(m, prob = 95), "between 0 and 1")
  expect_error(plot_information(1), "brmsfit")
  other <- function(fam, data = m$data) suppressMessages(brms::brm(
    y | thres(gr = item) ~ 1 + (1 | id), data = data, family = fam,
    empty = TRUE))
  expect_error(plot_information(other(brms::acat("cloglog"))), "'cloglog' link")
  expect_error(plot_information(other(brms::cumulative())), "cumulative family")
  expect_error(plot_information(other(brms::acat(), rbind(m$data, m$data))),
               "one response per")
})

test_that("item information keeps its precision far from the thresholds", {
  tau <- list(a = matrix(c(-1, 0, 1), 50, 3, byrow = TRUE),
              b = matrix(c(-0.5, 0.5, 1.5), 50, 3, byrow = TRUE))
  s <- .information_curve(tau, c(-45, -38, -36, 36, 38, 45), "sem", 0.95)
  expect_true(all(is.finite(as.matrix(s))))
  # Far out only the outermost threshold counts: information exp(-distance)
  i <- .item_info_draws(tau$a, c(41))
  expect_equal(i / exp(-40), rep(1, 50), tolerance = 1e-6)
})

test_that("the plot builds when xlim has no whole number", {
  m <- info_model()
  for (x in list(c(0.2, 0.8), c(0.8, 1.2), c(-0.01, 0.01))) {
    p <- plot_information(m, xlim = x)
    expect_no_warning(b <- ggplot2::ggplot_build(p))
    br <- b$layout$panel_params[[1]]$x$breaks
    expect_gte(sum(!is.na(br)), 2L)
  }
  expect_equal(.logit_breaks(c(-2.5, 1)), -2:1)
})

test_that("the person distribution is scaled to its peak, or left out", {
  m <- info_model()   # persons from -1 to 1
  area <- function(p) max(ggplot2::layer_data(p, 1L)$y)
  full <- plot_information(m, center = FALSE, xlim = c(-4, 4))
  tail <- plot_information(m, center = FALSE, xlim = c(1.5, 4))
  expect_length(tail$layers, 3L)
  top <- function(p) max(p$data$upper)
  expect_equal(area(full), top(full) / 4, tolerance = 0.01)
  expect_lt(area(tail), 0.5 * top(tail) / 4)
  none <- plot_information(m, center = FALSE, xlim = c(10, 12))
  expect_length(none$layers, 2L)
  expect_no_match(none$labels$caption, "Grey")
  expect_no_warning(ggplot2::ggplot_build(none))
})

test_that("models with a discrimination parameter stop", {
  m <- info_model()
  disc <- suppressMessages(brms::brm(
    brms::bf(y | thres(gr = item) ~ 1 + (1 | id), disc ~ 0 + item),
    data = m$data, family = brms::acat(), empty = TRUE))
  expect_error(plot_information(disc), "discrimination parameter")
})
