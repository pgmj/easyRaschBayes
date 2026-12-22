# Tests for plot_facet_map(), on model shells with fixed draws.

fm_model <- function(formula, data, family = brms::bernoulli()) {
  suppressMessages(brms::brm(formula, data = data, family = family,
                             empty = TRUE))
}
fm_data <- function(persons_by_rater, items = c("c1", "c2", "c3")) {
  d <- do.call(rbind, lapply(names(persons_by_rater), function(r) {
    expand.grid(id = persons_by_rater[[r]], item = items, rater = r,
                stringsAsFactors = FALSE)
  }))
  d$y <- rep(0:1, length.out = nrow(d))
  d$yo <- rep(1:3, length.out = nrow(d))
  d
}
fm_draws <- function(cols, n = 6) {
  d <- as.data.frame(lapply(cols, function(v) rep(v, length.out = n)),
                     check.names = FALSE)
  d$.chain <- rep(1:2, each = n / 2)
  d
}
fm_core <- function(model, draws, ordinal, output = "list", sort = "data") {
  fr <- suppressWarnings(.resolve_facet(model, "id", "item", "rater", "t"))
  .facet_map_core(model, draws, "rater", "item", "id", fr, ordinal,
                  show_ci = TRUE, ci_prob = 0.9, sort_elements = sort,
                  xlim = c(-4, 4), bins = NULL, category_labels = NULL,
                  person_fill = "#0072B2", viridis_option = "G",
                  viridis_begin = 0.9, viridis_end = 0.2,
                  height_ratios = NULL, output = output)
}

d <- fm_data(list(R1 = 1:6, R2 = 4:9, R3 = c(1, 9)))
theta <- seq(-1, 1, length.out = 9)
r <- c(R1 = 0.4, R2 = 0, R3 = -0.7)       # added to the linear predictor
persons <- setNames(as.list(theta), sprintf("r_id[%d,Intercept]", 1:9))
raters <- setNames(as.list(r), sprintf("r_rater[%s,Intercept]", names(r)))

test_that("dichotomous map: centred items and raters, persons shifted", {
  m <- fm_model(y ~ 1 + item + (1 | rater) + (1 | id), d)
  dr <- fm_draws(c(list(b_Intercept = 0.2, b_itemc2 = -0.3, b_itemc3 = 0.5),
                   raters, persons))
  res <- fm_core(m, dr, ordinal = FALSE)
  el <- res$elements
  delta <- -(0.2 + c(0, -0.3, 0.5))
  lambda <- -r
  expect_equal(el$location[el$facet == "rater"], unname(lambda - mean(lambda)))
  expect_equal(el$location[el$facet == "item"], delta - mean(delta))
  # Persons keep their distance to item + rater: theta - delta - lambda
  # is unchanged by the shift
  expect_equal(res$persons$location, theta - mean(delta) - mean(lambda))
  # Same facet locations as facet_parameters()
  fp <- .facet_parameters_core(m, dr, "rater", "item", "id", FALSE, 0.9)
  expect_equal(el$location[el$facet == "rater"], fp$summary$location,
               tolerance = 1e-4)
  expect_s3_class(res$p3, "ggplot")
  expect_null(res$p4)
  expect_null(res$scale)
})

test_that("rating scale model: one scale row per item, no item panel", {
  m <- fm_model(yo ~ 1 + item + (1 | rater) + (1 | id), d,
                family = brms::acat())
  dr <- fm_draws(c(list("b_Intercept[1]" = -1, "b_Intercept[2]" = 1.4,
                        b_itemc2 = -0.3, b_itemc3 = 0.5),
                   raters, persons))
  res <- fm_core(m, dr, ordinal = TRUE)
  el <- res$elements
  item_loc <- setNames(el$location[el$facet == "item"],
                       el$element[el$facet == "item"])
  sc <- res$scale
  expect_setequal(unique(sc$item), names(item_loc))
  # Each item's thresholds: the shared centred thresholds shifted by the
  # item location
  for (it in names(item_loc)) {
    expect_equal(sc$location[sc$item == it],
                 c(-1, 1.4) - 0.2 + unname(item_loc[it]))
  }
  expect_null(res$p3)
  expect_s3_class(res$p4, "ggplot")
  p <- fm_core(m, dr, ordinal = TRUE, output = "patchwork")
  expect_s3_class(p, "patchwork")
})

test_that("thresholds by rater: one scale row per rater, in panel order", {
  d2 <- fm_data(list(R1 = 1:6, R2 = 4:9))
  m <- fm_model(yo | thres(gr = rater) ~ 1 + item + (1 | id), d2,
                family = brms::acat())
  dr <- fm_draws(c(list("b_Intercept[R1,1]" = -1, "b_Intercept[R1,2]" = 1,
                        "b_Intercept[R2,1]" = -0.2, "b_Intercept[R2,2]" = 0.6,
                        b_itemc2 = 0.3, b_itemc3 = -0.1),
                   persons))
  res <- fm_core(m, dr, ordinal = TRUE, sort = "location")
  el <- res$elements
  expect_equal(el$location[el$facet == "rater"], c(-0.1, 0.1))
  expect_setequal(unique(res$scale$item), c("R1", "R2"))
  expect_s3_class(res$p3, "ggplot")
  # Each rater's thresholds average to its location
  sc <- res$scale
  expect_equal(as.numeric(tapply(sc$location, sc$item, mean)[c("R1", "R2")]),
               c(-0.1, 0.1))
})

test_that("unsupported families stop", {
  m <- fm_model(yo ~ 1 + item + (1 | rater) + (1 | id), d,
                family = brms::cumulative())
  expect_error(plot_facet_map(m, facet_var = rater), "acat\\(\\) and bernoulli")
})

test_that(".facet_draws() errors name the calling function", {
  local_mocked_bindings(
    .item_levels = function(model, name) c("a", "b"),
    .item_tau_draws = function(...) {
      list(R1 = matrix(0, 2, 2), R2 = matrix(0, 2, 3))
    }
  )
  fr <- list(roles = list(thres = TRUE))
  model <- list(data = data.frame(rater = 1))
  expect_error(.facet_draws(data.frame(x = 1:2), model, "rater", "item",
                            "id", fr, TRUE, "plot_facet_map"),
               "^`plot_facet_map\\(\\)`: the levels of 'rater'")
  expect_error(.facet_draws(data.frame(x = 1:2), model, "rater", "item",
                            "id", fr, TRUE),
               "^`facet_parameters\\(\\)`")
})
