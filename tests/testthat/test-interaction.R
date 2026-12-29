# Tests for interaction_statistic() and its helpers.

ia_model <- function(formula, data, family = brms::bernoulli()) {
  suppressMessages(brms::brm(formula, data = data, family = family,
                             empty = TRUE))
}

ia_data <- function(persons_by_rater, items = c("c1", "c2", "c3")) {
  d <- do.call(rbind, lapply(names(persons_by_rater), function(r) {
    expand.grid(id = persons_by_rater[[r]], item = items, rater = r,
                stringsAsFactors = FALSE)
  }))
  d
}

# A brmsfit shell whose posterior_epred() returns the main-effects
# probabilities, while the data may be generated with an extra effect.
# Every draw has the same parameters.
ia_mock <- function(env = parent.frame(),
                    persons_by_rater = list(R1 = 1:150, R2 = 76:225,
                                            R3 = c(1:75, 151:225)),
                    items = c("c1", "c2", "c3", "c4"),
                    extra = function(d) 0, seed = 21, keep = NULL) {
  set.seed(seed)
  d <- ia_data(persons_by_rater, items)
  # keep: optional function of the data giving the rows to keep, for
  # incomplete designs
  if (!is.null(keep)) d <- d[keep(d), , drop = FALSE]
  n_p <- max(unlist(persons_by_rater))
  theta <- rnorm(n_p)
  gender <- rep(c("f", "m"), length.out = n_p)
  d$gender <- gender[d$id]
  b_item <- seq(-0.6, 0.6, length.out = length(items))
  names(b_item) <- items
  sev <- seq(-0.3, 0.3, length.out = length(persons_by_rater))
  names(sev) <- names(persons_by_rater)
  eta <- theta[d$id] - b_item[d$item] - sev[d$rater]
  p <- plogis(eta)
  d$y <- rbinom(nrow(d), 1, plogis(eta + extra(d)))
  m <- ia_model(y ~ 1 + item + (1 | rater) + (1 | id), d)
  testthat::local_mocked_bindings(
    posterior_epred = function(object, draw_ids = NULL, ...) {
      matrix(p, nrow = length(draw_ids), ncol = length(p), byrow = TRUE)
    },
    ndraws = function(x) 40L,
    variables = function(x, ...) {
      c("b_Intercept", "sd_id__Intercept", "sd_rater__Intercept")
    },
    .package = "brms", .env = env
  )
  list(model = m, data = d, p = p)
}

# --- helpers ---------------------------------------------------------------

# --- interaction_statistic() -----------------------------------------------

test_that("interaction = 'item' finds a rater x item bias with the right sign", {
  # R2 rates c1 lower than its main effects imply (more severe)
  mk <- ia_mock(extra = function(d) ifelse(d$rater == "R2" & d$item == "c1",
                                           -1.5, 0))
  set.seed(1)
  res <- interaction_statistic(mk$model, facet_var = rater)
  s <- res$summary
  expect_equal(names(s)[1:4], c("cell", "item", "rater", "n_persons"))
  expect_equal(nrow(s), 12L)
  expect_true(all(c("estimate", "lower", "upper", "pd", "rope_percentage",
                    "flag", "ppp", "p_adj") %in% names(s)))
  top <- s[which.max(s$estimate), ]
  expect_equal(as.character(top$cell), "c1:R2")
  expect_gt(top$estimate, 0.5)
  expect_match(top$flag, "^Bias (detected|likely)$")
  expect_lt(top$p_adj, 0.05)
  expect_equal(dim(res$draws), c(40L, 12L))
  # Anchored on the posterior means: polishing the mean table again
  # removes nothing more
  a <- as.integer(factor(s$rater))
  b <- as.integer(factor(s$item))
  off <- .median_polish_offsets(matrix(colMeans(res$draws), 1), a, b)
  expect_equal(as.vector(off), rep(0, 12), tolerance = 1e-6)
})

test_that("interaction = 'group' builds the refit model with the facet as item", {
  mk <- ia_mock()
  res <- suppressMessages(interaction_statistic(
    mk$model, facet_var = rater, interaction = "group", group_var = gender,
    data = mk$data, refit = FALSE))
  expect_null(res$summary)
  f <- deparse(res$refit_formula$formula, width.cutoff = 500)
  expect_match(f, "difgroup + difc1 + difc2", fixed = TRUE)
  # The contrasts are coded over raters: constant within each rater
  rd <- res$refit_data
  expect_equal(nrow(unique(rd[rd$difgroup == 1, c("rater", "difc1")])), 3L)
  expect_equal(unique(rd$difc1[rd$difgroup == 0]), 0)
  expect_equal(res$settings$group_levels, c("f", "m"))
  # gender is not in the model data
  expect_error(interaction_statistic(mk$model, facet_var = rater,
                                     interaction = "group",
                                     group_var = gender, refit = FALSE),
               "not found")
  # A rater without focal persons
  d2 <- mk$data
  d2$gender[d2$rater == "R1"] <- "f"
  d2 <- d2[!(d2$id %in% d2$id[d2$rater == "R1"] & d2$gender == "m"), ]
  expect_error(interaction_statistic(mk$model, facet_var = rater,
                                     interaction = "group",
                                     group_var = gender, data = d2,
                                     refit = FALSE),
               "rate no persons in one of the groups")
  # `...` only for the refit
  expect_error(interaction_statistic(mk$model, facet_var = rater,
                                     cores = 2),
               "only used with")
})

test_that("the refit of interaction = 'group' has fixed facet effects", {
  mk <- ia_mock()
  mock <- function(f, prior = NULL) {
    m <- mk$model
    m$formula <- brms::bf(stats::as.formula(f))
    m$prior <- prior
    m
  }
  rhs <- function(f, prior = NULL, data = mk$data) {
    out <- .fixed_main_effect(mock(f, prior), data, "rater", "f")
    c(out, rhs = paste(deparse(out$model$formula$formula[[3]],
                               width.cutoff = 500), collapse = ""))
  }
  a <- rhs("y ~ 1 + item + (1 | rater) + (1 | id) + (1 | rater:id)")
  expect_equal(a$rhs, "1 + item + (1 | id) + (1 | rater:id) + rater")
  cm <- stats::contrasts(a$data$rater)
  expect_equal(unname(colSums(cm)), c(0, 0))
  expect_equal(rhs("y ~ 1 + (1 | gr(rater)) + (1 | id)")$rhs,
               "1 + (1 | id) + rater")
  expect_equal(rhs("y ~ 1 + (1 | rater/id) + (1 | id)")$rhs,
               "1 + (1 | rater:id) + (1 | id) + rater")
  # Already fixed, or thresholds per rater: unchanged
  f <- "y ~ 1 + item + rater + (1 | id)"
  expect_equal(rhs(f)$rhs, "1 + item + rater + (1 | id)")
  g <- "y | thres(gr = rater) ~ 1 + item + (1 | id)"
  expect_equal(rhs(g)$rhs, "1 + item + (1 | id)")
  # With thresholds per rater a random intercept is only removed
  g <- "y | thres(gr = rater) ~ 1 + item + (1 | rater) + (1 | id)"
  expect_equal(rhs(g)$rhs, "1 + item + (1 | id)")
  # Random slopes are kept, with a message
  expect_message(h <- rhs("y ~ 1 + (1 + item | rater) + (1 | id)"),
                 "kept in the refit")
  expect_match(h$rhs, "(1 + item | rater)", fixed = TRUE)
  # The prior of the removed term goes, the others stay
  pr <- c(brms::set_prior("normal(0, 1)", class = "sd", group = "rater"),
          brms::set_prior("normal(0, 2)", class = "sd", group = "id"))
  expect_equal(rhs("y ~ 1 + (1 | rater) + (1 | id)", pr)$model$prior$group,
               "id")
})

test_that(".group_anchor() shifts every draw and keeps DSF + impact", {
  set.seed(4)
  truth <- c(R1 = 1, R2 = 0, R3 = 0, R4 = 0, R5 = 0)
  D <- sweep(matrix(rnorm(200 * 5, sd = 0.1), 200), 2,
             truth - mean(truth), "+")
  colnames(D) <- names(truth)
  m <- .group_anchor(D, "mean")
  expect_equal(m$draws, D)
  md <- .group_anchor(D, "median")
  expect_equal(unname(colMeans(md$draws)), unname(truth), tolerance = 0.05)
  expect_equal(md$draws + md$offset, D)
  gi <- .group_anchor(D, "gini")
  expect_true(gi$element %in% names(truth)[-1])
  expect_equal(unname(gi$draws[, gi$element]), rep(0, 200))
  expect_equal(gi$draws + gi$offset, D)
  expect_equal(unname(colMeans(gi$draws))[1], 1, tolerance = 0.1)
  expect_equal(gi$anchor, "gini")
  # Too few elements for Gini: mean, with a message, and reported as such
  expect_message(two <- .group_anchor(D[, 1:2], "gini"), "at least three")
  expect_null(two$element)
  expect_equal(two$anchor, "mean")
  expect_equal(two$draws, D[, 1:2])
  # All-NA Gini criterion: mean, with a message, instead of an error
  local_mocked_bindings(
    .gini_criterion_table = function(item_draws) {
      data.frame(item = colnames(item_draws), gini = NA_real_)
    }
  )
  expect_message(na <- .group_anchor(D, "gini"), "could not be computed")
  expect_null(na$element)
  expect_equal(na$anchor, "mean")
  expect_equal(na$draws, D)
})

test_that("interaction = 'group' summarises the refitted draws", {
  mk <- ia_mock()
  set.seed(5)
  truth <- c(R1 = 0, R2 = 0, R3 = 1.2)
  D <- sweep(matrix(rnorm(400 * 3, sd = 0.15), 400), 2,
             truth - mean(truth), "+")
  colnames(D) <- names(truth)
  local_mocked_bindings(
    dif_statistic = function(...) {
      list(dif_draws = D, impact_draws = rep(0.3, 400) + mean(truth),
           dif_model = "fit", dif_formula = "f")
    }
  )
  res <- interaction_statistic(mk$model, facet_var = rater,
                               interaction = "group", group_var = gender,
                               data = mk$data, anchor = "median")
  s <- res$summary
  expect_equal(names(s)[1:5], c("rater", "n_reference", "n_focal",
                                "n_reference_shared", "n_focal_shared"))
  # Every person is rated by two raters
  expect_equal(s$n_reference_shared, s$n_reference)
  expect_equal(s$n_focal_shared, s$n_focal)
  expect_false("ppp" %in% names(s))
  expect_equal(as.character(s$rater), c("R1", "R2", "R3"))
  expect_equal(s$estimate, unname(truth), tolerance = 0.05)
  expect_match(s$flag[3], "^Bias (detected|likely)$")
  expect_equal(res$impact$estimate, 0.3 + mean(truth) +
                 stats::median(colMeans(D)), tolerance = 1e-8)
  expect_equal(res$refit_model, "fit")
  expect_equal(res$settings$anchor, "median")
  # Gini anchor: needs three or more elements, here exactly three
  res_g <- interaction_statistic(mk$model, facet_var = rater,
                                 interaction = "group", group_var = gender,
                                 data = mk$data)
  expect_equal(sum(res_g$summary$flag == "Anchor"), 1L)
  expect_true(is.na(res_g$summary$pd[res_g$summary$flag == "Anchor"]))
  expect_true(res_g$settings$anchor_element %in% c("R1", "R2"))
})

test_that("interaction = 'group' drops unused levels and stops on NA groups", {
  mk <- ia_mock()
  # An unused third level passes to dif_statistic() as a two-level factor
  d2 <- mk$data
  d2$gender <- factor(d2$gender, levels = c("f", "m", "other"))
  res <- suppressMessages(interaction_statistic(
    mk$model, facet_var = rater, interaction = "group", group_var = gender,
    data = d2, refit = FALSE))
  expect_equal(res$settings$group_levels, c("f", "m"))
  expect_equal(levels(res$refit_data$gender), c("f", "m"))
  # A person in the model without a group stops instead of being dropped
  d3 <- mk$data
  d3$gender[d3$id == 1] <- NA
  expect_error(interaction_statistic(mk$model, facet_var = rater,
                                     interaction = "group",
                                     group_var = gender, data = d3,
                                     refit = FALSE),
               "1 id\\(s\\) in the model have no value")
})

test_that("interaction = 'group' reports the mean anchor with two raters", {
  mk <- ia_mock(persons_by_rater = list(R1 = 1:150, R2 = 76:225))
  set.seed(6)
  D <- matrix(rnorm(400 * 2, sd = 0.15), 400)
  colnames(D) <- c("R1", "R2")
  local_mocked_bindings(
    dif_statistic = function(...) {
      list(dif_draws = D, impact_draws = rep(0.3, 400),
           dif_model = "fit", dif_formula = "f")
    }
  )
  expect_message(
    res <- interaction_statistic(mk$model, facet_var = rater,
                                 interaction = "group", group_var = gender,
                                 data = mk$data),
    "at least three"
  )
  expect_equal(res$settings$anchor, "mean")
  expect_null(res$settings$anchor_element)
})

test_that("interaction = 'item' leaves out cells without information", {
  # R4 rates only persons 226-227, nobody else rates them, and they score
  # the maximum on every item: no conditional variance in R4's cells
  mk <- ia_mock(
    persons_by_rater = list(R1 = 1:150, R2 = 76:225,
                            R3 = c(1:75, 151:225), R4 = 226:227),
    extra = function(d) ifelse(d$rater == "R4", 50, 0)
  )
  expect_true(all(mk$data$y[mk$data$rater == "R4"] == 1))
  set.seed(7)
  # R4 is also not connected to the other raters, which warns
  expect_message(
    res <- suppressWarnings(interaction_statistic(mk$model,
                                                  facet_var = rater)),
    "4 item x rater cell\\(s\\) have no persons with information"
  )
  s <- res$summary
  expect_equal(nrow(s), 12L)
  expect_false("R4" %in% as.character(s$rater))
  expect_false(anyNA(s$estimate))
  expect_equal(ncol(res$draws), 12L)
})

test_that("interaction = 'group' stops in a nested design", {
  mk <- ia_mock(persons_by_rater = list(R1 = 1:40, R2 = 41:80, R3 = 81:120))
  expect_error(
    suppressWarnings(interaction_statistic(mk$model, facet_var = rater,
                                           interaction = "group",
                                           group_var = gender,
                                           data = mk$data)),
    "cannot be separated"
  )
})

test_that("interaction = 'group' reports when few persons have several raters", {
  # Persons 1-10 rated by all raters, the others by one
  mk <- ia_mock(persons_by_rater = list(R1 = 1:40, R2 = c(1:10, 41:70),
                                        R3 = c(1:10, 71:100)))
  D <- matrix(rnorm(400 * 3, sd = 0.15), 400,
              dimnames = list(NULL, c("R1", "R2", "R3")))
  local_mocked_bindings(
    dif_statistic = function(...) {
      list(dif_draws = D, impact_draws = rep(0.3, 400),
           dif_model = "fit", dif_formula = "f")
    }
  )
  expect_message(
    res <- interaction_statistic(mk$model, facet_var = rater,
                                 interaction = "group", group_var = gender,
                                 data = mk$data),
    "10 of 100 persons are rated by more than one rater"
  )
  s <- res$summary
  expect_equal(s$n_reference + s$n_focal, rep(40L, 3))
  expect_equal(s$n_reference_shared, rep(5L, 3))
  expect_equal(s$n_focal_shared, rep(5L, 3))
  # No message when all persons are shared
  mk2 <- ia_mock()
  expect_no_message(
    interaction_statistic(mk2$model, facet_var = rater,
                          interaction = "group", group_var = gender,
                          data = mk2$data),
    message = "more than one rater"
  )
})

test_that("interaction_statistic() argument checks", {
  mk <- ia_mock()
  expect_error(interaction_statistic(mk$model, facet_var = rater,
                                     interaction = "group"),
               "needs `group_var`")
  expect_error(interaction_statistic(mk$model, facet_var = rater,
                                     group_var = gender),
               "only used with")
  d2 <- mk$data
  d2$gender[d2$id == 1][1] <- "m"
  expect_error(interaction_statistic(mk$model, facet_var = rater,
                                     interaction = "group",
                                     group_var = gender, data = d2),
               "one value per")
})

test_that(".median_polish_offsets() leaves the medpolish residuals", {
  set.seed(10)
  a <- rep(1:6, each = 4)
  b <- rep(1:4, times = 6)
  m <- matrix(rnorm(3 * 24), 3)
  off <- .median_polish_offsets(m, a, b)
  for (d in 1:3) {
    tab <- matrix(m[d, ], 6, 4, byrow = TRUE)
    mp <- suppressWarnings(stats::medpolish(tab, trace.iter = FALSE,
                                            maxiter = 50L))
    expect_equal(m[d, ] - off[d, ], as.vector(t(mp$residuals)))
  }
  # An additive table plus one outlier: the outlier is recovered in full
  # and the other cells stay at zero (mean centring would spread it)
  add <- outer(c(-1, 0, 0.5, 2, 1, -0.3), c(0.2, -0.4, 0, 1), "+")
  v <- as.vector(t(add))
  v[1] <- v[1] + 1.5
  res <- v - .median_polish_offsets(matrix(v, 1), a, b)[1, ]
  expect_equal(res[1], 1.5)
  expect_equal(res[-1], rep(0, 23))
  # Missing cells are ignored
  m2 <- matrix(v, 1)
  m2[, 7] <- NA
  res2 <- m2 - .median_polish_offsets(m2, a, b)
  expect_true(is.na(res2[7]))
  expect_equal(res2[1], 1.5)
})

test_that("simultaneous intervals are wider and their flags follow them", {
  set.seed(11)
  x <- matrix(rnorm(4000 * 24), 4000)
  x[, 1] <- x[, 1] * 0.2 + 1          # one clear effect
  si <- .simultaneous_interval(x, 0.95)
  # About the Sidak value for 24 independent normals
  expect_equal(si$crit, stats::qnorm(1 - (1 - 0.95^(1 / 24)) / 2),
               tolerance = 0.05)
  sm <- .summarise_dif_draws(x, 0.95, 0.5)
  expect_true(all((si$upper - si$lower)[-1] > (sm$upper - sm$lower)[-1]))
  # The max-T p-value agrees with the simultaneous interval
  pa <- .maxt_padj(x)
  excl <- si$lower > 0 | si$upper < 0
  expect_equal(pa < 0.05, excl)
  expect_lt(pa[1], 0.001)
  fl <- .interval_flag(si$lower, si$upper, sm$rope_pct, 0.5)
  expect_equal(fl[1], "DIF detected")
  expect_true(all(fl[-1] %in% c("Inconclusive", "Negligible")))
  # Same rule as .summarise_dif_draws() for the same interval
  expect_equal(.interval_flag(sm$lower, sm$upper, sm$rope_pct, 0.5), sm$flag)
  expect_equal(.interval_flag(sm$lower, sm$upper, NA, 0),
               .summarise_dif_draws(x, 0.95, 0)$flag)
})

test_that("adjust = 'none' gives per-row intervals, 'simultaneous' wider", {
  mk <- ia_mock(extra = function(d) ifelse(d$rater == "R2" & d$item == "c1",
                                           -1.5, 0))
  set.seed(1)
  r_sim <- interaction_statistic(mk$model, facet_var = rater)
  set.seed(1)
  r_none <- interaction_statistic(mk$model, facet_var = rater,
                                  adjust = "none")
  expect_equal(r_sim$settings$adjust, "simultaneous")
  expect_equal(r_sim$summary$estimate, r_none$summary$estimate)
  sm <- .summarise_dif_draws(r_none$draws, 0.95, 0.5)
  expect_equal(r_none$summary$lower, sm$lower)
  expect_true(all(r_sim$summary$upper - r_sim$summary$lower >
                    r_none$summary$upper - r_none$summary$lower))
  expect_error(interaction_statistic(mk$model, facet_var = rater,
                                     adjust = "bonferroni"),
               "should be one of")
})

test_that("the refit of interaction = 'group' has priors on the facet effects", {
  mk <- ia_mock()
  prior_of <- function(...) {
    p <- as.data.frame(suppressMessages(interaction_statistic(
      mk$model, facet_var = rater, interaction = "group", group_var = gender,
      data = mk$data, refit = FALSE, ...))$refit_prior)
    stats::setNames(p$prior, p$coef)
  }
  p <- prior_of()
  expect_equal(unname(p[c("rater1", "rater2")]), rep("normal(0, 5)", 2))
  expect_equal(unname(p["difc1"]), "normal(0, 1)")
  # A prior from the user on the same coefficient wins
  p <- prior_of(prior = brms::set_prior("normal(0, 2)", class = "b",
                                        coef = "rater1"))
  expect_equal(unname(p[c("rater1", "rater2")]),
               c("normal(0, 2)", "normal(0, 5)"))
  # A class-level prior does not reach them, with a message
  expect_message(
    interaction_statistic(
      mk$model, facet_var = rater, interaction = "group", group_var = gender,
      data = mk$data, refit = FALSE,
      prior = brms::set_prior("normal(0, 0.3)", class = "b")),
    "does not apply to the group and differential severity effects or to the rater"
  )
  expect_no_message(prior_of(), message = "does not apply")
})

test_that("interaction = 'group' does not count missing ratings", {
  # One rater per person, but a row with NA for each of the other raters
  mk <- ia_mock(persons_by_rater = list(R1 = 1:40, R2 = 41:80, R3 = 81:120))
  full <- merge(expand.grid(id = 1:120, item = c("c1", "c2", "c3", "c4"),
                            rater = c("R1", "R2", "R3"),
                            stringsAsFactors = FALSE),
                mk$data[c("id", "item", "rater", "y")], all.x = TRUE)
  full$gender <- rep(c("f", "m"), length.out = 120)[full$id]
  expect_error(
    interaction_statistic(mk$model, facet_var = rater, interaction = "group",
                          group_var = gender, data = full, refit = FALSE),
    "cannot be separated"
  )
  # The refit data are the same with and without the NA rows, and without
  # persons who are not in the model
  mk <- ia_mock()
  extra <- mk$data[1:30, ]
  extra$y[1:20] <- NA
  extra$id[21:30] <- 900L
  build <- function(d) {
    suppressMessages(interaction_statistic(
      mk$model, facet_var = rater, interaction = "group", group_var = gender,
      data = d, refit = FALSE))$refit_data
  }
  expect_equal(nrow(build(rbind(mk$data, extra))), nrow(mk$data))
  d <- mk$data
  d$id <- d$id + 1000L
  expect_error(build(d), "no ratings of the persons in the model")
})
