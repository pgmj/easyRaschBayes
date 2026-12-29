# Functions with Rasch and partial credit formulas, and models for which
# those formulas do not hold (another link or another ordinal family).

link_data <- function() {
  d <- expand.grid(id = paste0("p", 1:6), item = c("i1", "i2", "i3"),
                   stringsAsFactors = FALSE)
  d$y <- rep(c(0, 1, 1, 0, 1), length.out = nrow(d))
  d
}
link_shell <- function(formula, family, data = link_data()) {
  suppressMessages(brms::brm(formula, data = data, family = family,
                             empty = TRUE))
}

# Fake draws for y ~ 0 + item + (1 | id), so that no sampling is needed
mock_link_draws <- function(env = parent.frame()) {
  d <- link_data()
  ids <- unique(d$id)
  set.seed(1)
  dr <- data.frame(b_itemi1 = rnorm(1000, 1, 0.1),
                   b_itemi2 = rnorm(1000, 0, 0.1),
                   b_itemi3 = rnorm(1000, -1, 0.1),
                   sd_id__Intercept = abs(rnorm(1000, 1, 0.1)))
  re <- array(0.5, c(length(ids), 4, 1),
              list(ids, c("Estimate", "Est.Error", "Q2.5", "Q97.5"),
                   "Intercept"))
  testthat::local_mocked_bindings(
    as_draws_df = function(x, ...) posterior::as_draws_df(dr),
    ranef = function(object, ...) list(id = re),
    .package = "brms", .env = env)
}

test_that(".non_rasch_reason() names other links and families only", {
  f <- y ~ 0 + item + (1 | id)
  expect_null(.non_rasch_reason(link_shell(f, brms::bernoulli())))
  expect_equal(.non_rasch_reason(link_shell(f, brms::bernoulli("cloglog"))),
               "the 'cloglog' link")
  d <- link_data()
  d$y <- d$y + 1
  g <- y | thres(gr = item) ~ 1 + (1 | id)
  expect_null(.non_rasch_reason(link_shell(g, brms::acat(), d)))
  expect_equal(.non_rasch_reason(link_shell(g, brms::acat("cauchit"), d)),
               "the 'cauchit' link")
  for (fam in c("cumulative", "sratio", "cratio")) {
    m <- link_shell(g, brms::brmsfamily(fam), d)
    expect_equal(.non_rasch_reason(m), paste("the", fam, "family"))
  }
})

test_that("person_parameters() leaves out the WLE without the logit link", {
  mock_link_draws()
  f <- y ~ 0 + item + (1 | id)
  expect_no_message(logit <- person_parameters(link_shell(f, brms::bernoulli())))
  expect_message(
    other <- person_parameters(link_shell(f, brms::bernoulli("cloglog"))),
    "uses the 'cloglog' link")
  expect_false(anyNA(logit$person_estimates$wle))
  pe <- other$person_estimates
  expect_named(pe, names(logit$person_estimates))
  expect_true(all(is.na(pe$wle)) && all(is.na(pe$wle_se)))
  expect_equal(pe$eap, logit$person_estimates$eap)
  expect_named(other, names(logit))
  expect_null(other$score_table)
  expect_s3_class(logit$score_table, "tbl_df")
})

test_that("item_parameters() leaves out information without the logit link", {
  mock_link_draws()
  f <- y ~ 0 + item + (1 | id)
  expect_no_message(logit <- item_parameters(link_shell(f, brms::bernoulli())))
  expect_message(
    other <- item_parameters(link_shell(f, brms::bernoulli("cauchit"))),
    "uses the 'cauchit' link")
  expect_equal(logit$item_information$max_info, rep(0.25, 3))
  expect_null(other$item_information)
  expect_named(other, names(logit))
  expect_equal(other$summary, logit$summary)
})

test_that("plot_icc() and WLE targeting stop without the logit link", {
  mock_link_draws()
  m <- link_shell(y ~ 0 + item + (1 | id), brms::bernoulli("cloglog"))
  expect_error(plot_icc(m), "logit link only. The model uses the 'cloglog'")
  expect_error(plot_targeting(m, person_estimate = "wle"),
               "The model uses the 'cloglog' link")
})

# The same for y | thres(gr = item) ~ 1 + (1 | id) with three categories.
# Returns the data.
mock_ordinal_draws <- function(env = parent.frame()) {
  d <- link_data()
  d$y <- d$y + 1 + (seq_len(nrow(d)) %% 4 == 0)
  ids <- unique(d$id)
  set.seed(1)
  tau <- expand.grid(k = 1:2, item = c("i1", "i2", "i3"))
  dr <- as.data.frame(lapply(seq_len(nrow(tau)), function(j)
    rnorm(1000, c(-0.5, 0.5)[tau$k[j]], 0.1)))
  names(dr) <- paste0("b_Intercept[", tau$item, ",", tau$k, "]")
  dr$sd_id__Intercept <- abs(rnorm(1000, 1, 0.1))
  re <- array(0.5, c(length(ids), 4, 1),
              list(ids, c("Estimate", "Est.Error", "Q2.5", "Q97.5"),
                   "Intercept"))
  testthat::local_mocked_bindings(
    as_draws_df = function(x, ...) posterior::as_draws_df(dr),
    ranef = function(object, ...) list(id = re),
    .package = "brms", .env = env)
  d
}

test_that("no WLE when persons have several responses to the same item", {
  # Two raters per person and item
  mock_link_draws()
  f <- y ~ 0 + item + (1 | id)
  one <- person_parameters(link_shell(f, brms::bernoulli()))
  d2 <- rbind(link_data(), link_data())
  m <- link_shell(f, brms::bernoulli(), d2)
  expect_message(two <- person_parameters(m, draws = FALSE),
                 "more than one response")
  pe <- two$person_estimates
  expect_true(all(is.na(pe$wle)) && all(is.na(pe$wle_se)))
  expect_null(two$score_table)
  expect_named(two, names(one))
  expect_equal(pe$eap, one$person_estimates$eap)
  expect_equal(pe$sum_score, 2 * one$person_estimates$sum_score)
  expect_error(plot_targeting(m, person_estimate = "wle"),
               "more than one response")

  # The same for a partial credit model
  d <- mock_ordinal_draws()
  g <- y | thres(gr = item) ~ 1 + (1 | id)
  expect_message(pcm <- person_parameters(link_shell(g, brms::acat(),
                                                     rbind(d, d))),
                 "more than one response")
  expect_true(all(is.na(pcm$person_estimates$wle)))
  expect_null(pcm$score_table)
})

test_that("cumulative, sratio and cratio models get no WLE or information", {
  d <- mock_ordinal_draws()
  f <- y | thres(gr = item) ~ 1 + (1 | id)
  acat <- link_shell(f, brms::acat(), d)
  expect_no_message(pp0 <- person_parameters(acat))
  expect_no_message(ip0 <- item_parameters(acat))
  expect_false(anyNA(pp0$person_estimates$wle))
  expect_s3_class(ip0$item_information, "tbl_df")
  for (fam in c("cumulative", "sratio", "cratio")) {
    m <- link_shell(f, brms::brmsfamily(fam), d)
    expect_message(pp <- person_parameters(m), paste("the", fam, "family"))
    expect_true(all(is.na(pp$person_estimates$wle)))
    expect_null(pp$score_table)
    expect_equal(pp$person_estimates$eap, pp0$person_estimates$eap)
    expect_message(ip <- item_parameters(m), paste("the", fam, "family"))
    expect_null(ip$item_information)
    expect_equal(ip$summary, ip0$summary)
    expect_error(plot_targeting(m, person_estimate = "wle"),
                 paste("the", fam, "family"))
  }
})

test_that("a discrimination parameter gives no WLE or information", {
  d <- mock_ordinal_draws()
  f <- y | thres(gr = item) ~ 1 + (1 | id)
  est <- link_shell(brms::bf(f, disc ~ 0 + item), brms::acat(), d)
  expect_match(.non_rasch_reason(est), "discrimination parameter")
  # Fixed at another value than 1, and at 1
  expect_true(.has_disc(link_shell(brms::bf(f, disc = 2), brms::acat(), d)))
  expect_false(.has_disc(link_shell(brms::bf(f, disc = 1), brms::acat(), d)))
  expect_message(pp <- person_parameters(est), "discrimination parameter")
  expect_true(all(is.na(pp$person_estimates$wle)))
  expect_false(anyNA(pp$person_estimates$eap))
  expect_null(pp$score_table)
  expect_message(ip <- item_parameters(est), "discrimination parameter")
  expect_null(ip$item_information)
  expect_error(plot_targeting(est, person_estimate = "wle"),
               "discrimination parameter")
  expect_error(plot_icc(est), "estimates `disc`")
})

test_that("plot_targeting() has no category bands for other families", {
  d <- mock_ordinal_draws()
  f <- y | thres(gr = item) ~ 1 + (1 | id)
  acat <- plot_targeting(link_shell(f, brms::acat(), d), output = "list")
  expect_s3_class(acat$categories, "tbl_df")
  for (fam in c("cumulative", "sratio", "cratio")) {
    m <- link_shell(f, brms::brmsfamily(fam, "probit"), d)
    expect_error(plot_targeting(m), paste("bands for the", fam, "family"))
    res <- plot_targeting(m, panel = "thresholds", output = "list")
    expect_named(res, names(acat))
    expect_null(res$categories)
    expect_equal(res$disordered, acat$disordered)
    expect_match(res$p3$labels$x, "probit scale")
    expect_s3_class(plot_targeting(m, panel = "thresholds"), "patchwork")
  }
})

test_that("plot_targeting() stops for links without bands, panel categories", {
  mock_link_draws()
  m <- link_shell(y ~ 0 + item + (1 | id), brms::bernoulli("log"))
  expect_error(plot_targeting(m), "bands for the 'log' link")
  res <- plot_targeting(m, panel = "thresholds", output = "list")
  expect_match(res$p3$labels$x, "log scale")
  expect_null(res$categories)
})
