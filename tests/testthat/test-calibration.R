# Tests for the PAV calibration core in R/calibration_plot.R. No brms fits.

# Reference weighted PAV with ties pooled first, copied from easyRasch2's
# .pav() (R/item_cat_fit_plot.R). Returns the CEP per distinct p.
ref_pav <- function(p, y) {
  u <- sort(unique(p))
  idx <- match(p, u)
  n <- tabulate(idx, length(u))
  v <- as.numeric(rowsum(y, idx, reorder = TRUE)[, 1L] / n)
  bv <- bw <- numeric(0)
  bl <- integer(0)
  for (j in seq_along(u)) {
    bv <- c(bv, v[j]); bw <- c(bw, n[j]); bl <- c(bl, 1L)
    while (length(bv) > 1L && bv[length(bv) - 1L] > bv[length(bv)]) {
      t <- length(bv)
      bv[t - 1L] <- (bv[t - 1L] * bw[t - 1L] + bv[t] * bw[t]) /
        (bw[t - 1L] + bw[t])
      bw[t - 1L] <- bw[t - 1L] + bw[t]
      bl[t - 1L] <- bl[t - 1L] + bl[t]
      bv <- bv[-t]; bw <- bw[-t]; bl <- bl[-t]
    }
  }
  data.frame(p = u, cep = rep(bv, bl))
}

pav_in_data_order <- function(p, y) {
  ord <- order(p)
  out <- numeric(length(p))
  out[ord] <- .calib_pav_sorted(y, ord, .calib_tie_id(p[ord]))
  out
}

test_that("PAV without ties agrees with stats::isoreg and the reference", {
  set.seed(1)
  p <- runif(200)
  y <- rbinom(200, 1, p)
  cep <- pav_in_data_order(p, y)
  ord <- order(p)
  expect_equal(cep[ord], stats::isoreg(y[ord])$yf)
  ref <- ref_pav(p, y)
  expect_equal(cep, ref$cep[match(p, ref$p)])
})

test_that("PAV with ties pools them and agrees with the reference", {
  set.seed(2)
  p <- round(runif(300), 1)
  y <- rbinom(300, 1, p)
  cep <- pav_in_data_order(p, y)
  ref <- ref_pav(p, y)
  expect_equal(cep, ref$cep[match(p, ref$p)])
  # Constant within ties and nondecreasing in p.
  expect_true(all(tapply(cep, p, function(x) diff(range(x))) < 1e-12))
  expect_true(all(diff(cep[order(p)]) >= -1e-12))
})

test_that("event probabilities are reverse cumulative sums of categories", {
  set.seed(3)
  S <- 4; N <- 6; K <- 4
  ep <- array(runif(S * N * K), dim = c(S, N, K))
  # Rows 5 and 6 have three categories, as items with fewer thresholds.
  ep[, 5:6, 4] <- 0
  ep <- ep / array(apply(ep, c(1, 2), sum), dim = c(S, N, K))
  expect_equal(.calib_event_prob(ep, 1), 1 - ep[, , 1])
  expect_equal(.calib_event_prob(ep, 3), ep[, , 4])
  expect_equal(.calib_event_prob(ep, 2, rows = c(2, 5)),
               ep[, c(2, 5), 3] + ep[, c(2, 5), 4])
  expect_equal(.calib_row_ncat(ep), c(4L, 4L, 4L, 4L, 3L, 3L))
  expect_error(.calib_event_prob(ep, 4), "outside")
  # One draw and one row keep the matrix shape.
  expect_equal(dim(.calib_event_prob(ep[1, , , drop = FALSE], 2, rows = 1)),
               c(1L, 1L))

  pb <- matrix(runif(12), 3, 4)
  expect_identical(.calib_event_prob(pb, 1), pb)
  expect_identical(.calib_event_prob(pb, 1, rows = 2:3), pb[, 2:3])
  expect_error(.calib_event_prob(pb, 2), "only the event")
  expect_equal(.calib_row_ncat(pb), rep(2L, 4))
})

test_that("calibrated data stay mostly inside the band", {
  set.seed(4)
  N <- 400; S <- 200
  p_true <- plogis(rnorm(N))
  # Posterior draws scattered around the truth, outcomes from the truth.
  p_s <- plogis(matrix(qlogis(p_true), S, N, byrow = TRUE) +
                  matrix(rnorm(S * N, sd = 0.2), S, N))
  y <- rbinom(N, 1, p_true)
  for (band in c("joint", "independent")) {
    d <- .calib_pav(y, p_s, band = band, B = 300)
    expect_named(d, c("p", "cep", "lower", "upper", "outside"))
    expect_equal(d$p, colMeans(p_s))
    expect_true(all(d$lower <= d$upper))
    expect_true(all(d$cep >= 0 & d$cep <= 1))
    expect_lt(mean(d$outside), 0.10)
  }
  # The joint band adds parameter uncertainty, so it is wider on average.
  dj <- .calib_pav(y, p_s, band = "joint", B = 300)
  di <- .calib_pav(y, p_s, band = "independent", B = 300)
  expect_gt(mean(dj$upper - dj$lower), mean(di$upper - di$lower))
})

test_that("miscalibrated data leave the band", {
  set.seed(5)
  N <- 1000; S <- 100
  p_true <- plogis(rnorm(N, sd = 1.5))
  # Predictions too extreme: the slope on the logit scale is 2.
  p_s <- matrix(plogis(2 * qlogis(p_true)), S, N, byrow = TRUE)
  y <- rbinom(N, 1, p_true)
  d <- .calib_pav(y, p_s, band = "independent", B = 300)
  expect_gt(mean(d$outside), 0.3)
})

test_that("equal weights give the unweighted result", {
  set.seed(6)
  N <- 50; S <- 40
  p_s <- matrix(runif(S * N), S, N)
  y <- rbinom(N, 1, 0.5)
  w <- matrix(1 / S, S, N)
  set.seed(7)
  a <- .calib_pav(y, p_s, band = "independent", B = 50)
  set.seed(7)
  b <- .calib_pav(y, p_s, w = w, band = "independent", B = 50)
  expect_equal(a, b)
  expect_error(.calib_pav(y, p_s, w = w, band = "joint"), "independent")
  expect_error(.calib_pav(y[-1], p_s), "differ in length")
  expect_error(.calib_pav(y + 1, p_s), "0/1")
})

test_that("PSIS weights are normalised and checked against the draws", {
  skip_if_not_installed("loo")
  set.seed(8)
  S <- 400; N <- 30
  ll <- matrix(rnorm(S * N, -1, 0.3), S, N)
  lw <- .calib_loo_weights(ll)
  expect_equal(dim(lw$w), c(S, N))
  expect_equal(colSums(lw$w), rep(1, N))
  expect_length(lw$pareto_k, N)

  ps <- suppressWarnings(loo::psis(-ll, r_eff = rep(1, N)))
  expect_equal(.calib_loo_weights(ll, psis_object = ps)$w, lw$w)
  expect_error(.calib_loo_weights(ll[1:100, ], psis_object = ps),
               "same draws")
  expect_error(.calib_loo_weights(ll, psis_object = list()), "'psis' object")
})

# --- .calib_panels() ------------------------------------------------------

# S draws of PCM category probabilities in long format (persons within
# items), with brms-style trailing zero slots for items with fewer
# categories, and responses simulated from the first draw.
pcm_epred <- function(n, tau, S = 20, sd_draw = 0.1) {
  k <- length(tau)
  K <- max(lengths(tau)) + 1L
  theta <- rnorm(n)
  pid <- rep(seq_len(n), times = k)
  iid <- rep(seq_len(k), each = n)
  ep <- array(0, dim = c(S, n * k, K))
  for (s in seq_len(S)) {
    th <- theta + rnorm(n, sd = sd_draw)
    for (r in seq_along(pid)) {
      ct <- c(0, cumsum(tau[[iid[r]]]))
      num <- exp((seq_along(ct) - 1) * th[pid[r]] - ct)
      ep[s, r, seq_along(ct)] <- num / sum(num)
    }
  }
  slot <- vapply(seq_along(pid), function(r) {
    sample.int(K, 1, prob = ep[1, r, ])
  }, integer(1))
  list(ep = ep, slot = slot, item = paste0("i", iid))
}

test_that("panels have one event per category step of each item", {
  set.seed(9)
  # i2 has three categories, the others four.
  sim <- pcm_epred(60, list(c(-1, 0, 1), c(-0.5, 0.5), c(0, 0.3, 0.8)))
  labs <- paste0("r \u2265 ", 2:4)
  d <- .calib_panels(sim$ep, sim$slot, sim$item, c("i1", "i2", "i3"),
                     event_labels = labs, B = 20)
  expect_s3_class(d, "tbl_df")
  expect_named(d, c("group", "event", ".row", "p", "cep", "lower", "upper",
                    "outside", "pareto_k"))
  n_ev <- tapply(as.integer(d$event), d$group, max)
  expect_equal(as.vector(n_ev), c(3L, 2L, 3L))
  expect_equal(nrow(d), 60 * (3 + 2 + 3))
  expect_true(all(is.na(d$pareto_k)))
  # Rows and outcomes line up with the input.
  r <- d[d$group == "i3" & d$event == labs[2], ]
  expect_true(all(sim$item[r$.row] == "i3"))
  expect_equal(r$p, colMeans(.calib_event_prob(sim$ep, 2, r$.row)))

  # Item subset keeps the requested order.
  d2 <- .calib_panels(sim$ep, sim$slot, sim$item, c("i3", "i1"),
                      keep = sim$item %in% c("i3", "i1"),
                      event_labels = labs, B = 20)
  expect_equal(levels(d2$group), c("i3", "i1"))
  expect_false(any(sim$item[d2$.row] == "i2"))

  # Pooled: the top event only has the items that have that category.
  d3 <- .calib_panels(sim$ep, sim$slot, sim$item, c("i1", "i2", "i3"),
                      pooled = TRUE, event_labels = labs, B = 20)
  expect_equal(as.vector(table(d3$event)), c(180L, 180L, 120L))
  expect_false(any(sim$item[d3$.row[d3$event == labs[3]]] == "i2"))
  expect_true(all(is.na(d3$group)))

  # Pooled over a subset of items uses only the kept rows.
  d4 <- .calib_panels(sim$ep, sim$slot, sim$item, c("i1", "i2", "i3"),
                      keep = sim$item == "i2", pooled = TRUE,
                      event_labels = labs, B = 20)
  expect_equal(as.vector(table(d4$event)), c(60L, 60L, 0L))
})

test_that("panels by another grouping (facet) keep only the selected items", {
  set.seed(11)
  sim <- pcm_epred(40, list(c(-1, 0, 1), c(-0.5, 0.5), c(0, 0.3, 0.8)))
  # Two raters: persons 1-20 rated by A, 21-40 by B (rows are persons
  # within items).
  rater <- rep(rep(c("A", "B"), each = 20), times = 3)
  labs <- paste0("r \u2265 ", 2:4)
  keep <- sim$item != "i2"
  d <- .calib_panels(sim$ep, sim$slot, rater, c("A", "B"), keep = keep,
                     event_labels = labs, B = 20)
  expect_equal(levels(d$group), c("A", "B"))
  expect_false(any(sim$item[d$.row] == "i2"))
  expect_true(all(rater[d$.row] == as.character(d$group)))
  # Rater A, top event: items i1 and i3, 20 persons each.
  expect_equal(sum(d$group == "A" & d$event == labs[3]), 40L)
})

test_that("panels pass weights and Pareto k through, and check slots", {
  set.seed(10)
  sim <- pcm_epred(30, list(c(-1, 1), c(0, 0.5)), S = 10)
  N <- length(sim$slot)
  w <- matrix(1 / 10, 10, N)
  pk <- seq(0, 1, length.out = N)
  d <- .calib_panels(sim$ep, sim$slot, sim$item, c("i1", "i2"),
                     event_labels = c("a", "b"), w = w, pareto_k = pk,
                     band = "independent", B = 10)
  expect_equal(d$pareto_k, pk[d$.row])
  bad <- sim$slot
  bad[1] <- 4L
  expect_error(.calib_panels(sim$ep, bad, sim$item, c("i1", "i2"),
                             event_labels = c("a", "b"), B = 10),
               "outside the categories")

  # Dichotomous: one event per item.
  pb <- matrix(runif(10 * 40), 10, 40)
  db <- .calib_panels(pb, rbinom(40, 1, 0.5) + 1L, rep(c("a", "b"), 20),
                      c("a", "b"), event_labels = "y = 1", B = 10)
  expect_equal(nrow(db), 40)
  expect_equal(levels(db$event), "y = 1")
})

test_that("prediction bars cover all responses and scale within panel", {
  d <- data.frame(item = rep(c("a", "b"), c(5, 3)), event = "e",
                  p = c(0, 0.01, 0.01, 0.5, 1, 0.3, 0.3, 0.9))
  b <- .calib_bars(d, "item")
  expect_equal(as.numeric(tapply(b$n, b$item, sum)), c(5, 3))
  expect_equal(as.numeric(tapply(b$ymax, b$item, max)), c(-0.04, -0.04))
  expect_true(all(b$xmin >= 0 & b$xmax <= 1 & b$ymin == -0.2))
  expect_equal(sum(.calib_bars(d, NULL)$n), 8)
})
