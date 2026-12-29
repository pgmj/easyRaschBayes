# Why the rater x item bias is overestimated with the true anchor: the
# expected value of the conditional statistic in very large samples, without
# simulation or model fits (audit 2026-12-27).
#
# For each pair of raters, the score distribution given the true model is
# integrated over a normal person distribution. The main effects are the
# conditional maximum likelihood estimates of the model without bias. Then
# T / I per cell, as in interaction_statistic(interaction = "item"), with the
# true anchor (additive fit to the cells without bias) and median polish.
# Design: 6 or 12 raters, two neighbouring raters per person, 4 categories.
#
# Run from the package root (a few seconds): Rscript dev/interaction_item_exact.R
# Output: dev/results/interaction_item_exact.rds
stopifnot(file.exists("DESCRIPTION"))
tau <- c(-1.5, 0, 1.5)
theta <- seq(-6, 6, 0.05)
x <- 0:3

conv <- function(a, b) {
  o <- numeric(length(a) + length(b) - 1)
  for (j in seq_along(b)) {
    k <- j:(j + length(a) - 1)
    o[k] <- o[k] + b[j] * a
  }
  o
}
weights1 <- function(d, thr) exp(-c(0, cumsum(d + thr)))

# Score generating function and category probabilities given the total score
# for the cells of one rater pair with locations d
pair_model <- function(d, thr) {
  w <- lapply(d, weights1, thr = thr)
  g <- Reduce(conv, w)
  p <- lapply(seq_along(w), function(cc) {
    rest <- Reduce(conv, w[-cc])
    m <- matrix(0, length(g), 4)
    for (v in x) {
      k <- seq_along(g) - 1 - v
      ok <- k >= 0 & k < length(rest)
      m[ok, v + 1] <- w[[cc]][v + 1] * rest[k[ok] + 1]
    }
    m / g
  })
  list(g = g, p = p)
}
score_dist <- function(g) {
  w <- dnorm(theta) / sum(dnorm(theta))
  r <- seq_along(g) - 1
  rowSums(vapply(seq_along(theta), function(i) {
    l <- g * exp(r * theta[i])
    w[i] * l / sum(l)
  }, numeric(length(g))))
}

statistic <- function(bias) {
  R <- nrow(bias)
  I <- ncol(bias)
  sev <- seq(-0.5, 0.5, length.out = R)
  loc <- seq(-0.45, 0.45, length.out = I)
  loc_true <- outer(sev, loc, "+") + bias
  cells <- lapply(seq_len(R), function(p) {
    cbind(rep(c(p, p %% R + 1), each = I), rep(seq_len(I), 2))
  })
  tr <- lapply(cells, function(cl) {
    m <- pair_model(loc_true[cl], tau)
    list(r = score_dist(m$g) / R, p = m$p)
  })
  decode <- function(b) {
    list(d = outer(c(0, b[1:(R - 1)]), c(0, b[R:(R + I - 2)]), "+"),
         thr = b[(R + I - 1):(R + I + 1)])
  }
  nll <- function(b) {
    q <- decode(b)
    v <- 0
    for (k in seq_len(R)) {
      w <- lapply(q$d[cells[[k]]], weights1, thr = q$thr)
      z <- tr[[k]]
      ll <- sum(vapply(seq_along(w), function(cc) {
        sum(z$r * (z$p[[cc]] %*% log(w[[cc]])))
      }, numeric(1)))
      v <- v - ll + sum(z$r * log(Reduce(conv, w)))
    }
    v
  }
  start <- c(sev[-1] - sev[1], loc[-1] - loc[1], tau + sev[1] + loc[1])
  opt <- optim(start, nll, method = "BFGS",
               control = list(reltol = 1e-13, maxit = 500))
  stopifnot(opt$convergence == 0)
  q <- decode(opt$par)
  sc <- inf <- matrix(0, R, I)
  for (k in seq_len(R)) {
    fit <- pair_model(q$d[cells[[k]]], q$thr)
    for (cc in seq_len(2 * I)) {
      e1 <- tr[[k]]$p[[cc]] %*% x
      e0 <- fit$p[[cc]] %*% x
      ij <- cells[[k]][cc, , drop = FALSE]
      sc[ij] <- sc[ij] + sum(tr[[k]]$r * (e1 - e0))
      inf[ij] <- inf[ij] + sum(tr[[k]]$r * (fit$p[[cc]] %*% x^2 - e0^2))
    }
  }
  -sc / inf
}
true_anchor <- function(m, unbiased) {
  d <- expand.grid(a = factor(seq_len(nrow(m))), b = factor(seq_len(ncol(m))))
  d$y <- as.vector(m)
  f <- lm(y ~ a + b, d[as.vector(unbiased), ])
  m - matrix(predict(f, d), nrow(m))
}

one <- function(R, I, size) {
  b <- matrix(0, R, I)
  b[1, 1] <- size
  e <- statistic(b)
  mp <- stats::medpolish(e, trace.iter = FALSE, maxiter = 50)$residuals
  data.frame(raters = R, items = I, ratings = 2 * I, bias = size,
             true = true_anchor(e, b == 0)[1, 1] / size,
             median_means = mp[1, 1] / size)
}
grid <- rbind(data.frame(R = 6, I = c(2, 3, 4, 6), size = 1),
              data.frame(R = 12, I = 4, size = 1),
              data.frame(R = 6, I = 4, size = 0.1))
res <- do.call(rbind, Map(one, grid$R, grid$I, grid$size))
res$K_ratio <- res$ratings / (res$ratings - 1)
print(res, digits = 4)
saveRDS(list(results = res, date = Sys.time(), session = sessionInfo()),
        file.path("dev", "results", "interaction_item_exact.rds"))
