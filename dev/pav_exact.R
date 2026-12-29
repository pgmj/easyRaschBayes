# Calibration curves with exact predictions, on the datasets of
# calibration_null.R. No brms model is fitted.
#
# In a PCM with normally distributed person locations, the predicted
# probability of a response depends only on the person's total score
# (in-sample) or rest score (leave-one-out, LOO), and can be computed by
# numerical integration. This is used for three questions:
#
#   1. Is the slope of the in-sample curves above 1 because each response is
#      part of the total score that predicts it? The expected slope is
#      computed for scales of 5 to 50 items, without simulation.
#   2. Is the share of responses outside the LOO band below 5% because the
#      item parameters are estimated from the same data? The curves are
#      computed with the true item parameters and with conditional maximum
#      likelihood (CML) estimates.
#   3. How much of the slope comes from the PAV smoothing? The slope is
#      computed with (slope) and without (slope_raw) smoothing.
#
# Run from the package root, about 5 minutes on 4 cores:
#   Rscript dev/pav_exact.R --cores=4
# Test with fewer replications per cell (written to pav_exact_smoke.rds):
#   Rscript dev/pav_exact.R --cores=2 --reps=2
# Writes dev/results/pav_exact.rds and a dated copy.

suppressMessages({
  library(psychotools)
  library(parallel)
})
arg <- function(name, default) {
  a <- grep(paste0("^--", name, "="), commandArgs(trailingOnly = TRUE),
            value = TRUE)
  if (length(a)) as.integer(sub(".*=", "", a)) else default
}
CORES <- arg("cores", 10L)
REPS <- arg("reps", 100L)
B <- 500L                      # replicated datasets per band
res_dir <- "dev/results"

# ---- Generating model, identical to calibration_null.R ----
items <- sprintf("I%d", 1:9)
loc   <- setNames(seq(-1, 1, length.out = 9), items)
steps <- c(-1.2, 0, 1.2)
cells <- c("null_n300", "lowdisc_n300", "null_n1000", "lowdisc_n1000")

simulate_data <- function(cond, n) {
  a <- setNames(rep(1, 9), items)
  if (cond == "lowdisc") a["I1"] <- 0.5
  theta <- rnorm(n)
  d <- expand.grid(id = seq_len(n), item = items, stringsAsFactors = FALSE)
  tau <- outer(loc[d$item], steps, "+")
  eta <- a[d$item] * (theta[d$id] - tau)
  lp <- cbind(0, t(apply(eta, 1L, cumsum)))
  p <- exp(lp - apply(lp, 1L, max))
  p <- p / rowSums(p)
  u <- runif(nrow(d))
  d$response <- 1L + rowSums(u > t(apply(p, 1L, cumsum))[, -4L,
                                                         drop = FALSE])
  d
}

# ---- Exact predictions ----
z <- seq(-6, 6, length.out = 121)

# Category probabilities of one item (rows: person locations)
cat_probs <- function(thr, theta) {
  l <- outer(theta, 0:3) - rep(c(0, cumsum(thr)), each = length(theta))
  e <- exp(l - apply(l, 1, max))
  e / rowSums(e)
}

# P(Y >= k) per person, item and event, with theta ~ N(mu, sigma^2)
predictions <- function(X, thr, mu, sigma) {
  theta <- mu + sigma * z
  P <- lapply(thr, cat_probs, theta = theta)
  total <- rowSums(X)
  log_zero <- Reduce(`+`, lapply(P, function(p) log(p[, 1])))
  # Posterior of theta given a sum score, one row per score
  posterior <- function(score, lz) {
    w <- exp(outer(score, theta) +
               rep(lz + dnorm(z, log = TRUE), each = length(score)))
    w / rowSums(w)
  }
  w_total <- posterior(0:27, log_zero)
  lapply(1:9, function(i) {
    G <- sapply(1:3, function(k) rowSums(P[[i]][, (k + 1):4, drop = FALSE]))
    w_rest <- posterior(0:24, log_zero - log(P[[i]][, 1]))
    list(insample = (w_total %*% G)[total + 1, , drop = FALSE],
         loo = (w_rest %*% G)[total - X[, i] + 1, , drop = FALSE])
  })
}

# ML estimates of the mean and SD of theta, given the item parameters
fit_population <- function(X, thr) {
  freq <- tabulate(rowSums(X) + 1, 28)
  g <- 1                       # elementary symmetric functions
  for (t in thr) {
    out <- numeric(length(g) + 3)
    eps <- exp(-c(0, cumsum(t)))
    for (x in 1:4) {
      at <- x - 1 + seq_along(g)
      out[at] <- out[at] + eps[x] * g
    }
    g <- out
  }
  nll <- function(par) {
    theta <- par[1] + exp(par[2]) * z
    log_zero <- Reduce(`+`, lapply(thr, function(t) {
      log(cat_probs(t, theta)[, 1])
    }))
    m <- colSums(exp(outer(theta, 0:27) + log_zero) * dnorm(z)) * g
    -sum(freq * log(m / sum(m)))
  }
  o <- optim(c(0, 0), nll)
  c(o$par[1], exp(o$par[2]))
}

# ---- Calibration curve of one item and event ----
# Persons with the same score have the same prediction and are pooled.
calibration <- function(p, y, band) {
  p <- round(p, 10)
  u <- sort(unique(p))
  g <- match(p, u)
  w <- tabulate(g, length(u))
  id <- rep(seq_along(u), w)
  first <- !duplicated(id)
  pav <- function(s) stats::isoreg((s / w)[id])$yf
  cep <- pav(as.numeric(rowsum(y, g)))
  out <- data.frame(p = u, w = w, cep = cep[first], lower = NA, upper = NA)
  if (band) {
    m <- vapply(seq_len(B), function(b) pav(rbinom(length(u), w, u))[first],
                numeric(length(u)))
    q <- apply(matrix(m, nrow = length(u)), 1, quantile, c(.025, .975),
               names = FALSE)
    out$lower <- q[1, ]
    out$upper <- q[2, ]
  }
  attr(out, "slope_raw") <- cov(p, y) / var(p)
  out
}
summarise_curve <- function(d) {
  m <- sum(d$w * d$p) / sum(d$w)
  data.frame(
    slope = sum(d$w * (d$p - m) * d$cep) / sum(d$w * (d$p - m)^2),
    slope_raw = attr(d, "slope_raw"),
    outside = sum(d$w * (d$cep < d$lower | d$cep > d$upper)) / sum(d$w)
  )
}

one <- function(cell, rep, example = FALSE) {
  cond <- sub("_.*", "", cell)
  n <- as.integer(sub(".*_n", "", cell))
  set.seed(1e5 * match(cell, cells) + rep)
  d <- simulate_data(cond, n)
  X <- matrix(d$response - 1L, n)
  thr <- lapply(threshpar(pcmodel(X), type = "mode"), as.numeric)
  pop <- fit_population(X, thr)
  pr <- list(true = predictions(X, lapply(loc, function(l) l + steps), 0, 1),
             cml = predictions(X, thr, pop[1], pop[2]))
  grid <- expand.grid(k = 1:3, item = 1:9, mode = c("insample", "loo"),
                      source = names(pr), stringsAsFactors = FALSE)
  if (example) grid <- grid[grid$source == "cml", ]
  out <- lapply(seq_len(nrow(grid)), function(j) {
    g <- grid[j, ]
    cal <- calibration(pr[[g$source]][[g$item]][[g$mode]][, g$k],
                       as.numeric(X[, g$item] >= g$k),
                       band = example || (cond == "null" && g$mode == "loo"))
    data.frame(source = g$source, mode = g$mode, item = items[g$item],
               k = g$k, if (example) cal else summarise_curve(cal))
  })
  cbind(cell = cell, cond = cond, n = n, rep = rep,
        data_sum = sum(d$response * seq_len(nrow(d))), do.call(rbind, out))
}

# ---- Expected in-sample slope by number of items, no simulation ----
expected_slope <- function(n_items) {
  theta <- seq(-7, 7, length.out = 281)
  prior <- dnorm(theta) / sum(dnorm(theta))
  P <- lapply(seq(-1, 1, length.out = n_items), function(l) {
    cat_probs(l + steps, theta)
  })
  add_item <- function(D, p) {
    out <- matrix(0, nrow(D), ncol(D) + 3)
    for (x in 1:4) {
      at <- x - 1 + seq_len(ncol(D))
      out[, at] <- out[, at] + D * p[, x]
    }
    out
  }
  res <- lapply(seq_len(n_items), function(i) {
    rest <- matrix(1, length(theta), 1)
    for (j in setdiff(seq_len(n_items), i)) rest <- add_item(rest, P[[j]])
    joint <- add_item(rest, P[[i]]) * prior
    p_total <- colSums(joint)
    do.call(rbind, lapply(1:3, function(k) {
      # Predicted: posterior mean of P(Y >= k) given the total score
      pred <- colSums(joint * rowSums(P[[i]][, (k + 1):4, drop = FALSE])) /
        p_total
      # Actual: P(Y >= k) given the total score that includes Y
      act <- numeric(length(p_total))
      for (x in k:3) {
        at <- x + seq_len(ncol(rest))
        act[at] <- act[at] + colSums(rest * prior * P[[i]][, x + 1])
      }
      act <- act / p_total
      m <- sum(p_total * pred)
      data.frame(n_items = n_items, item = i, k = k,
                 slope = sum(p_total * (pred - m) * act) /
                   sum(p_total * (pred - m)^2))
    }))
  })
  do.call(rbind, res)
}
theory <- do.call(rbind, lapply(c(5, 9, 15, 20, 30, 50), expected_slope))

# ---- Run ----
jobs <- expand.grid(rep = seq_len(REPS), cell = cells,
                    stringsAsFactors = FALSE)
res <- mclapply(seq_len(nrow(jobs)), function(j) {
  one(jobs$cell[j], jobs$rep[j])
}, mc.cores = CORES, mc.preschedule = FALSE)
bad <- !vapply(res, is.data.frame, logical(1))
if (any(bad)) stop(sum(bad), " datasets failed: ", res[[which(bad)[1]]])
res <- do.call(rbind, res)

# One dataset with its curves, for a figure: the first replication
example <- one("lowdisc_n1000", 1L, example = TRUE)

# ---- Checks against the brms results ----
saved <- readRDS(file.path(res_dir, "calibration_null.rds"))
k <- unique(res[c("cell", "rep", "data_sum")])
m <- match(paste(k$cell, k$rep), paste(saved$info$cell, saved$info$rep))
stopifnot(!anyNA(m), k$data_sum == saved$info$data_sum[m])
s <- saved$items
s$k <- match(s$event, sort(unique(s$event)))
s$mode <- c(insample_indep = "insample", loo = "loo")[s$mode]
s <- s[!is.na(s$mode), ]
e <- res[res$source == "cml", ]
key <- function(d) paste(d$cell, d$rep, d$item, d$k, d$mode)
e$brms <- s$slope[match(key(e), key(s))]
stopifnot(!anyNA(e$brms))
for (md in unique(e$mode)) {
  x <- e[e$mode == md, ]
  cat(md, "slope, exact against brms: r =", round(cor(x$slope, x$brms), 3),
      ", mean difference", round(mean(x$brms - x$slope), 3), "\n")
}

out <- list(values = res, theory = theory, example = example, reps = REPS,
            B = B, date = as.character(Sys.Date()),
            session = utils::sessionInfo())
name <- if (REPS < 100L) "pav_exact_smoke" else "pav_exact"
saveRDS(out, file.path(res_dir, paste0(name, ".rds")))
saveRDS(out, file.path(res_dir, paste0(name, "_", Sys.Date(), ".rds")))
cat("saved", name, "\n")
