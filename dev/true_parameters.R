# Why the posterior predictive p-values reject too seldom under the null.
#
# The item parameters are estimated from the responses whose fit is tested.
# This script recreates every dataset of the two null studies from its seed
# and computes the observed statistics twice: with the true item parameters,
# and with conditional maximum likelihood (CML) estimates from the same data.
# No brms model is fitted.
#
#   infit       conditional infit, datasets of null_infit_adj_calibration.R
#   restscore   observed minus expected gamma, datasets of null_restscore_calibration.R
#
# If estimation is the cause, the SD of a statistic across datasets is smaller
# with estimated than with true parameters, and the SD with true parameters
# matches the SD of the replicated statistic.
#
# Run from the package root, about 1 minute on 4 cores:
#   Rscript dev/true_parameters.R --cores=4
# Writes dev/results/true_parameters.rds and a dated copy.

suppressMessages({
  library(psychotools)
  library(parallel)
})
arg <- grep("^--cores=", commandArgs(trailingOnly = TRUE), value = TRUE)
CORES <- if (length(arg)) as.integer(sub("--cores=", "", arg)) else 10L
REPS <- 200L
res_dir <- "dev/results"

# ---- Generating model, identical to the two simulation scripts ----
b_dich  <- seq(-1.5, 1.5, length.out = 10L)
tau_pcm <- lapply(seq(-1, 1, length.out = 8L), function(l) l + c(-1.2, 0, 1.2))

# Persons x items matrix, scored from 0. The random number calls are those of
# simulate_data() in the simulation scripts, in the same order.
simulate_matrix <- function(model_type, n, seed) {
  set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion",
           sample.kind = "Rejection")
  theta <- rnorm(n)
  if (model_type != "pcm") {
    return(sapply(b_dich, function(b) rbinom(n, 1, plogis(theta - b))))
  }
  sapply(tau_pcm, function(tau) {
    ct <- c(0, cumsum(tau))
    num <- exp(outer(theta, 0:length(tau)) -
                 matrix(ct, n, length(ct), byrow = TRUE))
    p <- num / rowSums(num)
    u <- runif(n)
    rowSums(u > t(apply(p, 1, cumsum))[, -ncol(p), drop = FALSE])
  })
}

# ---- Conditional probabilities given the total score ----
# Elementary symmetric functions of the item weights
esf <- function(W) {
  s <- 1
  for (i in seq_len(nrow(W))) {
    out <- numeric(length(s) + ncol(W) - 1L)
    for (x in seq_len(ncol(W))) {
      at <- x - 1L + seq_along(s)
      out[at] <- out[at] + W[i, x] * s
    }
    s <- out
  }
  s
}

# For each item, P(X = x | total = r) as a matrix with rows r = 0..M
cond_probs <- function(thr) {
  n_cat <- length(thr[[1]]) + 1L
  W <- t(vapply(thr, function(t) exp(-c(0, cumsum(t))), numeric(n_cat)))
  M <- nrow(W) * (n_cat - 1L)
  full <- esf(W)
  lapply(seq_len(nrow(W)), function(i) {
    g <- esf(W[-i, , drop = FALSE])
    vapply(seq_len(n_cat), function(x) {
      rest <- 0:M - (x - 1L)
      ok <- rest >= 0L & rest < length(g)
      out <- numeric(M + 1L)
      out[ok] <- W[i, x] * g[rest[ok] + 1L]
      out / full
    }, numeric(M + 1L))
  })
}

gk_gamma <- function(tab) {
  nr <- nrow(tab); nc <- ncol(tab)
  conc <- disc <- 0
  for (i in seq_len(nr - 1L)) {
    below <- colSums(tab[(i + 1L):nr, , drop = FALSE])
    cs <- cumsum(below)
    conc <- conc + sum(tab[i, ] * (cs[nc] - cs))
    disc <- disc + sum(tab[i, ] * c(0, cs[-nc]))
  }
  (conc - disc) / (conc + disc)
}

# Conditional infit, as iarm::out_infit()
cond_infit <- function(X, P) {
  r <- rowSums(X)
  use <- r > 0 & r < nrow(P[[1]]) - 1L
  scores <- seq_len(ncol(P[[1]])) - 1
  vapply(seq_along(P), function(i) {
    E <- as.vector(P[[i]] %*% scores)
    V <- as.vector(P[[i]] %*% scores^2) - E^2
    sum((X[use, i] - E[r[use] + 1L])^2) / sum(V[r[use] + 1L])
  }, 0)
}

# Observed minus expected gamma [Kreiner, 2011]
gamma_diff <- function(X, P) {
  r <- rowSums(X)
  M <- nrow(P[[1]]) - 1L
  n_r <- tabulate(r + 1L, M + 1L)
  vapply(seq_along(P), function(i) {
    n_cat <- ncol(P[[i]])
    expected <- matrix(0, M + 1L, n_cat)
    for (x in seq_len(n_cat)) {
      rest <- 0:M - (x - 1L)
      ok <- rest >= 0L
      expected[rest[ok] + 1L, x] <- n_r[ok] * P[[i]][ok, x]
    }
    observed <- table(factor(r - X[, i], 0:M), factor(X[, i], 0:(n_cat - 1L)))
    gk_gamma(unclass(observed)) - gk_gamma(expected)
  }, 0)
}

# ---- Run ----
cells <- expand.grid(model_type = c("dich_ri", "dich_fi", "pcm"),
                     n = c(300L, 1000L), stringsAsFactors = FALSE)
cells$cond <- paste0(cells$model_type, "_n", cells$n)
# Seed offsets of the two scripts
offsets <- c(restscore = 0, infit = 9e6)

one <- function(ci, rep, study) {
  cell <- cells[ci, ]
  X <- simulate_matrix(cell$model_type, cell$n,
                       1e5 * ci + rep + offsets[[study]])
  thr_true <- if (cell$model_type == "pcm") tau_pcm else as.list(b_dich)
  m <- if (cell$model_type == "pcm") pcmodel(X) else raschmodel(X)
  thr_cml <- lapply(threshpar(m, type = "mode"), as.numeric)
  f <- if (study == "infit") cond_infit else gamma_diff
  data.frame(study = study, cond = cell$cond, model_type = cell$model_type,
             n = cell$n, rep = rep, item = sprintf("I%02d", seq_len(ncol(X))),
             true = f(X, cond_probs(thr_true)), cml = f(X, cond_probs(thr_cml)))
}
jobs <- expand.grid(ci = seq_len(nrow(cells)), rep = seq_len(REPS),
                    study = names(offsets), stringsAsFactors = FALSE)
res <- mclapply(seq_len(nrow(jobs)), function(j) {
  one(jobs$ci[j], jobs$rep[j], jobs$study[j])
}, mc.cores = CORES)
bad <- !vapply(res, is.data.frame, logical(1))
if (any(bad)) stop(sum(bad), " datasets failed: ", res[[which(bad)[1]]])
res <- do.call(rbind, res)

# ---- Checks against the saved results ----
b <- readRDS(file.path(res_dir, "null_infit_adj.rds"))
b <- b[b$method == "conditional", ]
key <- function(d) paste(d$cond, d$rep, d$item)
inf <- res[res$study == "infit", ]
stopifnot(nrow(inf) == nrow(b), setequal(key(inf), key(b)))
post <- b$infit_obs[match(key(inf), key(b))]
cat("infit, posterior mean against CML: r =", round(cor(post, inf$cml), 4),
    ", largest difference", round(max(abs(post - inf$cml)), 3), "\n")
a <- readRDS(file.path(res_dir, "null_restscore.rds"))
rs <- res[res$study == "restscore", ]
stopifnot(nrow(rs) == nrow(a), setequal(key(rs), key(a)))
postg <- (a$gamma_obs - a$gamma_exp)[match(key(rs), key(a))]
cat("restscore, posterior mean against CML: r =", round(cor(postg, rs$cml), 4),
    ", largest difference", round(max(abs(postg - rs$cml)), 3), "\n")

out <- list(values = res, reps = REPS, date = as.character(Sys.Date()),
            session = utils::sessionInfo())
saveRDS(out, file.path(res_dir, "true_parameters.rds"))
saveRDS(out, file.path(res_dir, paste0("true_parameters_", Sys.Date(), ".rds")))
