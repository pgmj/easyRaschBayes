# Prototype: residuals against a continuous covariate (e.g. age), as a screen
# for DIF without cutting the covariate into groups. Not part of the package.
# Run from the package root:
#   Rscript dev/covariate_residuals_proto.R simfit FILE   # one fit, 3 chains
#   Rscript dev/covariate_residuals_proto.R phq9          # saved vignette fit
#   Rscript dev/covariate_residuals_proto.R sim FILE      # the simulated data
# FILE is where the simulated fit is stored (large, keep it out of the repo).

suppressMessages({
  pkgload::load_all(".", quiet = TRUE)
  library(brms); library(ggplot2)
})
out <- "dev/results"

# One simulated dataset: PHQ-9-like thresholds, latent mean rises 0.4 logits
# per SD of age (a real difference, not DIF), and q5 has uniform DIF: its
# location falls 0.6 logits per SD of age (older persons respond higher).
sim_data <- function(n = 600, impact = 0.4, dif = 0.6) {
  tau <- .model_tau_draws(readRDS("vignettes/fits/fit_pcm_phq9.rds"), "item")
  tau <- lapply(tau, function(m) sort(colMeans(m)))
  age <- round(runif(n, 18, 80)); z <- (age - mean(age)) / sd(age)
  th <- 0.45 + impact * z + rnorm(n, 0, 1.2)
  do.call(rbind, lapply(names(tau), function(i) {
    loc <- th + if (i == "q5") dif * z else 0
    lp <- cbind(0, t(apply(outer(loc, tau[[i]], `-`), 1, cumsum)))
    p <- exp(lp - apply(lp, 1, max)); p <- p / rowSums(p)
    data.frame(id = as.character(seq_len(n)), item = i, age = age,
               response = 1L + rowSums(runif(n) > t(apply(p, 1, cumsum))[, -4]))
  }))
}

# LOO category probabilities and scores, one row per response
loo_pred <- function(model, ndraws = 500) {
  ids <- sample(ndraws(model), ndraws)
  w <- .calib_loo_weights(log_lik(model, draw_ids = ids), NULL, r_eff = NA,
                          dims = c(ndraws, nrow(model$data)))$w
  ep <- posterior_epred(model, draw_ids = ids)
  P <- vapply(seq_len(dim(ep)[3]), function(k) colSums(w * ep[, , k]),
              numeric(ncol(ep)))
  P / rowSums(P)
}

# Local linear smoother (tricube, nearest 60% of persons) as a matrix
smoother <- function(x, grid, span = 0.6) {
  t(vapply(grid, function(g) {
    d <- abs(x - g); h <- sort(d)[ceiling(span * length(x))]
    w <- pmax(0, 1 - (d / h)^3)^3
    X <- cbind(1, x - g)
    drop(solve(crossprod(X, w * X), t(w * X))[1, ])
  }, numeric(length(x))))
}

# Smoothed residual (observed minus LOO expected score) per item over the
# covariate, with a pointwise band from responses simulated from the LOO
# probabilities. relative = TRUE subtracts each person's mean residual over
# the items, so a trend shared by all items is taken out.
item_trends <- function(P, y, item, id, age, B = 500, relative = FALSE) {
  items <- unique(item); ids <- unique(id)
  pos <- cbind(match(id, ids), match(item, items))
  ex <- drop(P %*% seq_len(ncol(P)))
  cum <- t(apply(P, 1, cumsum))[, -ncol(P)]
  to_mat <- function(v) { m <- matrix(NA_real_, length(ids), length(items))
    m[pos] <- v; if (relative) m - rowMeans(m) else m }
  a <- age[match(ids, id)]
  grid <- seq(quantile(a, 0.02), quantile(a, 0.98), length.out = 40)
  S <- smoother(a, grid)
  obs <- S %*% to_mat(y - ex)
  rep <- replicate(B, S %*% to_mat(1 + rowSums(runif(length(y)) > cum) - ex))
  q <- apply(rep, 1:2, quantile, c(0.025, 0.975))
  data.frame(item = rep(items, each = length(grid)), age = grid,
             trend = c(obs), lower = c(q[1, , ]), upper = c(q[2, , ]))
}

# The paper's version: PAV-adjusted CEP minus prediction, per event, smoothed
# over age in the same way. Summed over events it is on the score scale.
pav_trends <- function(P, y, item, id, age) {
  ex_cep <- numeric(length(y))
  for (i in unique(item)) for (k in 2:ncol(P)) {
    r <- which(item == i); p <- rowSums(P[r, k:ncol(P), drop = FALSE])
    o <- order(p)
    ex_cep[r[o]] <- ex_cep[r[o]] + isoreg(1 * (y[r[o]] >= k))$yf - p[o]
  }
  do.call(rbind, lapply(unique(item), function(i) {
    r <- which(item == i); g <- seq(quantile(age, 0.02), quantile(age, 0.98),
                                    length.out = 40)
    data.frame(item = i, age = g, trend = drop(smoother(age[r], g) %*% ex_cep[r]))
  }))
}

plot_trends <- function(d, title) {
  d$type <- factor(d$type, levels = unique(d$type))
  ggplot(d, aes(age, trend)) +
    geom_hline(yintercept = 0, colour = "grey40", linetype = "dotted") +
    geom_ribbon(data = d[!is.na(d$lower), ], aes(ymin = lower, ymax = upper),
                fill = "grey85") +
    geom_line(colour = "#1c5cab", linewidth = 0.7) +
    facet_grid(type ~ item) + theme_bw() +
    scale_x_continuous(breaks = c(20, 40, 60, 80)) +
    labs(x = "Age", y = "Observed minus expected score", title = title)
}

args <- commandArgs(TRUE); set.seed(2026)
if (args[1] == "simfit") {
  d <- sim_data()
  fit <- brm(response | thres(gr = item) ~ 1 + (1 | id), data = d,
             family = acat(), prior = prior(normal(0, 3), class = Intercept),
             backend = "stanli", chains = 3, cores = 3, iter = 1200,
             warmup = 600, seed = 1, refresh = 0)
  print(max(rhat(fit)[c("sd_id__Intercept", "b_Intercept[q5,1]")]))
  saveRDS(list(fit = fit, age = d$age), args[2])
} else {
  if (args[1] == "sim") {
    s <- readRDS(args[2]); fit <- s$fit; age <- s$age
  } else {
    fit <- readRDS("vignettes/fits/fit_pcm_phq9.rds")
    age <- phq9$age[as.integer(as.character(fit$data$id))]
    # The ids must be the row numbers of phq9
    stopifnot(all(fit$data$response - 1L == as.matrix(phq9[, 1:9])[
      cbind(as.integer(as.character(fit$data$id)),
            match(as.character(fit$data$item), names(phq9)[1:9]))]))
  }
  ok <- !is.na(age)
  P <- loo_pred(fit)[ok, ]; y <- as.integer(fit$data$response)[ok]
  item <- as.character(fit$data$item)[ok]; id <- as.character(fit$data$id)[ok]
  age <- age[ok]
  one <- function(d, type) { if (is.null(d$lower)) d$lower <- d$upper <- NA
    cbind(type = type, d) }
  res <- rbind(
    one(pav_trends(P, y, item, id, age), "A. PAV (paper)"),
    one(item_trends(P, y, item, id, age), "B. Raw"),
    one(item_trends(P, y, item, id, age, relative = TRUE), "C. Relative"))
  saveRDS(res, file.path(out, paste0("covariate_residuals_", args[1], ".rds")))
  ggsave(file.path(out, paste0("covariate_residuals_", args[1], ".png")),
         plot_trends(res, if (args[1] == "sim")
           "Simulated: DIF by age in q5 only, latent mean rises with age" else
             "PHQ-9 (phq9 data)"), width = 12, height = 6.5, dpi = 100)
  sm <- do.call(rbind, by(res, list(res$item, res$type), function(z)
    data.frame(type = z$type[1], item = z$item[1],
               change = z$trend[40] - z$trend[1],
               outside = mean(z$trend < z$lower | z$trend > z$upper))))
  options(digits = 2)
  print(reshape(sm, idvar = "item", timevar = "type", direction = "wide"),
        row.names = FALSE)
  cat("persons:", length(unique(id)), " age r with sum score:",
      cor(tapply(y, id, sum), tapply(age, id, mean)), "\n")
}
