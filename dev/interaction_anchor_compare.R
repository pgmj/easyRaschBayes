# Anchoring of interaction (bias) estimates: mean vs median (polish) vs Gini
#
# Table-level comparison for interaction_statistic(). No models are fitted.
# Each replication draws a sparse table of true interaction effects, adds
# independent noise (the sampling error of the estimates) and centres the
# result by means, which is what fitted main effects do to an interaction:
# they absorb its row and column means. The anchoring methods then try to
# recover the sparse truth.
#
# Two-way (rater x item, interaction = "item"): mean (double centring, as
# built), Tukey's median polish (stats::medpolish), and Gini applied
# alternately to columns and rows (an ad hoc extension: Strobl et al. 2021
# define the Gini anchor for one vector).
# One-way (rater x group over raters, or common item DIF over items): mean,
# median, Gini (the anchor of dif_statistic()).
#
# Usage: Rscript dev/interaction_anchor_compare.R [--reps=1000] [--cores=N]
# Output: dev/results/interaction_anchor.rds (+ dated copy, ignored by git)

args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(name, default) {
  hit <- grep(paste0("^--", name, "="), args, value = TRUE)
  if (length(hit)) as.numeric(sub(".*=", "", hit)) else default
}
reps  <- get_arg("reps", 1000)
cores <- get_arg("cores", 1)

gini <- function(x) {
  k <- length(x)
  s <- sum(x)
  if (!is.finite(s) || s <= 0) return(0)
  2 * sum(seq_len(k) * sort(x)) / (k * s) - (k + 1) / k
}
# Strobl et al. (2021) anchor point: align at the element whose removal of
# its own value maximises the Gini index of the absolute values
gini_centre <- function(d) {
  crit <- vapply(seq_along(d), function(a) gini(abs(d - d[a])), numeric(1))
  d - d[which.max(crit)]
}
gini_polish <- function(m, max_iter = 20) {
  for (it in seq_len(max_iter)) {
    old <- m
    for (j in seq_len(ncol(m))) m[, j] <- gini_centre(m[, j])
    for (i in seq_len(nrow(m))) m[i, ] <- gini_centre(m[i, ])
    if (max(abs(m - old)) < 1e-10) break
  }
  m
}
double_centre <- function(m) {
  sweep(sweep(m, 1, rowMeans(m)), 2, colMeans(sweep(m, 1, rowMeans(m))))
}

# One replication. Returns per-cell estimates for each method with the truth.
one_rep_two_way <- function(R, I, K, size, sd, sign) {
  truth <- matrix(0, R, I)
  if (K > 0) {
    pos <- sample(R * I, K)
    s <- if (sign == "same") rep(1, K) else rep(c(1, -1), length.out = K)
    truth[pos] <- size * s
  }
  obs <- double_centre(truth + matrix(rnorm(R * I, 0, sd), R, I))
  est <- list(
    mean   = obs,
    median = suppressWarnings(stats::medpolish(obs, trace.iter = FALSE,
                                               maxiter = 50)$residuals),
    gini   = gini_polish(obs)
  )
  do.call(rbind, lapply(names(est), function(m) {
    data.frame(method = m, truth = as.vector(truth),
               est = as.vector(est[[m]]))
  }))
}
one_rep_one_way <- function(J, K, size, sd, sign) {
  truth <- numeric(J)
  if (K > 0) {
    pos <- sample(J, K)
    s <- if (sign == "same") rep(1, K) else rep(c(1, -1), length.out = K)
    truth[pos] <- size * s
  }
  obs <- truth + rnorm(J, 0, sd)
  obs <- obs - mean(obs)
  est <- list(mean = obs, median = obs - stats::median(obs),
              gini = gini_centre(obs))
  do.call(rbind, lapply(names(est), function(m) {
    data.frame(method = m, truth = truth, est = est[[m]])
  }))
}

# Per replication: cell-level errors and flags (|est| > 1.96 sd, the
# nominal two-sided 5% rule with the noise SD as the standard error)
summarise_rep <- function(x, sd) {
  x$flag <- abs(x$est) > 1.96 * sd
  x$biased <- x$truth != 0
  do.call(rbind, lapply(split(x, x$method), function(d) {
    data.frame(
      method = d$method[1],
      sq_err_null = sum((d$est[!d$biased])^2), n_null = sum(!d$biased),
      false_flags = sum(d$flag[!d$biased]),
      any_false = any(d$flag[!d$biased]),
      sq_err_bias = sum((d$est[d$biased] - d$truth[d$biased])^2),
      hits = sum(d$flag[d$biased] &
                   sign(d$est[d$biased]) == sign(d$truth[d$biased])),
      n_bias = sum(d$biased),
      recovered = sum(d$est[d$biased] / d$truth[d$biased])
    )
  }))
}

grid_two <- expand.grid(R = c(3, 6, 10), I = c(4, 8), K = 0:3,
                        sd = c(0.15, 0.3), sign = c("same", "mixed"),
                        stringsAsFactors = FALSE)
grid_two <- subset(grid_two, !(sign == "mixed" & K < 2))
grid_two <- subset(grid_two, !(R == 3 & I == 8) & !(R == 10 & I == 4))
grid_one <- expand.grid(J = c(3, 6, 10), K = 0:3, sd = c(0.15, 0.3),
                        sign = c("same", "mixed"), stringsAsFactors = FALSE)
grid_one <- subset(grid_one, !(sign == "mixed" & K < 2) & K < J / 2)
size <- 1

run_cell <- function(g, fun, type) {
  set.seed(20261216 + g$row_id)
  res <- do.call(rbind, lapply(seq_len(reps), function(r) {
    x <- if (type == "two") {
      one_rep_two_way(g$R, g$I, g$K, size, g$sd, g$sign)
    } else {
      one_rep_one_way(g$J, g$K, size, g$sd, g$sign)
    }
    summarise_rep(x, g$sd)
  }))
  agg <- do.call(rbind, lapply(split(res, res$method), function(d) {
    data.frame(
      method = d$method[1],
      rmse_null = sqrt(sum(d$sq_err_null) / sum(d$n_null)),
      false_rate = sum(d$false_flags) / sum(d$n_null),
      fwer = mean(d$any_false),
      rmse_bias = if (sum(d$n_bias)) sqrt(sum(d$sq_err_bias) / sum(d$n_bias)) else NA,
      power = if (sum(d$n_bias)) sum(d$hits) / sum(d$n_bias) else NA,
      recovery = if (sum(d$n_bias)) sum(d$recovered) / sum(d$n_bias) else NA
    )
  }))
  cbind(g[rep(1, nrow(agg)), setdiff(names(g), "row_id"), drop = FALSE],
        type = type, agg, row.names = NULL)
}

grid_two$row_id <- seq_len(nrow(grid_two))
grid_one$row_id <- 1000 + seq_len(nrow(grid_one))
apply_fun <- if (cores > 1) {
  function(X, FUN) parallel::mclapply(X, FUN, mc.cores = cores)
} else lapply

t0 <- Sys.time()
two <- do.call(rbind, apply_fun(split(grid_two, seq_len(nrow(grid_two))),
                                function(g) run_cell(g, NULL, "two")))
one <- do.call(rbind, apply_fun(split(grid_one, seq_len(nrow(grid_one))),
                                function(g) run_cell(g, NULL, "one")))
elapsed <- Sys.time() - t0

out <- list(two_way = two, one_way = one, reps = reps, size = size,
            date = Sys.Date(), elapsed = elapsed,
            session = utils::sessionInfo()$R.version$version.string)
dir.create("dev/results", showWarnings = FALSE)
saveRDS(out, "dev/results/interaction_anchor.rds")
saveRDS(out, sprintf("dev/results/interaction_anchor_%s.rds",
                     format(Sys.Date(), "%Y%m%d")))
cat("Done in", format(elapsed), "\n")
