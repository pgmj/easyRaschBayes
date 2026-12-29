# Rater x item bias: median polish on the posterior means, with per-cell
# and simultaneous intervals. Follows dev/interaction_multiplicity_sim.R
# (2026-12-18: median polish per draw + simultaneous far too conservative,
# critical value 3.9-4.0) and the pooling pilot (refits shrink a single
# bias almost away; dropped). See dev/mfrm-tam-gap-analysis.md.
#
# Question: anchored by median polish on the posterior means (one shift
# for all draws, so the draws keep their shape), how often are unbiased
# cells flagged (per cell and per table), how often are biased cells
# flagged, and how good are the estimates? The true anchor is the
# benchmark. Median polish per draw is in interaction_multiplicity.rds,
# from the same seeds (same datasets and fits on the same machine).
#
# Design: as dev/interaction_anchor_fit_sim.R, with the same seeds.
#   scenario   null        no bias
#              one         R1 x c1 +1 logit (R1 more severe on c1)
#              two_same    R1 x c1 +1 and R2 x c3 +1
#              two_mixed   R1 x c1 +1 and R2 x c3 -1
#   n          200 and 400 persons
#   raters     6 and 12; each person rated by two raters (r, r + 1 mod R)
#   items      4 criteria, rating scale model with 4 categories,
#              thresholds -1.5, 0, 1.5, item locations -0.45 to 0.45, rater
#              severities -0.5 to 0.5, theta ~ N(0, 1)
#   Bias is on the severity scale: the cell's ratings are lower.
#
# Model (stanli, 4 chains x 1000 iterations, 500 warmup, adapt_delta 0.9,
# chains in sequence, one core per job), as in the MFRM vignette:
#   rating ~ 1 + item + (1 | rater) + (1 | id), family = acat
#
# Methods, on NDRAWS draws of the conditional cell statistic:
#   median_means  median polish on the posterior means of observed minus
#                 replicated; its row, column and overall effects
#                 subtracted from the observed values in every draw
#   true          additive fit on the unbiased cells per draw (benchmark)
# Each with adjust = "none" (per-cell equal-tailed interval) and
# "simultaneous" (single-step max-T interval; Hothorn, Bretz & Westfall,
# 2008), through .interaction_summary(). Flags as dif_statistic(), 95%
# intervals, ROPE 0.5.
#
# Saved per replication: one row per method x adjust x cell (truth,
# estimate, sd, lower, upper, rope_percentage, flag, ppp, p_adj); per fit
# divergences, max Rhat, min bulk ESS, fit and statistic time.
#
# Run from the package root on the host:
#   LANG=en_US.UTF-8 LC_ALL=en_US.UTF-8 nohup Rscript dev/interaction_median_means_sim.R --cores=10 > dev/results/interaction_median_means.log 2>&1 &
# Smoke test (1 rep per cell, full chain settings, for timing):
#   SMOKE=1 Rscript dev/interaction_median_means_sim.R --cores=4
# Workers: --cores=N, else NCORES, else 10 (smoke 4). Each replication is
# saved on its own, so an interrupted run resumes where it stopped. PSOCK
# workers, not forks (fork crash on macOS 2026-12-09).

stopifnot(file.exists("DESCRIPTION"),
          read.dcf("DESCRIPTION")[, "Package"] == "easyRaschBayes")
smoke <- Sys.getenv("SMOKE") == "1"

suppressMessages({
  devtools::load_all(".", quiet = TRUE)
  source("dev/interaction_conditional_helpers.R")
  library(brms)
})

cores_arg <- grep("^--cores=", commandArgs(trailingOnly = TRUE), value = TRUE)
ncores_env <- Sys.getenv("NCORES")
N_WORKERS <- if (length(cores_arg)) {
  suppressWarnings(as.integer(sub("^--cores=", "", cores_arg[length(cores_arg)])))
} else if (nzchar(ncores_env)) {
  suppressWarnings(as.integer(ncores_env))
} else if (smoke) 4L else 10L
if (is.na(N_WORKERS) || N_WORKERS < 1L) {
  stop("--cores (or NCORES) must be a positive integer.")
}
REPS   <- if (smoke) 1L else 100L
CHAINS <- 4L
ITER   <- 1000L
WARMUP <- 500L
NDRAWS <- 1000L
BIAS   <- 1
PROB   <- 0.95
ROPE   <- 0.5
ITEMS  <- c("c1", "c2", "c3", "c4")
TAU    <- c(-1.5, 0, 1.5)
ADAPT_MAIN  <- 0.9

name <- if (smoke) "interaction_median_means_smoke" else "interaction_median_means"
out_dir <- file.path("dev", "results", name)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

conditions <- expand.grid(scenario = c("null", "one", "two_same", "two_mixed"),
                          n = c(200L, 400L), raters = c(6L, 12L),
                          stringsAsFactors = FALSE)
conditions$cell <- with(conditions, sprintf("%s_n%d_r%d", scenario, n, raters))
conditions$cell_id <- seq_len(nrow(conditions))

# True bias per rater x item cell (severity sign)
bias_table <- function(scenario, raters) {
  rl <- sprintf("R%d", seq_len(raters))
  b <- matrix(0, raters, length(ITEMS), dimnames = list(rl, ITEMS))
  if (scenario != "null") b["R1", "c1"] <- BIAS
  if (scenario == "two_same")  b["R2", "c3"] <- BIAS
  if (scenario == "two_mixed") b["R2", "c3"] <- -BIAS
  b
}

# Identical to dev/interaction_anchor_fit_sim.R (same seeds, same data)
sim_ratings <- function(scenario, n, raters, seed) {
  set.seed(seed)
  rl <- sprintf("R%d", seq_len(raters))
  theta <- rnorm(n)
  sev <- setNames(seq(-0.5, 0.5, length.out = raters), rl)
  loc <- setNames(seq(-0.45, 0.45, length.out = length(ITEMS)), ITEMS)
  b <- bias_table(scenario, raters)
  pair <- (seq_len(n) - 1L) %% raters + 1L
  d <- rbind(
    expand.grid(item = ITEMS, id = seq_len(n), stringsAsFactors = FALSE),
    expand.grid(item = ITEMS, id = seq_len(n), stringsAsFactors = FALSE)
  )
  first <- rep(c(TRUE, FALSE), each = n * length(ITEMS))
  r_idx <- ifelse(first, pair[d$id], pair[d$id] %% raters + 1L)
  d$rater <- rl[r_idx]
  eta <- theta[d$id] - loc[d$item] - sev[d$rater] - b[cbind(d$rater, d$item)]
  lo <- cbind(0, eta - TAU[1], 2 * eta - TAU[1] - TAU[2],
              3 * eta - sum(TAU))
  pr <- exp(lo - apply(lo, 1, max))
  pr <- pr / rowSums(pr)
  u <- runif(nrow(pr))
  d$rating <- 1L + rowSums(u > t(apply(pr, 1, cumsum))[, 1:3, drop = FALSE])
  d$id <- factor(d$id)
  d
}

fit_model <- function(formula, d, seed, adapt) {
  brm(formula, data = d, family = acat(), seed = seed, chains = CHAINS,
      cores = 1, iter = ITER, warmup = WARMUP, backend = "stanli",
      refresh = 0, silent = 2, control = list(adapt_delta = adapt))
}

fit_diag <- function(fit, secs) {
  np <- nuts_params(fit)
  summ <- posterior::summarise_draws(posterior::as_draws_df(fit),
                                     "rhat", "ess_bulk")
  data.frame(divergent = sum(np$Value[np$Parameter == "divergent__"]),
             rhat_max = max(summ$rhat, na.rm = TRUE),
             ess_bulk_min = min(summ$ess_bulk, na.rm = TRUE),
             fit_sec = secs)
}

# Observed and replicated cell statistic per draw (severity sign), before
# centring, from the internals of interaction_statistic(interaction = "item")
raw_cell_draws <- function(fit) {
  fs <- .facet_setup(fit, "id", "item", "rater", "sim")
  fr <- fs$facet
  dd <- .cond_prepare_data(fs$model, "rating", .cell_col, "id")
  cell_lab <- as.character(dd$unique_items)
  ci <- match(cell_lab, levels(fr$cell))
  layers <- list(cell = list(block = NULL, n_block = length(cell_lab),
                             split = FALSE))
  ids <- .select_draw_ids(fit, NDRAWS)
  pd <- .cond_map_draws(fs$model, ids, dd$n_cat_max, .interaction_draw,
                        person_idx = dd$person_idx, item_idx = dd$item_idx,
                        x_obs = dd$x_obs, layers = layers, gi = NULL)
  obs <- -do.call(rbind, lapply(pd, function(x) x$cell$obs))
  rep <- -do.call(rbind, lapply(pd, function(x) x$cell$rep))
  list(obs = obs, rep = rep, rater = as.character(fr$cell_facet[ci]),
       item = as.character(fr$cell_item[ci]))
}

# Summaries for both methods and both adjustments, from raw draws. The
# median_means method uses the package helpers of interaction_statistic().
method_summaries <- function(rc, a, b, truth) {
  lab <- data.frame(cell = paste(rc$item, rc$rater, sep = ":"),
                    rater = rc$rater, item = rc$item, truth = truth,
                    stringsAsFactors = FALSE)
  X <- stats::model.matrix(~ factor(a) + factor(b))
  U <- truth == 0
  B <- solve(crossprod(X[U, , drop = FALSE]), t(X[U, , drop = FALSE]))
  true_fn <- function(m) m - m[, U, drop = FALSE] %*% t(B) %*% t(X)
  off <- .median_polish_offsets(matrix(colMeans(rc$obs - rc$rep), 1),
                                a, b)[1, ]
  inputs <- list(median_means = list(obs = sweep(rc$obs, 2L, off),
                                     rep = rc$rep),
                 true = list(obs = true_fn(rc$obs), rep = true_fn(rc$rep)))
  out <- list()
  for (m in names(inputs)) for (adj in c("none", "simultaneous")) {
    s <- .interaction_summary(inputs[[m]]$obs, inputs[[m]]$rep, lab, PROB,
                              ROPE, "Bias", adj)$summary
    s$method <- m
    s$adjust <- adj
    out[[paste(m, adj)]] <- s
  }
  do.call(rbind, out)
}

run_one <- function(cond_row, rep) {
  f <- file.path(out_dir, cond_row$cell, sprintf("rep_%03d.rds", rep))
  if (file.exists(f)) return(invisible(NULL))
  seed <- 100000L * cond_row$cell_id + rep
  d <- sim_ratings(cond_row$scenario, cond_row$n, cond_row$raters, seed)
  t0 <- Sys.time()
  fit <- fit_model(bf(rating ~ 1 + item + (1 | rater) + (1 | id)), d, seed,
                   ADAPT_MAIN)
  dg <- fit_diag(fit, as.numeric(difftime(Sys.time(), t0, units = "secs")))
  t0 <- Sys.time()
  set.seed(seed)
  rc <- raw_cell_draws(fit)
  bt <- bias_table(cond_row$scenario, cond_row$raters)
  a <- match(rc$rater, rownames(bt))
  b <- match(rc$item, colnames(bt))
  truth <- bt[cbind(a, b)]
  cells <- method_summaries(rc, a, b, truth)
  dg$stat_sec <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  meta <- data.frame(cell_id = cond_row$cell, scenario = cond_row$scenario,
                     n = cond_row$n, raters = cond_row$raters, rep = rep,
                     seed = seed, stringsAsFactors = FALSE)
  res <- list(cells = cbind(meta, cells, row.names = NULL),
              diag = cbind(meta, dg, row.names = NULL))
  dir.create(dirname(f), recursive = TRUE, showWarnings = FALSE)
  saveRDS(res, f)
  invisible(NULL)
}

jobs <- expand.grid(ci = seq_len(nrow(conditions)), rep = seq_len(REPS))
cat(format(Sys.time()), "starting", nrow(jobs), "datasets on", N_WORKERS,
    "workers\n")
cl <- parallel::makePSOCKcluster(N_WORKERS, outfile = "")
pkg_dir <- getwd()
parallel::clusterCall(cl, function(dir) {
  setwd(dir)
  suppressMessages({
    devtools::load_all(".", quiet = TRUE)
    source("dev/interaction_conditional_helpers.R")
    library(brms)
  })
  NULL
}, pkg_dir)
parallel::clusterExport(cl, c(
  "smoke", "REPS", "CHAINS", "ITER", "WARMUP", "NDRAWS", "BIAS", "PROB",
  "ROPE", "ITEMS", "TAU", "ADAPT_MAIN", "out_dir", "conditions", "jobs",
  "bias_table", "sim_ratings", "fit_model", "fit_diag", "raw_cell_draws",
  "method_summaries", "run_one"))
status <- parallel::parLapplyLB(cl, seq_len(nrow(jobs)), function(j) {
  cell <- conditions$cell[jobs$ci[j]]
  t0 <- Sys.time()
  out <- tryCatch({
    run_one(conditions[jobs$ci[j], ], jobs$rep[j])
    "ok"
  }, error = function(e) paste("error:", conditionMessage(e)))
  cat(format(Sys.time()), cell, "rep", jobs$rep[j], out, "in",
      round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1),
      "min\n")
  out
}, chunk.size = 1L)
parallel::stopCluster(cl)
status <- unlist(status)
cat(format(Sys.time()), "finished.", sum(status == "ok"), "ok,",
    sum(status != "ok"), "errors\n")
if (any(status != "ok")) print(table(status[status != "ok"]))

files <- list.files(out_dir, pattern = "^rep_.*\\.rds$", recursive = TRUE,
                    full.names = TRUE)
reps <- lapply(files, readRDS)
all_res <- list(cells   = do.call(rbind, lapply(reps, `[[`, "cells")),
                diag    = do.call(rbind, lapply(reps, `[[`, "diag")),
                settings = list(reps = REPS, chains = CHAINS, iter = ITER,
                                warmup = WARMUP, ndraws = NDRAWS,
                                adapt_main = ADAPT_MAIN, bias = BIAS,
                                prob = PROB, rope = ROPE, backend = "stanli",
                                date = Sys.time()),
                session = sessionInfo())
saveRDS(all_res, file.path("dev", "results", paste0(name, ".rds")))
saveRDS(all_res, file.path("dev", "results",
                           paste0(name, "_", format(Sys.Date(), "%Y%m%d"), ".rds")))
cat("saved", length(reps), "replications\n")
