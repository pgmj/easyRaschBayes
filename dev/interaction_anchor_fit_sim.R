# Anchoring rater x item bias estimates on fitted models: simulation
# (dev/mfrm-tam-gap-analysis.md, "Anchoring comparison"; table-level
# precursor dev/interaction_anchor_compare.R and dev/interaction-anchor.qmd).
#
# Question: with the anchor applied to the posterior draws of
# interaction_statistic(interaction = "item"), how often are unbiased
# rater x item cells flagged, and how often are biased cells flagged, for
# the true anchor (benchmark), mean (double centring, as built), median
# polish per draw, median polish on the posterior means, and Gini on the
# posterior means? The table-level comparison used a fixed SE rule, which
# the DIF anchor study showed can reverse the ranking of Gini and median
# anchors (dev/dif-anchor-studies.qmd, Study 1).
#
# Design: 4 scenarios x 2 sample sizes x 2 numbers of raters, REPS
# replications. Rater counts changed from 4/8 to 6/12 after the smoke test
# (user, 2026-12-16): 6 is where median polish started to work in the
# table-level comparison, 12 a larger pool with fewer ratings per cell.
#   scenario   null        no bias
#              one         R1 x c1 +1 logit (R1 more severe on c1)
#              two_same    R1 x c1 +1 and R2 x c3 +1
#              two_mixed   R1 x c1 +1 and R2 x c3 -1
#   n          200 and 400 persons
#   raters     6 and 12; each person rated by two raters, rater pairs
#              (r, r + 1 mod R) assigned in turn, so the design is connected
#   items      4 criteria, rating scale model with 4 categories,
#              thresholds -1.5, 0, 1.5, item locations -0.45 to 0.45, rater
#              severities -0.5 to 0.5, theta ~ N(0, 1)
#   Bias is on the severity scale: the cell's ratings are lower.
#
# Model (stanli, 4 chains x 1000 iterations, 500 warmup, adapt_delta 0.9,
# chains in sequence, one core per job), as in the MFRM vignette:
#   rating ~ 1 + item + (1 | rater) + (1 | id), family = acat
#
# Per fit: the conditional cell statistic of interaction_statistic() on
# NDRAWS draws, observed minus replicated per draw, severity sign, before
# any centring. Anchors, applied to these draws:
#   none          no centring (what the fitted main effects leave)
#   mean          double centring per draw (interaction_statistic() as built)
#   median_draw   stats::medpolish() residuals in each draw
#   median_means  medpolish() on the posterior means; its row, column and
#                 overall effects subtracted from every draw
#   gini_means    Gini anchor (Strobl et al., 2021) alternately on columns
#                 and rows of the posterior means; the offsets subtracted
#                 from every draw (as dif_statistic(): anchor chosen on the
#                 means, used in every draw)
#   true          additive fit (rater + item) on the unbiased cells only,
#                 per draw (benchmark; equals mean in the null scenario)
# Flags as dif_statistic(), 95% intervals, ROPE 0.5.
#
# Saved per replication, one row per anchor x cell: truth, estimate,
# lower, upper, flag; plus per fit divergences, max Rhat, min bulk ESS, fit
# time and statistic time.
#
# Run from the package root on the host:
#   LANG=en_US.UTF-8 LC_ALL=en_US.UTF-8 nohup Rscript dev/interaction_anchor_fit_sim.R --cores=10 > dev/results/interaction_anchor_fit.log 2>&1 &
# Smoke test (1 rep per cell, full chain settings, for timing):
#   SMOKE=1 Rscript dev/interaction_anchor_fit_sim.R --cores=4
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

out_dir <- file.path("dev", "results",
                     if (smoke) "interaction_anchor_fit_smoke"
                     else "interaction_anchor_fit")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

conditions <- expand.grid(scenario = c("null", "one", "two_same", "two_mixed"),
                          n = c(200L, 400L), raters = c(6L, 12L),
                          stringsAsFactors = FALSE)
conditions$cell <- with(conditions, sprintf("%s_n%d_r%d", scenario, n, raters))
conditions$cell_id <- seq_len(nrow(conditions))

# True bias per rater x item cell (severity sign), named "item:rater" as
# the cell labels of interaction_statistic()
bias_table <- function(scenario, raters) {
  rl <- sprintf("R%d", seq_len(raters))
  b <- matrix(0, raters, length(ITEMS), dimnames = list(rl, ITEMS))
  if (scenario != "null") b["R1", "c1"] <- BIAS
  if (scenario == "two_same")  b["R2", "c3"] <- BIAS
  if (scenario == "two_mixed") b["R2", "c3"] <- -BIAS
  b
}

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
  # Rating scale model, 4 categories: P(x) prop. to exp(sum_{j<=x}(eta - tau_j))
  lo <- cbind(0, eta - TAU[1], 2 * eta - TAU[1] - TAU[2],
              3 * eta - sum(TAU))
  pr <- exp(lo - apply(lo, 1, max))
  pr <- pr / rowSums(pr)
  u <- runif(nrow(pr))
  d$rating <- 1L + rowSums(u > t(apply(pr, 1, cumsum))[, 1:3, drop = FALSE])
  d$id <- factor(d$id)
  d
}

ADAPT_DELTA <- 0.9
fit_args <- list(chains = CHAINS, cores = 1, iter = ITER, warmup = WARMUP,
                 backend = "stanli", refresh = 0, show_messages = FALSE,
                 silent = 2, control = list(adapt_delta = ADAPT_DELTA))

# Observed minus replicated cell statistic per draw (severity sign), before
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
  list(diff = obs - rep, rater = fr$cell_facet[ci], item = fr$cell_item[ci],
       cell = cell_lab)
}

gini_index <- function(x) {
  k <- length(x); s <- sum(x)
  if (!is.finite(s) || s <= 0) return(0)
  2 * sum(seq_len(k) * sort(x)) / (k * s) - (k + 1) / k
}
gini_centre <- function(d) {
  crit <- vapply(seq_along(d), function(a) gini_index(abs(d - d[a])),
                 numeric(1))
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

# Anchored draws (draws x cells) for each method
anchor_draws <- function(diff, a, b, truth) {
  idx <- cbind(a, b)
  to_mat <- function(v) {
    m <- matrix(NA_real_, max(a), max(b))
    m[idx] <- v
    m
  }
  mp_resid <- function(v) {
    suppressWarnings(stats::medpolish(to_mat(v), trace.iter = FALSE,
                                      maxiter = 50))$residuals[idx]
  }
  means <- colMeans(diff)
  off_median <- means - mp_resid(means)
  off_gini <- means - gini_polish(to_mat(means))[idx]
  X <- stats::model.matrix(~ factor(a) + factor(b))
  U <- truth == 0
  B <- solve(crossprod(X[U, , drop = FALSE]), t(X[U, , drop = FALSE]))
  list(
    none         = diff,
    mean         = .double_centre(diff, a, b),
    median_draw  = t(apply(diff, 1, mp_resid)),
    median_means = sweep(diff, 2, off_median),
    gini_means   = sweep(diff, 2, off_gini),
    true         = diff - diff[, U, drop = FALSE] %*% t(B) %*% t(X)
  )
}

run_one <- function(cond_row, rep) {
  f <- file.path(out_dir, cond_row$cell, sprintf("rep_%03d.rds", rep))
  if (file.exists(f)) return(invisible(NULL))
  seed <- 100000L * cond_row$cell_id + rep
  d <- sim_ratings(cond_row$scenario, cond_row$n, cond_row$raters, seed)
  t0 <- Sys.time()
  fit <- do.call(brm, c(list(formula = bf(rating ~ 1 + item + (1 | rater) +
                                            (1 | id)),
                             data = d, family = acat(), seed = seed),
                        fit_args))
  fit_sec <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  t0 <- Sys.time()
  set.seed(seed)
  rc <- raw_cell_draws(fit)
  stat_sec <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  bt <- bias_table(cond_row$scenario, cond_row$raters)
  a <- match(rc$rater, rownames(bt))
  b <- match(rc$item, colnames(bt))
  truth <- bt[cbind(a, b)]
  an <- anchor_draws(rc$diff, a, b, truth)
  rows <- lapply(names(an), function(m) {
    s <- .summarise_dif_draws(an[[m]], prob = PROB, rope = ROPE)
    data.frame(anchor = m, cell = rc$cell, rater = rc$rater, item = rc$item,
               truth = truth, estimate = s$estimate, lower = s$lower,
               upper = s$upper, flag = s$flag, stringsAsFactors = FALSE)
  })
  np <- nuts_params(fit)
  summ <- posterior::summarise_draws(posterior::as_draws_df(fit),
                                     "rhat", "ess_bulk")
  meta <- data.frame(cell_id = cond_row$cell, scenario = cond_row$scenario,
                     n = cond_row$n, raters = cond_row$raters, rep = rep,
                     seed = seed, stringsAsFactors = FALSE)
  res <- list(
    cells = cbind(meta, do.call(rbind, rows), row.names = NULL),
    diag = cbind(meta, data.frame(
      divergent = sum(np$Value[np$Parameter == "divergent__"]),
      rhat_max = max(summ$rhat, na.rm = TRUE),
      ess_bulk_min = min(summ$ess_bulk, na.rm = TRUE),
      fit_sec = fit_sec, stat_sec = stat_sec))
  )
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
  "ROPE", "ITEMS", "TAU", "ADAPT_DELTA", "out_dir", "conditions", "jobs",
  "fit_args", "bias_table", "sim_ratings", "raw_cell_draws", "gini_index",
  "gini_centre", "gini_polish", "anchor_draws", "run_one"))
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
all_res <- list(cells = do.call(rbind, lapply(reps, `[[`, "cells")),
                diag  = do.call(rbind, lapply(reps, `[[`, "diag")),
                settings = list(reps = REPS, chains = CHAINS, iter = ITER,
                                warmup = WARMUP, ndraws = NDRAWS,
                                adapt_delta = ADAPT_DELTA, bias = BIAS,
                                prob = PROB, rope = ROPE, backend = "stanli",
                                date = Sys.time()),
                session = sessionInfo())
name <- if (smoke) "interaction_anchor_fit_smoke" else "interaction_anchor_fit"
saveRDS(all_res, file.path("dev", "results", paste0(name, ".rds")))
saveRDS(all_res, file.path("dev", "results",
                           paste0(name, "_", format(Sys.Date(), "%Y%m%d"), ".rds")))
cat("saved", length(reps), "replications\n")
