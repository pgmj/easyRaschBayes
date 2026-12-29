# Differential rater severity (interaction_statistic(interaction =
# "group")): which anchor for the one-way contrast over raters? Follows the
# rater x item runs (dev/interaction-multiplicity.qmd: median polish on the
# posterior means + simultaneous intervals is the "item" default) and the
# DIF anchor study (dev/dif-anchor-studies.qmd: Gini, applied per draw,
# is the dif_statistic() default). See dev/mfrm-tam-gap-analysis.md.
#
# Question: for each rater, the focal group's bias minus the reference
# group's bias, anchored over raters. How often are raters without
# differential severity flagged (per rater and per table), how often are
# the raters with it flagged, and how good are the estimates? With per-row
# and simultaneous intervals.
#
# Design: the rater x item design of dev/interaction_median_means_sim.R,
# with no rater x item bias, plus a person group.
#   scenario   null        no differential severity
#              one         R1 gives the focal group +1 logit higher ratings
#              two_same    R1 +1 and R2 +1
#              two_mixed   R1 +1 and R2 -1
#   n          200 and 400 persons, half in each group (random), focal
#              group theta mean +0.3 (impact)
#   raters     6 and 12; each person rated by two neighbouring raters
#              (r, r + 1 mod R)
#   items      4 criteria, rating scale model with 4 categories,
#              thresholds -1.5, 0, 1.5, item locations -0.45 to 0.45, rater
#              severities -0.5 to 0.5, theta ~ N(0, 1) (+0.3 focal)
#   Sign as interaction_statistic(): positive = the rater gives the focal
#   group higher ratings.
#
# Model (stanli, 4 chains x 1000 iterations, 500 warmup, adapt_delta 0.9,
# chains in sequence, one core per job), main effects only, group not in
# the model:  rating ~ 1 + item + (1 | rater) + (1 | id), family = acat
#
# Anchors, on NDRAWS draws of the per-rater contrast (focal minus
# reference) of observed and replicated values:
#   mean          centre on the mean over raters in each draw, observed and
#                 replicated (interaction_statistic() as built)
#   median_means  the median over raters of the posterior means of observed
#                 minus replicated, subtracted from the observed values in
#                 every draw (as the "item" default)
#   gini_draw     anchor rater chosen with the Gini criterion on the
#                 posterior means; its contrast subtracted in every draw,
#                 observed and replicated (as dif_statistic()). The anchor
#                 rater itself is 0 in every draw and not counted.
#   true          mean of the raters without differential severity per
#                 draw (benchmark)
# Each with adjust = "none" and "simultaneous" through
# .interaction_summary(). Flags as dif_statistic(), 95% intervals, ROPE 0.5.
#
# Saved per replication: one row per anchor x adjust x rater (truth,
# estimate, sd, lower, upper, rope_percentage, flag, ppp, p_adj,
# is_anchor); per fit divergences, max Rhat, min bulk ESS, fit and
# statistic time, and the Gini anchor rater.
#
# Run from the package root on the host:
#   LANG=en_US.UTF-8 LC_ALL=en_US.UTF-8 nohup Rscript dev/interaction_group_sim.R --cores=10 > dev/results/interaction_group.log 2>&1 &
# Summary:
#   LANG=en_US.UTF-8 Rscript dev/interaction_sim_summary.R interaction_group
# Smoke test (1 rep per cell, full chain settings, for timing):
#   SMOKE=1 Rscript dev/interaction_group_sim.R --cores=4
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
DSF    <- 1
IMPACT <- 0.3
PROB   <- 0.95
ROPE   <- 0.5
ITEMS  <- c("c1", "c2", "c3", "c4")
TAU    <- c(-1.5, 0, 1.5)
ADAPT_MAIN  <- 0.9

name <- if (smoke) "interaction_group_smoke" else "interaction_group"
out_dir <- file.path("dev", "results", name)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

conditions <- expand.grid(scenario = c("null", "one", "two_same", "two_mixed"),
                          n = c(200L, 400L), raters = c(6L, 12L),
                          stringsAsFactors = FALSE)
conditions$cell <- with(conditions, sprintf("%s_n%d_r%d", scenario, n, raters))
conditions$cell_id <- seq_len(nrow(conditions))

# True differential severity per rater (focal minus reference, positive =
# higher ratings for the focal group)
dsf_vector <- function(scenario, raters) {
  v <- setNames(numeric(raters), sprintf("R%d", seq_len(raters)))
  if (scenario != "null") v["R1"] <- DSF
  if (scenario == "two_same")  v["R2"] <- DSF
  if (scenario == "two_mixed") v["R2"] <- -DSF
  v
}

sim_ratings <- function(scenario, n, raters, seed) {
  set.seed(seed)
  rl <- sprintf("R%d", seq_len(raters))
  focal <- sample(rep(c(FALSE, TRUE), length.out = n))
  theta <- rnorm(n) + IMPACT * focal
  sev <- setNames(seq(-0.5, 0.5, length.out = raters), rl)
  loc <- setNames(seq(-0.45, 0.45, length.out = length(ITEMS)), ITEMS)
  dsf <- dsf_vector(scenario, raters)
  pair <- (seq_len(n) - 1L) %% raters + 1L
  d <- rbind(
    expand.grid(item = ITEMS, id = seq_len(n), stringsAsFactors = FALSE),
    expand.grid(item = ITEMS, id = seq_len(n), stringsAsFactors = FALSE)
  )
  first <- rep(c(TRUE, FALSE), each = n * length(ITEMS))
  r_idx <- ifelse(first, pair[d$id], pair[d$id] %% raters + 1L)
  d$rater <- rl[r_idx]
  eta <- theta[d$id] - loc[d$item] - sev[d$rater] +
    dsf[d$rater] * focal[d$id]
  lo <- cbind(0, eta - TAU[1], 2 * eta - TAU[1] - TAU[2],
              3 * eta - sum(TAU))
  pr <- exp(lo - apply(lo, 1, max))
  pr <- pr / rowSums(pr)
  u <- runif(nrow(pr))
  d$rating <- 1L + rowSums(u > t(apply(pr, 1, cumsum))[, 1:3, drop = FALSE])
  d$group <- factor(ifelse(focal[d$id], "focal", "reference"),
                    levels = c("reference", "focal"))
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

# Observed and replicated per-rater contrast (focal minus reference) per
# draw, before anchoring, from the internals of
# interaction_statistic(interaction = "group")
raw_group_draws <- function(fit, d) {
  fs <- .facet_setup(fit, "id", "item", "rater", "sim")
  fr <- fs$facet
  dd <- .cond_prepare_data(fs$model, "rating", .cell_col, "id")
  ci <- match(as.character(dd$unique_items), levels(fr$cell))
  facet_block <- match(fr$cell_facet[ci], fr$facet_levels)
  persons <- sort(unique(fs$model$data$id))
  gm <- .interaction_person_groups(fit, d, persons, "id", "group", "sim")
  stopifnot(identical(gm$levels, c("reference", "focal")))
  nf <- length(fr$facet_levels)
  layers <- list(facet = list(block = facet_block, n_block = nf,
                              split = TRUE))
  ids <- .select_draw_ids(fit, NDRAWS)
  pd <- .cond_map_draws(fs$model, ids, dd$n_cat_max, .interaction_draw,
                        person_idx = dd$person_idx, item_idx = dd$item_idx,
                        x_obs = dd$x_obs, layers = layers, gi = gm$index)
  con <- function(what) {
    m <- do.call(rbind, lapply(pd, function(x) x$facet[[what]]))
    m[, nf + seq_len(nf), drop = FALSE] - m[, seq_len(nf), drop = FALSE]
  }
  n <- pd[[1L]]$facet$n
  stopifnot(all(n > 0))
  list(obs = con("obs"), rep = con("rep"),
       rater = as.character(fr$facet_levels))
}

# The Gini anchor of dif_statistic(): the element whose alignment gives
# the highest Gini index of the absolute posterior mean contrasts
gini_pick <- function(diff) {
  m <- colMeans(diff)
  which.max(vapply(m, function(cc) .gini_index(abs(m - cc)), numeric(1)))
}

anchor_summaries <- function(rc, truth) {
  lab <- data.frame(rater = rc$rater, truth = truth,
                    stringsAsFactors = FALSE)
  obs <- rc$obs
  rep <- rc$rep
  U <- truth == 0
  ctr <- function(m, w) m - rowMeans(m[, w, drop = FALSE])
  off_med <- stats::median(colMeans(obs - rep))
  g <- gini_pick(obs - rep)
  inputs <- list(
    mean = list(obs = ctr(obs, TRUE), rep = ctr(rep, TRUE)),
    median_means = list(obs = obs - off_med, rep = rep),
    gini_draw = list(obs = obs - obs[, g], rep = rep - rep[, g]),
    true = list(obs = ctr(obs, U), rep = ctr(rep, U))
  )
  out <- list()
  for (m in names(inputs)) for (adj in c("none", "simultaneous")) {
    s <- .interaction_summary(inputs[[m]]$obs, inputs[[m]]$rep, lab, PROB,
                              ROPE, "Bias", adj)$summary
    s$method <- m
    s$adjust <- adj
    s$is_anchor <- m == "gini_draw" & seq_len(nrow(s)) == g
    out[[paste(m, adj)]] <- s
  }
  list(cells = do.call(rbind, out), gini_anchor = rc$rater[g],
       gini_anchor_biased = !U[g])
}

run_one <- function(cond_row, rep) {
  f <- file.path(out_dir, cond_row$cell, sprintf("rep_%03d.rds", rep))
  if (file.exists(f)) return(invisible(NULL))
  seed <- 100000L * cond_row$cell_id + rep + 50000L
  d <- sim_ratings(cond_row$scenario, cond_row$n, cond_row$raters, seed)
  t0 <- Sys.time()
  fit <- fit_model(bf(rating ~ 1 + item + (1 | rater) + (1 | id)), d, seed,
                   ADAPT_MAIN)
  dg <- fit_diag(fit, as.numeric(difftime(Sys.time(), t0, units = "secs")))
  t0 <- Sys.time()
  set.seed(seed)
  rc <- raw_group_draws(fit, d)
  truth <- unname(dsf_vector(cond_row$scenario, cond_row$raters)[rc$rater])
  as <- anchor_summaries(rc, truth)
  dg$stat_sec <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  dg$gini_anchor <- as$gini_anchor
  dg$gini_anchor_biased <- as$gini_anchor_biased
  meta <- data.frame(cell_id = cond_row$cell, scenario = cond_row$scenario,
                     n = cond_row$n, raters = cond_row$raters, rep = rep,
                     seed = seed, stringsAsFactors = FALSE)
  res <- list(cells = cbind(meta, as$cells, row.names = NULL),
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
  "smoke", "REPS", "CHAINS", "ITER", "WARMUP", "NDRAWS", "DSF", "IMPACT",
  "PROB", "ROPE", "ITEMS", "TAU", "ADAPT_MAIN", "out_dir", "conditions",
  "jobs", "dsf_vector", "sim_ratings", "fit_model", "fit_diag",
  "raw_group_draws", "gini_pick", "anchor_summaries", "run_one"))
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
                                adapt_main = ADAPT_MAIN, dsf = DSF,
                                impact = IMPACT,
                                prob = PROB, rope = ROPE, backend = "stanli",
                                date = Sys.time()),
                session = sessionInfo())
saveRDS(all_res, file.path("dev", "results", paste0(name, ".rds")))
saveRDS(all_res, file.path("dev", "results",
                           paste0(name, "_", format(Sys.Date(), "%Y%m%d"), ".rds")))
cat("saved", length(reps), "replications\n")
