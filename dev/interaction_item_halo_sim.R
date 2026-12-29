# Rater x item bias, interaction_statistic(interaction = "item"), with a halo
# in the ratings (audit 2026-12-27, see dev/mfrm-tam-gap-analysis.md). The
# earlier runs (dev/interaction_median_means_sim.R) had no halo, but a halo
# term is recommended for rater data.
#
# Questions: with a halo of SD 0.6 for all raters, how often are cells without
# bias flagged, how often is a bias of 1 logit flagged and how large is the
# error, for models with (arm halo_term) and without (arm no_term)
# (1 | rater:id)?
#
# Design as before: 4 items, 4 categories, two neighbouring raters per person,
# rater severities -0.5 to 0.5, 200 and 400 persons, 6 and 12 raters.
# Scenarios null and one (R1 x c1 +1 logit, lower ratings). 8 datasets per
# replication and two models each, 16 conditions.
#
# Anchors: median_means (the package: median polish of the posterior means)
# and true (an additive fit to the cells without bias, in each draw), each
# with per-cell and simultaneous intervals, from 500 draws (1000 in the
# earlier runs), because the statistic is slow with a halo term.
#
# Run from the package root on the host:
#   LANG=en_US.UTF-8 LC_ALL=en_US.UTF-8 nohup Rscript dev/interaction_item_halo_sim.R --cores=10 > dev/results/interaction_item_halo.log 2>&1 &
# Options: --cores=N (default 10), --reps=N per condition (default 100).
#   --reps=0 only combines saved fits.
# Smoke test: SMOKE=1 Rscript dev/interaction_item_halo_sim.R --cores=4 --reps=1
# Each fit is saved, so an interrupted run continues where it stopped.

stopifnot(file.exists("DESCRIPTION"),
          read.dcf("DESCRIPTION")[, "Package"] == "easyRaschBayes")
args <- commandArgs(trailingOnly = TRUE)
int_arg <- function(name, default, min) {
  a <- grep(paste0("^--", name, "="), args, value = TRUE)
  if (!length(a)) return(default)
  v <- suppressWarnings(as.integer(sub("^[^=]*=", "", a[1])))
  if (is.na(v) || v < min) stop("--", name, " must be an integer >= ", min)
  v
}
CORES   <- int_arg("cores", 10L, 1L)
REPS    <- int_arg("reps", 100L, 0L)
smoke   <- nzchar(Sys.getenv("SMOKE"))
CHAINS  <- if (smoke) 2L else 4L
ITER    <- if (smoke) 300L else 1000L
WARMUP  <- if (smoke) 150L else 500L
HALO_SD <- 0.6
PROB    <- 0.95
ROPE    <- 0.5
ITEMS   <- c("c1", "c2", "c3", "c4")
TAU     <- c(-1.5, 0, 1.5)
NDRAWS  <- if (smoke) 100L else 500L
BIAS    <- 1
name <- if (smoke) "interaction_item_halo_smoke" else "interaction_item_halo"
out_dir <- file.path("dev", "results", name)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
suppressMessages({ devtools::load_all(".", quiet = TRUE); library(brms) })

conditions <- expand.grid(scenario = c("null", "one"), n = c(200L, 400L),
                          raters = c(6L, 12L), stringsAsFactors = FALSE)
conditions$data_id <- seq_len(nrow(conditions))
conditions <- merge(conditions, data.frame(arm = c("halo_term", "no_term")),
                    by = NULL)
conditions$cell_id <- with(conditions, sprintf("%s_n%d_r%d_%s", scenario, n,
                                               raters, arm))
bias_table <- function(scenario, raters) {
  b <- matrix(0, raters, length(ITEMS),
              dimnames = list(sprintf("R%d", seq_len(raters)), ITEMS))
  if (scenario == "one") b["R1", "c1"] <- BIAS
  b
}

# Ratings from a rating scale model. b: raters x items bias on the severity
# scale (positive = lower ratings), dsf: extra leniency per rater toward the
# focal group (positive = higher ratings), halo_sd: SD of one effect per
# rater x person. With halo_sd = 0 no random numbers are drawn for it.
gen_ratings <- function(theta, focal, raters, b, dsf, halo_sd) {
  n <- length(theta)
  rl <- sprintf("R%d", seq_len(raters))
  sev <- setNames(seq(-0.5, 0.5, length.out = raters), rl)
  loc <- setNames(seq(-0.45, 0.45, length.out = length(ITEMS)), ITEMS)
  pair <- (seq_len(n) - 1L) %% raters + 1L
  one <- expand.grid(item = ITEMS, id = seq_len(n), stringsAsFactors = FALSE)
  d <- rbind(one, one)
  first <- rep(c(TRUE, FALSE), each = nrow(one))
  d$rater <- rl[ifelse(first, pair[d$id], pair[d$id] %% raters + 1L)]
  eta <- theta[d$id] - loc[d$item] - sev[d$rater] -
    b[cbind(d$rater, d$item)] + dsf[d$rater] * focal[d$id]
  if (halo_sd > 0) {
    h <- matrix(rnorm(2 * n, 0, halo_sd), n)
    eta <- eta + h[cbind(d$id, ifelse(first, 1L, 2L))]
  }
  lo <- cbind(0, eta - TAU[1], 2 * eta - TAU[1] - TAU[2], 3 * eta - sum(TAU))
  pr <- exp(lo - apply(lo, 1, max))
  pr <- pr / rowSums(pr)
  u <- runif(nrow(pr))
  d$rating <- 1L + rowSums(u > t(apply(pr, 1, cumsum))[, 1:3, drop = FALSE])
  d$id <- factor(d$id)
  d
}

fit_diag <- function(fit, secs) {
  np <- nuts_params(fit)
  sm <- posterior::summarise_draws(posterior::as_draws_df(fit), "rhat",
                                   "ess_bulk")
  data.frame(divergent = sum(np$Value[np$Parameter == "divergent__"]),
             rhat_max = max(sm$rhat, na.rm = TRUE),
             ess_bulk_min = min(sm$ess_bulk, na.rm = TRUE), fit_sec = secs)
}

rep_file <- function(cell_id, rep) {
  file.path(out_dir, cell_id, sprintf("rep_%03d.rds", rep))
}
run_one <- function(cond, rep) {
  seed <- 100000L * cond$data_id + rep + 70000L
  set.seed(seed)
  b <- bias_table(cond$scenario, cond$raters)
  d <- gen_ratings(rnorm(cond$n), logical(cond$n), cond$raters, b,
                   setNames(numeric(cond$raters), rownames(b)), HALO_SD)
  f <- if (cond$arm == "halo_term") {
    bf(rating ~ 1 + item + (1 | rater) + (1 | id) + (1 | rater:id))
  } else bf(rating ~ 1 + item + (1 | rater) + (1 | id))
  t0 <- Sys.time()
  fit <- brm(f, data = d, family = acat(), seed = seed, chains = CHAINS,
             cores = 1, iter = ITER, warmup = WARMUP, backend = "stanli",
             refresh = 0, silent = 2, control = list(adapt_delta = 0.9))
  dg <- fit_diag(fit, as.numeric(difftime(Sys.time(), t0, units = "secs")))
  dg$halo_sd <- if (cond$arm == "halo_term") {
    v <- VarCorr(fit)
    v[[setdiff(names(v), c("id", "rater"))]]$sd[1, "Estimate"]
  } else NA_real_
  t0 <- Sys.time()
  set.seed(seed)
  st <- suppressMessages(interaction_statistic(fit, facet_var = rater,
                                               ndraws_use = NDRAWS))
  dg$stat_sec <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  s <- st$summary
  rl <- as.character(s$rater)
  il <- as.character(s$item)
  truth <- b[cbind(rl, il)]
  X <- model.matrix(~ factor(rl) + factor(il))
  U <- truth == 0
  H <- X %*% solve(crossprod(X[U, ]), t(X[U, ]))
  dr <- list(median_means = st$draws,
             true = st$draws - st$draws[, U] %*% t(H))
  lab <- data.frame(rater = rl, item = il, truth = truth)
  cells <- do.call(rbind, lapply(names(dr), function(m) {
    do.call(rbind, lapply(c("none", "simultaneous"), function(adj) {
      cbind(as.data.frame(.draws_summary(dr[[m]], lab, PROB, ROPE, "Bias",
                                         adj)), anchor = m, adjust = adj)
    }))
  }))
  # The package's own simultaneous interval, as a check of the lines above
  own <- subset(cells, anchor == "median_means" & adjust == "simultaneous")
  stopifnot(isTRUE(all.equal(own$lower, s$lower)))
  meta <- data.frame(cond[c("cell_id", "scenario", "n", "raters", "arm")],
                     rep = rep, row.names = NULL)
  out <- list(cells = cbind(meta, cells, row.names = NULL),
              diag = cbind(meta, dg, row.names = NULL))
  file <- rep_file(cond$cell_id, rep)
  dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
  saveRDS(out, file)
}

# Replications in the outer loop, so a partial run covers every condition
jobs <- expand.grid(ci = seq_len(nrow(conditions)), rep = seq_len(REPS))
if (nrow(jobs)) {
  jobs <- jobs[!file.exists(rep_file(conditions$cell_id[jobs$ci], jobs$rep)), ]
}
cat(format(Sys.time()), nrow(jobs), "fits to do on", CORES, "workers\n")
if (nrow(jobs)) {
  cl <- parallel::makePSOCKcluster(min(CORES, nrow(jobs)), outfile = "")
  parallel::clusterExport(cl, setdiff(ls(globalenv()), c("cl", "args")))
  invisible(parallel::clusterCall(cl, function(dir) {
    setwd(dir)
    suppressMessages({ devtools::load_all(".", quiet = TRUE); library(brms) })
    NULL
  }, getwd()))
  status <- unlist(parallel::parLapplyLB(cl, seq_len(nrow(jobs)), function(j) {
    cond <- conditions[jobs$ci[j], ]
    t0 <- Sys.time()
    out <- tryCatch({ run_one(cond, jobs$rep[j]); "ok" },
                    error = function(e) paste("error:", conditionMessage(e)))
    cat(format(Sys.time()), cond$cell_id, "rep", jobs$rep[j], out, "in",
        round(as.numeric(difftime(Sys.time(), t0, units = "secs"))), "s\n")
    out
  }, chunk.size = 1L))
  parallel::stopCluster(cl)
  cat(format(Sys.time()), sum(status == "ok"), "ok,", sum(status != "ok"),
      "errors\n")
  if (any(status != "ok")) print(table(status[status != "ok"]))
}

files <- list.files(out_dir, pattern = "^rep_.*[.]rds$", recursive = TRUE,
                    full.names = TRUE)
if (!length(files)) quit(save = "no")
reps <- lapply(files, readRDS)
res <- list(cells = do.call(rbind, lapply(reps, `[[`, "cells")),
            diag = do.call(rbind, lapply(reps, `[[`, "diag")),
            settings = list(reps = REPS, chains = CHAINS, iter = ITER,
                            warmup = WARMUP, halo_sd = HALO_SD, prob = PROB,
                            rope = ROPE, backend = "stanli",
                            date = Sys.time()),
            session = sessionInfo())
saveRDS(res, file.path("dev", "results", paste0(name, ".rds")))
saveRDS(res, file.path("dev", "results",
                       paste0(name, "_", format(Sys.Date(), "%Y%m%d"), ".rds")))
cat("saved", length(reps), "fits\n")

# Quick summary, to check the run. The results go in
# dev/interaction-multiplicity.qmd.
x <- res$cells
x$flagged <- x$flag %in% c("Bias detected", "Bias likely")
z <- subset(x, truth == 0)
cat("\nCells without bias flagged (%), per-cell intervals\n")
i <- z$adjust == "none"
print(round(100 * tapply(z$flagged[i], z[i, c("cell_id", "anchor")], mean), 1))
cat("\nTables with a false flag (%), simultaneous intervals\n")
ff <- aggregate(flagged ~ cell_id + anchor + rep, z[!i, ], any)
print(round(100 * tapply(ff$flagged, ff[c("cell_id", "anchor")], mean)))
bi <- subset(x, truth != 0 & adjust == "simultaneous")
if (nrow(bi)) {
  cat("\nBiased cell: flagged (%) and mean error\n")
  print(round(100 * tapply(bi$flagged, bi[c("cell_id", "anchor")], mean)))
  print(round(tapply(bi$estimate - bi$truth, bi[c("cell_id", "anchor")],
                     mean), 2))
}
cat("\nFits\n")
print(aggregate(cbind(divergent > 0, rhat_max > 1.01, rhat_max, fit_sec,
                      stat_sec) ~ cell_id, res$diag, mean), digits = 2)
