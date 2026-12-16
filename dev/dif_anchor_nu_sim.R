# Anchoring non-uniform DIF in a Bayesian PCM: simulation
# (dev/dif-anchor-plan.md). Follow-up to dev/dif_anchor_sim.R, which
# covered uniform DIF only.
#
# Questions:
#   1. Does the Gini anchor, chosen on the posterior means of the item mean
#      threshold DIF and applied with .apply_dif_anchor(), keep its uniform
#      DIF behaviour (Type I error rate at or below the true anchor, power
#      close to it) when DIF is in the thresholds?
#   2. Does it still work when DIF is in one threshold only, so that the
#      item mean DIF is half the threshold DIF?
#   3. Type I error rate and power of the anchor-free spacing contrasts.
#
# Design: 3 scenarios x 2 test lengths, n = 400 (200 per group), REPS
# replications.
#   scenario  null    no DIF
#             shift   I1, I2: both thresholds 0.8 lower for the focal group
#                     (= uniform DIF of 0.8)
#             onethr  I1, I2: first threshold 0.8 lower for the focal group,
#                     second unchanged (item mean DIF 0.4, spacing +0.8)
#   items     6 and 10, 3 categories (brms codes 1-3), thresholds evenly
#             spaced, first from -1.5 to 0.5, second from -0.5 to 1.5
#   impact    0.3 (focal group mean), theta ~ N(mean, 1)
#   Generator as in dev/dif_anchor_sim.R. Positive DIF = threshold lower
#   (easier) for the focal group, as in dif_statistic().
#
# Model: the dif_statistic(dif_type = "non-uniform") model,
#   response | thres(gr = difitemgroup) ~ 1 + (1 | id),
#   brms default priors, stanli backend, 4 chains x 1000 iterations, 500
#   warmup, adapt_delta 0.9, chains in sequence, one core per job.
#   DIF and spacing draws come from the package's own
#   .extract_dif_threshold(); anchors use .apply_dif_anchor().
# Anchors:
#   mean    mean of all items, exact per draw (the current default)
#   true    the DIF-free items (not defined in the null scenario)
#   gini    one item, chosen by the Gini criterion on the posterior means
#           of the item mean DIF, then used for every draw
# Flags as dif_statistic(), 95% intervals, ROPE 0.5. Saved per anchor at
# two levels: threshold (as dif_statistic() reports) and item (mean of the
# item's threshold DIF per draw). Spacing contrasts saved once per fit.
#
# Run from the package root on the host:
#   LANG=en_US.UTF-8 LC_ALL=en_US.UTF-8 nohup Rscript dev/dif_anchor_nu_sim.R --cores=10 > dev/results/dif_anchor_nu_sim.log 2>&1 &
# Smoke test (1 rep per cell, full chain settings, for timing):
#   SMOKE=1 Rscript dev/dif_anchor_nu_sim.R --cores=4
# Workers: --cores=N, else NCORES, else 10 (smoke 4). Each replication is
# saved on its own, so an interrupted run resumes where it stopped.
# Socket (PSOCK) cluster, not mclapply: forking crashed on macOS.

stopifnot(file.exists("DESCRIPTION"),
          read.dcf("DESCRIPTION")[, "Package"] == "easyRaschBayes")
smoke <- Sys.getenv("SMOKE") == "1"

suppressMessages({
  devtools::load_all(".", quiet = TRUE)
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
IMPACT <- 0.3
DIF    <- 0.8
PROB   <- 0.95
ROPE   <- 0.5
N      <- 400L

out_dir <- file.path("dev", "results",
                     if (smoke) "dif_anchor_nu_sim_smoke" else "dif_anchor_nu_sim")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

conditions <- expand.grid(scenario = c("null", "shift", "onethr"),
                          k = c(6L, 10L), stringsAsFactors = FALSE)
conditions$n <- N
conditions$cell <- with(conditions, sprintf("%s_n%d_k%d", scenario, n, k))
conditions$cell_id <- seq_len(nrow(conditions))

# k x 2 matrix of threshold DIF (positive = lower for the focal group)
dif_matrix <- function(scenario, k) {
  d <- matrix(0, k, 2)
  if (scenario == "shift")  d[1:2, ] <- DIF
  if (scenario == "onethr") d[1:2, 1] <- DIF
  d
}

sim_pcm_nu <- function(difm, n, seed) {
  set.seed(seed)
  k <- nrow(difm)
  items <- sprintf("I%02d", seq_len(k))
  grp <- rep(c("ref", "foc"), each = n / 2)
  theta <- rnorm(n, ifelse(grp == "foc", IMPACT, 0))
  tau <- cbind(seq(-1.5, 0.5, length.out = k), seq(-0.5, 1.5, length.out = k))
  d <- expand.grid(id = seq_len(n), item = items, stringsAsFactors = FALSE)
  g <- as.numeric(grp[d$id] == "foc")
  ii <- match(d$item, items)
  t1 <- tau[ii, 1] - g * difm[ii, 1]
  t2 <- tau[ii, 2] - g * difm[ii, 2]
  # PCM with 3 categories: P(x) proportional to exp(sum_{j<=x} (theta - tau_j))
  l1 <- theta[d$id] - t1
  l2 <- l1 + theta[d$id] - t2
  pr <- cbind(1, exp(l1), exp(l2))
  pr <- pr / rowSums(pr)
  u <- runif(nrow(pr))
  d$response <- 1L + (u > pr[, 1]) + (u > pr[, 1] + pr[, 2])
  # As dif_statistic(): labels from indices, group 1 = reference
  d$difitemgroup <- factor(paste0("i", ii, "g", 1L + g))
  d
}

ADAPT_DELTA <- 0.9
fit_args <- list(chains = CHAINS, cores = 1, iter = ITER, warmup = WARMUP,
                 backend = "stanli", refresh = 0, show_messages = FALSE,
                 silent = 2, control = list(adapt_delta = ADAPT_DELTA))

fit_nu <- function(d, seed) {
  f <- bf(response | thres(gr = difitemgroup) ~ 1 + (1 | id))
  t0 <- Sys.time()
  fit <- do.call(brm, c(list(formula = f, data = d, family = acat(),
                             seed = seed), fit_args))
  sec <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  items <- sort(unique(d$item))
  info <- .extract_dif_threshold(as_draws_df(fit), items)
  np <- nuts_params(fit)
  summ <- posterior::summarise_draws(posterior::as_draws_df(fit),
                                     "rhat", "ess_bulk")
  list(info = info,
       diag = data.frame(divergent = sum(np$Value[np$Parameter == "divergent__"]),
                         rhat_max = max(summ$rhat, na.rm = TRUE),
                         ess_bulk_min = min(summ$ess_bulk, na.rm = TRUE),
                         fit_sec = sec))
}

gini_index <- function(x) {         # as easyRasch2:::.gini_index
  k <- length(x); s <- sum(x)
  if (!is.finite(s) || s <= 0) return(NA_real_)
  2 * sum(seq_len(k) * sort(x)) / (k * s) - (k + 1) / k
}
gini_pick <- function(dvec) {
  which.max(vapply(dvec, function(cc) gini_index(abs(dvec - cc)), numeric(1)))
}

item_mean_draws <- function(m, col_items, items) {
  out <- vapply(items, function(it) rowMeans(m[, col_items == it, drop = FALSE]),
                numeric(nrow(m)))
  colnames(out) <- items
  out
}

summ_rows <- function(m, level, anchor, items, thresholds, truth) {
  s <- .summarise_dif_draws(m, prob = PROB, rope = ROPE)
  data.frame(level = level, anchor = anchor, item = items,
             threshold = thresholds, truth = truth,
             estimate = s$estimate, lower = s$lower, upper = s$upper,
             flag = s$flag, stringsAsFactors = FALSE)
}

anchor_rows <- function(info, difm) {
  m <- info$draws_mat
  col_items <- info$labels$item
  thr <- info$labels$threshold
  items <- unique(col_items)
  k <- length(items)
  truth_thr <- difm[cbind(match(col_items, items), as.integer(thr))]
  truth_item <- rowMeans(difm)
  clean <- items[truth_item == 0 & rowSums(abs(difm)) == 0]
  anchors <- list(mean = NULL)
  if (length(clean) < k) anchors$true <- clean
  gi <- items[gini_pick(colMeans(item_mean_draws(m, col_items, items)))]
  anchors$gini <- gi
  rows <- list(); imp <- list()
  for (a in names(anchors)) {
    if (is.null(anchors[[a]])) {
      ma <- m; ia <- info$impact
    } else {
      an <- .apply_dif_anchor(m, info$impact, col_items, anchors[[a]])
      ma <- an$draws_mat; ia <- an$impact
    }
    rows[[length(rows) + 1L]] <- summ_rows(ma, "threshold", a, col_items,
                                           thr, truth_thr)
    rows[[length(rows) + 1L]] <- summ_rows(
      item_mean_draws(ma, col_items, items), "item", a, items, NA, truth_item)
    imp[[a]] <- data.frame(
      anchor = a, gini_item = if (a == "gini") gi else NA,
      impact = mean(ia),
      impact_lower = unname(quantile(ia, (1 - PROB) / 2)),
      impact_upper = unname(quantile(ia, 1 - (1 - PROB) / 2)),
      stringsAsFactors = FALSE)
  }
  sp <- NULL
  if (!is.null(info$spacing_draws)) {
    sl <- info$spacing_labels
    sp <- summ_rows(info$spacing_draws, "spacing", "none", sl$item,
                    sl$thresholds,
                    difm[match(sl$item, items), 1] - difm[match(sl$item, items), 2])
  }
  list(items = do.call(rbind, c(rows, list(sp))),
       impact = do.call(rbind, imp))
}

run_one <- function(cond_row, rep) {
  f <- file.path(out_dir, cond_row$cell, sprintf("rep_%03d.rds", rep))
  if (file.exists(f)) return(invisible(NULL))
  seed <- 100000L * (cond_row$cell_id + 20L) + rep
  difm <- dif_matrix(cond_row$scenario, cond_row$k)
  d <- sim_pcm_nu(difm, cond_row$n, seed)
  fm <- fit_nu(d, seed)
  ar <- anchor_rows(fm$info, difm)
  meta <- data.frame(cell = cond_row$cell, scenario = cond_row$scenario,
                     n = cond_row$n, k = cond_row$k, rep = rep, seed = seed,
                     stringsAsFactors = FALSE)
  res <- list(items  = cbind(meta, ar$items, row.names = NULL),
              impact = cbind(meta, ar$impact, row.names = NULL),
              diag   = cbind(meta, fm$diag, row.names = NULL))
  dir.create(dirname(f), recursive = TRUE, showWarnings = FALSE)
  saveRDS(res, f)
  invisible(NULL)
}

jobs <- expand.grid(ci = seq_len(nrow(conditions)), rep = seq_len(REPS))
cat(format(Sys.time()), "starting", nrow(jobs), "datasets (1 fit each) on",
    N_WORKERS, "workers\n")
cl <- parallel::makePSOCKcluster(N_WORKERS, outfile = "")
pkg_dir <- getwd()
parallel::clusterCall(cl, function(dir) {
  setwd(dir)
  suppressMessages({
    devtools::load_all(".", quiet = TRUE)
    library(brms)
  })
  NULL
}, pkg_dir)
parallel::clusterExport(cl, c(
  "smoke", "REPS", "CHAINS", "ITER", "WARMUP", "IMPACT", "DIF", "PROB",
  "ROPE", "N", "ADAPT_DELTA", "out_dir", "conditions", "jobs", "fit_args",
  "dif_matrix", "sim_pcm_nu", "fit_nu", "gini_index", "gini_pick",
  "item_mean_draws", "summ_rows", "anchor_rows", "run_one"))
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
all_res <- list(items  = do.call(rbind, lapply(reps, `[[`, "items")),
                impact = do.call(rbind, lapply(reps, `[[`, "impact")),
                diag   = do.call(rbind, lapply(reps, `[[`, "diag")),
                settings = list(reps = REPS, chains = CHAINS, iter = ITER,
                                warmup = WARMUP, adapt_delta = ADAPT_DELTA,
                                impact = IMPACT, dif = DIF, n = N,
                                prob = PROB, rope = ROPE, backend = "stanli",
                                date = Sys.time()),
                session = sessionInfo())
name <- if (smoke) "dif_anchor_nu_sim_smoke" else "dif_anchor_nu_sim"
saveRDS(all_res, file.path("dev", "results", paste0(name, ".rds")))
saveRDS(all_res, file.path("dev", "results",
                           paste0(name, "_", format(Sys.Date(), "%Y%m%d"), ".rds")))
cat("saved", length(reps), "replications\n")
