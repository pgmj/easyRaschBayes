# Anchoring uniform DIF in a Bayesian PCM: simulation (dev/dif-anchor-plan.md,
# step 3). Follows the prototypes in dev/dif_anchor_proto/.
#
# Questions:
#   1. With the anchor applied to the posterior draws, how often are
#      DIF-free items flagged, and how often are DIF items flagged, for the
#      true anchor (benchmark), the median item DIF per draw, and the Gini
#      anchor point (Strobl et al., 2021) chosen on the posterior means?
#      The mean of all items, centred exactly per draw, is kept as a
#      reference row (no extra fit).
#   2. Does fitting DIF as fixed item x group effects instead of item random
#      slopes reduce the shrinkage of DIF, and is that worth the fit time?
#
# Design: 3 scenarios x 2 sample sizes x 2 test lengths, REPS replications.
#   scenario  null        no DIF
#             unbalanced  I1, I2 +0.8 (easier for the focal group)
#             balanced    I1 +0.8, I2 -0.8
#   n         400 and 800 persons, half in each group
#   items     6 and 10, 3 categories (brms codes 1-3), thresholds evenly
#             spaced, first from -1.5 to 0.5, second from -0.5 to 1.5
#   impact    0.3 (focal group mean), theta ~ N(mean, 1)
#   With 2 DIF items, DIF is in 33% (6 items) or 20% (10 items) of items.
#
# Models (both fitted to every dataset, stanli backend, 4 chains x 1000
# iterations, 500 warmup, adapt_delta 0.9, chains in sequence, one core
# per job):
#   slopes  response | thres(gr = item) ~ 1 + (1 | id) + g + (0 + g | item),
#           brms default priors (= dif_statistic(), dif_type = "uniform")
#   fixed   response | thres(gr = item) ~ 1 + (1 | id) + g + dif1 + ... +
#           difK (item x group dummies for all items), normal(0, 1) on the
#           dummies, normal(0, 2) on g
# Anchors, applied per draw to the DIF draws of each model:
#   mean    mean of all items (reference row)
#   true    the DIF-free items (benchmark; not defined in the null scenario,
#           where the mean of all items is the true anchor)
#   median  the median item DIF in each draw
#   gini    one item, chosen by the Gini criterion on the posterior means,
#           then used for every draw (= anchor_items with one item)
# Flags as dif_statistic(), 95% intervals, ROPE 0.5:
#   "DIF detected", "DIF likely", "Negligible", "Inconclusive".
#
# Saved per replication, one row per model x anchor x item: estimate,
# lower, upper, flag, impact (mean and interval), plus per model the
# divergences, max Rhat, min bulk ESS and fit time.
#
# Run from the package root on the host:
#   LANG=en_US.UTF-8 LC_ALL=en_US.UTF-8 nohup Rscript dev/dif_anchor_sim.R --cores=10 > dev/results/dif_anchor_sim.log 2>&1 &
# Smoke test (1 rep per cell, full chain settings, for timing):
#   SMOKE=1 Rscript dev/dif_anchor_sim.R --cores=4
# Workers: --cores=N, else NCORES, else 10 (smoke 4). Each replication is
# saved on its own, so an interrupted run resumes where it stopped.
# The workers are a socket (PSOCK) cluster, not forked processes: forking
# with mclapply() crashed on macOS on 2026-12-09 (objc fork-safety check).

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

out_dir <- file.path("dev", "results",
                     if (smoke) "dif_anchor_sim_smoke" else "dif_anchor_sim")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

conditions <- expand.grid(scenario = c("null", "unbalanced", "balanced"),
                          n = c(400L, 800L), k = c(6L, 10L),
                          stringsAsFactors = FALSE)
conditions$cell <- with(conditions, sprintf("%s_n%d_k%d", scenario, n, k))
conditions$cell_id <- seq_len(nrow(conditions))

dif_vector <- function(scenario, k) {
  d <- rep(0, k)
  if (scenario == "unbalanced") d[1:2] <- c(DIF, DIF)
  if (scenario == "balanced")   d[1:2] <- c(DIF, -DIF)
  d
}

sim_pcm <- function(dif, n, seed) {
  set.seed(seed)
  k <- length(dif)
  items <- sprintf("I%02d", seq_len(k))
  grp <- rep(c("ref", "foc"), each = n / 2)
  theta <- rnorm(n, ifelse(grp == "foc", IMPACT, 0))
  tau <- cbind(seq(-1.5, 0.5, length.out = k), seq(-0.5, 1.5, length.out = k))
  d <- expand.grid(id = seq_len(n), item = items, stringsAsFactors = FALSE)
  d$g <- as.numeric(grp[d$id] == "foc")
  ii <- match(d$item, items)
  eta <- theta[d$id] + d$g * dif[ii]
  # PCM with 3 categories: P(x) proportional to exp(sum_{j<=x} (eta - tau_j))
  l1 <- eta - tau[ii, 1]
  l2 <- l1 + eta - tau[ii, 2]
  pr <- cbind(1, exp(l1), exp(l2))
  pr <- pr / rowSums(pr)
  u <- runif(nrow(pr))
  d$response <- 1L + (u > pr[, 1]) + (u > pr[, 1] + pr[, 2])
  for (j in seq_len(k)) d[[sprintf("dif%d", j)]] <- d$g * (ii == j)
  d
}

ADAPT_DELTA <- 0.9
fit_args <- list(chains = CHAINS, cores = 1, iter = ITER, warmup = WARMUP,
                 backend = "stanli", refresh = 0, show_messages = FALSE,
                 silent = 2, control = list(adapt_delta = ADAPT_DELTA))

fit_model <- function(type, d, k, seed) {
  if (type == "slopes") {
    f <- bf(response | thres(gr = item) ~ 1 + (1 | id) + g + (0 + g | item))
    pr <- NULL
  } else {
    f <- bf(as.formula(paste(
      "response | thres(gr = item) ~ 1 + (1 | id) + g +",
      paste(sprintf("dif%d", seq_len(k)), collapse = " + "))))
    pr <- prior(normal(0, 1), class = "b") +
      prior(normal(0, 2), class = "b", coef = "g")
  }
  t0 <- Sys.time()
  fit <- do.call(brm, c(list(formula = f, data = d, family = acat(),
                             prior = pr, seed = seed), fit_args))
  sec <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  items <- sort(unique(d$item))
  fe <- fixef(fit, summary = FALSE)
  if (type == "slopes") {
    m <- ranef(fit, summary = FALSE)$item[, items, "g"]
  } else {
    m <- fe[, sprintf("dif%d", seq_len(k)), drop = FALSE]
  }
  colnames(m) <- items
  np <- nuts_params(fit)
  summ <- posterior::summarise_draws(posterior::as_draws_df(fit),
                                     "rhat", "ess_bulk")
  list(draws = m, impact = as.numeric(fe[, "g"]),
       diag = data.frame(model = type,
                         divergent = sum(np$Value[np$Parameter == "divergent__"]),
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

shift_by <- function(m, imp, shift) {
  list(draws = m - shift, impact = imp + shift)
}

anchor_rows <- function(model, m, imp, truth) {
  items <- colnames(m)
  out <- list(
    mean   = shift_by(m, imp, rowMeans(m)),
    median = shift_by(m, imp, apply(m, 1, stats::median))
  )
  if (any(truth != 0)) {
    out$true <- shift_by(m, imp, rowMeans(m[, truth == 0, drop = FALSE]))
  }
  gi <- gini_pick(colMeans(m))
  out$gini <- shift_by(m, imp, m[, gi])
  rows <- lapply(names(out), function(a) {
    s <- .summarise_dif_draws(out[[a]]$draws, prob = PROB, rope = ROPE)
    data.frame(model = model, anchor = a, item = items, truth = truth,
               estimate = s$estimate, lower = s$lower, upper = s$upper,
               flag = s$flag, gini_item = if (a == "gini") items[gi] else NA,
               impact = mean(out[[a]]$impact),
               impact_lower = unname(quantile(out[[a]]$impact, (1 - PROB) / 2)),
               impact_upper = unname(quantile(out[[a]]$impact, 1 - (1 - PROB) / 2)),
               stringsAsFactors = FALSE)
  })
  do.call(rbind, rows)
}

run_one <- function(cond_row, rep) {
  f <- file.path(out_dir, cond_row$cell, sprintf("rep_%03d.rds", rep))
  if (file.exists(f)) return(invisible(NULL))
  seed <- 100000L * cond_row$cell_id + rep
  truth <- dif_vector(cond_row$scenario, cond_row$k)
  d <- sim_pcm(truth, cond_row$n, seed)
  tabs <- list(); diags <- list()
  for (type in c("slopes", "fixed")) {
    fm <- fit_model(type, d, cond_row$k, seed)
    tabs[[type]] <- anchor_rows(type, fm$draws, fm$impact, truth)
    diags[[type]] <- fm$diag
  }
  meta <- data.frame(cell = cond_row$cell, scenario = cond_row$scenario,
                     n = cond_row$n, k = cond_row$k, rep = rep, seed = seed,
                     stringsAsFactors = FALSE)
  res <- list(items = cbind(meta, do.call(rbind, tabs), row.names = NULL),
              diag  = cbind(meta, do.call(rbind, diags), row.names = NULL))
  dir.create(dirname(f), recursive = TRUE, showWarnings = FALSE)
  saveRDS(res, f)
  invisible(NULL)
}

jobs <- expand.grid(ci = seq_len(nrow(conditions)), rep = seq_len(REPS))
cat(format(Sys.time()), "starting", nrow(jobs), "datasets (2 fits each) on",
    N_WORKERS, "workers\n")
# Socket cluster: each worker is a fresh R session, so it loads the package
# and brms itself and gets the script's objects by export. outfile = ""
# sends the workers' progress lines to this script's log.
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
  "ROPE", "ADAPT_DELTA", "out_dir", "conditions", "jobs", "fit_args",
  "dif_vector", "sim_pcm", "fit_model", "gini_index", "gini_pick",
  "shift_by", "anchor_rows", "run_one"))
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
all_res <- list(items = do.call(rbind, lapply(reps, `[[`, "items")),
                diag  = do.call(rbind, lapply(reps, `[[`, "diag")),
                settings = list(reps = REPS, chains = CHAINS, iter = ITER,
                                warmup = WARMUP, adapt_delta = ADAPT_DELTA,
                                impact = IMPACT, dif = DIF,
                                prob = PROB, rope = ROPE, backend = "stanli",
                                date = Sys.time()),
                session = sessionInfo())
name <- if (smoke) "dif_anchor_sim_smoke" else "dif_anchor_sim"
saveRDS(all_res, file.path("dev", "results", paste0(name, ".rds")))
saveRDS(all_res, file.path("dev", "results",
                           paste0(name, "_", format(Sys.Date(), "%Y%m%d"), ".rds")))
cat("saved", length(reps), "replications\n")
