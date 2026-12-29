# Differential rater severity, interaction_statistic(interaction = "group"),
# with fixed rater effects in the refit (audit 2026-12-27, see
# dev/mfrm-tam-gap-analysis.md). Replaces dev/interaction_group_refit_sim.R,
# whose refit kept the random rater effect: its shrinkage appeared as
# differential severity in the most lenient and most severe raters.
#
# Questions
#   1. Does the trend over rater severity disappear, with fixed rater effects
#      (arm fixed, the package) or with a random rater effect and the group
#      indicator coded -0.5/0.5 (arm centred)?
#   2. False flags, detection and error for the four anchors.
#   3. The same with unequal groups (30% focal persons).
#   4. The same with a halo in the ratings, for models with and without
#      (1 | rater:id).
#
# Blocks (--blocks=, default all)
#   main     no halo, half of the persons focal. Scenarios null, one (R1 +1),
#            two_same (R1, R2 +1), two_mixed (R1 +1, R2 -1), 200 and 400
#            persons, 6 and 12 raters. Datasets (seeds) of
#            dev/interaction_group_refit_sim.R. Arm fixed in all, centred in
#            null.                                               20 conditions
#   unequal  no halo, 30% focal persons. null and two_mixed, 200 persons,
#            6 and 12 raters, arms fixed and centred.             8 conditions
#   halo     halo SD 0.6 for all raters, half focal. null and two_mixed, 200
#            and 400 persons, 6 and 12 raters, arms halo_term (fixed rater
#            effects and the halo term) and fixed (without the term).
#                                                                16 conditions
# In the arms of a block the datasets are the same. Design otherwise as
# before: 4 items, 4 categories, two neighbouring raters per person, rater
# severities -0.5 (R1) to 0.5, focal group mean +0.3.
#
# Anchors: mean, median, gini (the anchor rater is 0 and marked is_anchor) and
# true (mean of the raters without differential severity), each with per-rater
# and simultaneous intervals.
#
# Run from the package root on the host:
#   LANG=en_US.UTF-8 LC_ALL=en_US.UTF-8 nohup Rscript dev/interaction_severity_sim.R --cores=10 > dev/results/interaction_severity.log 2>&1 &
# Options: --cores=N (default 10), --reps=N per condition (default 100),
#   --blocks=main,unequal,halo. --reps=0 only combines saved fits.
# Smoke test: SMOKE=1 Rscript dev/interaction_severity_sim.R --cores=4 --reps=1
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
IMPACT  <- 0.3
DSF     <- 1
b_arg   <- grep("^--blocks=", args, value = TRUE)
BLOCKS  <- if (length(b_arg)) {
  strsplit(sub("^[^=]*=", "", b_arg[1]), ",")[[1]]
} else c("main", "unequal", "halo")
if (!all(BLOCKS %in% c("main", "unequal", "halo"))) stop("Unknown block.")
name <- if (smoke) "interaction_severity_smoke" else "interaction_severity"
out_dir <- file.path("dev", "results", name)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
suppressMessages({ devtools::load_all(".", quiet = TRUE); library(brms) })

# data_id numbers the datasets. In the main block it is the cell_id of
# dev/interaction_group_refit_sim.R.
SCEN <- c("null", "one", "two_same", "two_mixed")
grid <- function(block, scenario, n, data0, arms, p_focal, halo) {
  g <- expand.grid(scenario = scenario, n = n, raters = c(6L, 12L),
                   stringsAsFactors = FALSE)
  g$data_id <- data0 + seq_len(nrow(g))
  g$block <- block
  g$p_focal <- p_focal
  g$halo <- halo
  merge(g, data.frame(arm = arms), by = NULL)
}
conditions <- rbind(
  grid("main", SCEN, c(200L, 400L), 0L, c("fixed", "centred"), 0.5, 0),
  grid("unequal", c("null", "two_mixed"), 200L, 20L, c("fixed", "centred"),
       0.3, 0),
  grid("halo", c("null", "two_mixed"), c(200L, 400L), 30L,
       c("halo_term", "fixed"), 0.5, HALO_SD))
conditions <- subset(conditions, !(block == "main" & arm == "centred" &
                                     scenario != "null") & block %in% BLOCKS)
conditions$cell_id <- with(conditions, sprintf("%s_%s_n%d_r%d_%s", block,
                                               scenario, n, raters, arm))

dsf_vector <- function(scenario, raters) {
  v <- setNames(numeric(raters), sprintf("R%d", seq_len(raters)))
  if (scenario != "null") v["R1"] <- DSF
  if (scenario == "two_same")  v["R2"] <- DSF
  if (scenario == "two_mixed") v["R2"] <- -DSF
  v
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

sim_data <- function(cond, rep) {
  set.seed(100000L * cond$data_id + rep + 50000L)
  n <- cond$n
  nf <- round(cond$p_focal * n)
  # rep() as in the earlier script, so that the main block has its datasets
  focal <- sample(if (cond$p_focal == 0.5) {
    rep(c(FALSE, TRUE), length.out = n)
  } else rep(c(FALSE, TRUE), c(n - nf, nf)))
  theta <- rnorm(n) + IMPACT * focal
  b <- matrix(0, cond$raters, length(ITEMS),
              dimnames = list(sprintf("R%d", seq_len(cond$raters)), ITEMS))
  d <- gen_ratings(theta, focal, cond$raters, b,
                   dsf_vector(cond$scenario, cond$raters), cond$halo)
  d$group <- factor(ifelse(focal[as.integer(d$id)], "focal", "reference"),
                    levels = c("reference", "focal"))
  d
}

# Draws of the differential severity (draws x raters, centred on their mean).
# Formula, data and priors come from the package. The main model is not
# fitted: the refit needs only its formula and data.
refit <- function(d, arm, seed) {
  f <- if (arm == "halo_term") {
    bf(rating ~ 1 + item + (1 | rater) + (1 | id) + (1 | rater:id))
  } else bf(rating ~ 1 + item + (1 | rater) + (1 | id))
  main <- brm(f, data = d, family = acat(), empty = TRUE)
  rf <- suppressMessages(interaction_statistic(
    main, facet_var = rater, interaction = "group", group_var = group,
    data = d, refit = FALSE))
  rd <- rf$refit_data
  items <- unique(rd$rater)
  B <- .stz_basis(length(items))
  cn <- paste0("difc", seq_len(ncol(B)))
  frm <- rf$refit_formula
  if (arm == "centred") {
    frm <- bf(as.formula(paste("rating ~ 1 + item + (1 | rater) + (1 | id) +",
                               "difgroup +", paste(cn, collapse = " + "))))
    # No priors for the fixed rater effects, which this arm does not have
    rf$refit_prior <- subset(rf$refit_prior, !grepl("^rater[0-9]+$", coef))
    rd$difgroup <- rd$difgroup - 0.5
    for (m in seq_along(cn)) {
      rd[[cn[m]]] <- rd$difgroup * B[match(rd$rater, items), m]
    }
  }
  t0 <- Sys.time()
  fit <- brm(frm, data = rd, prior = rf$refit_prior, family = acat(),
             seed = seed, chains = CHAINS, cores = 1, iter = ITER,
             warmup = WARMUP, backend = "stanli", refresh = 0, silent = 2,
             control = list(adapt_delta = 0.9))
  secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  ex <- .extract_dif_fixed(fit, items, cn, B, "difgroup")
  hs <- if (arm == "halo_term") {
    v <- VarCorr(fit)
    v[[setdiff(names(v), c("id", "rater"))]]$sd[1, "Estimate"]
  } else NA_real_
  list(D = ex$draws_mat[, levels(factor(rd$rater)), drop = FALSE],
       impact = mean(ex$impact), diag = cbind(fit_diag(fit, secs), halo_sd = hs))
}

anchor_summaries <- function(D, truth) {
  lab <- data.frame(rater = colnames(D), truth = truth)
  g <- .group_anchor(D, "gini")
  dr <- list(mean = D, median = .group_anchor(D, "median")$draws,
             gini = g$draws,
             true = D - rowMeans(D[, truth == 0, drop = FALSE]))
  out <- do.call(rbind, lapply(names(dr), function(m) {
    do.call(rbind, lapply(c("none", "simultaneous"), function(adj) {
      cbind(as.data.frame(.draws_summary(dr[[m]], lab, PROB, ROPE, "Bias",
                                         adj)), anchor = m, adjust = adj)
    }))
  }))
  out$is_anchor <- out$anchor == "gini" & out$rater %in% g$element
  out
}

rep_file <- function(cell_id, rep) {
  file.path(out_dir, cell_id, sprintf("rep_%03d.rds", rep))
}
run_one <- function(cond, rep) {
  d <- sim_data(cond, rep)
  rr <- refit(d, cond$arm, 100000L * cond$data_id + rep)
  truth <- unname(dsf_vector(cond$scenario, cond$raters)[colnames(rr$D)])
  meta <- data.frame(cond[c("cell_id", "block", "scenario", "n", "raters",
                            "p_focal", "halo", "arm")], rep = rep,
                     row.names = NULL)
  out <- list(cells = cbind(meta, anchor_summaries(rr$D, truth),
                            row.names = NULL),
              diag = cbind(meta, rr$diag, impact_mean = rr$impact,
                           row.names = NULL))
  f <- rep_file(cond$cell_id, rep)
  dir.create(dirname(f), recursive = TRUE, showWarnings = FALSE)
  saveRDS(out, f)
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

# Quick summary, to check the run. The results go in dev/interaction-group.qmd.
x <- subset(res$cells, !is_anchor)
x$flagged <- x$flag %in% c("Bias detected", "Bias likely")
j <- as.integer(sub("R", "", x$rater))
x$severity <- -0.5 + (j - 1) / (x$raters - 1)
nul <- subset(x, scenario == "null" & anchor == "true" & adjust == "none")
cat("\nSlope of the estimate on rater severity, no differential severity\n")
print(do.call(rbind, lapply(split(nul, nul$cell_id), function(d) {
  s <- vapply(split(d, d$rep), function(r) coef(lm(estimate ~ severity, r))[[2]],
              numeric(1))
  data.frame(slope = mean(s), se = sd(s) / sqrt(length(s)))
})), digits = 2)
cat("\nTables with a false flag (%), simultaneous intervals\n")
ff <- subset(x, truth == 0 & adjust == "simultaneous")
ff <- aggregate(flagged ~ cell_id + anchor + rep, ff, any)
print(round(100 * tapply(ff$flagged, ff[c("cell_id", "anchor")], mean)))
bi <- subset(x, truth != 0 & adjust == "simultaneous")
if (nrow(bi)) {
  cat("\nRaters with differential severity flagged (%)\n")
  print(round(100 * tapply(bi$flagged, bi[c("cell_id", "anchor")], mean)))
  cat("\nMean error (estimate minus truth), true anchor, by rater\n")
  tr <- subset(bi, anchor == "true")
  print(round(tapply(tr$estimate - tr$truth, tr[c("cell_id", "rater")], mean), 2))
}
cat("\nFits\n")
print(aggregate(cbind(divergent > 0, rhat_max > 1.01, rhat_max, fit_sec) ~
                  cell_id, res$diag, mean), digits = 2)
