# DIF by a continuous covariate: minimal simulation (dev/dif-continuous-design.md)
#
# Questions
#   1. How often does dif_statistic(covariate_var =) flag items without DIF
#      (Type I error rate) and items with DIF (power), with the Gini anchor?
#   2. How often does plot_residual_covariate(), applied to the DIF model, show
#      a curve outside its band when the model is right, and when it is not?
#
# Design: 6 cells, one sample size.
#   null            no DIF
#   dif1            I1 has linear DIF of 0.8 logits
#   dif2            I1 and I2 have linear DIF of 0.8 logits, same direction
#   dif_curved      I1 has DIF that rises and then falls, range 0.8 logits
#   impact_curved   no DIF, latent mean also has a curved part (range 0.8)
#   sd_changes      no DIF, latent SD rises from 0.8 (age 20) to 1.6 (age 80)
# In all cells: 400 persons, 8 items with 4 categories, age uniform on 20 to
# 80, linear impact of 0.8 logits. DIF and impact are differences between
# ages 26 and 74, the 10th and 90th percentiles, which are also the
# covariate_values used. Latent SD 1.2 except in sd_changes.
#
# One DIF model per dataset: 2 chains of 1000 iterations (500 warmup), stanli.
# Not covered: other sample sizes and test lengths, skewed covariates, the
# plot applied to the model without DIF.
#
# Run from the package root on the host:
#   LANG=en_US.UTF-8 LC_ALL=en_US.UTF-8 nohup Rscript dev/dif_covariate_sim.R --cores=10 > dev/results/dif_covariate_sim.log 2>&1 &
# Options: --cores=N (default 10), --reps=N per cell (default 200).
# Smoke test: SMOKE=1 Rscript dev/dif_covariate_sim.R --cores=4 --reps=2
# Each replication is saved, so an interrupted run continues where it stopped.
# Summary of saved replications only: --reps=0

args <- commandArgs(trailingOnly = TRUE)
int_arg <- function(name, default, min) {
  a <- grep(paste0("^--", name, "="), args, value = TRUE)
  if (!length(a)) return(default)
  v <- suppressWarnings(as.integer(sub("^[^=]*=", "", a[1])))
  if (is.na(v) || v < min) stop("--", name, " must be an integer >= ", min)
  v
}
CORES <- int_arg("cores", 10L, 1L)
REPS  <- int_arg("reps", 200L, 0L)
smoke <- nzchar(Sys.getenv("SMOKE"))
name  <- if (smoke) "dif_covariate_sim_smoke" else "dif_covariate_sim"
out_dir <- file.path("dev", "results", name)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

CELLS <- c("null", "dif1", "dif2", "dif_curved", "impact_curved", "sd_changes")
N <- 400L; ITEMS <- paste0("I", 1:8); SIZE <- 0.8; VALUES <- c(26, 74)

sim_data <- function(cell, seed) {
  set.seed(seed)
  age <- runif(N, 20, 80)
  lin <- (age - 50) / diff(VALUES)          # one unit = age 26 to 74
  bent <- 0.5 - ((age - 50) / 30)^2         # 0.5 in the middle, -0.5 at the ends
  sd <- if (cell == "sd_changes") 0.8 * 2^((age - 20) / 60) else 1.2
  theta <- SIZE * lin + (cell == "impact_curved") * SIZE * bent + rnorm(N, 0, sd)
  loc <- seq(-1, 1, length.out = length(ITEMS))[c(4, 7, 1, 6, 3, 8, 2, 5)]
  do.call(rbind, lapply(seq_along(ITEMS), function(i) {
    dif <- if (cell == "dif_curved" && i == 1) SIZE * bent
      else if ((cell == "dif1" && i == 1) || (cell == "dif2" && i <= 2)) SIZE * lin
      else 0
    lp <- cbind(0, t(apply(outer(theta + dif, loc[i] + c(-1, 0, 1), `-`), 1, cumsum)))
    p <- exp(lp - apply(lp, 1, max)); p <- p / rowSums(p)
    data.frame(id = as.character(seq_len(N)), item = ITEMS[i], age = age,
               response = 1L + rowSums(runif(N) > t(apply(p, 1, cumsum))[, -4]))
  }))
}

run_one <- function(cell, rep, template) {
  f <- file.path(out_dir, sprintf("%s_%04d.rds", cell, rep))
  if (file.exists(f)) return("ok")
  seed <- 10000L * match(cell, CELLS) + rep
  t0 <- Sys.time()
  d <- sim_data(cell, seed)
  r <- suppressMessages(suppressWarnings(dif_statistic(
    template, covariate_var = age, data = d, covariate_values = VALUES,
    chains = 2, cores = 1, iter = 1000, warmup = 500, seed = seed, refresh = 0)))
  k <- suppressMessages(plot_residual_covariate(
    r$dif_model, age, data = d, output = "data"))
  s <- r$summary
  out <- data.frame(
    cell = cell, rep = rep, item = s$item,
    dif_item = s$item %in% switch(cell, dif1 = , dif_curved = "I1",
                                  dif2 = c("I1", "I2"), character(0)),
    estimate = s$dif_estimate, lower = s$dif_lower, upper = s$dif_upper,
    flag = s$flag, anchor = s$anchor,
    curve_outside = as.numeric(tapply(k$outside, k$item, mean)[s$item]),
    impact = r$impact$estimate,
    rhat = max(brms::rhat(r$dif_model), na.rm = TRUE),
    secs = as.numeric(difftime(Sys.time(), t0, units = "secs")))
  saveRDS(out, f)
  "ok"
}

jobs <- expand.grid(cell = CELLS, rep = seq_len(REPS), stringsAsFactors = FALSE)
jobs <- jobs[!file.exists(file.path(out_dir, sprintf("%s_%04d.rds", jobs$cell, jobs$rep))), ]
t_start <- Sys.time()
if (nrow(jobs)) {
  suppressMessages({ devtools::load_all(".", quiet = TRUE); library(brms) })
  # Baseline model, needed only as the template that dif_statistic() updates
  template <- suppressWarnings(brm(
    response | thres(gr = item) ~ 1 + (1 | id), data = sim_data("null", 1),
    family = acat(), prior = prior(normal(0, 3), class = Intercept),
    backend = "stanli", chains = 1, iter = 300, seed = 1, refresh = 0))
  cat(format(Sys.time()), nrow(jobs), "datasets on", CORES, "cores\n")
  cl <- parallel::makePSOCKcluster(min(CORES, nrow(jobs)), outfile = "")
  invisible(parallel::clusterCall(cl, function(dir) {
    setwd(dir)
    suppressMessages({ devtools::load_all(".", quiet = TRUE); library(brms) })
    NULL
  }, getwd()))
  parallel::clusterExport(cl, c("out_dir", "CELLS", "N", "ITEMS", "SIZE",
                                "VALUES", "sim_data", "run_one", "template", "jobs"))
  st <- unlist(parallel::parLapplyLB(cl, seq_len(nrow(jobs)), function(j) {
    s <- tryCatch(run_one(jobs$cell[j], jobs$rep[j], template),
                  error = function(e) paste("error:", conditionMessage(e)))
    cat(format(Sys.time()), jobs$cell[j], jobs$rep[j], s, "\n")
    s
  }, chunk.size = 1L))
  parallel::stopCluster(cl)
  cat("Failed:", sum(st != "ok"), "\n")
  if (any(st != "ok")) print(table(st[st != "ok"]))
}

files <- list.files(out_dir, pattern = "\\.rds$", full.names = TRUE)
if (!length(files)) stop("No saved replications in ", out_dir)
res <- do.call(rbind, lapply(files, readRDS))
saveRDS(res, file.path("dev", "results", paste0(name, ".rds")))
saveRDS(res, file.path("dev", "results", paste0(name, "_", format(Sys.Date(), "%Y%m%d"), ".rds")))

# Rates in %. An item used as the anchor has DIF fixed at 0 and cannot be
# flagged. It is left out for items without DIF, and counts as missed for
# items with DIF. Monte Carlo SE from the rates per replication.
res$cell <- factor(res$cell, CELLS)
res$nonzero <- !is.na(res$lower) & !res$anchor & (res$lower > 0 | res$upper < 0)
res$detected <- res$flag == "DIF detected"
res$curve <- res$curve_outside > 0
rate <- function(d, v) {
  if (!nrow(d)) return("")
  m <- tapply(d[[v]], d$rep, mean)
  sprintf("%.1f (%.1f)", 100 * mean(m), 100 * sd(m) / sqrt(length(m)))
}
tab <- do.call(rbind, lapply(split(res, res$cell, drop = TRUE), function(d) {
  one <- function(dif) {
    x <- d[d$dif_item == dif, ]; y <- if (dif) x else x[!x$anchor, ]
    if (!nrow(x)) return(NULL)
    data.frame(cell = d$cell[1], reps = length(unique(d$rep)),
               items = if (dif) "with DIF" else "without DIF",
               estimate = round(mean(x$estimate), 2),
               interval_excl_0 = rate(y, "nonzero"),
               DIF_detected = rate(y, "detected"),
               curve_leaves_band = rate(x, "curve"),
               share_of_curve_outside = rate(x, "curve_outside"))
  }
  rbind(one(FALSE), one(TRUE))
}))
cat("\nRates in % (Monte Carlo SE)\n"); print(tab, row.names = FALSE)
a <- res[res$anchor, ]
cat("\nAnchor was an item with DIF (%):\n")
print(round(100 * tapply(a$dif_item, a$cell, mean), 1))
u <- res[!duplicated(res[c("cell", "rep")]), ]
cat("\nMean impact estimate (true linear part 0.8):\n")
print(round(tapply(u$impact, u$cell, mean), 2))
cat("\nLargest Rhat", round(max(u$rhat), 3), " above 1.05:", sum(u$rhat > 1.05),
    "of", nrow(u), "\nMedian seconds per dataset", round(median(u$secs)),
    "\nThis run took", round(as.numeric(difftime(Sys.time(), t_start, units = "mins")), 1),
    "min\n")
