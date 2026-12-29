# New band of plot_residual_covariate(): rerun of dev/dif_covariate_sim.R
#
# The band now leaves out what the model would have fitted to the simulated
# responses: each item's location and, for the linear DIF model, its linear
# change with the covariate. It is also simultaneous over the covariate instead
# of pointwise. This script uses the same six cells, seeds, data and DIF model
# as dev/dif_covariate_sim.R, and compares three 95% bands on the same fits:
#   sim    the package's band: corrected, simultaneous
#   point  corrected, pointwise
#   old    the band of the first study: not corrected, pointwise
# Outcomes: share of the points on the curves outside the band, and share of
# items, and of datasets, with a curve outside anywhere. Without DIF, about 5%
# of the points should be outside `point` and 5% of the items outside `sim`.
# It also saves Rhat and bulk ESS for the persons, the other parameters, the
# anchored DIF and the impact, and the session info.
#
# Run from the package root on the host:
#   LANG=en_US.UTF-8 LC_ALL=en_US.UTF-8 nohup Rscript dev/dif_covariate_band_sim.R --cores=10 > dev/results/dif_covariate_band_sim.log 2>&1 &
# Options: --cores=N (default 10), --reps=N per cell (default 200).
# Smoke test: SMOKE=1 Rscript dev/dif_covariate_band_sim.R --cores=4 --reps=1
# Each replication is saved, so an interrupted run continues where it stopped.
# Summary of saved replications only: --reps=0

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
CORES <- int_arg("cores", 10L, 1L)
REPS  <- int_arg("reps", 200L, 0L)
smoke <- nzchar(Sys.getenv("SMOKE"))
name  <- if (smoke) "dif_covariate_band_sim_smoke" else "dif_covariate_band_sim"
out_dir <- file.path("dev", "results", name)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# Design constants and sim_data() from the first study
src <- readLines("dev/dif_covariate_sim.R")
eval(parse(text = src[grep("^CELLS", src):(grep("^run_one", src) - 1L)]))

run_one <- function(cell, rep, template) {
  f <- file.path(out_dir, sprintf("%s_%04d.rds", cell, rep))
  if (file.exists(f)) return("ok")
  seed <- 10000L * match(cell, CELLS) + rep
  d <- sim_data(cell, seed)
  r <- suppressMessages(suppressWarnings(dif_statistic(
    template, covariate_var = age, data = d, covariate_values = VALUES,
    chains = 2, cores = 1, iter = 1000, warmup = 500, seed = seed, refresh = 0)))
  curves <- function() {
    set.seed(seed)
    suppressMessages(plot_residual_covariate(r$dif_model, age, data = d,
                                             output = "data"))
  }
  pointwise <- function(curves, prob) {
    apply(curves, 1L, stats::quantile,
          probs = c((1 - prob) / 2, (1 + prob) / 2), names = FALSE)
  }
  sim <- curves()
  point <- testthat::with_mocked_bindings(
    curves(), .curve_band = pointwise, .package = "easyRaschBayes")
  old <- testthat::with_mocked_bindings(
    curves(), .curve_band = pointwise,
    .refit_smoother = function(s, v, x, trend) s,
    .package = "easyRaschBayes")
  stopifnot(isTRUE(all.equal(sim$residual, old$residual)),
            isTRUE(all.equal(sim$residual, point$residual)))
  s <- r$summary
  by_item <- function(v) as.numeric(tapply(v, sim$item, mean)[s$item])
  diag_of <- function(x) {
    m <- matrix(x, ncol = 2)
    c(posterior::rhat(m), posterior::ess_bulk(m))
  }
  dif <- apply(r$dif_draws[, !s$anchor, drop = FALSE], 2, diag_of)
  par <- posterior::summarise_draws(posterior::as_draws_df(r$dif_model),
                                    "rhat", "ess_bulk")
  par <- par[!is.na(par$rhat), ]
  pers <- grepl("^r_id", par$variable)
  imp <- diag_of(r$impact_draws)
  saveRDS(data.frame(
    cell = cell, rep = rep, item = s$item,
    dif_item = s$item %in% switch(cell, dif1 = , dif_curved = "I1",
                                  dif2 = c("I1", "I2"), character(0)),
    anchor = s$anchor, estimate = s$dif_estimate,
    sim_outside = by_item(sim$outside),
    point_outside = by_item(point$outside),
    old_outside = by_item(old$outside),
    sim_width = by_item(sim$upper - sim$lower),
    point_width = by_item(point$upper - point$lower),
    old_width = by_item(old$upper - old$lower),
    rhat_persons = max(par$rhat[pers]), rhat_other = max(par$rhat[!pers]),
    ess_other = min(par$ess_bulk[!pers]),
    rhat_dif = max(dif[1, ]), ess_dif = min(dif[2, ]),
    rhat_impact = imp[1], ess_impact = imp[2]), f)
  "ok"
}

jobs <- expand.grid(cell = CELLS, rep = seq_len(REPS), stringsAsFactors = FALSE)
jobs <- jobs[!file.exists(file.path(out_dir, sprintf("%s_%04d.rds", jobs$cell, jobs$rep))), ]
t_start <- Sys.time()
if (nrow(jobs)) {
  suppressMessages({ devtools::load_all(".", quiet = TRUE); library(brms) })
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
all_res <- list(items = res, date = Sys.time(), session = sessionInfo())
saveRDS(all_res, file.path("dev", "results", paste0(name, ".rds")))
saveRDS(all_res, file.path("dev", "results",
                           paste0(name, "_", format(Sys.Date(), "%Y%m%d"), ".rds")))

res$cell <- factor(res$cell, CELLS)
BANDS <- c("sim", "point", "old")
tab <- do.call(rbind, lapply(
  split(res, list(res$cell, res$dif_item), drop = TRUE), function(d) {
    do.call(rbind, lapply(BANDS, function(b) {
      o <- d[[paste0(b, "_outside")]]
      item <- tapply(o > 0, d$rep, mean)
      data.frame(cell = d$cell[1], dif_item = d$dif_item[1],
                 reps = length(item), band = b, points = 100 * mean(o),
                 items = 100 * mean(item),
                 items_se = 100 * sd(item) / sqrt(length(item)),
                 datasets = 100 * mean(tapply(o > 0, d$rep, any)),
                 width = mean(d[[paste0(b, "_width")]]))
    }))
  }))
cat("\n% outside the band: points, items with any (Monte Carlo SE),",
    "datasets with any.\nWidth of the band in score points\n")
print(tab, row.names = FALSE, digits = 3)
u <- res[!duplicated(res[c("cell", "rep")]), ]
cat("\nConvergence over datasets\n")
print(summary(u[grep("^rhat|^ess", names(u))]))
cat("This run took",
    round(as.numeric(difftime(Sys.time(), t_start, units = "mins")), 1), "min\n")
