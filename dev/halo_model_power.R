# Can rater infit still find an inconsistent rater and a rater with central
# tendency when the model has a halo term? (audit of dev/mfrm-studies.qmd,
# 2026-12-26)
#
# Studies 3 and 4 put these rater effects in data without a halo and fitted
# models without a halo term. The advice is to include the term, and study 1
# showed that infit then flags only 1-2% of fitting raters. This script uses
# the misfit condition of dev/halo_followup.R (R2 discrimination 0.4, and in
# the RSM R5 thresholds x 1.8), adds a halo of SD 0.6 for all raters, and fits
# each dataset with two or three models (arms):
#   halo        response ~ 1 + item + (1 | rater) + (1 | id) + (1 | rater:id)
#   no_halo     the same without (1 | rater:id)
#   thres_halo  response | thres(gr = rater) ~ 1 + item + (1 | id) +
#               (1 | rater:id), RSM only (third model of the MFRM vignette)
# n = 300, 5 items, 8 raters, two adjacent raters per person. Datasets:
#   rm        dichotomous, item locations -0.8 to 0.8 (as in the other studies)
#   rsm       4 categories, item locations -0.8 to 0.8
#   rsm_wide  4 categories, item locations -2 to 2. Central tendency gives less
#             overfit when the items differ more in difficulty (Myford & Wolfe,
#             2004). Expected infit of R5 at the true parameters, person SD 1:
#             0.80 with items from -0.8 to 0.8, 0.92 with items from -2 to 2.
# The arm thres_halo is fitted to rsm only. In total 7 fits per replication.
# The statistics use 500 posterior draws (1000 in the other studies).
#
# Saved per fit:
#   raters  infit per rater (mid-p ppp, two-sided max-T p_adj), mean
#           same-rater Q3 per rater (one-sided max-T p_adj), severity,
#           threshold spread (third minus first threshold, thres_halo)
#   cells   item-restscore per cell (ppp, p_adj)
#   info    halo SD (posterior mean), Rhat, bulk ESS, divergences, times
# The rates in fitting raters are the false flags. Study 1 has the null
# condition with the halo term.
#
# Run from the package root on the host:
#   LANG=en_US.UTF-8 LC_ALL=en_US.UTF-8 nohup Rscript dev/halo_model_power.R --cores=10 > dev/results/halo_model_power.log 2>&1 &
# Options: --cores=N (default 10), --reps=N per dataset type (default 100).
# Smoke test: SMOKE=1 Rscript dev/halo_model_power.R --cores=2 --reps=1
# Each fit is saved, so an interrupted run continues where it stopped.
# Summary of saved fits only: --reps=0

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
REPS  <- int_arg("reps", 100L, 0L)
smoke <- nzchar(Sys.getenv("SMOKE"))
N       <- if (smoke) 80L else 300L
ITER    <- if (smoke) 300L else 1500L
WARMUP  <- if (smoke) 150L else 500L
NDRAWS  <- if (smoke) 50L else 500L
HALO_SD <- 0.6
name  <- if (smoke) "halo_model_power_smoke" else "halo_model_power"
out_dir <- file.path("dev", "results", name)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
t_start <- Sys.time()

suppressMessages({ devtools::load_all(".", quiet = TRUE); library(brms) })

# Generator, Q3 and infit helpers from the halo follow-up, unchanged
src <- readLines("dev/halo_followup.R")
block <- function(from, to) {
  eval(parse(text = src[grep(from, src)[1]:(grep(to, src)[1] - 1L)]),
       envir = globalenv())
}
block("^items  <-", "^# Seeds of the quick run")
block("^midp_upper <-", "^run_one <-")
rater_setup_misfit <- rater_setup
rater_setup <- function(cond, model_type) {
  rs <- rater_setup_misfit("misfit", model_type)
  rs$halo_sd[] <- HALO_SD
  rs
}

# Dataset types: model family and item locations
B_ITEM <- list(rm = b_item, rsm = b_item,
               rsm_wide = setNames(seq(-2, 2, length.out = 5), items))
fam_of <- function(data_type) sub("_wide", "", data_type)
sim_misfit <- function(data_type, n) {
  assign("b_item", B_ITEM[[data_type]], envir = globalenv())
  simulate_data(fam_of(data_type), "misfit", n)
}

make_template <- function(model_type, arm) {
  f <- switch(arm,
    no_halo = bf(response ~ 1 + item + (1 | rater) + (1 | id)),
    halo = bf(response ~ 1 + item + (1 | rater) + (1 | id) + (1 | rater:id)),
    thres_halo = bf(response | thres(gr = rater) ~ 1 + item + (1 | id) +
                      (1 | rater:id)))
  set.seed(1)
  suppressMessages(suppressWarnings(brm(
    f, data = sim_misfit(model_type, 40),
    family = if (model_type == "rsm") acat() else bernoulli(),
    prior = prior(normal(0, 3), class = "Intercept") +
      prior(normal(0, 3), class = "b") + prior(exponential(1), class = "sd"),
    backend = "stanli", chains = 1, iter = 200, seed = 1, refresh = 0)))
}

rep_file <- function(data_type, arm, rep) {
  file.path(out_dir, sprintf("%s_%s_%04d.rds", data_type, arm, rep))
}

run_one <- function(data_type, arm, rep) {
  f <- rep_file(data_type, arm, rep)
  if (file.exists(f)) return("ok")
  seed <- 7e6 + 1e5 * match(data_type, names(B_ITEM)) + rep
  set.seed(seed)                       # same dataset in every arm
  dat <- sim_misfit(data_type, N)
  sec <- function(t0) as.numeric(difftime(Sys.time(), t0, units = "secs"))
  t0 <- Sys.time()
  fit <- suppressMessages(suppressWarnings(update(
    templates[[paste(fam_of(data_type), arm)]], newdata = dat, chains = 2, cores = 1,
    iter = ITER, warmup = WARMUP, refresh = 0, seed = seed)))
  fit_sec <- sec(t0)
  info <- data.frame(data_type = data_type, arm = arm, rep = rep)

  t0 <- Sys.time()
  set.seed(seed + 1)
  inf <- infit_by_rater(suppressMessages(infit_statistic(
    fit, facet_var = rater, by = "facet", ndraws_use = NDRAWS)))
  infit_sec <- sec(t0)

  t0 <- Sys.time()
  set.seed(seed + 2)
  q3 <- halo_stats(suppressMessages(q3_statistic(
    fit, facet_var = rater, ndraws_use = NDRAWS)))$per_rater
  names(q3)[-1] <- paste0("q3_", names(q3)[-1])
  q3_sec <- sec(t0)

  t0 <- Sys.time()
  set.seed(seed + 3)
  rs <- suppressMessages(item_restscore_statistic(
    fit, facet_var = rater, ndraws_use = NDRAWS))$result
  rest_sec <- sec(t0)

  fpar <- suppressMessages(facet_parameters(fit, facet_var = rater))
  fp <- as.data.frame(fpar$summary)
  raters_tab <- merge(merge(inf, q3, by = "rater"),
                      fp[c("rater", "location", "hdci_lower", "hdci_upper")],
                      by = "rater")
  raters_tab$truth <- (severity - mean(severity))[raters_tab$rater]
  raters_tab$spread <- NA_real_
  if (arm == "thres_halo") {
    th <- as.data.frame(fpar$thresholds)
    at <- function(k) {
      x <- th[th$threshold == k, ]
      x$location[match(raters_tab$rater, as.character(x$rater))]
    }
    raters_tab$spread <- at(3) - at(1)
  }
  par <- posterior::summarise_draws(posterior::as_draws_df(fit),
                                    "rhat", "ess_bulk")
  par <- par[!is.na(par$rhat), ]
  pers <- grepl("^r_id|^r_rater:id|^r_id:rater", par$variable)
  halo_sd <- if (arm != "no_halo") {
    vc <- VarCorr(fit)
    vc[[grep(":", names(vc))]]$sd[1, "Estimate"]
  } else NA_real_
  np <- nuts_params(fit)
  saveRDS(list(
    info = data.frame(info, halo_sd = halo_sd,
                      n_div = sum(np$Value[np$Parameter == "divergent__"]),
                      rhat_persons = max(par$rhat[pers]),
                      rhat_other = max(par$rhat[!pers]),
                      ess_other = min(par$ess_bulk[!pers]),
                      fit_sec, infit_sec, q3_sec, rest_sec),
    raters = data.frame(info, raters_tab),
    cells = data.frame(info, rater = as.character(rs$rater),
                       item = as.character(rs$item),
                       gamma_obs = rs$gamma_obs, gamma_exp = rs$gamma_exp,
                       ppp = rs$ppp, p_adj = rs$p_adj)), f)
  "ok"
}

cells_run <- data.frame(
  data_type = c("rsm", "rsm_wide", "rsm", "rm", "rsm", "rsm_wide", "rm"),
  arm = c("halo", "halo", "thres_halo", "halo", rep("no_halo", 3)))
jobs <- cells_run[rep(seq_len(nrow(cells_run)), REPS), ]
jobs$rep <- rep(seq_len(REPS), each = nrow(cells_run))   # conditions in turn
jobs <- jobs[!file.exists(rep_file(jobs$data_type, jobs$arm, jobs$rep)), ]
if (nrow(jobs)) {
  keys <- unique(data.frame(model_type = fam_of(jobs$data_type),
                            arm = jobs$arm))
  templates <- Map(make_template, keys$model_type, keys$arm)
  names(templates) <- paste(keys$model_type, keys$arm)
  cat(format(Sys.time()), nrow(jobs), "fits on", CORES, "cores\n")
  st <- unlist(parallel::mclapply(seq_len(nrow(jobs)), function(j) {
    t0 <- Sys.time()
    s <- tryCatch(run_one(jobs$data_type[j], jobs$arm[j], jobs$rep[j]),
                  error = function(e) paste("error:", conditionMessage(e)))
    cat(format(Sys.time()), jobs$data_type[j], jobs$arm[j], jobs$rep[j], s,
        round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1),
        "min\n")
    s
  }, mc.cores = CORES, mc.preschedule = FALSE))
  cat("Failed:", nrow(jobs) - sum(st == "ok"), "\n")
  if (any(st != "ok")) print(table(st[st != "ok"]))
}

files <- list.files(out_dir, pattern = "\\.rds$", full.names = TRUE)
if (!length(files)) stop("No saved fits in ", out_dir)
reps <- lapply(files, readRDS)
parts <- c("info", "raters", "cells")
all_res <- lapply(parts, function(p) dplyr::bind_rows(lapply(reps, `[[`, p)))
names(all_res) <- parts
all_res$date <- Sys.time()
all_res$session <- sessionInfo()
saveRDS(all_res, file.path("dev", "results", paste0(name, ".rds")))
saveRDS(all_res, file.path("dev", "results",
                           paste0(name, "_", format(Sys.Date(), "%Y%m%d"), ".rds")))

role <- function(rater, data_type) {
  ifelse(rater == "R2", "inconsistent (R2)",
         ifelse(rater == "R5" & data_type != "rm", "central tendency (R5)",
                "other"))
}
r <- all_res$raters
r$role <- role(r$rater, r$data_type)
r$under <- 100 * (r$infit_p_adj < .05 & r$infit_obs > r$infit_rep)
r$over  <- 100 * (r$infit_p_adj < .05 & r$infit_obs < r$infit_rep)
r$q3    <- 100 * (r$q3_p_adj < .05)
r$covered <- 100 * (r$truth >= r$hdci_lower & r$truth <= r$hdci_upper)
cat("\n% of raters flagged at .05 (max-T): infit underfit, infit overfit, Q3.",
    "\nMean observed infit and coverage of the 95% severity interval (%)\n")
print(aggregate(cbind(under, over, q3, infit_obs, covered) ~
                  role + arm + data_type, r, mean), digits = 3)
sp <- r[!is.na(r$spread), ]
if (nrow(sp)) {
  cat("\nThreshold spread by rater role (generating 2.4, R5 4.32)\n")
  print(aggregate(spread ~ role, sp, mean), digits = 3)
}
cl <- all_res$cells
cl$role <- role(cl$rater, cl$data_type)
cl$flag <- cl$p_adj < .05
any_cell <- aggregate(flag ~ rep + rater + role + arm + data_type, cl, any)
any_cell$flag <- 100 * any_cell$flag
cat("\n% of raters with at least one of 5 cells flagged by item-restscore\n")
print(aggregate(flag ~ role + arm + data_type, any_cell, mean), digits = 3)
cat("\nConvergence, estimated halo SD and seconds per step (means)\n")
i <- all_res$info
i$div <- 100 * (i$n_div > 0)
i$halo_sd[is.na(i$halo_sd)] <- -1      # -1 = no halo term in the model
print(aggregate(cbind(halo_sd, div, rhat_persons, rhat_other, ess_other,
                      fit_sec, infit_sec, q3_sec, rest_sec) ~
                  arm + data_type, i, mean), digits = 3)
cat("Fits:", nrow(i), " This run took",
    round(as.numeric(difftime(Sys.time(), t_start, units = "mins")), 1), "min\n")
