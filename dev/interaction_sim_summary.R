# Quick summary of the interaction_statistic() simulation results
# (dev/interaction_median_means_sim.R, dev/interaction_multiplicity_sim.R,
# dev/interaction_pooling_sim.R, dev/interaction_group_sim.R), per method x
# adjustment x condition. Not the write-up (that is a dev qmd from the
# saved rds). Argument: the rds name in dev/results, without .rds.
#   Rscript dev/interaction_sim_summary.R interaction_median_means
suppressMessages(library(dplyr))
arg <- commandArgs(trailingOnly = TRUE)
if (!length(arg)) stop("Give the rds name, e.g. interaction_median_means.")
f <- file.path("dev", "results", paste0(sub("\\.rds$", "", arg[1]), ".rds"))
x <- readRDS(f)
d <- x$cells
options(width = 160, pillar.width = 160, dplyr.summarise.inform = FALSE)
cat(f, ":", length(unique(paste(d$cell_id, d$rep))), "replications\n\n")

cat("== Fit diagnostics per model ==\n")
if (!"model" %in% names(x$diag)) x$diag$model <- "main"
print(x$diag %>% group_by(model) %>%
        summarise(fits = n(), with_divergences = sum(divergent > 0),
                  rhat_gt_1.01 = sum(rhat_max > 1.01),
                  rhat_max = round(max(rhat_max), 3),
                  ess_min = round(min(ess_bulk_min)),
                  median_sec = round(median(fit_sec))) %>% as.data.frame())
if (!is.null(x$sd_cell)) {
  cat("\n== Posterior mean SD (and df) of the cell effect ==\n")
  print(x$sd_cell %>% group_by(model, scenario, raters, n) %>%
          summarise(sd_cell = round(mean(sd_cell), 2),
                    df_cell = round(mean(df_cell), 1)) %>% as.data.frame())
}

# The Gini anchor element is 0 in every draw by construction
# (dev/interaction_group_sim.R): left out of all rates
if ("is_anchor" %in% names(d)) d <- d[!d$is_anchor, ]
if ("gini_anchor_biased" %in% names(x$diag)) {
  cat("\n== Gini anchor is an element with true bias (% of fits) ==\n")
  print(x$diag %>% group_by(scenario, raters, n) %>%
          summarise(pct = round(100 * mean(gini_anchor_biased))) %>%
          as.data.frame())
}

d$flagged <- d$flag %in% c("Bias detected", "Bias likely")
d$detected <- d$flag == "Bias detected"
d$covered <- d$lower <= d$truth & d$truth <= d$upper
d$crit <- (d$upper - d$lower) / (2 * d$sd)
d$cond <- paste0(d$scenario, "_r", d$raters, "_n", d$n)
meth <- c("true", "mean", "median", "median_draw", "median_means",
          "gini_draw", "gini", "refit_normal", "refit_student")
d$method <- factor(d$method, intersect(meth, unique(d$method)))

cat("\n== Unbiased cells: % flagged per cell, % of tables with any flag ==\n")
print(d %>% filter(truth == 0) %>% group_by(cond, method, adjust) %>%
        summarise(pct_cells = round(100 * mean(flagged), 1),
                  pct_tables = round(100 * mean(tapply(flagged, rep, any))),
                  pct_tables_detected = round(100 * mean(tapply(detected, rep, any))),
                  crit = round(median(crit), 2)) %>%
        arrange(cond, method, adjust) %>% as.data.frame())

cat("\n== Biased cells: % flagged, % detected, error (signed by truth; ",
    "negative = shrunk towards 0), % coverage ==\n", sep = "")
print(d %>% filter(truth != 0) %>% group_by(cond, method, adjust) %>%
        summarise(power = round(100 * mean(flagged)),
                  power_detected = round(100 * mean(detected)),
                  error = round(mean((estimate - truth) * sign(truth)), 2),
                  coverage = round(100 * mean(covered))) %>%
        arrange(cond, method, adjust) %>% as.data.frame())

cat("\nWrong-sign flags:", sum(d$flagged & d$truth != 0 &
                                 sign(d$estimate) != sign(d$truth)), "\n")
