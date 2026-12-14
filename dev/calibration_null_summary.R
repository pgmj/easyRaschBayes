# Summary of dev/calibration_null.R (PAV calibration step 5).
# Run from the package root:
#   Rscript dev/calibration_null_summary.R            # full run
#   RUN=calibration_null_smoke Rscript dev/calibration_null_summary.R

stopifnot(file.exists("DESCRIPTION"))
run <- Sys.getenv("RUN", "calibration_null")
res <- readRDS(file.path("dev", "results", paste0(run, ".rds")))
info <- res$info
it <- res$items

cat("Replications per cell:\n")
print(table(info$cell))

# Distinct datasets per cell (a repeated seed would repeat data)
dup <- tapply(info$data_sum, info$cell, function(x) sum(duplicated(x)))
cat("\nRepeated datasets per cell (should be 0):\n")
print(dup)

cat("\nConvergence: replications with max Rhat > 1.01 per cell:\n")
print(tapply(info$rhat_max > 1.01, info$cell, sum))

cat("\nMinutes per replication (median fit, median calibration):\n")
print(round(cbind(
  fit = tapply(info$fit_sec, info$cell, median) / 60,
  calib = tapply(info$calib_sec, info$cell, median) / 60
), 2))

it$which <- ifelse(it$cond == "lowdisc" & it$item == "I1", "I1 (a = 0.5)",
                   ifelse(it$cond == "lowdisc", "other items",
                          "all items (null)"))
agg <- function(x) {
  stats::aggregate(
    cbind(outside, slope, citl, dev_lo, dev_hi) ~ n + which + mode + event,
    data = x, FUN = mean
  )
}
show <- function(x) {
  x[, c("outside", "slope", "citl", "dev_lo", "dev_hi")] <-
    round(x[, c("outside", "slope", "citl", "dev_lo", "dev_hi")], 3)
  print(x[order(x$n, x$which, x$mode, x$event), ], row.names = FALSE)
}

cat("\n=== Question 1: correct model (null cells) ===\n")
cat("Mean over items and replications. Pointwise band 95%, so a calibrated",
    "band gives outside near .05. slope 1 = parallel to the diagonal.\n")
show(agg(it[it$cond == "null", ]))

cat("\n=== Question 2: item I1 with discrimination 0.5 ===\n")
show(agg(it[it$cond == "lowdisc", ]))

# Detection: is I1 the item with the largest share outside (mean over its
# events) in a replication? Chance is 1/9 = .11.
cat("\nShare of replications where I1 has the largest mean 'outside'",
    "(chance .11), and the lowest mean slope:\n")
ld <- it[it$cond == "lowdisc", ]
per_item <- stats::aggregate(cbind(outside, slope) ~ n + mode + rep + item,
                             data = ld, FUN = mean)
det <- do.call(rbind, lapply(
  split(per_item, list(per_item$n, per_item$mode, per_item$rep), drop = TRUE),
  function(x) data.frame(n = x$n[1], mode = x$mode[1],
                         top_outside = x$item[which.max(x$outside)] == "I1",
                         min_slope = x$item[which.min(x$slope)] == "I1"))
)
print(stats::aggregate(cbind(top_outside, min_slope) ~ n + mode, data = det,
                       FUN = mean))

cat("\nPareto k > 0.7 with LOO: mean count of responses per replication",
    "(of n x 9 responses; each response counted once, under event 1):\n")
pk <- it[it$mode == "loo" & it$event == sort(unique(it$event))[1], ]
pk <- stats::aggregate(pareto_k_high ~ cell + rep, data = pk, FUN = sum)
print(stats::aggregate(pareto_k_high ~ cell, data = pk, FUN = mean))
