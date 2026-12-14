# Calibration plots on the vignette fits, in-sample and LOO
# (easyRaschBayes 0.4.0.9001, PAV calibration, see dev/pav-calibration-plan.md
# and dev/pav_calibration.qmd).
#
# Fits: vignettes/fits/ (not in git, made by vignettes/fit-vignette-models.R
# and vignettes/fit-mfrm-vignette-models.R).
#   pcm   fit_pcm_phq9.rds      PHQ-9, 600 persons, 9 items, 4 categories
#   mfrm  fit_mfrm_rsm_halo.rds simulated ratings, 6 raters, 4 criteria,
#                               R6 discrimination 0.4, R3 central tendency
#   hpcm  fit_hpcm.rds          PHQ-9 NHANES, 1,000 persons, hurdle PCM
#   pcm_nhanes fit_pcm_nhanes.rds  PCM on the same data
# Each fit is checked with loo = TRUE and loo = FALSE (band = "joint"),
# 500 draws, B = 1000. The output = "data" tibbles are saved.
#
# Run from the package root (about 5 min on one core):
#   LANG=en_US.UTF-8 LC_ALL=en_US.UTF-8 Rscript dev/pav_calibration_examples.R

stopifnot(file.exists("DESCRIPTION"),
          read.dcf("DESCRIPTION")[, "Package"] == "easyRaschBayes")
suppressMessages({
  devtools::load_all(".", quiet = TRUE)
  library(brms)
})

fits <- c(pcm        = "fit_pcm_phq9.rds",
          mfrm       = "fit_mfrm_rsm_halo.rds",
          hpcm       = "fit_hpcm.rds",
          pcm_nhanes = "fit_pcm_nhanes.rds")
stopifnot(all(file.exists(file.path("vignettes", "fits", fits))))

run_one <- function(name, loo) {
  fit <- readRDS(file.path("vignettes", "fits", fits[[name]]))
  set.seed(2026)
  t0 <- Sys.time()
  d <- switch(name,
    pcm  = plot_calibration(fit, loo = loo, ndraws_use = 500,
                            output = "data"),
    mfrm = plot_calibration(fit, facet_var = rater, by = "facet", loo = loo,
                            ndraws_use = 500, output = "data"),
    hpcm = plot_calibration_hpcm(fit, by = "pooled", loo = loo,
                                 ndraws_use = 500, output = "data"),
    pcm_nhanes = plot_calibration(fit, by = "pooled", loo = loo,
                                  ndraws_use = 500, output = "data")
  )
  stopifnot(nrow(d) > 0, all(c("p", "cep", "lower", "upper", "outside") %in%
                               names(d)))
  cat(format(Sys.time()), name, "loo =", loo, nrow(d), "rows in",
      round(as.numeric(difftime(Sys.time(), t0, units = "secs"))), "s\n")
  d
}

out <- list()
for (name in names(fits)) {
  out[[name]] <- list(loo = run_one(name, TRUE), insample = run_one(name, FALSE))
}
out$settings <- list(ndraws_use = 500, B = 1000, seed = 2026,
                     band_insample = "joint")
out$session <- sessionInfo()

dir.create(file.path("dev", "results"), showWarnings = FALSE)
saveRDS(out, file.path("dev", "results", "pav_calibration_examples.rds"))
saveRDS(out, file.path("dev", "results",
                       paste0("pav_calibration_examples", Sys.Date(), ".rds")))
cat("saved\n")
