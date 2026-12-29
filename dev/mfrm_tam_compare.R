# easyRaschBayes results for the comparison with TAM in dev/mfrm-tam-compare.qmd.
#
# Uses the saved fits of the MFRM vignette (vignettes/fits/, made by
# vignettes/fit-mfrm-vignette-models.R) and adds two fits with the rater as a
# fixed effect, because TAM only has fixed facets. The TAM models are fitted in
# the qmd itself, they take a few seconds each.
#
# Run from the package root:  Rscript dev/mfrm_tam_compare.R [--cores=4]
# Writes dev/results/mfrm_tam_compare.rds (read by the qmd) and a dated copy.
# About 3 minutes on 4 cores (container).

stopifnot(file.exists("DESCRIPTION"),
          read.dcf("DESCRIPTION")[, "Package"] == "easyRaschBayes")
suppressMessages({
  library(brms)
  library(dplyr)
  pkgload::load_all(".", quiet = TRUE)
})
args  <- commandArgs(trailingOnly = TRUE)
cores <- as.integer(sub("--cores=", "", grep("^--cores=", args, value = TRUE)))
if (!length(cores)) cores <- 4L
t_start <- Sys.time()

fit_dir <- "vignettes/fits"
d    <- readRDS(file.path(fit_dir, "mfrm_data.rds"))
fits <- list(
  rsm     = readRDS(file.path(fit_dir, "fit_mfrm_rsm.rds")),
  halo    = readRDS(file.path(fit_dir, "fit_mfrm_rsm_halo.rds")),
  scales  = readRDS(file.path(fit_dir, "fit_mfrm_rsm_scales.rds")),
  rm_halo = readRDS(file.path(fit_dir, "fit_mfrm_rm_halo.rds"))
)

# --- Fixed rater effect, same priors as the vignette models ----------------
dd <- d
contrasts(dd$item)  <- contr_sum_zero(levels(dd$item))
contrasts(dd$rater) <- contr_sum_zero(levels(dd$rater))
pri <- prior(normal(0, 3), class = "Intercept") +
  prior(normal(0, 1.1547), class = "b") +
  prior(exponential(1), class = "sd")
fit_fixed <- function(formula) {
  brm(formula, data = dd, family = acat(), prior = pri, chains = 4,
      cores = min(4L, cores), iter = 2000, seed = 2026, refresh = 0,
      backend = "stanli")
}
fits$rsm_fixed  <- fit_fixed(rating ~ 1 + item + rater + (1 | id))
fits$halo_fixed <- fit_fixed(rating ~ 1 + item + rater + (1 | id) +
                               (1 | rater:id))
diagnostics <- lapply(fits, function(f) data.frame(
  max_rhat = max(rhat(f), na.rm = TRUE),
  divergent = sum(subset(nuts_params(f), Parameter == "divergent__")$Value)
)) %>% bind_rows(.id = "model")

# --- Statistics, one job per model and statistic ----------------------------
nd <- 1000L
jobs <- list(
  infit_rater_rsm    = function() infit_post(infit_statistic(fits$rsm, facet_var = rater, by = "facet", ndraws_use = nd))$summary,
  infit_rater_halo   = function() infit_post(infit_statistic(fits$halo, facet_var = rater, by = "facet", ndraws_use = nd))$summary,
  infit_rater_scales = function() infit_post(infit_statistic(fits$scales, facet_var = rater, by = "facet", ndraws_use = nd))$summary,
  infit_rater_rm     = function() infit_post(infit_statistic(fits$rm_halo, facet_var = rater, by = "facet", ndraws_use = nd))$summary,
  infit_item_rsm     = function() infit_post(infit_statistic(fits$rsm, facet_var = rater, by = "item", ndraws_use = nd))$summary,
  infit_cell_rsm     = function() infit_post(infit_statistic(fits$rsm, facet_var = rater, ndraws_use = nd))$summary,
  infit_cell_halo    = function() infit_post(infit_statistic(fits$halo, facet_var = rater, ndraws_use = nd))$summary,
  q3_rsm             = function() q3_post(q3_statistic(fits$rsm, facet_var = rater, ndraws_use = nd))$summary,
  q3_halo            = function() q3_post(q3_statistic(fits$halo, facet_var = rater, ndraws_use = nd))$summary,
  bias_rsm           = function() interaction_statistic(fits$rsm, facet_var = rater, ndraws_use = nd)$summary,
  bias_halo          = function() interaction_statistic(fits$halo, facet_var = rater, ndraws_use = nd)$summary,
  loo                = function() loo_compare(loo(fits$rsm), loo(fits$halo))
)
RNGkind("L'Ecuyer-CMRG")
set.seed(2026)
stats <- parallel::mclapply(jobs, function(f) {
  tryCatch(suppressMessages(f()), error = function(e) {
    structure(conditionMessage(e), class = "job_error")
  })
}, mc.cores = cores, mc.preschedule = FALSE)
bad <- vapply(stats, inherits, logical(1), c("job_error", "try-error"))
if (any(bad)) {
  print(stats[bad])
  stop("Failed jobs: ", paste(names(stats)[bad], collapse = ", "))
}

facets <- lapply(fits, function(f) {
  facet_parameters(f, facet_var = rater)[c("summary", "facet_sd", "thresholds")]
})

# Items: linear predictor at each criterion, centred per draw. Same as
# item_parameters() locations up to centring, sign as difficulty.
item_locations <- function(fit) {
  b <- as.matrix(as_draws_df(fit)[paste0("b_item", 1:3)])
  loc <- -b %*% t(contr_sum_zero(levels(d$item)))
  data.frame(item = levels(d$item), location = colMeans(loc),
             se = apply(loc, 2, sd), row.names = NULL)
}
items <- lapply(fits, item_locations)

# Persons: posterior mean and SD of the person effect
persons <- lapply(fits, function(f) {
  r <- ranef(f, groups = "id")$id[, , "Intercept"]
  data.frame(id = rownames(r), eap = r[, "Estimate"], sd = r[, "Est.Error"],
             row.names = NULL)
})
sds <- lapply(fits, function(f) lapply(VarCorr(f), function(v) v$sd))

out <- list(data = d, truth = readRDS(file.path(fit_dir, "mfrm_truth.rds")),
            facets = facets, items = items, persons = persons, sds = sds,
            stats = stats, diagnostics = diagnostics,
            settings = list(ndraws_use = nd, date = Sys.Date(),
                            version = read.dcf("DESCRIPTION")[, "Version"],
                            brms = as.character(packageVersion("brms"))))
saveRDS(out, "dev/results/mfrm_tam_compare.rds")
saveRDS(out, paste0("dev/results/mfrm_tam_compare_",
                    format(Sys.Date(), "%Y%m%d"), ".rds"))
print(diagnostics)
message("Done in ", format(Sys.time() - t_start))
