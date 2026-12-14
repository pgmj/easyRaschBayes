# Run time of the vignette hurdle PCM fit: default backend (rstan) vs
# backend = "stanli" (brms >= 2.24.0).
#
# The comparison is the wall time of the whole brm() call, which includes
# model compilation for rstan (stanli has no compile step). Time outside the
# chains (compilation plus setup) is wall minus the slowest chain's
# warmup + sampling, where the backend reports per-chain times.
#
# Same data (taken from the saved vignette fit), formula, priors, stanvars,
# chains, iter and seed as vignettes/hpcm-rasch-analysis.Rmd.orig. Also
# saves the posterior summaries, so that we can check the two backends agree.
#
# Host (full run, about 10 min):
#   cd R_packages/easyRaschBayes
#   LANG=en_US.UTF-8 LC_ALL=en_US.UTF-8 nohup Rscript dev/stanli_benchmark_hpcm.R \
#     > dev/stanli_benchmark_hpcm.log 2>&1 &
# Smoke test (container): SMOKE=1 Rscript dev/stanli_benchmark_hpcm.R
#
# Output: dev/results/stanli_benchmark_hpcm.rds (+ dated copy). No fits are
# saved, only timings and summaries.

suppressPackageStartupMessages({
  library(brms)
  devtools::load_all(".", quiet = TRUE)
})

smoke <- identical(Sys.getenv("SMOKE"), "1")
iter   <- if (smoke) 200 else 2000
chains <- if (smoke) 2 else 4
seed   <- 2026

stopifnot(packageVersion("brms") >= "2.24.0")

df_hpcm <- readRDS("vignettes/fits/fit_hpcm.rds")$data[, c("response", "item", "id")]

prior_hpcm <- prior("normal(0, 3)", class = "Intercept") +
  prior("normal(0, 3)", class = "b", dpar = "hu") +
  prior("normal(0, 3)", class = "sd", group = "id") +
  prior("normal(0, 3)", class = "sd", group = "id", dpar = "hu") +
  prior("lkj(2)", class = "cor")

fit_one <- function(backend) {
  wall <- system.time(
    fit <- brm(
      bf(
        response | thres(gr = item) ~ 1 + (1 |g| id),
        hu ~ 0 + factor(item) + (1 |g| id)
      ),
      data     = df_hpcm,
      family   = hurdle_acat(),
      stanvars = hurdle_acat_stanvars(),
      prior    = prior_hpcm,
      chains   = chains, cores = chains, iter = iter,
      seed     = seed, backend = backend, refresh = 0
    )
  )[["elapsed"]]
  chain_time <- tryCatch(rstan::get_elapsed_time(fit$fit),
                         error = function(e) NULL)
  summ <- posterior::summarise_draws(
    posterior::subset_draws(posterior::as_draws_df(fit),
                            variable = c("^b_", "^sd_", "^cor_"), regex = TRUE)
  )
  max_chain <- if (is.null(chain_time)) NA_real_ else max(rowSums(chain_time))
  list(backend = backend, wall = wall, chain_time = chain_time,
       max_chain = max_chain, outside_chains = wall - max_chain,
       summary = summ,
       max_rhat = max(summ$rhat, na.rm = TRUE),
       min_ess_bulk = min(summ$ess_bulk, na.rm = TRUE),
       n_divergent = sum(nuts_params(fit)$Value[nuts_params(fit)$Parameter == "divergent__"]))
}

res <- lapply(c("rstan", "stanli"), function(b) {
  message("Fitting with backend = ", b)
  r <- fit_one(b)
  message(b, ": ", round(r$wall, 1), " s wall")
  r
})
names(res) <- c("rstan", "stanli")

out <- list(
  results  = res,
  settings = list(iter = iter, chains = chains, seed = seed, smoke = smoke,
                  n_rows = nrow(df_hpcm), cores = parallel::detectCores(),
                  date = Sys.time()),
  session  = sessionInfo()
)

dir.create("dev/results", showWarnings = FALSE)
stem <- if (smoke) "stanli_benchmark_hpcm_smoke" else "stanli_benchmark_hpcm"
saveRDS(out, file.path("dev/results", paste0(stem, ".rds")))
saveRDS(out, file.path("dev/results", paste0(stem, "_", format(Sys.Date(), "%Y%m%d"), ".rds")))

print(data.frame(
  backend = names(res),
  wall_s = sapply(res, `[[`, "wall"),
  slowest_chain_s = sapply(res, `[[`, "max_chain"),
  outside_chains_s = sapply(res, `[[`, "outside_chains"),
  max_rhat = sapply(res, `[[`, "max_rhat"),
  min_ess_bulk = sapply(res, `[[`, "min_ess_bulk"),
  divergent = sapply(res, `[[`, "n_divergent")
))
