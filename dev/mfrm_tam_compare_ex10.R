# easyRaschBayes results for the second dataset in dev/mfrm-tam-compare.qmd:
# TAM's example data data.ex10 (398 persons, 3 raters, 5 dichotomous items,
# incomplete design). One brms fit with fixed raters, no halo term.
#
# Run from the package root:  Rscript dev/mfrm_tam_compare_ex10.R [--cores=4]
# Writes dev/results/mfrm_tam_compare_ex10.rds and a dated copy.

stopifnot(file.exists("DESCRIPTION"),
          read.dcf("DESCRIPTION")[, "Package"] == "easyRaschBayes")
suppressMessages({
  library(brms)
  library(dplyr)
  library(tidyr)
  pkgload::load_all(".", quiet = TRUE)
})
args  <- commandArgs(trailingOnly = TRUE)
cores <- as.integer(sub("--cores=", "", grep("^--cores=", args, value = TRUE)))
if (!length(cores)) cores <- 4L
t_start <- Sys.time()

data(data.ex10, package = "TAM")
d <- data.ex10 %>%
  pivot_longer(starts_with("I0"), names_to = "item", values_to = "y") %>%
  transmute(id = factor(pid), item = factor(item),
            rater = factor(paste0("R", rater)), y = as.integer(y)) %>%
  as.data.frame()
contrasts(d$item)  <- contr_sum_zero(levels(d$item))
contrasts(d$rater) <- contr_sum_zero(levels(d$rater))
pri <- prior(normal(0, 3), class = "Intercept") +
  prior(normal(0, 1.5), class = "b") + prior(exponential(1), class = "sd")
fit <- brm(y ~ 1 + item + rater + (1 | id), data = d, family = bernoulli(),
           prior = pri, chains = 4, cores = min(4L, cores), iter = 2000,
           seed = 2026, refresh = 0, backend = "stanli")

set.seed(2026)
q3  <- q3_statistic(fit, facet_var = rater, ndraws_use = 1000)
# SD of Q3 in replicated data = its spread when the model is true
q3_null <- q3 %>%
  group_by(item_pair, item_1, item_2, pair_type) %>%
  summarise(sd_rep = sd(q3_rep), .groups = "drop") %>%
  as.data.frame()

out <- list(
  severity = facet_parameters(fit, facet_var = rater)$summary,
  sd = VarCorr(fit)$id$sd, q3 = q3_post(q3)$summary, q3_null = q3_null,
  diagnostics = c(max_rhat = max(rhat(fit), na.rm = TRUE),
                  divergent = sum(subset(nuts_params(fit),
                                         Parameter == "divergent__")$Value)))
saveRDS(out, "dev/results/mfrm_tam_compare_ex10.rds")
saveRDS(out, paste0("dev/results/mfrm_tam_compare_ex10_",
                    format(Sys.Date(), "%Y%m%d"), ".rds"))
print(out$diagnostics)
message("Done in ", format(Sys.time() - t_start))
