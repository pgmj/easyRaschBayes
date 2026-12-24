# Feasibility check for DIF by a continuous covariate, see
# dev/dif-continuous-design.md. The uniform DIF model of dif_statistic(), with
# the 0/1 group indicator replaced by the standardised covariate, and the
# package's own extraction and anchoring.
#   Rscript dev/dif_continuous_proto.R sim SIMFIT   # from covariate_residuals_proto.R
#   Rscript dev/dif_continuous_proto.R phq9
suppressMessages({ pkgload::load_all(".", quiet = TRUE); library(brms) })
a <- commandArgs(TRUE)
if (a[1] == "sim") {
  s <- readRDS(a[2]); d <- s$fit$data[c("response", "item", "id")]; d$age <- s$age
} else {
  f <- readRDS("vignettes/fits/fit_pcm_phq9.rds")
  d <- f$data[c("response", "item", "id")]
  d$age <- phq9$age[as.integer(as.character(d$id))]
}
d <- d[!is.na(d$age), ]; p <- !duplicated(d$id)
d$difgroup <- (d$age - mean(d$age[p])) / sd(d$age[p])
items <- unique(as.character(d$item)); K <- length(items); B <- .stz_basis(K)
con <- paste0("difc", seq_len(K - 1))
for (m in seq_along(con)) d[[con[m]]] <- d$difgroup * B[match(d$item, items), m]
fml <- as.formula(paste("response | thres(gr = item) ~ 1 + (1 | id) + difgroup +",
                        paste(con, collapse = " + ")))
pr <- c(set_prior(sprintf("normal(0, %.6g)", sqrt(4 + 1 / K)), class = "b", coef = "difgroup"),
        do.call(c, lapply(con, function(x) set_prior("normal(0, 1)", class = "b", coef = x))),
        set_prior("normal(0, 3)", class = "Intercept"))
t0 <- Sys.time()
fit <- brm(fml, data = d, family = acat(), prior = pr, backend = "stanli",
           chains = 2, cores = 2, iter = 1500, warmup = 500, seed = 1, refresh = 0)
cat(a[1], "fit secs", round(as.numeric(difftime(Sys.time(), t0, units = "secs"))),
    " max Rhat fixed effects", round(max(rhat(fit)[grep("^b_dif", names(rhat(fit)))]), 3), "\n")
e <- .extract_dif_fixed(fit, items, con, B, "difgroup")
for (an in c("gini", "mean")) {
  r <- .dif_finish(e$draws_mat, e$impact, e$labels, NULL, NULL, items, an, NULL,
                   0.95, 0.5, c("low", "high"), "uniform")
  cat("--", an, "anchor:", if (an == "gini") r$anchor_items, " impact:",
      sprintf("%.2f (%.2f, %.2f)", r$impact$estimate, r$impact$lower, r$impact$upper), "\n")
  print(transform(as.data.frame(r$summary[c("item", "dif_estimate", "dif_lower", "dif_upper", "pd")]),
    dif_estimate = round(dif_estimate, 2), dif_lower = round(dif_lower, 2),
    dif_upper = round(dif_upper, 2), pd = round(pd, 3)), row.names = FALSE)
}
if (a[1] == "phq9") cat("age mean, SD:", mean(d$age[p]), sd(d$age[p]), "\n")
