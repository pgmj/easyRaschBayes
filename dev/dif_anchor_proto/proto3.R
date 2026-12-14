# Step 2, round 3 of dev/dif-anchor-plan.md: fixed-effects uniform DIF.
#
# The random-slope DIF model, (0 + g | item), shrinks DIF towards the mean
# of all items before any anchor is applied. Here DIF is instead one fixed
# coefficient per item (item x group dummies for ALL items) with a
# normal(0, 1) prior, plus the impact g with normal(0, 2). The likelihood
# identifies only impact + DIF_i, so the priors decide the split in the
# fit, and the anchor rule decides it afterwards, per draw.
#
# Both models are fitted to the same two unbalanced datasets as round 2
# (I1, I2 +0.8, impact 0.3; n = 400 and n = 1000), and the same anchor
# rules are applied to both: mean of all items, true anchor, median per
# draw, Gini on the posterior means.
#
# Smoke test only (container, stanli, one dataset per n):
#   LANG=C.UTF-8 LC_ALL=C.UTF-8 Rscript dev/dif_anchor_proto/proto3.R

suppressPackageStartupMessages({
  library(brms)
  devtools::load_all(".", quiet = TRUE)
})

out_dir <- "dev/dif_anchor_proto"
chains <- 4; iter <- 1000; seed <- 2026
fit_args <- list(chains = chains, cores = min(4, chains), iter = iter,
                 backend = "stanli", refresh = 0, show_messages = FALSE,
                 silent = 2)

# Same generator and seeds as proto2.R
sim_pcm <- function(dif, impact = 0.3, n = 400, seed = 1) {
  set.seed(seed)
  items <- paste0("I", seq_along(dif))
  grp <- rep(c("ref", "foc"), each = n / 2)
  theta <- rnorm(n, ifelse(grp == "foc", impact, 0))
  k <- length(dif)
  tau <- cbind(seq(-1.5, 0.5, length.out = k), seq(-0.5, 1.5, length.out = k))
  draw1 <- function(th, t) {
    eta <- c(0, cumsum(th - t))
    sample(0:2, 1, prob = exp(eta - max(eta)))
  }
  d <- expand.grid(id = seq_len(n), item = items, stringsAsFactors = FALSE)
  d$group <- factor(grp[d$id], levels = c("ref", "foc"))
  ii <- match(d$item, items)
  d$response <- mapply(function(p, i) {
    draw1(theta[p] + (grp[p] == "foc") * dif[i], tau[i, ])
  }, d$id, ii) + 1
  d
}

scenarios <- list(
  unbalanced_400  = list(dif = c(0.8, 0.8, 0, 0, 0, 0), n = 400, seed = 1),
  unbalanced_1000 = list(dif = c(0.8, 0.8, 0, 0, 0, 0), n = 1000, seed = 3)
)

gini_index <- function(x) {         # as easyRasch2:::.gini_index
  k <- length(x); s <- sum(x)
  if (!is.finite(s) || s <= 0) return(NA_real_)
  2 * sum(seq_len(k) * sort(x)) / (k * s) - (k + 1) / k
}
gini_pick <- function(d) {
  which.max(vapply(d, function(cc) gini_index(abs(d - cc)), numeric(1)))
}
median_draw <- function(draws_mat, impact) {
  shift <- apply(draws_mat, 1, stats::median)
  list(draws_mat = draws_mat - shift, impact = impact + shift)
}
mean_draw <- function(draws_mat, impact) {
  shift <- rowMeans(draws_mat)
  list(draws_mat = draws_mat - shift, impact = impact + shift)
}

summ <- function(model, method, scen, draws_mat, impact, truth) {
  s <- .summarise_dif_draws(draws_mat, prob = 0.95, rope = 0.5)
  data.frame(scenario = scen, model = model, method = method,
             item = colnames(draws_mat), truth = truth,
             estimate = s$estimate, lower = s$lower, upper = s$upper,
             flag = s$flag, impact = mean(impact),
             impact_lower = quantile(impact, .025),
             impact_upper = quantile(impact, .975), row.names = NULL)
}

all_anchors <- function(model, scen, dm, imp, truth) {
  clean <- colnames(dm)[truth == 0]
  out <- list()
  m <- mean_draw(dm, imp)
  out[[1]] <- summ(model, "mean of all items", scen, m$draws_mat, m$impact, truth)
  a <- .apply_dif_anchor(dm, imp, colnames(dm), clean)
  out[[2]] <- summ(model, "true anchor", scen, a$draws_mat, a$impact, truth)
  md <- median_draw(dm, imp)
  out[[3]] <- summ(model, "median per draw", scen, md$draws_mat, md$impact, truth)
  gi <- colnames(dm)[gini_pick(colMeans(dm))]
  g <- .apply_dif_anchor(dm, imp, colnames(dm), gi)
  out[[4]] <- summ(model, paste0("gini on means (", gi, ")"), scen,
                   g$draws_mat, g$impact, truth)
  do.call(rbind, out)
}

fit_fixed <- function(d) {
  items <- sort(unique(d$item))
  g <- as.numeric(d$group == "foc")
  dum <- paste0("dif", seq_along(items))
  for (j in seq_along(items)) d[[dum[j]]] <- g * (d$item == items[j])
  d$g <- g
  f <- bf(as.formula(paste("response | thres(gr = item) ~ 1 + (1 | id) + g +",
                           paste(dum, collapse = " + "))))
  pr <- prior(normal(0, 1), class = "b") +
    prior(normal(0, 2), class = "b", coef = "g")
  fit <- do.call(brm, c(list(formula = f, data = d, family = acat(),
                             prior = pr, seed = seed), fit_args))
  fe <- fixef(fit, summary = FALSE)
  m <- fe[, dum, drop = FALSE]
  colnames(m) <- items
  list(fit = fit, draws_mat = m, impact = as.numeric(fe[, "g"]))
}

diag_of <- function(fit) {
  np <- nuts_params(fit)
  data.frame(divergent = sum(np$Value[np$Parameter == "divergent__"]),
             max_rhat = max(rhat(fit), na.rm = TRUE),
             time_s = sum(rstan::get_elapsed_time(fit$fit)) / chains)
}

rows <- list(); diags <- list()
for (scen in names(scenarios)) {
  truth <- scenarios[[scen]]$dif
  d <- sim_pcm(truth, n = scenarios[[scen]]$n, seed = scenarios[[scen]]$seed)

  message("== ", scen, ": random slopes")
  fit0 <- do.call(brm, c(list(formula = response | thres(gr = item) ~ 1 + (1 | id),
                              data = d, family = acat(), seed = seed), fit_args))
  rs <- dif_statistic(fit0, group_var = group, data = d, refresh = 0,
                      seed = seed, show_messages = FALSE, silent = 2)
  imp_rs <- as.numeric(fixef(rs$dif_model, summary = FALSE)[, "difgroup"])
  diags[[paste(scen, "random slopes")]] <- diag_of(rs$dif_model)
  rows[[length(rows) + 1]] <- all_anchors("random slopes", scen, rs$dif_draws,
                                          imp_rs, truth)

  message("== ", scen, ": fixed effects")
  fx <- fit_fixed(d)
  diags[[paste(scen, "fixed effects")]] <- diag_of(fx$fit)
  rows[[length(rows) + 1]] <- all_anchors("fixed effects", scen, fx$draws_mat,
                                          fx$impact, truth)
}

res <- do.call(rbind, rows)
diag_tab <- cbind(model = names(diags), do.call(rbind, diags))
out <- list(results = res, diagnostics = diag_tab,
            settings = list(chains = chains, iter = iter, seed = seed,
                            backend = "stanli", dif_prior = "normal(0, 1)",
                            impact_prior = "normal(0, 2)", date = Sys.time()),
            session = sessionInfo())
saveRDS(out, file.path(out_dir, "proto3_smoke.rds"))
saveRDS(out, file.path(out_dir, paste0("proto3_smoke_", format(Sys.Date(), "%Y%m%d"), ".rds")))

options(width = 200)
print(res, digits = 2)
print(diag_tab, digits = 3)
