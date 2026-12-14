# Step 2 of dev/dif-anchor-plan.md: prototypes of three ways to anchor DIF
# in a Bayesian PCM, compared on two simulated datasets.
#
#   A. Gini anchor point (Strobl et al., 2021) on the uniform DIF model's
#      draws, two variants:
#        gini_draw: per draw, the item whose alignment maximises the Gini
#                   index of |DIF - c| becomes the anchor in that draw;
#        gini_mean: the anchor item is chosen once from the posterior means,
#                   then used for every draw (= anchor_items with one item).
#   B. Regularized horseshoe on item x group DIF dummies, impact in its
#      own nlpar with a normal prior (no anchor rule at all).
#   C. Student-t item random slopes instead of normal ones.
#
# Reference points: the current default (mean of all items) and the true
# anchor (anchor_items = the DIF-free items).
#
# Datasets: "unbalanced" (I1, I2 +0.8 easier for the focal group, impact
# 0.3) and "null" (no DIF, impact 0.3). 400 persons, 6 items, 3 categories.
#
# Smoke test only: one dataset per scenario, so differences between methods
# are partly noise. Container: about 10-15 min with stanli.
#   LANG=C.UTF-8 LC_ALL=C.UTF-8 Rscript dev/dif_anchor_proto/proto.R

suppressPackageStartupMessages({
  library(brms)
  devtools::load_all(".", quiet = TRUE)
})

out_dir <- "dev/dif_anchor_proto"
chains <- 4; iter <- 1000; seed <- 2026
fit_args <- list(chains = chains, cores = min(4, chains), iter = iter,
                 backend = "stanli", refresh = 0, show_messages = FALSE,
                 silent = 2)

# ---- data ------------------------------------------------------------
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
  unbalanced = c(0.8, 0.8, 0, 0, 0, 0),
  null       = rep(0, 6)
)

# ---- Gini anchor ---------------------------------------------------------
gini_index <- function(x) {         # as easyRasch2:::.gini_index
  k <- length(x); s <- sum(x)
  if (!is.finite(s) || s <= 0) return(NA_real_)
  2 * sum(seq_len(k) * sort(x)) / (k * s) - (k + 1) / k
}
gini_pick <- function(d) {          # index of the Gini anchor item
  which.max(vapply(d, function(cc) gini_index(abs(d - cc)), numeric(1)))
}
gini_draw <- function(draws_mat, impact) {
  pick <- apply(draws_mat, 1, gini_pick)
  shift <- draws_mat[cbind(seq_len(nrow(draws_mat)), pick)]
  list(draws_mat = draws_mat - shift, impact = impact + shift,
       pick_share = table(factor(colnames(draws_mat)[pick],
                                 levels = colnames(draws_mat))) / length(pick))
}

summ <- function(method, scen, draws_mat, impact, truth, extra = NULL) {
  s <- .summarise_dif_draws(draws_mat, prob = 0.95, rope = 0.5)
  data.frame(scenario = scen, method = method, item = colnames(draws_mat),
             truth = truth, estimate = s$estimate, lower = s$lower,
             upper = s$upper, flag = s$flag,
             impact = mean(impact), impact_lower = quantile(impact, .025),
             impact_upper = quantile(impact, .975), row.names = NULL)
}

# ---- horseshoe model ---------------------------------------------------------
fit_horseshoe <- function(d, p0 = 1) {
  items <- sort(unique(d$item))
  D <- length(items)
  g <- as.numeric(d$group == "foc")
  dum <- paste0("dif", seq_len(D))
  for (j in seq_len(D)) d[[dum[j]]] <- g * (d$item == items[j])
  d$g <- g
  n_focal <- length(unique(d$id[g == 1]))
  # Piironen & Vehtari (2017) eq. 3.12 with the logistic pseudo SD 2 and
  # n = focal persons (each contributes one response per DIF dummy)
  tau0 <- p0 / (D - p0) * 2 / sqrt(n_focal)
  f <- bf(as.formula(paste0("response | thres(gr = item) ~ imp + dif")),
          imp ~ 0 + g + (1 | id),
          as.formula(paste("dif ~ 0 +", paste(dum, collapse = " + "))),
          nl = TRUE)
  pr <- set_prior(sprintf("horseshoe(df = 1, scale_global = %.5f, df_slab = 4, scale_slab = 1)", tau0),
                  class = "b", nlpar = "dif") +
    prior(normal(0, 2), class = "b", nlpar = "imp")
  fit <- do.call(brm, c(list(formula = f, data = d, family = acat(),
                             prior = pr, seed = seed,
                             control = list(adapt_delta = 0.95)), fit_args))
  dr <- as_draws_df(fit)
  m <- as.matrix(dr[, paste0("b_dif_", dum)])
  colnames(m) <- items
  list(fit = fit, draws_mat = m, impact = dr$b_imp_g, tau0 = tau0)
}

# ---- student-t slopes ----------------------------------------------------------
fit_student <- function(d) {
  d$g <- as.numeric(d$group == "foc")
  f <- bf(response | thres(gr = item) ~ 1 + (1 | id) + g +
            (0 + g | gr(item, dist = "student")))
  fit <- do.call(brm, c(list(formula = f, data = d, family = acat(),
                             seed = seed), fit_args))
  re <- ranef(fit, summary = FALSE)$item[, , "g"]
  list(fit = fit, draws_mat = re, impact = fixef(fit, summary = FALSE)[, "g"])
}

diag_of <- function(fit) {
  np <- nuts_params(fit)
  data.frame(divergent = sum(np$Value[np$Parameter == "divergent__"]),
             max_rhat = max(rhat(fit), na.rm = TRUE),
             time_s = sum(rstan::get_elapsed_time(fit$fit)) / chains)
}

# ---- run ---------------------------------------------------------------
rows <- list(); diags <- list(); picks <- list()
for (scen in names(scenarios)) {
  truth <- scenarios[[scen]]
  d <- sim_pcm(truth, seed = which(names(scenarios) == scen))
  clean <- paste0("I", which(truth == 0))
  message("== ", scen, ": baseline + uniform DIF model")
  fit0 <- do.call(brm, c(list(formula = response | thres(gr = item) ~ 1 + (1 | id),
                              data = d, family = acat(), seed = seed), fit_args))
  base <- dif_statistic(fit0, group_var = group, data = d, rope = 0.5,
                        refresh = 0, seed = seed, show_messages = FALSE,
                        silent = 2)
  dm <- base$dif_draws
  imp <- as.numeric(fixef(base$dif_model, summary = FALSE)[, "difgroup"])
  diags[[paste(scen, "normal slopes")]] <- diag_of(base$dif_model)

  rows[[length(rows) + 1]] <- summ("mean of all items", scen, dm, imp, truth)
  if (length(clean) < length(truth)) {
    a <- .apply_dif_anchor(dm, imp, colnames(dm), clean)
    rows[[length(rows) + 1]] <- summ("true anchor", scen, a$draws_mat, a$impact, truth)
  }
  gd <- gini_draw(dm, imp)
  picks[[scen]] <- gd$pick_share
  rows[[length(rows) + 1]] <- summ("gini per draw", scen, gd$draws_mat, gd$impact, truth)
  gm_item <- colnames(dm)[gini_pick(colMeans(dm))]
  gm <- .apply_dif_anchor(dm, imp, colnames(dm), gm_item)
  rows[[length(rows) + 1]] <- summ(paste0("gini on means (", gm_item, ")"), scen,
                                   gm$draws_mat, gm$impact, truth)

  message("== ", scen, ": horseshoe")
  hs <- fit_horseshoe(d)
  diags[[paste(scen, "horseshoe")]] <- diag_of(hs$fit)
  rows[[length(rows) + 1]] <- summ("horseshoe", scen, hs$draws_mat, hs$impact, truth)

  message("== ", scen, ": student-t slopes")
  st <- fit_student(d)
  diags[[paste(scen, "student-t")]] <- diag_of(st$fit)
  rows[[length(rows) + 1]] <- summ("student-t slopes", scen, st$draws_mat, st$impact, truth)
}

res <- do.call(rbind, rows)
diag_tab <- cbind(model = names(diags), do.call(rbind, diags))
out <- list(results = res, diagnostics = diag_tab, gini_picks = picks,
            settings = list(chains = chains, iter = iter, seed = seed,
                            backend = "stanli", date = Sys.time()),
            session = sessionInfo())
saveRDS(out, file.path(out_dir, "proto_smoke.rds"))
saveRDS(out, file.path(out_dir, paste0("proto_smoke_", format(Sys.Date(), "%Y%m%d"), ".rds")))

options(width = 160)
print(res, digits = 2)
print(diag_tab, digits = 3)
print(picks)
