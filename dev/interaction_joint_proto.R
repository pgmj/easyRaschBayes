# Prototype: joint one-step estimate for interaction_statistic(interaction
# = "group"), against the per-element step (as built) and a fixed-effects
# refit (the TAM route). dev/mfrm-tam-gap-analysis.md, "Group sim results
# (2026-12-19): artificial differential severity".
#
# Problem: the per-element step T_j / I_jj is score-conditional. With two
# raters per person and the total fixed, one rater's differential severity
# appears with the opposite sign in its co-raters' scores (artificial DIF,
# Andrich & Hagquist, 2012).
#
# Joint step: per draw, T (elements) and the full conditional information
# matrix I, whose off-diagonal entries are the conditional covariances of
# the block scores of two raters within persons, summed over persons.
# delta = ginv(I) T. The covariance of blocks j and k for a person comes
# from Var(S_j + S_k | r) = Var(S_j | r) + Var(S_k | r) + 2 Cov, with the
# variance of the merged block from .cond_block_moments().
#
# Refit: rating ~ 1 + item + rater:foc + (1 | rater) + (1 | id), foc = 1
# for the focal group, one fixed coefficient per rater (impact goes into
# the common part, which the anchor removes).
#
# Datasets: the same seeds as dev/interaction_group_sim.R. Anchors: mean,
# median_means, gini_draw, true, as there. Per-row 95% intervals, ROPE 0.5.
#
# Container prototype: Rscript dev/interaction_joint_proto.R --cores=4
# Output: dev/results/interaction_joint_proto.rds (gitignored).

stopifnot(file.exists("DESCRIPTION"),
          read.dcf("DESCRIPTION")[, "Package"] == "easyRaschBayes")
suppressMessages({
  devtools::load_all(".", quiet = TRUE)
  source("dev/interaction_conditional_helpers.R")
  library(brms)
})
cores_arg <- grep("^--cores=", commandArgs(trailingOnly = TRUE), value = TRUE)
N_WORKERS <- if (length(cores_arg)) as.integer(sub("^--cores=", "", cores_arg)) else 4L

# Settings and data generator from the simulation script, without running it
keep <- c("CHAINS", "ITER", "WARMUP", "DSF", "IMPACT", "PROB", "ROPE",
          "ITEMS", "TAU", "ADAPT_MAIN", "conditions", "dsf_vector",
          "sim_ratings", "fit_model", "gini_pick")
ex <- parse("dev/interaction_group_sim.R")
for (e in ex) {
  if (is.call(e) && identical(e[[1]], as.name("<-")) &&
      is.name(e[[2]]) && as.character(e[[2]]) %in% keep) eval(e)
  if (is.call(e) && identical(e[[1]], as.name("<-")) &&
      is.call(e[[2]]) && identical(e[[2]][[1]], as.name("$")) &&
      identical(e[[2]][[2]], as.name("conditions"))) eval(e)
}
NDRAWS <- 500L

jobs <- rbind(
  data.frame(cell = c("null_n400_r6", "one_n400_r6", "two_same_n400_r6",
                      "two_mixed_n400_r6"), rep = 1L),
  data.frame(cell = c("null_n400_r6", "one_n400_r6", "two_same_n400_r6",
                      "two_mixed_n400_r6"), rep = 2L),
  data.frame(cell = c("one_n400_r12", "two_mixed_n400_r12"), rep = 1L)
)

# One draw: per-element and joint steps, observed and replicated
joint_draw <- function(prob, person_idx, item_idx, x_obs, block, nb, gi,
                       pairs) {
  st <- .cond_draw_setup(prob, person_idx, item_idx, x_obs)
  x_rep <- .cond_replicate(st)
  x_rep[is.na(x_obs)] <- NA
  bm <- .cond_block_moments(st, block, nb)
  E <- bm$E
  V <- bm$V
  S_obs <- .block_sums(x_obs, block, nb)
  S_rep <- .block_sums(x_rep, block, nb)
  ne <- 2L * nb
  elem <- function(b) b + (gi - 1L) * nb      # per person, for block b
  Imat <- matrix(0, ne, ne)
  T_obs <- T_rep <- numeric(ne)
  for (b in seq_len(nb)) {
    p <- which(!is.na(V[, b]) & V[, b] > 1e-12)
    el <- elem(b)[p]
    diag(Imat) <- diag(Imat) + tabulate_sum(V[p, b], el, ne)
    T_obs <- T_obs + tabulate_sum(S_obs[p, b] - E[p, b], el, ne)
    T_rep <- T_rep + tabulate_sum(S_rep[p, b] - E[p, b], el, ne)
  }
  for (q in seq_len(nrow(pairs))) {
    j <- pairs[q, 1L]
    k <- pairs[q, 2L]
    b2 <- block
    b2[block == k] <- j
    Vjk <- .cond_block_moments(st, b2, nb)$V[, j]
    p <- which(!is.na(V[, j]) & !is.na(V[, k]))
    if (!length(p)) next
    cv <- (Vjk[p] - V[p, j] - V[p, k]) / 2
    for (g in unique(gi[p])) {
      s <- sum(cv[gi[p] == g])
      a <- j + (g - 1L) * nb
      c <- k + (g - 1L) * nb
      Imat[a, c] <- Imat[a, c] + s
      Imat[c, a] <- Imat[c, a] + s
    }
  }
  d <- diag(Imat)
  G <- MASS::ginv(Imat)
  list(diag_obs = T_obs / d, diag_rep = T_rep / d,
       joint_obs = as.vector(G %*% T_obs), joint_rep = as.vector(G %*% T_rep))
}
tabulate_sum <- function(v, idx, n) {
  out <- numeric(n)
  s <- rowsum(v, idx)
  out[as.integer(rownames(s))] <- s[, 1L]
  out
}

anchor_set <- function(obs, rep, truth, refit = FALSE) {
  U <- truth == 0
  ctr <- function(m, w) m - rowMeans(m[, w, drop = FALSE])
  diff <- if (refit) obs else obs - rep
  g <- gini_pick(diff)
  if (refit) {
    list(mean = ctr(obs, TRUE), median_means = obs - median(colMeans(obs)),
         gini_draw = obs - obs[, g], true = ctr(obs, U), g = g)
  } else {
    list(mean = list(ctr(obs, TRUE), ctr(rep, TRUE)),
         median_means = list(obs - median(colMeans(obs - rep)), rep),
         gini_draw = list(obs - obs[, g], rep - rep[, g]),
         true = list(ctr(obs, U), ctr(rep, U)), g = g)
  }
}

run_job <- function(cell, rep) {
  cr <- conditions[conditions$cell == cell, ]
  seed <- 100000L * cr$cell_id + rep + 50000L
  d <- sim_ratings(cr$scenario, cr$n, cr$raters, seed)
  truth_v <- dsf_vector(cr$scenario, cr$raters)
  t0 <- Sys.time()
  fit <- fit_model(bf(rating ~ 1 + item + (1 | rater) + (1 | id)), d, seed,
                   ADAPT_MAIN)
  fs <- .facet_setup(fit, "id", "item", "rater", "proto")
  fr <- fs$facet
  dd <- .cond_prepare_data(fs$model, "rating", .cell_col, "id")
  ci <- match(as.character(dd$unique_items), levels(fr$cell))
  block <- match(fr$cell_facet[ci], fr$facet_levels)
  nb <- length(fr$facet_levels)
  persons <- sort(unique(fs$model$data$id))
  gm <- .interaction_person_groups(fit, d, persons, "id", "group", "proto")
  has <- !is.na(.block_sums(dd$x_obs, block, nb))
  pairs <- which(crossprod(has) > 0 & upper.tri(diag(nb)), arr.ind = TRUE)
  set.seed(seed)
  ids <- .select_draw_ids(fit, NDRAWS)
  pd <- .cond_map_draws(fs$model, ids, dd$n_cat_max, joint_draw,
                        person_idx = dd$person_idx, item_idx = dd$item_idx,
                        x_obs = dd$x_obs, block = block, nb = nb,
                        gi = gm$index, pairs = pairs)
  con <- function(what) {
    m <- do.call(rbind, lapply(pd, `[[`, what))
    m[, nb + seq_len(nb)] - m[, seq_len(nb)]
  }
  raters <- as.character(fr$facet_levels)
  truth <- unname(truth_v[raters])
  stat_sec <- as.numeric(difftime(Sys.time(), t0, units = "secs"))

  # Refit with fixed rater x focal terms
  d$foc <- as.numeric(d$group == "focal")
  t1 <- Sys.time()
  fit2 <- fit_model(bf(rating ~ 1 + item + rater:foc + (1 | rater) + (1 | id)),
                    d, seed, ADAPT_MAIN)
  B <- posterior::as_draws_matrix(fit2)
  B <- B[, paste0("b_rater", raters, ":foc")]
  B <- matrix(as.numeric(B), nrow = nrow(B))
  refit_sec <- as.numeric(difftime(Sys.time(), t1, units = "secs"))
  np <- nuts_params(fit2)

  out <- list()
  lab <- data.frame(rater = raters, truth = truth)
  for (meth in c("diag", "joint")) {
    a <- anchor_set(con(paste0(meth, "_obs")), con(paste0(meth, "_rep")),
                    truth)
    for (an in c("mean", "median_means", "gini_draw", "true")) {
      s <- .interaction_summary(a[[an]][[1]], a[[an]][[2]], lab, PROB, ROPE,
                                "Bias", "none")$summary
      s$is_anchor <- an == "gini_draw" & seq_len(nb) == a$g
      out[[paste(meth, an)]] <- cbind(method = meth, anchor = an, s)
    }
  }
  a <- anchor_set(B, NULL, truth, refit = TRUE)
  for (an in c("mean", "median_means", "gini_draw", "true")) {
    sm <- .summarise_dif_draws(a[[an]], PROB, ROPE)
    s <- lab
    s$estimate <- sm$estimate
    s$lower <- sm$lower
    s$upper <- sm$upper
    s$flag <- sub("^DIF ", "Bias ", sm$flag)
    s$is_anchor <- an == "gini_draw" & seq_len(nb) == a$g
    out[[paste("refit", an)]] <- cbind(method = "refit", anchor = an, s)
  }
  keepc <- c("method", "anchor", "rater", "truth", "estimate", "lower",
             "upper", "flag", "is_anchor")
  res <- do.call(rbind, lapply(out, function(x) x[, keepc]))
  cbind(cell = cell, rep = rep, res, row.names = NULL) |>
    transform(stat_sec = stat_sec, refit_sec = refit_sec,
              refit_div = sum(np$Value[np$Parameter == "divergent__"]))
}

cl <- parallel::makePSOCKcluster(N_WORKERS, outfile = "")
parallel::clusterCall(cl, function(dir) {
  setwd(dir)
  suppressMessages({
    devtools::load_all(".", quiet = TRUE)
    source("dev/interaction_conditional_helpers.R")
    library(brms)
  })
  NULL
}, getwd())
parallel::clusterExport(cl, c(keep, "NDRAWS", "joint_draw", "tabulate_sum",
                              "anchor_set", "run_job", "jobs"))
res <- parallel::parLapplyLB(cl, seq_len(nrow(jobs)), function(i) {
  t0 <- Sys.time()
  r <- tryCatch(run_job(jobs$cell[i], jobs$rep[i]),
                error = function(e) conditionMessage(e))
  cat(format(Sys.time()), jobs$cell[i], jobs$rep[i],
      if (is.character(r)) paste("ERROR", r) else "ok",
      round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min\n")
  r
}, chunk.size = 1L)
parallel::stopCluster(cl)
err <- vapply(res, is.character, logical(1))
if (any(err)) print(unlist(res[err]))
all_res <- do.call(rbind, res[!err])
saveRDS(all_res, file.path("dev", "results", "interaction_joint_proto.rds"))
cat("saved", sum(!err), "jobs\n")
