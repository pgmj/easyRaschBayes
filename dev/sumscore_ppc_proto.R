# Prototype: sum score predictive check for new persons.
# Plan: dev/sumscore-ppc-plan.md. Not part of the package.
# Run from the package root (under a minute per fit, one core):
#   Rscript dev/sumscore_ppc_proto.R [phq9|nhanes|hpcm] [ndraws]
# Then, when nhanes and hpcm are both done, for the comparison figure:
#   Rscript dev/sumscore_ppc_proto.R compare
# Discrete rootogram, ours against bayesplot's (refreshes both predictions):
#   Rscript dev/sumscore_ppc_proto.R rootogram [ndraws]

suppressMessages({
  pkgload::load_all(".", quiet = TRUE)
  library(brms)
  library(ggplot2)
})

# Person scores, observed and predicted -----------------------------------
# persons: "new" draws persons from the estimated latent distribution.
#   "resampled" (brms's default for new levels) and "observed" are only here
#   to show that they hide a misfitting person distribution.
# score: "sum" = sum score, "count" = number of items answered above the
#   lowest category. In the hurdle model the count depends on the hurdle part
#   only. Both work for the PCM too, so the models can be compared.
# The model type is read from the family, so there is nothing to choose.
sumscore_draws <- function(model, person_var = "id", ndraws = 1000,
                           persons = c("new", "resampled", "observed")) {
  persons <- match.arg(persons)
  nd <- model$data
  resp <- all.vars(model$formula$formula[[2]])[1]
  id <- as.character(nd[[person_var]])
  fam <- stats::family(model)$family
  lowest <- if (fam == "acat") 1L else 0L     # acat is coded from 1
  n_items <- table(id)
  if (length(unique(n_items)) > 1L) {
    stop("Persons answered different numbers of items. Not handled yet.")
  }
  if (persons != "observed") nd[[person_var]] <- paste0("new_", id)
  yrep <- posterior_predict(
    model, newdata = nd, ndraws = ndraws, allow_new_levels = TRUE,
    sample_new_levels = if (persons == "resampled") "uncertainty" else
      "gaussian"
  ) - lowest
  y <- as.integer(as.character(nd[[resp]])) - lowest
  by_person <- function(m) t(rowsum(t(m), id, reorder = FALSE))
  list(
    y = list(sum = drop(by_person(t(y))), count = drop(by_person(t(1L * (y > 0))))),
    yrep = list(sum = by_person(yrep), count = by_person(1L * (yrep > 0))),
    n_items = as.integer(n_items[1]),
    max = c(sum = sum(tapply(y, nd[[2]], max)), count = as.integer(n_items[1]))
  )
}

# Counts per score with pointwise intervals ---------------------------------
sumscore_table <- function(d, score = "sum", prob = 0.95) {
  lev <- 0:d$max[[score]]
  tab <- function(x) tabulate(x + 1L, nbins = length(lev))
  rep_n <- apply(d$yrep[[score]], 1L, tab)
  a <- (1 - prob) / 2
  obs <- tab(d$y[[score]])
  data.frame(score = lev, observed = obs,
             predicted = apply(rep_n, 1L, median),
             lower = apply(rep_n, 1L, quantile, a),
             upper = apply(rep_n, 1L, quantile, 1 - a)) |>
    transform(outside = observed < lower | observed > upper)
}

# Shape summaries, observed against the predictive distribution --------------
sumscore_shape <- function(d, score = "sum") {
  mx <- d$max[[score]]
  f <- function(x) {
    z <- (x - mean(x)) / sd(x)
    c(mean = mean(x), sd = sd(x), skewness = mean(z^3),
      n_zero = sum(x == 0), n_max = sum(x == mx))
  }
  r <- apply(d$yrep[[score]], 1L, f)
  o <- f(d$y[[score]])
  data.frame(stat = names(o), observed = o, predicted = apply(r, 1L, median),
             lower = apply(r, 1L, quantile, 0.025),
             upper = apply(r, 1L, quantile, 0.975), row.names = NULL)
}

plot_sumscore_proto <- function(tab, score = "sum", n, prob = 0.95) {
  x_lab <- if (score == "sum") "Sum score" else
    "Number of items above the lowest category"
  p <- ggplot(tab, aes(x = score)) +
    geom_col(aes(y = observed), fill = "#0072B2", alpha = 0.55, width = 0.85) +
    geom_errorbar(aes(ymin = lower, ymax = upper), width = 0.35,
                  colour = "grey20") +
    geom_point(aes(y = predicted), size = 1.8, colour = "grey20") +
    labs(x = x_lab, y = "Persons", caption = .erb_caption(paste0(
      "Bars: observed. Points and intervals: median and ", 100 * prob,
      "% pointwise interval of the counts predicted for new persons drawn ",
      "from the estimated person distribution. n = ", n, " persons."))) +
    theme_bw() + .erb_caption_theme()
  if ("model" %in% names(tab)) p <- p + facet_wrap(~ model, ncol = 1)
  p
}

# Discrete rootogram (Säilynoja et al. 2025, Fig. 19b): square root y axis with
# untransformed counts, observed counts as points, those outside highlighted.
plot_sumscore_rootogram <- function(tab, score = "sum", n, prob = 0.95) {
  x_lab <- if (score == "sum") "Sum score" else
    "Number of items above the lowest category"
  lv <- c("Inside the interval", "Outside the interval")
  tab$where <- factor(ifelse(tab$outside, lv[2], lv[1]), levels = lv)
  top <- max(tab$upper, tab$observed)
  brk <- c(0, 1, 5, 10, 25, 50, 100, 150, 200, 300, 400, 600, 800, 1000)
  p <- ggplot(tab, aes(x = score)) +
    geom_linerange(aes(ymin = lower, ymax = upper), colour = "#9ecae1",
                   linewidth = 2.2) +
    geom_point(aes(y = predicted), colour = "#2171b5", shape = 95, size = 6) +
    geom_point(aes(y = observed, colour = where, shape = where), size = 2,
               show.legend = TRUE) +
    scale_y_sqrt(breaks = brk[brk <= top]) +
    scale_colour_manual("Observed", values = c("grey15", "#B2182B"),
                        drop = FALSE) +
    scale_shape_manual("Observed", values = c(16, 17), drop = FALSE) +
    labs(x = x_lab, y = "Persons (square root scale)",
         caption = .erb_caption(paste0(
           "Blue: median and ", 100 * prob, "% pointwise interval of the ",
           "counts predicted for new persons drawn from the estimated person ",
           "distribution. Under a correct model some counts fall outside. n = ",
           n, " persons."))) +
    theme_bw() + theme(legend.position = "bottom") + .erb_caption_theme()
  if ("model" %in% names(tab)) p <- p + facet_wrap(~ model, ncol = 1)
  p
}

# Independent check: simulate the PCM by hand, without posterior_predict() ----
manual_pcm_sums <- function(model, n, ndraws = 1000) {
  dr <- as_draws_df(model)
  dr <- dr[sample(nrow(dr), ndraws), ]
  tau <- .item_tau_draws(dr, .item_levels(model, "item"), "item", TRUE)
  sd_id <- dr$sd_id__Intercept
  t(vapply(seq_len(ndraws), function(s) {
    th <- rnorm(n, 0, sd_id[s])
    rowSums(vapply(tau, function(m) {
      eta <- cbind(0, outer(th, m[s, ], `-`))
      cum <- t(apply(eta, 1L, cumsum))
      pr <- exp(cum - apply(cum, 1L, max))
      cp <- t(apply(pr / rowSums(pr), 1L, cumsum))
      rowSums(runif(n) > cp[, -ncol(cp), drop = FALSE])
    }, numeric(n)))
  }, numeric(n)))
}

args <- commandArgs(TRUE)
which_fit <- if (length(args)) args[1] else "phq9"
ndraws <- if (length(args) > 1) as.integer(args[2]) else 1000L
out <- "dev/results"
files <- c(phq9 = "fit_pcm_phq9", nhanes = "fit_pcm_nhanes", hpcm = "fit_hpcm")

if (which_fit == "rootogram") {
  set.seed(2026)
  labs_m <- c(nhanes = "Partial credit model",
              hpcm = "Hurdle partial credit model")
  d <- lapply(names(labs_m), function(f) sumscore_draws(
    readRDS(file.path("vignettes/fits", paste0(files[[f]], ".rds"))),
    ndraws = ndraws))
  names(d) <- labs_m
  n <- length(d[[1]]$y$sum)
  tab <- do.call(rbind, lapply(labs_m, function(m)
    cbind(model = m, sumscore_table(d[[m]]))))
  tab$model <- factor(tab$model, levels = labs_m)

  # bayesplot: both models as groups in one call
  y <- unlist(lapply(d, function(x) unname(x$y$sum)), use.names = FALSE)
  yrep <- do.call(cbind, lapply(d, function(x) unname(x$yrep$sum)))
  g <- factor(rep(labs_m, each = n), levels = labs_m)
  bp <- bayesplot::ppc_rootogram_grouped(y, yrep, g, style = "discrete",
                                         prob = 0.95,
                                         facet_args = list(ncol = 1))
  bp2 <- suppressMessages(
    bp + theme_bw() + theme(legend.position = "bottom") +
      scale_shape_manual("Observed", values = c(In = 16, Out = 17),
                         labels = c("Inside the interval",
                                    "Outside the interval")) +
      labs(x = "Sum score", y = "Persons (square root scale)"))

  m <- merge(tab, setNames(as.data.frame(bp$data)[c("group", "xpos", "obs",
    "pred_median", "lower", "upper", "obs_shape")],
    c("model", "score", "b_obs", "b_med", "b_lo", "b_up", "b_shape")))
  cat("rows ours", nrow(tab), " bayesplot", nrow(bp$data), " matched", nrow(m),
      "\nlargest difference:", max(abs(m$observed - m$b_obs),
        abs(m$predicted - m$b_med), abs(m$lower - m$b_lo),
        abs(m$upper - m$b_up)),
      "\nsame points outside:", all(m$outside == (m$b_shape == "Out")), "\n")

  sv <- function(p, nm) ggsave(file.path(out, paste0("sumscore_rootogram_", nm,
    ".png")), p, width = 7.5, height = 7, dpi = 120)
  sv(plot_sumscore_rootogram(tab, "sum", n), "own")
  sv(bp, "bayesplot")
  sv(bp2, "bayesplot_restyled")
  saveRDS(tab, file.path(out, "sumscore_rootogram_table.rds"))
} else if (which_fit == "compare") {
  r <- lapply(c("nhanes", "hpcm"), function(f)
    readRDS(file.path(out, paste0("sumscore_ppc_", f, ".rds"))))
  names(r) <- c("Partial credit model", "Hurdle partial credit model")
  for (sc in c("sum", "count")) {
    tab <- do.call(rbind, lapply(names(r), function(m)
      cbind(model = m, r[[m]]$tab[[sc]])))
    tab$model <- factor(tab$model, levels = names(r))
    ggsave(file.path(out, paste0("sumscore_ppc_compare_", sc, ".png")),
           plot_sumscore_proto(tab, sc, r[[1]]$n), width = 7.5, height = 7,
           dpi = 120)
  }
} else {
  set.seed(2026)
  model <- readRDS(file.path("vignettes/fits", paste0(files[[which_fit]], ".rds")))
  d <- sumscore_draws(model, ndraws = ndraws)
  n <- length(d$y$sum)
  res <- list(
    n = n, ndraws = ndraws,
    tab = lapply(c(sum = "sum", count = "count"), function(s) sumscore_table(d, s)),
    shape = lapply(c(sum = "sum", count = "count"), function(s) sumscore_shape(d, s)))
  res$alternatives <- lapply(c(resampled = "resampled", observed = "observed"),
    function(p) sumscore_shape(sumscore_draws(model, ndraws = 300, persons = p)))
  if (which_fit != "hpcm") {
    m <- manual_pcm_sums(model, n, ndraws)
    lev <- 0:d$max[["sum"]]
    prop <- function(x) tabulate(x + 1L, length(lev)) / length(x)
    res$manual_check <- data.frame(score = lev, brms = prop(d$yrep$sum),
                                   manual = prop(m))
  }
  res$session <- sessionInfo()
  dir.create(out, showWarnings = FALSE)
  saveRDS(res, file.path(out, paste0("sumscore_ppc_", which_fit, ".rds")))
  saveRDS(res, file.path(out, paste0("sumscore_ppc_", which_fit, "_",
                                     Sys.Date(), ".rds")))
  ggsave(file.path(out, paste0("sumscore_ppc_", which_fit, ".png")),
         plot_sumscore_proto(res$tab$sum, "sum", n), width = 7.5, height = 4.5,
         dpi = 120)
  options(width = 120, digits = 3)
  cat("== ", which_fit, " n =", n, "\n")
  for (s in c("sum", "count")) { cat("--", s, "\n"); print(res$shape[[s]])
    cat("scores outside:", with(res$tab[[s]], score[outside]), "\n") }
  print(res$tab$sum); print(res$alternatives)
  if (!is.null(res$manual_check))
    cat("max abs diff, brms vs manual:",
        with(res$manual_check, max(abs(brms - manual))), "\n")
}
