# PAV-adjusted calibration of cumulative event probabilities
# (Saeilynoja, Johnson, Martin & Vehtari, 2025, arXiv:2503.01509; Dimitriadis,
# Gneiting & Jordan, 2021, PNAS 118, e2016191118).
#
# For each event "y >= k", the observed indicator is regressed isotonically
# (pool-adjacent-violators, PAV) on the predicted event probability. The
# resulting conditional event probability (CEP) lies on the diagonal for a
# calibrated model. The band shows where CEP curves of data replicated from
# the model fall, at the same predictions.
#
# Design notes and decisions: dev/pav-calibration-plan.md.
# Core ported from analyses/ordbeta_ppc/ppc_ordbeta.R (pav_calibration_core),
# which runs PAV once on y ordered by the posterior mean prediction. This is
# not bayesplot's `prep` route, which averages single-draw PAV curves rank by
# rank (that average showed an artefact in the ordbeta null simulation).

# ---------------------------------------------------------------------
# Internal: events
# ---------------------------------------------------------------------

#' Predicted probability of the event y >= k, one draw per row
#'
#' @param epred Output of `brms::posterior_epred()`: an S x N matrix of
#'   P(y = 1) for `bernoulli`, or an S x N x K array of category
#'   probabilities for `acat` and `hurdle_acat` (slot j = category j - 1
#'   in the 0-based score, trailing slots are 0 for items with fewer
#'   categories).
#' @param k Event, as a 0-based category score (1, ..., K - 1).
#' @param rows Optional observation indices, to avoid copying the full
#'   array.
#' @return S x length(rows) matrix.
#' @keywords internal
#' @noRd
.calib_event_prob <- function(epred, k, rows = NULL) {
  if (length(dim(epred)) == 2L) {
    if (k != 1L) stop("A dichotomous model has only the event y >= 1.",
                      call. = FALSE)
    return(if (is.null(rows)) epred else epred[, rows, drop = FALSE])
  }
  K <- dim(epred)[3L]
  if (k < 1L || k > K - 1L) {
    stop("Event k = ", k, " is outside 1..", K - 1L, ".", call. = FALSE)
  }
  if (is.null(rows)) rows <- seq_len(dim(epred)[2L])
  out <- epred[, rows, k + 1L, drop = TRUE]
  if (k + 2L <= K) {
    for (j in (k + 2L):K) out <- out + epred[, rows, j, drop = TRUE]
  }
  matrix(out, nrow = dim(epred)[1L])
}

#' Number of categories per observation in a posterior_epred array
#'
#' The last slot with a positive probability in the first draw. Trailing
#' slots of items with fewer categories are exact zeros (brms and
#' `posterior_epred_hurdle_acat()` fill them with 0), so one draw is
#' enough.
#' @return Integer vector of length N (2 for a dichotomous model).
#' @keywords internal
#' @noRd
.calib_row_ncat <- function(epred) {
  if (length(dim(epred)) == 2L) return(rep(2L, ncol(epred)))
  first <- matrix(epred[1L, , ], nrow = dim(epred)[2L])
  pos <- first > 0
  as.integer(max.col(pos, ties.method = "last") * (rowSums(pos) > 0))
}

# ---------------------------------------------------------------------
# Internal: PAV and band
# ---------------------------------------------------------------------

#' PAV fit of y on the ordering `ord`, ties in p pooled first
#'
#' Replacing each y by the mean of its tie group and running
#' `stats::isoreg()` gives the weighted PAV fit of the tie-pooled data
#' (an isotonic least-squares fit is constant over equal consecutive
#' values), so the fit agrees with the tie-pooled PAV of easyRasch2's
#' `.pav()`, at C speed.
#'
#' @param y 0/1 vector in data order.
#' @param ord Ordering of the predictions, `order(p)`.
#' @param tie_id Integer tie-group index in sorted order, or NULL when p
#'   has no ties.
#' @return CEP in sorted order.
#' @keywords internal
#' @noRd
.calib_pav_sorted <- function(y, ord, tie_id = NULL) {
  ys <- as.numeric(y[ord])
  if (!is.null(tie_id)) {
    ys <- (rowsum(ys, tie_id, reorder = FALSE)[, 1L] /
             tabulate(tie_id))[tie_id]
  }
  stats::isoreg(ys)$yf
}

#' Tie groups of sorted predictions, NULL when there are none
#' @keywords internal
#' @noRd
.calib_tie_id <- function(p_sorted) {
  if (!anyDuplicated(p_sorted)) return(NULL)
  cumsum(c(TRUE, diff(p_sorted) != 0))
}

#' PAV calibration of one event with a consistency band
#'
#' @param y 0/1 vector of observed events, length N.
#' @param p_s S x N matrix of predicted event probabilities, one posterior
#'   draw per row.
#' @param w Optional S x N matrix of normalised importance weights (columns
#'   sum to 1), for PSIS-LOO. NULL means equal weights.
#' @param band "joint": each replicate draws its events from one posterior
#'   draw (Saeilynoja et al.). "independent": events drawn from the
#'   (weighted) mean prediction (Dimitriadis et al.). LOO needs
#'   "independent", since each observation has its own LOO posterior.
#' @param prob Band width.
#' @param B Number of replicates.
#' @return data.frame in data order with p (mean or LOO prediction), cep,
#'   lower, upper, outside.
#' @keywords internal
#' @noRd
.calib_pav <- function(y, p_s, w = NULL, band = c("joint", "independent"),
                       prob = 0.95, B = 1000L) {
  band <- match.arg(band)
  y <- as.numeric(y)
  S <- nrow(p_s)
  N <- ncol(p_s)
  if (length(y) != N) {
    stop("'y' and the columns of 'p_s' differ in length.", call. = FALSE)
  }
  if (!all(y %in% c(0, 1))) stop("'y' must be 0/1.", call. = FALSE)
  if (!is.null(w) && band == "joint") {
    stop("Weighted (LOO) predictions need band = \"independent\".",
         call. = FALSE)
  }
  p_bar <- if (is.null(w)) colMeans(p_s) else colSums(w * p_s)
  ord <- order(p_bar)
  tie_id <- .calib_tie_id(p_bar[ord])

  cep <- numeric(N)
  cep[ord] <- .calib_pav_sorted(y, ord, tie_id)

  # Replicates in the sorted order, B x N.
  p_sorted <- p_bar[ord]
  s_idx <- if (band == "joint") sample.int(S, B, replace = TRUE) else NULL
  m_rep <- matrix(NA_real_, nrow = B, ncol = N)
  seq_n <- seq_len(N)
  for (b in seq_len(B)) {
    p <- if (band == "joint") p_s[s_idx[b], ord] else p_sorted
    y_rep <- as.numeric(stats::runif(N) < p)
    m_rep[b, ] <- .calib_pav_sorted(y_rep, seq_n, tie_id)
  }
  probs <- c((1 - prob) / 2, 1 - (1 - prob) / 2)
  lim <- apply(m_rep, 2L, stats::quantile, probs = probs, names = FALSE,
               type = 7)
  lower <- upper <- numeric(N)
  lower[ord] <- lim[1L, ]
  upper[ord] <- lim[2L, ]
  data.frame(p = p_bar, cep = cep, lower = lower, upper = upper,
             outside = cep < lower | cep > upper)
}

# ---------------------------------------------------------------------
# Internal: PSIS-LOO weights
# ---------------------------------------------------------------------

#' Normalised PSIS-LOO weights for the draws used
#'
#' @param log_lik S x N pointwise log-likelihood for the draws used.
#' @param psis_object Optional `loo::psis` object supplied by the user. Its
#'   dimensions must match `log_lik` (same draws, same observations).
#' @param r_eff Relative efficiencies, or NA (taken as 1).
#' @param dims c(draws, observations) the weights must have. Defaults to
#'   the dimensions of `log_lik`.
#' @return list(w = S x N weights with columns summing to 1, pareto_k).
#' @keywords internal
#' @noRd
.calib_loo_weights <- function(log_lik = NULL, psis_object = NULL,
                               r_eff = NA, dims = dim(log_lik)) {
  if (!requireNamespace("loo", quietly = TRUE)) {
    stop("Package 'loo' is needed for loo = TRUE. ",
         "Install it with install.packages(\"loo\").", call. = FALSE)
  }
  if (is.null(psis_object)) {
    if (is.null(log_lik)) {
      stop("Either 'log_lik' or 'psis_object' is needed.", call. = FALSE)
    }
    if (length(r_eff) == 1L && is.na(r_eff)) r_eff <- rep(1, ncol(log_lik))
    psis_object <- suppressWarnings(
      loo::psis(-log_lik, r_eff = r_eff)
    )
  } else if (!inherits(psis_object, "psis")) {
    stop("'psis_object' must be a 'psis' object from the loo package, for ",
         "example loo::loo(model, save_psis = TRUE)$psis_object.",
         call. = FALSE)
  }
  lw <- stats::weights(psis_object, log = TRUE, normalize = TRUE)
  if (!is.null(dims) && !identical(as.integer(dim(lw)), as.integer(dims))) {
    stop("'psis_object' has ", nrow(lw), " draws and ", ncol(lw),
         " observations, but the model gives ", dims[1L], " and ",
         dims[2L], ". Compute it from the same draws, or leave ",
         "'ndraws_use' at NULL.", call. = FALSE)
  }
  list(w = exp(lw), pareto_k = loo::pareto_k_values(psis_object))
}

# Relative effective sample size of the likelihood, for .calib_loo_weights().
# `log_lik` must hold all draws in their original order. NA if it cannot be
# computed.
#' @keywords internal
#' @noRd
.loo_r_eff <- function(model, log_lik) {
  tryCatch({
    n_chains <- brms::nchains(model)
    # relative_eff() warns once per response when it caps the ESS (short
    # chains). The callers' Pareto k messages cover reliability.
    suppressWarnings(
      loo::relative_eff(exp(log_lik),
                        chain_id = rep(seq_len(n_chains),
                                       each = nrow(log_lik) / n_chains))
    )
  }, error = function(e) NA)
}

# ---------------------------------------------------------------------
# Internal: panels and plot
# ---------------------------------------------------------------------

#' Calibration data for all panels
#'
#' Pure function of the posterior predictions, so it can be tested without
#' a fitted model.
#'
#' @param epred S x N matrix (bernoulli) or S x N x K array.
#' @param slot Observed category slot per observation, 1..K (bernoulli:
#'   y + 1).
#' @param group Panel label per observation (character): the item, or the
#'   facet level for by = "facet". Ignored when `pooled = TRUE`.
#' @param group_levels Panels to show, in display order.
#' @param keep Logical, length N: observations that enter any panel (the
#'   selected items).
#' @param pooled If TRUE, one panel per event over all kept observations.
#' @param event_labels Character vector of length K - 1, label of event k.
#' @param w Optional S x N PSIS weights.
#' @param pareto_k Optional length-N Pareto k values.
#' @return tibble with group, event, .row, p, cep, lower, upper, outside,
#'   pareto_k. `group` is NA when pooled.
#' @keywords internal
#' @noRd
.calib_panels <- function(epred, slot, group, group_levels,
                          keep = rep(TRUE, length(slot)), pooled = FALSE,
                          event_labels, w = NULL, pareto_k = NULL,
                          band = "joint", prob = 0.95, B = 1000L) {
  N <- length(slot)
  ncat_row <- .calib_row_ncat(epred)
  if (any(slot > ncat_row | slot < 1L)) {
    stop("Observed responses fall outside the categories of the model ",
         "predictions.", call. = FALSE)
  }
  if (is.null(pareto_k)) pareto_k <- rep(NA_real_, N)

  one <- function(rows, k, g) {
    d <- .calib_pav(as.numeric(slot[rows] >= k + 1L),
                    .calib_event_prob(epred, k, rows),
                    w = if (is.null(w)) NULL else w[, rows, drop = FALSE],
                    band = band, prob = prob, B = B)
    data.frame(group = g, event = event_labels[k], .row = rows,
               d, pareto_k = pareto_k[rows], stringsAsFactors = FALSE)
  }
  events_of <- function(rows) {
    ks <- seq_len(max(ncat_row[rows]) - 1L)
    lapply(ks, function(k) {
      r <- rows[ncat_row[rows] > k]
      if (length(r) == 0L) NULL else list(k = k, rows = r)
    })
  }

  sel <- which(keep)
  out <- list()
  panels <- if (pooled) list(NA_character_) else as.list(group_levels)
  for (g in panels) {
    rows <- if (pooled) sel else sel[group[sel] == g]
    if (length(rows) == 0L) next
    for (ev in events_of(rows)) {
      if (!is.null(ev)) out[[length(out) + 1L]] <- one(ev$rows, ev$k, g)
    }
  }
  out <- do.call(rbind, out)
  out$group <- factor(out$group, levels = group_levels)
  out$event <- factor(out$event, levels = event_labels)
  tibble::as_tibble(out)
}

#' Histogram bars of the predictions, for the strip below 0 in each panel.
#' Bars are scaled to the tallest bar of their own panel.
#' @keywords internal
#' @noRd
.calib_bars <- function(d, panel, bins = 40L, top = -0.04, bottom = -0.2) {
  cols <- c(panel, "event")
  parts <- split(d, d[cols], drop = TRUE)
  out <- lapply(parts, function(x) {
    b <- pmin(pmax(ceiling(x$p * bins), 1L), bins)
    n <- tabulate(b, nbins = bins)
    i <- which(n > 0L)
    cbind(x[rep(1L, length(i)), cols, drop = FALSE],
          data.frame(xmin = (i - 1) / bins, xmax = i / bins, n = n[i],
                     ymin = bottom,
                     ymax = bottom + (top - bottom) * n[i] / max(n)))
  })
  out <- do.call(rbind, out)
  rownames(out) <- NULL
  out
}

#' @param panel Column of `d` that defines the panels besides the events,
#'   or NULL for one panel per event.
#' @keywords internal
#' @noRd
.calib_plot <- function(d, panel, ncol, caption, loo) {
  d <- if (is.null(panel)) {
    d[order(d$event, d$p), ]
  } else {
    d[order(d[[panel]], d$event, d$p), ]
  }
  one_event <- nlevels(droplevels(d$event)) == 1L
  brk <- c(0, 0.5, 1)
  g <- ggplot2::ggplot(d, ggplot2::aes(x = .data$p)) +
    # The band covers the diagonal, so the diagonal is drawn above it, and
    # only from 0 to 1, so it stays out of the histogram strip below 0.
    ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$lower,
                                      ymax = .data$upper),
                         fill = "grey85") +
    ggplot2::annotate("segment", x = 0, y = 0, xend = 1, yend = 1,
                      colour = "grey40", linetype = "dotted") +
    ggplot2::geom_step(ggplot2::aes(y = .data$cep), colour = "#1c5cab",
                       linewidth = 0.6) +
    ggplot2::geom_rect(data = .calib_bars(d, panel),
                       ggplot2::aes(xmin = .data$xmin, xmax = .data$xmax,
                                    ymin = .data$ymin, ymax = .data$ymax),
                       inherit.aes = FALSE, fill = "grey45") +
    ggplot2::scale_x_continuous(breaks = brk, labels = c("0", ".5", "1")) +
    ggplot2::scale_y_continuous(breaks = brk, labels = c("0", ".5", "1")) +
    ggplot2::coord_cartesian(xlim = c(0, 1), ylim = c(-0.2, 1))
  g <- if (is.null(panel) || one_event) {
    wrap <- if (is.null(panel)) "event" else panel
    g + ggplot2::facet_wrap(ggplot2::vars(.data[[wrap]]), ncol = ncol)
  } else {
    g + ggplot2::facet_grid(rows = ggplot2::vars(.data[[panel]]),
                            cols = ggplot2::vars(.data$event))
  }
  g +
    ggplot2::labs(
      x = if (loo) "LOO predicted probability" else "Predicted probability",
      y = "Conditional event probability (PAV)",
      caption = .erb_caption(caption)
    ) +
    ggplot2::theme_bw() +
    .erb_caption_theme() +
    ggplot2::theme(strip.text.y = ggplot2::element_text(angle = 0))
}

# ---------------------------------------------------------------------
# Exported
# ---------------------------------------------------------------------

#' PAV-Adjusted Calibration Plot of Response Category Events
#'
#' Checks whether the model's predicted probabilities agree with the
#' observed responses, for each event "response in category \eqn{k} or
#' higher". For each event, the observed 0/1 outcomes are smoothed
#' against the predicted probabilities with isotonic regression
#' (pool-adjacent-violators, PAV), which gives the conditional event
#' probability (CEP) at each prediction. A calibrated model gives a CEP
#' curve close to the diagonal. The grey band shows where CEP curves of
#' data simulated from the model fall. This follows the recommendation of
#' Säilynoja et al. (2025) for ordinal models, based on the CORP
#' reliability diagrams of Dimitriadis et al. (2021).
#'
#' @param model A fitted \code{\link[brms]{brmsfit}} object with
#'   \code{family = acat} (partial credit or rating scale model) or
#'   \code{family = bernoulli()} (dichotomous Rasch model). For the hurdle
#'   partial credit model, see \code{\link{plot_calibration_hpcm}}.
#' @param item_var An unquoted variable name identifying the item
#'   grouping variable in the model data. Default is \code{item}.
#' @param person_var An unquoted variable name identifying the person
#'   grouping variable in the model data. Default is \code{id}.
#' @param facet_var Optional unquoted variable name of a third facet in a
#'   many-facet Rasch model, for example \code{rater}. If \code{NULL} (the
#'   default), the model is a standard person x item model. See the
#'   section on many-facet models.
#' @param by \code{"item"} (the default) gives one panel per item and
#'   event, a check of each item's calibration. \code{"pooled"} gives one
#'   panel per event, with all selected items together, as in Säilynoja
#'   et al. (2025). \code{"facet"} (only with \code{facet_var}) gives one
#'   panel per facet element (for example per rater) and event, over the
#'   selected items.
#' @param items An optional character vector of item names to include.
#'   If \code{NULL} (the default), all items are included. For long
#'   scales, plot the items a few at a time. With \code{by = "facet"},
#'   only responses to these items enter the facet panels.
#' @param loo Logical. If \code{TRUE} (the default), the predictions are
#'   leave-one-out (LOO) predictions from Pareto smoothed importance
#'   sampling (PSIS), computed with the \pkg{loo} package. If
#'   \code{FALSE}, the predictions are in-sample. In-sample predictions
#'   use each response in its own prediction, and each person's location
#'   is estimated from only a few responses, so the curves are steeper
#'   than the diagonal even when the model is correct. See Details.
#' @param psis_object An optional \code{psis} object for \code{loo = TRUE},
#'   for example \code{loo::loo(model, save_psis = TRUE)$psis_object}. It
#'   must be computed from all draws (\code{ndraws_use = NULL}). If
#'   \code{NULL}, the PSIS weights are computed from
#'   \code{\link[brms]{log_lik}}.
#' @param band How the replicated data are simulated with
#'   \code{loo = FALSE}. \code{"joint"} (the default) simulates each
#'   replicate from one posterior draw, so the band includes posterior
#'   uncertainty. \code{"independent"} simulates from the mean predicted
#'   probabilities. With \code{loo = TRUE}, the replicates are simulated
#'   from the LOO predictions and \code{band} is ignored, since each
#'   response has its own LOO posterior.
#' @param prob Numeric in \eqn{(0, 1)}. Width of the band. Default is
#'   \code{0.95}.
#' @param B Integer. Number of replicated datasets for the band. Default
#'   is \code{1000}.
#' @param ndraws_use Optional positive integer. If specified, a random
#'   subset of posterior draws of this size is used. The predictions are
#'   held in memory as a draws x responses x categories array, so for
#'   large data a few hundred draws keep the memory use down. With
#'   \code{loo = TRUE}, fewer than 100 draws give a warning, since the
#'   LOO weights are then unreliable.
#' @param ncol Integer. Number of columns when the panels are wrapped
#'   (\code{by = "pooled"}, or dichotomous items). Ignored for the item
#'   by event grid.
#' @param output \code{"ggplot"} (the default) returns the plot.
#'   \code{"data"} returns the plotted data.
#'
#' @return With \code{output = "ggplot"}, a \code{\link[ggplot2]{ggplot}}
#'   object. With \code{output = "data"}, a tibble with one row per
#'   response and event:
#'   \describe{
#'     \item{item}{The item, named after \code{item_var}.}
#'     \item{facet}{(Only with \code{facet_var}) The facet element, named
#'       after \code{facet_var}.}
#'     \item{event}{The event as text: the name of the response variable,
#'       a "greater than or equal to" sign and the category. For example,
#'       the event for category 3 is a response of 3 or higher.}
#'     \item{.row}{Row of the response in \code{model$data}.}
#'     \item{p}{Predicted probability of the event (posterior mean, or
#'       LOO).}
#'     \item{cep}{Conditional event probability, the PAV fit.}
#'     \item{lower, upper}{Limits of the band at \code{p}.}
#'     \item{outside}{\code{TRUE} when \code{cep} is outside the band.}
#'     \item{pareto_k}{Pareto \eqn{k} of the response's PSIS weights
#'       (\code{NA} when \code{loo = FALSE}).}
#'   }
#'
#' @details
#' An item with \eqn{K} response categories has \eqn{K - 1} events:
#' a response in the second category or higher, and so on up to a
#' response in the highest category. The predicted probability of each
#' event is the sum of the predicted category probabilities from that
#' category up. The event labels use the response values of the model
#' data (brms codes \code{acat} categories from 1). Items with fewer
#' categories have fewer events. A dichotomous item has one event, a
#' response of 1.
#'
#' The CEP is computed once, from the observed responses ordered by the
#' posterior mean (or LOO) prediction. Each replicate simulates new
#' responses at the same predictions and runs PAV in the same order. The
#' band is pointwise. Even under a correct model, some points of the curve
#' fall outside it, so the share outside is a description, not a test.
#' Read the shape of the curve. A curve flatter than the diagonal means
#' the model's predictions are too extreme for that event (the item
#' discriminates less than the model assumes). A curve steeper than the
#' diagonal means the item discriminates more. Misfit is relative: one
#' item with low discrimination makes the others look steeper. A curve entirely above or
#' below the diagonal means the event is under- or overpredicted.
#'
#' The bars below 0 show how the predicted probabilities are distributed,
#' scaled to the tallest bar of each panel. Where the bars are low or
#' missing, the curve rests on few responses.
#'
#' LOO predictions are the default because in-sample predictions mislead
#' this check. In a simulation of partial credit models (9 items, 4
#' categories, 300 and 1000 persons, 100 datasets each), data generated
#' from the fitted model gave in-sample curves with a slope of about 1.3
#' against the diagonal, and 12-18% of the responses at n = 1000 had a
#' CEP outside the band. With LOO the slope was 1.02-1.06 and 3-4% were
#' outside. When one item had half the discrimination of the others, it
#' looked best in-sample (slope about 1, fewest outside) and the items
#' that fitted looked worst. With LOO it had the largest share outside in
#' 98-100% of the datasets. Use \code{loo = FALSE} only to compare with
#' the in-sample view. The simulation study is reported at
#' \url{https://pgmj.github.io/rasch_book/chapters/bayes-pav-calibration.html}.
#'
#' With \code{loo = TRUE}, responses with a high Pareto \eqn{k} have
#' unreliable LOO predictions. A message gives their number, and the
#' values are in the \code{pareto_k} column of \code{output = "data"}.
#'
#' With \code{by = "pooled"}, each response is in the panel of its event,
#' and the item column shows which item it belongs to.
#'
#' The band relies on random numbers. Use \code{\link{set.seed}} for
#' reproducible results.
#'
#' @section Many-facet models:
#' With \code{facet_var}, for example \code{facet_var = rater} in
#' \code{rating ~ 1 + item + (1 | rater) + (1 | id)}, the predictions
#' include the facet effects, so each response's predicted probability is
#' for its own item and rater. \code{by = "item"} pools the raters within
#' each item, and \code{by = "facet"} pools the items within each rater.
#' Compare the raters with each other. The model has one discrimination
#' for all raters, so an inconsistent rater lowers it, and the curves of
#' the other raters then become steeper than the diagonal. A rater who
#' avoids the outer categories (central tendency) shows a curve above the
#' diagonal for the lowest event and below it for the highest.
#'
#' With few ratings per person, in-sample predictions can hide an
#' inconsistent rater, because each person's location is estimated from
#' the same ratings. In the simulated data of the many-facet vignette
#' (one rater with discrimination 0.4, 12 ratings per person), that rater
#' stood out with \code{loo = TRUE} and not in-sample. Thresholds by rater
#' (\code{thres(gr = rater)}) give each rater their own events when the
#' raters use different numbers of categories. If the model has a person
#' x facet term such as \code{(1 | rater:id)} (a halo effect), the
#' predictions include it, and a message says so.
#'
#' @references
#' Säilynoja, T., Johnson, A. R., Martin, O. A., & Vehtari, A. (2025).
#' Recommendations for visual predictive checks in Bayesian workflow.
#' \emph{arXiv}. \doi{10.48550/arXiv.2503.01509}
#'
#' Dimitriadis, T., Gneiting, T., & Jordan, A. I. (2021). Stable
#' reliability diagrams for probabilistic classifiers. \emph{Proceedings
#' of the National Academy of Sciences, 118}(8), e2016191118.
#' \doi{10.1073/pnas.2016191118}
#'
#' @seealso \code{\link{plot_icc}}, \code{\link{infit_statistic}},
#'   \code{\link{item_restscore_statistic}}.
#'
#' @examples
#' \donttest{
#' library(brms)
#' library(dplyr)
#' library(tidyr)
#' library(tibble)
#'
#' df_pcm <- phq9[1:200, 1:9] %>%
#'   mutate(across(everything(), ~ .x + 1)) %>%
#'   rownames_to_column("id") %>%
#'   pivot_longer(!id, names_to = "item", values_to = "response")
#'
#' fit_pcm <- brm(
#'   response | thres(gr = item) ~ 1 + (1 | id),
#'   data   = df_pcm,
#'   family = acat,
#'   chains = 4,
#'   cores  = 1, # use more cores if you have
#'   iter   = 500 # use at least 2000
#' )
#'
#' set.seed(1)
#' plot_calibration(fit_pcm, ndraws_use = 200, B = 200) # use B = 1000
#'
#' # All items together, one panel per event
#' plot_calibration(fit_pcm, by = "pooled", ndraws_use = 200, B = 200)
#'
#' # In-sample predictions, for comparison
#' plot_calibration(fit_pcm, loo = FALSE, ndraws_use = 200, B = 200)
#' }
#'
#' @export
plot_calibration <- function(model,
                             item_var    = item,
                             person_var  = id,
                             facet_var   = NULL,
                             by          = c("item", "pooled", "facet"),
                             items       = NULL,
                             loo         = TRUE,
                             psis_object = NULL,
                             band        = c("joint", "independent"),
                             prob        = 0.95,
                             B           = 1000,
                             ndraws_use  = NULL,
                             ncol        = NULL,
                             output      = c("ggplot", "data")) {
  by     <- match.arg(by)
  band   <- match.arg(band)
  output <- match.arg(output)
  .calib_main(model,
              item_name   = rlang::as_name(rlang::enquo(item_var)),
              person_name = rlang::as_name(rlang::enquo(person_var)),
              facet_name  = .optional_name(rlang::enquo(facet_var)),
              by = by, items = items, loo = loo, psis_object = psis_object,
              band = band, prob = prob, B = B, ndraws_use = ndraws_use,
              ncol = ncol, output = output, hpcm = FALSE)
}

#' Shared body of plot_calibration() and plot_calibration_hpcm()
#' @keywords internal
#' @noRd
.calib_main <- function(model, item_name, person_name, facet_name, by,
                        items, loo, psis_object, band, prob, B, ndraws_use,
                        ncol, output, hpcm) {
  fun_name <- if (hpcm) "plot_calibration_hpcm" else "plot_calibration"
  if (!inherits(model, "brmsfit")) {
    stop("'model' must be a brmsfit object.", call. = FALSE)
  }
  if (by == "facet" && is.null(facet_name)) {
    stop("by = \"facet\" needs 'facet_var'.", call. = FALSE)
  }
  if (!is.numeric(prob) || length(prob) != 1L || prob <= 0 || prob >= 1) {
    stop("'prob' must be a single number between 0 and 1.", call. = FALSE)
  }
  if (!is.numeric(B) || length(B) != 1L || B < 1) {
    stop("'B' must be a positive integer.", call. = FALSE)
  }
  B <- as.integer(B)
  if (!is.logical(loo) || length(loo) != 1L || is.na(loo)) {
    stop("'loo' must be TRUE or FALSE.", call. = FALSE)
  }

  # Some brms versions report a custom family's family() as the literal
  # name (e.g., "hurdle_acat"); others report it as "custom". Accept both.
  family <- stats::family(model)$family
  is_hurdle <- family %in% c("hurdle_acat", "custom")
  if (hpcm && !is_hurdle) {
    stop("plot_calibration_hpcm() requires a model fitted with the ",
         "hurdle_acat() custom family. Got: '", family, "'.",
         call. = FALSE)
  }
  if (!hpcm && is_hurdle) {
    stop("For a hurdle_acat model, use plot_calibration_hpcm().",
         call. = FALSE)
  }
  if (!hpcm && !family %in% c("bernoulli", "acat")) {
    stop("plot_calibration() supports family = acat and bernoulli(), not '",
         family, "'.", call. = FALSE)
  }

  resp_var <- as.character(formula(model)$formula[[2]])
  if (length(resp_var) > 1) resp_var <- resp_var[2]
  model_data <- model$data
  fr <- NULL
  if (!is.null(facet_name)) {
    fr <- .resolve_facet(model, person_name, item_name, facet_name,
                         fun_name)
    .facet_halo_message(fr, fun_name, method = "theta")
  } else {
    for (v in c(item_name, person_name)) {
      if (!v %in% names(model_data)) {
        stop("Variable '", v, "' not found in the model data.",
             call. = FALSE)
      }
    }
  }

  clash <- intersect(c(item_name, facet_name),
                     c("event", ".row", "p", "cep", "lower", "upper",
                       "outside", "pareto_k"))
  if (length(clash) > 0L) {
    stop("`", fun_name, "()`: the output has a column `", clash[1L],
         "`, so `item_var` and `facet_var` cannot be called '", clash[1L],
         "'.", call. = FALSE)
  }

  item <- as.character(model_data[[item_name]])
  item_levels <- if (is.null(fr)) {
    as.character(.item_levels(model, item_name))
  } else {
    fr$item_levels
  }
  if (!is.null(items)) {
    invalid <- setdiff(items, item_levels)
    if (length(invalid) > 0) {
      stop("Items not found in model data: ",
           paste(invalid, collapse = ", "), call. = FALSE)
    }
    item_levels <- item_levels[item_levels %in% items]
  }
  keep <- item %in% item_levels
  facet <- if (is.null(fr)) NULL else as.character(model_data[[facet_name]])

  # Category slots: brms codes acat categories 1..K (ordered factors by
  # their integer code), bernoulli responses as 0/1 (a factor or character
  # response with its second level as 1), hurdle_acat responses as scores
  # 0..K-1 (slot = score + 1).
  y <- model_data[[resp_var]]
  if (hpcm) {
    slot <- as.integer(.hpcm_response_scores(y)) + 1L
    lab <- if (is.factor(y)) levels(y) else as.character(seq_len(max(slot)) - 1L)
  } else if (family == "bernoulli") {
    if (is.factor(y) || is.character(y)) {
      yf <- factor(y)
      slot <- as.integer(yf)
      event_labels <- paste0(resp_var, " = ", levels(yf)[2L])
    } else {
      slot <- as.integer(as.numeric(y)) + 1L
      event_labels <- paste0(resp_var, " = 1")
    }
  } else {
    slot <- as.integer(y)
    lab <- if (is.factor(y)) levels(y) else as.character(seq_len(max(slot)))
  }

  draw_ids <- .select_draw_ids(model, ndraws_use)
  epred <- brms::posterior_epred(model, draw_ids = draw_ids)
  S <- dim(epred)[1L]
  N <- dim(epred)[2L]
  if (N != nrow(model_data)) {
    stop("posterior_epred() returned ", N, " observations for ",
         nrow(model_data), " rows of model data.", call. = FALSE)
  }
  if (hpcm || family == "acat") {
    if (length(dim(epred)) != 3L) {
      stop("Expected a 3D posterior_epred array (draws x responses x ",
           "categories).", call. = FALSE)
    }
    K <- dim(epred)[3L]
    if (length(lab) < K) {
      first <- if (hpcm) 0L else 1L
      lab <- c(lab, as.character(first + (length(lab):(K - 1L))))
    }
    event_labels <- paste0(resp_var, " \u2265 ", lab[2:K])
  }

  w <- NULL
  pareto_k <- NULL
  if (loo) {
    band <- "independent"
    ll <- NULL
    r_eff <- NA
    if (is.null(psis_object)) {
      ll <- brms::log_lik(model, draw_ids = draw_ids)
      if (is.null(ndraws_use)) r_eff <- .loo_r_eff(model, ll)
    }
    lw <- .calib_loo_weights(ll, psis_object, r_eff = r_eff,
                             dims = c(S, N))
    rm(ll)
    w <- lw$w
    pareto_k <- lw$pareto_k
    k_thresh <- min(1 - 1 / log10(S), 0.7)
    n_high <- sum(pareto_k[keep] > k_thresh)
    if (S < 100L) {
      # The Pareto k threshold is 0 or below for S <= 10, and PSIS needs
      # many draws, so the per-response message would mean nothing.
      warning("The LOO weights are based on only ", S, " posterior draws, ",
              "so they are unreliable. Use at least 100 draws ",
              "('ndraws_use') or loo = FALSE.", call. = FALSE)
    } else if (n_high > 0) {
      message(n_high, " of ", sum(keep),
              " responses have Pareto k above ", round(k_thresh, 2),
              ", so their LOO predictions are unreliable. They are flagged ",
              "in the pareto_k column of output = \"data\".")
    }
  }

  if (by == "facet") {
    group <- facet
    group_levels <- fr$facet_levels[fr$facet_levels %in% facet[keep]]
  } else {
    group <- item
    group_levels <- item_levels
  }
  d <- .calib_panels(epred, slot, group, group_levels, keep = keep,
                     pooled = by == "pooled", event_labels = event_labels,
                     w = w, pareto_k = pareto_k, band = band, prob = prob,
                     B = B)
  # Item and facet columns named after the variables, from each row.
  d$group <- NULL
  lead <- tibble::tibble(
    i = factor(item[d$.row], levels = item_levels)
  )
  names(lead) <- item_name
  if (!is.null(fr)) {
    lead[[facet_name]] <- factor(facet[d$.row], levels = fr$facet_levels)
  }
  d <- dplyr::bind_cols(lead, d)
  if (output == "data") return(d)

  panel <- switch(by, item = item_name, facet = facet_name, pooled = NULL)
  band_text <- if (loo) {
    "each simulated from the LOO predictions"
  } else if (band == "joint") {
    "each simulated from one posterior draw"
  } else {
    "each simulated from the mean predictions"
  }
  caption <- paste0(
    "Blue: observed events smoothed by PAV. Grey: ", prob * 100,
    "% pointwise band of the PAV curves of ", B, " replicated datasets, ",
    band_text, ". Dotted: perfect calibration. Under a correct model some ",
    "points fall outside the band, so read the shape of the curve. ",
    "Bars: distribution of the predicted probabilities, scaled within ",
    "each panel."
  )
  .calib_plot(d, panel, ncol, caption, loo)
}

#' PAV-Adjusted Calibration Plot for the Hurdle Partial Credit Model
#'
#' The calibration check of \code{\link{plot_calibration}} for a model
#' fitted with the \code{\link{hurdle_acat}} custom family. For each item,
#' the events are a response of 1 or higher (the hurdle, symptom present),
#' 2 or higher, and so on up to the highest category. The predicted
#' probability of each event combines both submodels: \eqn{P(y \ge k) =
#' (1 - hu) P_{sev}(y \ge k \mid y > 0)}.
#'
#' The first event checks the hurdle submodel. The higher events check the
#' two submodels together, since a severity event can only occur when the
#' hurdle is crossed. Use it, for example, to compare a hurdle model with
#' a partial credit model fitted to the same data: both give predictions
#' of the same events.
#'
#' @inheritParams plot_calibration
#' @param model A fitted \code{\link[brms]{brmsfit}} object using the
#'   \code{\link{hurdle_acat}} custom family.
#' @param by \code{"item"} (the default) gives one panel per item and
#'   event. \code{"pooled"} gives one panel per event, with all selected
#'   items together.
#'
#' @return As \code{\link{plot_calibration}}. Events are labelled with the
#'   response scores of the model data, starting from 0, so the first event
#'   is a response of 1 or higher.
#'
#' @details See \code{\link{plot_calibration}} for how the curve and the
#'   band are computed and how to read them. With \code{loo = TRUE}, the
#'   log-likelihood comes from \code{\link{log_lik_hurdle_acat}}, which
#'   brms finds when easyRaschBayes is loaded.
#'
#' @references
#' Säilynoja, T., Johnson, A. R., Martin, O. A., & Vehtari, A. (2025).
#' Recommendations for visual predictive checks in Bayesian workflow.
#' \emph{arXiv}. \doi{10.48550/arXiv.2503.01509}
#'
#' @seealso \code{\link{plot_calibration}}, \code{\link{plot_icc_hpcm}},
#'   \code{\link{infit_statistic_hpcm}}.
#'
#' @examples
#' \dontrun{
#' # Fit a hurdle PCM with the hurdle_acat() family
#' fit <- brms::brm(
#'   brms::bf(
#'     response | brms::thres(gr = item) ~ 1 + (1 |g| id),
#'     hu ~ 0 + factor(item) + (1 |g| id)
#'   ),
#'   data     = dat,
#'   family   = hurdle_acat(),
#'   stanvars = hurdle_acat_stanvars()
#' )
#'
#' set.seed(1)
#' plot_calibration_hpcm(fit, ndraws_use = 200)
#'
#' # In-sample predictions, for comparison
#' plot_calibration_hpcm(fit, loo = FALSE, ndraws_use = 200)
#' }
#'
#' @export
plot_calibration_hpcm <- function(model,
                                  item_var    = item,
                                  person_var  = id,
                                  by          = c("item", "pooled"),
                                  items       = NULL,
                                  loo         = TRUE,
                                  psis_object = NULL,
                                  band        = c("joint", "independent"),
                                  prob        = 0.95,
                                  B           = 1000,
                                  ndraws_use  = NULL,
                                  ncol        = NULL,
                                  output      = c("ggplot", "data")) {
  by     <- match.arg(by)
  band   <- match.arg(band)
  output <- match.arg(output)
  .calib_main(model,
              item_name   = rlang::as_name(rlang::enquo(item_var)),
              person_name = rlang::as_name(rlang::enquo(person_var)),
              facet_name  = NULL,
              by = by, items = items, loo = loo, psis_object = psis_object,
              band = band, prob = prob, B = B, ndraws_use = ndraws_use,
              ncol = ncol, output = output, hpcm = TRUE)
}
