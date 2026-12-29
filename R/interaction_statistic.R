#' Rater interaction (bias) analysis for many-facet Rasch models
#'
#' Checks whether a rater (or other facet element) rates some items, or
#' some groups of persons, differently than the model with main effects
#' only predicts. This is the bias or interaction analysis of many-facet
#' Rasch measurement (Myford & Wolfe, 2003, 2004). Facet x item
#' interactions are computed without refitting the model, conditional on
#' each person's total score. Facet x group interactions (differential
#' severity) refit the model with the interaction.
#'
#' @param model A fitted \code{\link[brms]{brmsfit}} many-facet Rasch
#'   model (\code{bernoulli} or \code{acat} with logit link, as for the
#'   other conditional statistics).
#' @param facet_var Unquoted name of the facet variable, for example
#'   \code{rater}.
#' @param interaction Which interaction to check, see Details:
#'   \code{"item"} (facet x item, the default) or \code{"group"} (facet x
#'   person group).
#' @param group_var Unquoted name of a person-level grouping variable with
#'   exactly two levels. Required for \code{interaction = "group"}. The
#'   second factor level is the focal group.
#' @param item_var Unquoted name of the item variable. Default \code{item}.
#' @param person_var Unquoted name of the person variable. Default
#'   \code{id}.
#' @param data Optional data frame holding \code{person_var} and
#'   \code{group_var}. Needed when \code{group_var} is not in the model
#'   formula, because brms keeps only formula variables in
#'   \code{model$data}. Only the person to group mapping is taken from it.
#' @param prob Width of the credible intervals. Default 0.95.
#' @param rope Half-width of the region of practical equivalence around
#'   zero, in logits. Default 0.5, as in \code{\link{dif_statistic}}. Set
#'   to 0 to skip the ROPE.
#' @param adjust \code{"simultaneous"} (default) gives intervals that hold
#'   jointly for all rows of a table, so the flags control the chance of
#'   any false flag in the table. \code{"none"} gives a separate interval
#'   per row, as \code{\link{dif_statistic}}. See Details.
#' @param anchor For \code{interaction = "group"}: how the differential
#'   severity is anchored over the facet elements. \code{"gini"} (the
#'   default) aligns at the element chosen with the Gini criterion (Strobl
#'   et al., 2021), as \code{\link{dif_statistic}}. \code{"median"} uses
#'   the median element and \code{"mean"} the mean of all elements. The
#'   Gini anchor needs at least three elements; otherwise the mean is
#'   used, with a message. See Details. Ignored for the other
#'   interactions.
#' @param ndraws_use Optional number of posterior draws to use. Default
#'   \code{NULL} uses all draws. Not used for \code{interaction =
#'   "group"}, which uses all draws of the refitted model.
#' @param refit For \code{interaction = "group"}: if \code{TRUE} (the
#'   default) the model with the interaction is fitted by updating
#'   \code{model}. If \code{FALSE}, the result holds
#'   \code{refit_formula}, \code{refit_data} and \code{refit_prior} to
#'   fit it yourself, as in \code{\link{dif_statistic}}.
#' @param ... For \code{interaction = "group"}: further arguments to
#'   \code{\link[brms]{update.brmsfit}}, for example \code{cores} or
#'   \code{control}.
#'
#' @return A list with:
#' \describe{
#'   \item{summary}{A \code{\link[tibble]{tibble}} with one row per
#'     interaction element. For \code{"item"}: \code{cell}, the item
#'     column, the facet column and \code{n_persons}, the persons with
#'     information on the cell. For \code{"group"}: the facet column,
#'     \code{n_reference} and \code{n_focal} are all persons the element
#'     rated, and \code{n_reference_shared} and \code{n_focal_shared}
#'     those also rated by another element. Then \code{estimate},
#'     \code{sd}, \code{lower}, \code{upper}, \code{pd},
#'     \code{rope_percentage}, \code{flag}, \code{ppp} and
#'     \code{p_adj}. \code{"group"} has no \code{ppp}, and the Gini anchor
#'     element has the flag \code{"Anchor"}. Cells without persons with
#'     information (all with extreme total scores) are left out, with a
#'     message.}
#'   \item{draws}{Matrix (draws x elements) behind the estimates and
#'     intervals.}
#'   \item{impact, impact_draws}{For \code{"group"}: the difference in
#'     latent means, focal minus reference group, with the same anchor
#'     (posterior mean, SD and interval), and its draws.}
#'   \item{refit_model, refit_formula}{For \code{"group"}: the refitted
#'     \code{brmsfit} (\code{NULL} with \code{refit = FALSE}) and its
#'     formula. With \code{refit = FALSE} also \code{refit_data} and
#'     \code{refit_prior}.}
#'   \item{settings}{A list with \code{interaction}, \code{prob},
#'     \code{rope}, \code{adjust}, the variable names and the group
#'     levels, and for \code{"group"} the anchor used and the anchor
#'     element.}
#' }
#'
#' @details
#' \strong{The statistic} (\code{"item"}). For
#' each posterior draw, the item parameters and the facet effects are taken
#' as known, and each person's responses are compared with their expected
#' values given the person's total score, as in the conditional
#' \code{\link{infit_statistic}}. For one facet x item cell, let \eqn{s_n}
#' be person \eqn{n}'s score in the cell. The score \eqn{T = \sum_n (s_n -
#' E[s_n | r_n])} and the information \eqn{I = \sum_n Var(s_n | r_n)} give
#' \eqn{T / I}, one Newton step from zero of the conditional maximum
#' likelihood estimate of a shift in the cell's location, in logits.
#'
#' Each cell is treated separately, and a person's total score contains the
#' bias of the cell. A bias in one cell therefore gives the person's other
#' ratings a small shift in the opposite direction, and the estimated bias
#' is measured against them. In large samples it is too large by a factor of
#' about \eqn{K / (K - 1)}, with \eqn{K} the number of ratings per person:
#' about 14% with 8 ratings and 10% with 12. With 33 to 133 persons per
#' rater and 8 ratings per person, the mean error in simulations was -0.07
#' to 0.09 logits for a bias of 1 logit. With only two items, the anchoring
#' described below cannot tell which of a rater's two cells is biased, and a
#' bias is divided between them.
#'
#' The same quantity is computed for data replicated from the model,
#' conditional on each person's total score. The estimate, interval, pd
#' and ROPE percentage describe the draws of the observed minus the
#' replicated value. The observed value alone would carry only parameter
#' uncertainty and give intervals that are far too narrow. \code{ppp} is
#' the two-sided posterior predictive p-value of the mean observed value
#' against its replicated distribution. \code{p_adj} is the single-step
#' max-T adjusted p-value of the estimate against zero, from the same draws
#' and reference distribution as the simultaneous interval (see the
#' decision rule below): it is below \code{1 - prob} when that interval
#' excludes zero, whatever \code{adjust} is. Unlike \code{p_adj} in
#' \code{\link{item_restscore_statistic}}, it is not computed from the
#' replicated values alone, because the anchoring below shifts the
#' observed values only.
#'
#' \strong{Interactions and signs.}
#' \itemize{
#'   \item \code{"item"}: the bias of each facet element on each item.
#'     Positive means lower ratings than expected (a more severe rating of
#'     that item), the sign of \code{\link{facet_parameters}}. The table
#'     of cell biases is anchored by Tukey's median polish (Fink, 1988) of
#'     the posterior means: the medians of each facet element's and each
#'     item's cells are removed, so the biases show departures from the main
#'     effects only. The same offsets are removed from every draw, which
#'     keeps the shape of the posterior. A random facet effect is shrunk toward zero, and without the
#'     anchoring the part it leaves out would appear as bias in all of that
#'     element's cells. Medians rather than means keep one strongly biased
#'     cell from moving the other cells of its element and item in the
#'     other direction.
#'   \item \code{"group"}: differential severity. Positive means the
#'     element gives the focal group higher ratings, relative to the
#'     anchor, the sign of \code{\link{dif_statistic}}. This interaction is
#'     not computed with the conditional statistic. Each person's total
#'     score contains the differential severity of the raters who rated
#'     the person, so conditional on it a rater's differential severity
#'     appears with the opposite sign in the other raters of the same
#'     persons. This is artificial DIF (Andrich & Hagquist, 2012). In
#'     simulations with two raters per person it flagged raters without
#'     differential severity in up to 47% of cases. Instead, the model is
#'     refitted with a group effect and one effect per facet element for
#'     the focal group, as \code{\link{dif_statistic}} does for items
#'     (with the facet in the role of the item, the same sum-to-zero
#'     contrasts and priors). The group effect is the impact, the
#'     difference in latent means. Impact and differential severity are
#'     identified only up to a common shift, which the anchor fixes in each
#'     draw. With \code{anchor = "gini"} the anchor element has
#'     differential severity zero by definition. A random facet intercept
#'     \code{(1 | facet)} is replaced by fixed effects in the refit. A
#'     random effect is shrunk toward zero, and what the shrinkage leaves
#'     out would appear as differential severity in the most lenient and
#'     most severe elements.
#' }
#'
#' \strong{Nested designs.} With one rater per person (for example,
#' teachers rating their own students), a rater's severity toward a group
#' shifts all of a person's ratings equally and cannot be separated from
#' the person's location. A refitted model can then compare each rater's
#' group difference with the other raters' only under the assumption that
#' the true group difference is the same for every rater's persons, so for
#' \code{"group"} the function stops if no person is rated by more than one
#' facet element. When only some persons are rated by several elements, the
#' estimates for an element with few shared persons rest mainly on the same
#' assumption. The columns \code{n_reference_shared} and
#' \code{n_focal_shared} give the number of shared persons, and a message is
#' shown when fewer than half of all persons are shared. How well such bias
#' is detected depends on the rating design (Wind & Ge, 2021).
#'
#' \strong{Decision rule.} The flags follow \code{\link{dif_statistic}}:
#' interval excluding zero and under 5% of the draws inside the ROPE gives
#' \code{"... detected"}, interval excluding zero only \code{"... likely"},
#' over 95% inside the ROPE \code{"Negligible"}, otherwise
#' \code{"Inconclusive"}. A rater x item table has many cells, and with a
#' separate 95% interval per cell about 5% of the cells without bias are
#' flagged \code{"likely"}. With \code{adjust = "simultaneous"} the
#' interval is the posterior mean plus or minus \eqn{c} posterior SDs, with
#' \eqn{c} the \code{prob} quantile over draws of the largest absolute
#' standardised deviation over the rows (a single-step max-T interval;
#' Hothorn, Bretz & Westfall, 2008), so that the intervals hold jointly.
#' The ROPE criterion of \code{"detected"} is a criterion of size and is
#' not adjusted. In simulations of rater x item tables
#' (6 or 12 raters, 4 items, 200 or 400 persons), the simultaneous flags
#' gave at least one false flag in 6% to 13% of the tables and flagged
#' 54% to 100% of the cells with a bias of 1 logit. With a halo of SD 0.6
#' logits in the ratings and \code{(1 | facet:person)} in the model, this was
#' 4% to 11% and 55% to 100%, and the results were similar without the term.
#'
#' For \code{"group"}, simulations with two raters per person (6 or 12
#' raters, 4 items, 200 or 400 persons) gave at least one false flag in 0% to
#' 6% of the tables with the Gini anchor. It flagged 56% to 98% of the raters
#' with a differential severity of 1 logit, but only 15% to 18% with 12 raters
#' and 200 persons (33 persons per rater), where the mean of the unaffected
#' raters as anchor flagged 28% to 42%. A table without flags is weak evidence
#' of no differential severity in such designs. The mean anchor should not be
#' used when several raters can favour the same group, because their mean
#' moves all other raters in the other direction. If the ratings have a halo,
#' include \code{(1 | facet:person)} in \code{model}. In simulations with a
#' halo SD of 0.6 logits, 4% to 17% of the tables had a false flag without
#' this term and 0% to 7% with it (Gini anchor). The studies are reported in
#' full at
#' \url{https://pgmj.github.io/rasch_book/chapters/bayes-mfrm-interaction.html}.
#'
#' @references
#' Andrich, D., & Hagquist, C. (2012). Real and artificial differential item
#' functioning. \emph{Journal of Educational and Behavioral Statistics},
#' \emph{37}(3), 387--416. \doi{10.3102/1076998611411913}
#'
#' Fink, A. M. (1988). How to polish off median polish. \emph{SIAM
#' Journal on Scientific and Statistical Computing}, \emph{9}(5),
#' 932--940.
#'
#' Hothorn, T., Bretz, F., & Westfall, P. (2008). Simultaneous inference in
#' general parametric models. \emph{Biometrical Journal}, \emph{50}(3),
#' 346--363.
#'
#' Myford, C. M., & Wolfe, E. W. (2003). Detecting and measuring rater
#' effects using many-facet Rasch measurement: Part I. \emph{Journal of
#' Applied Measurement}, \emph{4}(4), 386--422.
#'
#' Myford, C. M., & Wolfe, E. W. (2004). Detecting and measuring rater
#' effects using many-facet Rasch measurement: Part II. \emph{Journal of
#' Applied Measurement}, \emph{5}(2), 189--227.
#'
#' Strobl, C., Kopf, J., Kohler, L., von Oertzen, T., & Zeileis, A.
#' (2021). Anchor point selection: Scale alignment based on an inequality
#' criterion. \emph{Applied Psychological Measurement}, \emph{45}(3),
#' 214--230. \doi{10.1177/0146621621990743}
#'
#' Wind, S. A., & Ge, Y. (2021). Detecting rater biases in sparse
#' rater-mediated assessment networks. \emph{Educational and Psychological
#' Measurement}, \emph{81}(5), 996--1022. \doi{10.1177/0013164420988108}
#'
#' @seealso \code{\link{facet_parameters}}, \code{\link{infit_statistic}},
#'   \code{\link{dif_statistic}}
#'
#' @examples
#' \donttest{
#' library(brms)
#' # Simulated ratings: 60 persons, 3 criteria, each person rated by two of
#' # three raters
#' set.seed(1)
#' persons <- data.frame(id = 1:60, gender = rep(c("f", "m"), 30),
#'                       theta = rnorm(60))
#' raters <- list(R1 = 1:40, R2 = 21:60, R3 = c(1:20, 41:60))
#' d <- do.call(rbind, lapply(names(raters), function(r) {
#'   expand.grid(id = raters[[r]], item = c("c1", "c2", "c3"), rater = r,
#'               stringsAsFactors = FALSE)
#' }))
#' d <- merge(d, persons)
#' b <- c(c1 = -0.5, c2 = 0, c3 = 0.5)
#' d$y <- rbinom(nrow(d), 1, plogis(d$theta - b[d$item]))
#'
#' fit <- brm(y ~ 1 + item + (1 | rater) + (1 | id), data = d,
#'            family = bernoulli(), chains = 2, iter = 1000)
#'
#' # Rater x item bias
#' interaction_statistic(fit, facet_var = rater)$summary
#'
#' # Differential severity by gender (gender is not in the model, so pass
#' # the data)
#' interaction_statistic(fit, facet_var = rater, interaction = "group",
#'                       group_var = gender, data = d)$summary
#' }
#' @export
interaction_statistic <- function(model, facet_var,
                                  interaction = c("item", "group"),
                                  group_var = NULL, item_var = item,
                                  person_var = id, data = NULL,
                                  prob = 0.95, rope = 0.5,
                                  adjust = c("simultaneous", "none"),
                                  anchor = c("gini", "median", "mean"),
                                  ndraws_use = NULL, refit = TRUE, ...) {
  fun <- "interaction_statistic"
  if (!inherits(model, "brmsfit")) {
    stop("'model' must be a brmsfit object.", call. = FALSE)
  }
  interaction <- match.arg(interaction)
  adjust <- match.arg(adjust)
  anchor <- match.arg(anchor)
  item_name   <- rlang::as_name(rlang::enquo(item_var))
  person_name <- rlang::as_name(rlang::enquo(person_var))
  facet_name  <- .optional_name(rlang::enquo(facet_var))
  group_name  <- .optional_name(rlang::enquo(group_var))
  if (is.null(facet_name)) {
    stop("`", fun, "()`: `facet_var` is required.", call. = FALSE)
  }
  if (interaction == "item" && !is.null(group_name)) {
    stop("`", fun, "()`: `group_var` is only used with interaction = ",
         "\"group\".", call. = FALSE)
  }
  if (interaction != "item" && is.null(group_name)) {
    stop("`", fun, "()`: interaction = \"", interaction, "\" needs ",
         "`group_var`.", call. = FALSE)
  }
  if (!is.numeric(prob) || length(prob) != 1L || prob <= 0 || prob >= 1) {
    stop("`prob` must be a single number between 0 and 1.", call. = FALSE)
  }
  if (!is.numeric(rope) || length(rope) != 1L || rope < 0) {
    stop("`rope` must be a single non-negative number.", call. = FALSE)
  }

  resp_var <- as.character(formula(model)$formula[[2]])
  if (length(resp_var) > 1) resp_var <- resp_var[2]
  if (!resp_var %in% names(model$data)) {
    stop("Response variable '", resp_var, "' not found in model data.",
         call. = FALSE)
  }
  if (interaction == "group") {
    return(.interaction_group_refit(model, data, facet_name, group_name,
                                    person_name, item_name, prob, rope,
                                    adjust, anchor, refit, fun, ...))
  }
  if (length(list(...))) {
    stop("`", fun, "()`: arguments in `...` are only used with ",
         "interaction = \"group\", which refits the model.", call. = FALSE)
  }
  .check_sufficient_score_brmsfit(model, person_name, fun)
  fs <- .facet_setup(model, person_name, item_name, facet_name, fun)
  fr <- fs$facet
  .facet_halo_message(fr, fun)

  dd <- .cond_prepare_data(fs$model, resp_var, .cell_col, person_name)
  cell_lab <- as.character(dd$unique_items)
  ci <- match(cell_lab, levels(fr$cell))
  cell_item  <- fr$cell_item[ci]
  cell_facet <- fr$cell_facet[ci]

  facet_block <- match(cell_facet, fr$facet_levels)
  item_block  <- match(cell_item, fr$item_levels)

  draw_ids <- .select_draw_ids(model, ndraws_use)
  per_draw <- .cond_map_draws(fs$model, draw_ids, dd$n_cat_max,
                              .interaction_draw,
                              person_idx = dd$person_idx,
                              item_idx = dd$item_idx, x_obs = dd$x_obs)
  counts <- per_draw[[1L]]$n

  # Severity sign: positive = lower ratings than expected. Anchored by
  # median polish of the posterior means of observed minus replicated,
  # the same offsets for every draw, so a main
  # effect that the model shrank (a random facet) does not show up as
  # bias in every cell, and a biased cell does not spread into the other
  # cells of its element and item, as it does with mean centring
  # (dev/interaction-anchor.qmd). Polishing each draw instead gives
  # heavy-tailed draws and simultaneous intervals far too wide
  # (dev/interaction-multiplicity.qmd). The offsets are taken from the
  # observed values, so observed minus replicated are the residuals.
  obs <- -do.call(rbind, lapply(per_draw, `[[`, "obs"))
  rep <- -do.call(rbind, lapply(per_draw, `[[`, "rep"))
  # A cell whose persons all have an extreme total score has no
  # conditional variance, so no information and NA in every draw
  keep <- counts > 0 & colSums(!is.finite(obs)) == 0
  if (!any(keep)) {
    stop("`", fun, "()`: no ", item_name, " x ", facet_name, " cell has ",
         "persons with information (all have extreme total scores).",
         call. = FALSE)
  }
  if (!all(keep)) {
    message("`", fun, "()`: ", sum(!keep), " ", item_name, " x ",
            facet_name, " cell(s) have no persons with information and ",
            "are left out.")
  }
  obs <- obs[, keep, drop = FALSE]
  rep <- rep[, keep, drop = FALSE]
  off <- .median_polish_offsets(matrix(colMeans(obs - rep), 1L),
                                facet_block[keep], item_block[keep])[1L, ]
  obs <- sweep(obs, 2L, off)
  lab <- tibble::tibble(.cell = factor(cell_lab[keep],
                                       levels = levels(fr$cell)))
  lab <- .label_cells(lab, fr, item_name, facet_name)
  lab$n_persons <- counts[keep]
  res <- .interaction_summary(obs, rep, lab, prob, rope, "Bias", adjust)
  settings <- list(interaction = interaction, prob = prob, rope = rope,
                   adjust = adjust, item_var = item_name,
                   facet_var = facet_name, person_var = person_name)
  list(summary = res$summary, draws = res$draws, settings = settings)
}

# One draw of interaction_statistic(interaction = "item"). Returns obs and
# rep (T / I per cell, higher-than-expected positive) and n (persons with
# information per cell).
.interaction_draw <- function(prob, person_idx, item_idx, x_obs) {
  st <- .cond_draw_setup(prob, person_idx, item_idx, x_obs)
  x_rep <- .cond_replicate(st)
  x_rep[is.na(x_obs)] <- NA
  mo <- .cond_moments(st, ncol(x_obs))
  use <- !is.na(mo$V) & mo$V > 1e-12
  sum_by <- function(v) {
    v[!use] <- 0
    colSums(v)
  }
  info <- sum_by(mo$V)
  info[info <= 0] <- NA
  list(obs = sum_by(x_obs - mo$E) / info,
       rep = sum_by(x_rep - mo$E) / info,
       n = as.integer(colSums(use)))
}

# Summary rows from the observed and replicated draws (draws x elements).
# With adjust = "simultaneous" the interval and the flag use the
# simultaneous interval over all elements of the table.
.interaction_summary <- function(obs, rep, labels, prob, rope, what,
                                 adjust = "none") {
  diff <- obs - rep
  out <- .draws_summary(diff, labels, prob, rope, what, adjust)
  obs_mean <- colMeans(obs, na.rm = TRUE)
  p_one <- .ppp_mid(obs_mean, rep)
  p_adj <- out$p_adj
  out$p_adj <- NULL
  out$ppp <- 2 * pmin(p_one, 1 - p_one)
  out$p_adj <- p_adj
  colnames(diff) <- NULL
  list(summary = out, draws = diff)
}

# Summary rows from draws (draws x elements): estimate, interval, pd, ROPE
# percentage, flag and the max-T adjusted p-value. With adjust =
# "simultaneous" the interval and the flag use the simultaneous interval
# over all elements.
.draws_summary <- function(diff, labels, prob, rope, what, adjust = "none") {
  sm <- .summarise_dif_draws(diff, prob, rope)
  lower <- sm$lower
  upper <- sm$upper
  flag <- sm$flag
  if (adjust == "simultaneous" && ncol(diff) > 1L) {
    si <- .simultaneous_interval(diff, prob)
    lower <- si$lower
    upper <- si$upper
    flag <- .interval_flag(lower, upper, sm$rope_pct, rope)
  }
  flag <- sub("^DIF ", paste0(what, " "), flag)
  out <- labels
  out$estimate <- sm$estimate
  out$sd <- sm$sd
  out$lower <- lower
  out$upper <- upper
  out$pd <- sm$pd
  out$rope_percentage <- sm$rope_pct
  out$flag <- flag
  out$p_adj <- .maxt_padj(diff)
  out
}

# Simultaneous interval over the columns of x (draws x elements): posterior
# mean +/- c * posterior SD, with c the prob quantile over draws of the
# largest absolute standardised deviation (single-step max-T; Hothorn,
# Bretz & Westfall, 2008). Columns that are all NA are ignored.
.simultaneous_interval <- function(x, prob) {
  mt <- .maxt_draws(x)
  crit <- unname(stats::quantile(mt$t_max, prob))
  list(lower = mt$est - crit * mt$sds, upper = mt$est + crit * mt$sds,
       crit = crit)
}

# Per draw, the largest absolute deviation of the columns of x (draws x
# elements) from their means, in posterior SDs. The reference distribution
# of the single-step max-T interval and p-value.
.maxt_draws <- function(x) {
  est <- colMeans(x, na.rm = TRUE)
  sds <- apply(x, 2L, stats::sd, na.rm = TRUE)
  ok <- is.finite(est) & is.finite(sds) & sds > 0
  z <- abs(sweep(sweep(x[, ok, drop = FALSE], 2L, est[ok]), 2L, sds[ok],
                 "/"))
  list(est = est, sds = sds, ok = ok, t_max = apply(z, 1L, max, na.rm = TRUE))
}

# Single-step max-T adjusted p-value of each column of x against zero: the
# share of draws whose largest standardised deviation is at least
# |mean| / SD of that column. It is below 1 - prob when the simultaneous
# interval of .simultaneous_interval() excludes zero.
.maxt_padj <- function(x) {
  mt <- .maxt_draws(x)
  out <- rep(NA_real_, length(mt$est))
  z0 <- abs(mt$est[mt$ok]) / mt$sds[mt$ok]
  out[mt$ok] <- vapply(z0, function(z) mean(mt$t_max >= z), numeric(1))
  out
}

# The flag rule of .summarise_dif_draws() for a given interval.
.interval_flag <- function(lower, upper, rope_pct, rope) {
  excl <- (lower > 0) | (upper < 0)
  outside <- if (rope > 0) rope_pct < 0.05 else rep(FALSE, length(lower))
  inside <- if (rope > 0) rope_pct > 0.95 else rep(FALSE, length(lower))
  ifelse(excl & outside, "DIF detected",
         ifelse(excl, "DIF likely",
                ifelse(inside, "Negligible", "Inconclusive")))
}

# Tukey's median polish (Fink, 1988) of each row of m (draws x cells), the cells
# laid out by a (rows) and b (columns). Returns the row, column and overall
# effects per draw and cell, so that m - offsets are the residuals. Missing
# cells are ignored.
.median_polish_offsets <- function(m, a, b) {
  idx <- cbind(a, b)
  na <- max(a)
  nb <- max(b)
  t(apply(m, 1L, function(v) {
    tab <- matrix(NA_real_, na, nb)
    tab[idx] <- v
    mp <- suppressWarnings(stats::medpolish(tab, trace.iter = FALSE,
                                            maxiter = 50L, na.rm = TRUE))
    v - mp$residuals[idx]
  }))
}


# interaction = "group": refit with one fixed facet x focal-group effect per
# facet element (through dif_statistic(), with the facet in the role of the
# item: sum-to-zero contrasts plus a group effect, the same priors), anchor
# the draws and summarise them. The conditional statistic of the other
# interactions moves a rater's differential severity to the other raters
# of the same persons, with the opposite sign (artificial DIF; Andrich &
# Hagquist, 2012), because each person's total score includes it
# (dev/mfrm-tam-gap-analysis.md, 2026-12-19). The refit does not.
.interaction_group_refit <- function(model, data, facet_name, group_name,
                                     person_name, item_name, prob, rope,
                                     adjust, anchor, refit, fun, ...) {
  src <- if (is.null(data)) model$data else as.data.frame(data)
  resp_name <- all.vars(stats::formula(model)$formula[[2L]])[1L]
  for (v in c(person_name, facet_name, group_name, resp_name)) {
    if (!v %in% names(src)) {
      stop("`", fun, "()`: variable '", v, "' not found in ",
           if (is.null(data)) "the model data" else "`data`", ".",
           if (is.null(data) && v == group_name)
             " Variables not in the model formula are dropped by brms, so pass the original data via `data`.",
           call. = FALSE)
    }
  }
  # Only the ratings behind the model: brms drops rows with a missing response
  # or predictor, and they must not count as ratings below
  model_vars <- intersect(all.vars(stats::formula(model)$formula), names(src))
  src <- src[stats::complete.cases(src[model_vars]) &
               as.character(src[[person_name]]) %in%
                 as.character(model$data[[person_name]]), , drop = FALSE]
  if (!nrow(src)) {
    stop("`", fun, "()`: `data` has no ratings of the persons in the model.",
         call. = FALSE)
  }
  g <- src[[group_name]]
  if (!is.factor(g)) g <- factor(g)
  g <- droplevels(g)
  pid <- as.character(src[[person_name]])
  # brms would drop the ratings of persons without a group from the refit
  # without saying so; stop as the other interactions do
  no_group <- unique(pid[is.na(g)])
  if (length(no_group)) {
    stop("`", fun, "()`: ", length(no_group), " ", person_name,
         "(s) in the model have no value of '", group_name, "'.",
         call. = FALSE)
  }
  if (nlevels(g) != 2L) {
    stop("`", fun, "()`: '", group_name, "' must have exactly two levels.",
         call. = FALSE)
  }
  # dif_statistic() counts the factor levels, so pass it without unused ones
  src[[group_name]] <- g
  if (any(tapply(as.character(g), pid,
                 function(x) length(unique(x[!is.na(x)]))) > 1L)) {
    stop("`", fun, "()`: '", group_name, "' must have one value per ",
         person_name, ", but some persons have several.", call. = FALSE)
  }
  fac <- factor(src[[facet_name]])
  lev <- levels(fac)
  n_per_person <- tapply(as.character(fac), pid,
                         function(x) length(unique(x)))
  if (all(n_per_person <= 1L)) {
    stop("`", fun, "()`: no person is rated by more than one ",
         facet_name, " element. In such a design differential severity ",
         "toward a group cannot be separated from the persons' locations, ",
         "except by assuming that the groups differ by the same amount ",
         "among every ", facet_name, " element's persons.",
         call. = FALSE)
  }
  ok <- !is.na(g)
  pairs <- unique(data.frame(p = pid[ok], f = as.character(fac[ok]),
                             g = g[ok]))
  n_tab <- table(factor(pairs$f, levels = lev), pairs$g)
  empty <- lev[n_tab[, 1L] == 0L | n_tab[, 2L] == 0L]
  if (length(empty)) {
    stop("`", fun, "()`: ", facet_name, " element(s) ",
         paste(empty, collapse = ", "), " rate no persons in one of the ",
         "groups, so their differential severity cannot be estimated.",
         call. = FALSE)
  }
  # Persons rated by several elements, who separate differential severity
  # from the persons' locations
  shared <- pairs$p %in% names(n_per_person)[n_per_person > 1L]
  n_shared <- table(factor(pairs$f[shared], levels = lev), pairs$g[shared])
  n_several <- sum(n_per_person > 1L)
  if (n_several < length(n_per_person) / 2) {
    message("`", fun, "()`: ", n_several, " of ", length(n_per_person),
            " persons are rated by more than one ", facet_name, " element. ",
            "With few such persons, the estimates rest mainly on the ",
            "assumption that the groups differ by the same amount among ",
            "every ", facet_name, " element's persons.")
  }
  settings <- list(interaction = "group", prob = prob, rope = rope,
                   adjust = adjust, anchor = anchor, anchor_element = NULL,
                   item_var = item_name, facet_var = facet_name,
                   person_var = person_name, group_var = group_name,
                   group_levels = levels(g))

  # Fixed facet main effects, so that shrinkage does not reach the contrasts
  fx <- .fixed_main_effect(model, src, facet_name, fun)

  # dif_statistic() sees the facet as already fixed, so its priors are set here.
  # A prior from the user on the same coefficient wins.
  dots <- list(...)
  if (.has_class_b_prior(dots$prior)) {
    message("`", fun, "()`: the prior on class \"b\" does not apply to the ",
            "group and differential severity effects",
            if (fx$added) paste0(" or to the ", facet_name, " effects that ",
                                 "replace the random intercept"),
            ", which keep their own priors. Set priors on them by ",
            "coefficient (see ?dif_statistic, Details).")
  }
  if (fx$added) {
    dots$prior <- .merge_priors(
      dots$prior, .main_effect_prior(facet_name, nlevels(fx$data[[facet_name]]))
    )
  }

  # The facet takes the place of the item in dif_statistic()
  res <- suppressMessages(do.call(dif_statistic, c(
    list(fx$model, group_var = as.name(group_name),
         item_var = as.name(facet_name), person_var = as.name(person_name),
         data = fx$data, anchor = "mean", prob = prob, rope = rope,
         refit = refit),
    dots
  )))
  if (!refit) {
    message("`", fun, "()`: refit model constructed but not fitted ",
            "(refit = FALSE).")
    return(list(summary = NULL, impact = NULL, draws = NULL,
                impact_draws = NULL,
                refit_model = NULL, refit_formula = res$dif_formula,
                refit_data = res$dif_data, refit_prior = res$dif_prior,
                settings = settings))
  }
  D <- res$dif_draws[, lev, drop = FALSE]
  anc <- .group_anchor(D, anchor, fun)
  impact <- res$impact_draws + anc$offset
  settings$anchor <- anc$anchor
  settings$anchor_element <- anc$element
  lab <- tibble::tibble(f = factor(lev, levels = lev),
                        n_reference = as.integer(n_tab[, 1L]),
                        n_focal = as.integer(n_tab[, 2L]),
                        n_reference_shared = as.integer(n_shared[, 1L]),
                        n_focal_shared = as.integer(n_shared[, 2L]))
  names(lab)[1] <- facet_name
  summ <- .draws_summary(anc$draws, lab, prob, rope, "Bias", adjust)
  if (!is.null(anc$element)) {
    # Zero in every draw by definition, as the anchor item of
    # dif_statistic()
    a <- match(anc$element, lev)
    summ$flag[a] <- "Anchor"
    summ$pd[a] <- NA_real_
    summ$rope_percentage[a] <- NA_real_
    summ$p_adj[a] <- NA_real_
  }
  imp <- .summarise_dif_draws(matrix(impact, ncol = 1L), prob, rope)
  impact_tbl <- tibble::tibble(estimate = imp$estimate, sd = imp$sd,
                               lower = imp$lower, upper = imp$upper)
  draws <- anc$draws
  colnames(draws) <- NULL
  list(summary = summ, impact = impact_tbl, draws = draws,
       impact_draws = impact,
       refit_model = res$dif_model, refit_formula = res$dif_formula,
       settings = settings)
}

# Anchor the facet x group draws (draws x elements, centred on their mean
# in each draw). "mean" keeps them. "median" subtracts the median over
# elements of the posterior means, the same in every draw. "gini" aligns
# at the element chosen with the Gini criterion on the posterior means
# (Strobl et al., 2021), which is then zero in every draw, as in
# dif_statistic(). With fewer than three elements, or when the criterion
# is NA for every element, the Gini criterion cannot choose and the mean
# is used, with a message. offset is what each draw lost, to be added to
# the impact; anchor is the anchor used.
.group_anchor <- function(D, anchor, fun = "interaction_statistic") {
  crit <- NULL
  if (anchor == "gini") {
    if (ncol(D) < 3L) {
      message("`", fun, "()`: the Gini anchor needs at least three ",
              "elements. Using the mean of all elements as anchor.")
      anchor <- "mean"
    } else {
      crit <- .gini_criterion_table(D)
      if (all(is.na(crit$gini))) {
        message("`", fun, "()`: the Gini criterion could not be computed ",
                "for any element. Using the mean of all elements as anchor.")
        anchor <- "mean"
      }
    }
  }
  if (anchor == "mean") {
    return(list(draws = D, offset = rep(0, nrow(D)), element = NULL,
                anchor = "mean"))
  }
  if (anchor == "median") {
    off <- stats::median(colMeans(D))
    return(list(draws = D - off, offset = rep(off, nrow(D)),
                element = NULL, anchor = "median"))
  }
  a <- which.max(crit$gini)
  off <- D[, a]
  list(draws = D - off, offset = off, element = colnames(D)[a],
       anchor = "gini")
}
