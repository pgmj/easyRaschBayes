#' Rater interaction (bias) analysis for many-facet Rasch models
#'
#' Checks whether a rater (or other facet element) rates some items, or
#' some groups of persons, differently than the model with main effects
#' only predicts. This is the bias or interaction analysis of many-facet
#' Rasch measurement (Myford & Wolfe, 2003, 2004). Facet x item and facet
#' x item x group interactions are computed without refitting the model,
#' conditional on each person's total score. Facet x group interactions
#' (differential severity) refit the model with the interaction.
#'
#' @param model A fitted \code{\link[brms]{brmsfit}} many-facet Rasch
#'   model (\code{bernoulli} or \code{acat} with logit link, as for the
#'   other conditional statistics).
#' @param facet_var Unquoted name of the facet variable, for example
#'   \code{rater}.
#' @param interaction Which interaction to check, see Details:
#'   \code{"item"} (facet x item, the default), \code{"group"} (facet x
#'   person group) or \code{"item_group"} (facet x item x person group,
#'   that is, DIF within each facet element).
#' @param group_var Unquoted name of a person-level grouping variable with
#'   exactly two levels. Required for \code{interaction = "group"} and
#'   \code{"item_group"}. The second factor level is the focal group.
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
#'     column, the facet column. For \code{"group"}: the facet column.
#'     For \code{"item_group"}: \code{cell}, the item column, the facet
#'     column, and the rater-specific DIF. Then \code{n_persons} (for the
#'     group interactions \code{n_reference} and \code{n_focal}), the
#'     persons with information on the element, \code{estimate},
#'     \code{sd}, \code{lower}, \code{upper}, \code{pd},
#'     \code{rope_percentage}, \code{flag}, \code{ppp} and
#'     \code{p_adj}. \code{"group"} has no \code{ppp}, and the Gini anchor
#'     element has the flag \code{"Anchor"}. Cells without persons with
#'     information (all with extreme total scores) are left out, with a
#'     message.}
#'   \item{common}{For \code{"item_group"}: the same columns for the DIF
#'     shared by all facet elements, one row per item. \code{NULL}
#'     otherwise.}
#'   \item{draws, common_draws}{Matrices (draws x elements) behind the
#'     estimates and intervals.}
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
#' \strong{The statistic} (\code{"item"} and \code{"item_group"}). For
#' each posterior draw, the item parameters and the facet effects are taken
#' as known, and each person's responses are compared with their expected
#' values given the person's total score, as in the conditional
#' \code{\link{infit_statistic}}. For an interaction element (one facet x
#' item cell, or one facet element's ratings of one item for one group of
#' persons), let \eqn{s_n} be person \eqn{n}'s summed score in the
#' element. The score \eqn{T = \sum_n (s_n - E[s_n | r_n])} and the
#' information \eqn{I = \sum_n Var(s_n | r_n)} give \eqn{T / I}, one
#' Newton step from zero of the conditional maximum likelihood estimate of
#' a shift in the element's location, in logits. When an element holds
#' several of a person's ratings, \eqn{Var(s_n | r_n)} is that of their sum,
#' from the elementary symmetric functions, not the sum of their
#' variances.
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
#'     differential severity zero by definition.
#'   \item \code{"item_group"}: \code{common} holds the item DIF shared by
#'     all facet elements, and \code{summary} the part specific to each
#'     element (its own item DIF minus the common DIF). Both are centred on
#'     the mean over items, within each element for the specific part.
#'     Positive means higher ratings for the focal group.
#' }
#'
#' \strong{Nested designs.} With one rater per person (for example,
#' teachers rating their own students), a rater's severity toward a group
#' shifts all of a person's ratings equally and cannot be separated from
#' the person's location. A refitted model can then compare each rater's
#' group difference with the other raters' only under the assumption that
#' the true group difference is the same for every rater's persons, so for
#' \code{"group"} the function stops if no person is rated by more than one
#' facet element. \code{"item_group"} is identified within persons and
#' works in nested designs.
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
#' not adjusted. For \code{"item_group"}, the common and the specific
#' tables are adjusted separately. In simulations of rater x item tables
#' (6 or 12 raters, 4 items, 200 or 400 persons), the simultaneous flags
#' gave at least one false flag in 6% to 13% of the tables and flagged
#' 54% to 100% of the cells with a bias of 1 logit. For \code{"group"}
#' with the Gini anchor (same design, half the persons in each group,
#' differential severity of 1 logit for none, one or two raters), at most
#' 5% of the tables had a false flag, and 31% to 100% of the raters with
#' differential severity were flagged, the fewest with 12 raters and 200
#' persons. The median anchor flagged more of them but gave false flags in
#' up to 22% of the tables, the mean in up to 93% when two raters favoured
#' the same group. \code{"item_group"} has not yet been evaluated in
#' simulations.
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
                                  interaction = c("item", "group",
                                                  "item_group"),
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
         "\"group\" or \"item_group\".", call. = FALSE)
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
  k <- length(cell_lab)
  persons <- sort(unique(fs$model$data[[person_name]]))

  gi <- NULL
  group_levels <- NULL
  if (!is.null(group_name)) {
    gm <- .interaction_person_groups(model, data, persons, person_name,
                                     group_name, fun)
    gi <- gm$index
    group_levels <- gm$levels
  }

  facet_block <- match(cell_facet, fr$facet_levels)
  item_block  <- match(cell_item, fr$item_levels)
  layers <- switch(
    interaction,
    item = list(cell = list(block = NULL, n_block = k, split = FALSE)),
    item_group = list(
      cell = list(block = NULL, n_block = k, split = TRUE),
      item = list(block = item_block, n_block = length(fr$item_levels),
                  split = TRUE)
    )
  )

  draw_ids <- .select_draw_ids(model, ndraws_use)
  per_draw <- .cond_map_draws(fs$model, draw_ids, dd$n_cat_max,
                              .interaction_draw,
                              person_idx = dd$person_idx,
                              item_idx = dd$item_idx, x_obs = dd$x_obs,
                              layers = layers, gi = gi)
  stack <- function(layer, what) {
    do.call(rbind, lapply(per_draw, function(x) x[[layer]][[what]]))
  }
  counts <- lapply(names(layers), function(l) per_draw[[1L]][[l]]$n)
  names(counts) <- names(layers)

  settings <- list(interaction = interaction, prob = prob, rope = rope,
                   adjust = adjust,
                   item_var = item_name, facet_var = facet_name,
                   person_var = person_name, group_var = group_name,
                   group_levels = group_levels)

  if (interaction == "item") {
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
    obs <- -stack("cell", "obs")
    rep <- -stack("cell", "rep")
    # A cell whose persons all have an extreme total score has no
    # conditional variance, so no information and NA in every draw
    keep <- counts$cell > 0 & colSums(!is.finite(obs)) == 0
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
    lab$n_persons <- counts$cell[keep]
    res <- .interaction_summary(obs, rep, lab, prob, rope, "Bias", adjust)
    return(list(summary = res$summary, common = NULL, draws = res$draws,
                common_draws = NULL, settings = settings))
  }

  # item_group: common item DIF and the facet-specific part
  ni <- length(fr$item_levels)
  n_ref_c <- counts$cell[seq_len(k)]
  n_foc_c <- counts$cell[k + seq_len(k)]
  n_ref_i <- counts$item[seq_len(ni)]
  n_foc_i <- counts$item[ni + seq_len(ni)]
  keep_c <- n_ref_c > 0 & n_foc_c > 0
  keep_i <- n_ref_i > 0 & n_foc_i > 0
  if (sum(keep_i) < 2L) {
    stop("`", fun, "()`: fewer than two items are rated in both groups, ",
         "so item DIF is not defined.", call. = FALSE)
  }
  if (!all(keep_c)) {
    message("`", fun, "()`: ", sum(!keep_c), " ", item_name, " x ",
            facet_name, " cell(s) have no persons with information in one ",
            "of the groups and are left out.")
  }
  item_contrast <- function(m) {
    d <- m[, ni + seq_len(ni), drop = FALSE] - m[, seq_len(ni), drop = FALSE]
    d[, !keep_i] <- NA
    d - rowMeans(d, na.rm = TRUE)
  }
  cell_contrast <- function(m, common) {
    d <- m[, k + seq_len(k), drop = FALSE] - m[, seq_len(k), drop = FALSE]
    d[, !keep_c] <- NA
    # Subtract the common item DIF, then centre within each facet element
    # over the items it has. In that order the specific DIF sums to zero
    # within every element also when an element lacks items (incomplete
    # designs, cells dropped by keep_c); the common DIF is centred over
    # all items, so centring first would leave a constant shift.
    d <- d - common[, item_block, drop = FALSE]
    for (f in unique(facet_block)) {
      cols <- which(facet_block == f)
      d[, cols] <- d[, cols, drop = FALSE] -
        rowMeans(d[, cols, drop = FALSE], na.rm = TRUE)
    }
    d
  }
  com_obs <- item_contrast(stack("item", "obs"))
  com_rep <- item_contrast(stack("item", "rep"))
  spec_obs <- cell_contrast(stack("cell", "obs"), com_obs)
  spec_rep <- cell_contrast(stack("cell", "rep"), com_rep)

  lab_i <- tibble::tibble(i = factor(fr$item_levels[keep_i],
                                     levels = fr$item_levels),
                          n_reference = n_ref_i[keep_i],
                          n_focal = n_foc_i[keep_i])
  names(lab_i)[1] <- item_name
  com <- .interaction_summary(com_obs[, keep_i, drop = FALSE],
                              com_rep[, keep_i, drop = FALSE], lab_i, prob,
                              rope, "DIF", adjust)
  lab_c <- tibble::tibble(.cell = factor(cell_lab[keep_c],
                                         levels = levels(fr$cell)))
  lab_c <- .label_cells(lab_c, fr, item_name, facet_name)
  lab_c$n_reference <- n_ref_c[keep_c]
  lab_c$n_focal <- n_foc_c[keep_c]
  spec <- .interaction_summary(spec_obs[, keep_c, drop = FALSE],
                               spec_rep[, keep_c, drop = FALSE], lab_c,
                               prob, rope, "DIF", adjust)
  list(summary = spec$summary, common = com$summary, draws = spec$draws,
       common_draws = com$draws, settings = settings)
}

# Person to group mapping for interaction_statistic(). Returns
# list(index = 1/2 per person in `persons` order, levels).
.interaction_person_groups <- function(model, data, persons, person_name,
                                       group_name, fun) {
  src <- if (is.null(data)) model$data else as.data.frame(data)
  for (v in c(person_name, group_name)) {
    if (!v %in% names(src)) {
      stop("`", fun, "()`: variable '", v, "' not found in ",
           if (is.null(data)) "the model data" else "`data`", ".",
           if (is.null(data) && v == group_name)
             " Variables not in the model formula are dropped by brms, so pass the original data via `data`.",
           call. = FALSE)
    }
  }
  g <- src[[group_name]]
  if (!is.factor(g)) g <- factor(g)
  g <- droplevels(g)
  pid <- as.character(src[[person_name]])
  ok <- !is.na(g)
  pairs <- unique(data.frame(p = pid[ok], g = as.character(g[ok]),
                             stringsAsFactors = FALSE))
  if (anyDuplicated(pairs$p)) {
    stop("`", fun, "()`: '", group_name, "' must have one value per ",
         person_name, ", but some persons have several.", call. = FALSE)
  }
  pg <- pairs$g[match(as.character(persons), pairs$p)]
  if (anyNA(pg)) {
    stop("`", fun, "()`: ", sum(is.na(pg)), " ", person_name,
         "(s) in the model have no value of '", group_name, "'.",
         call. = FALSE)
  }
  lev <- intersect(levels(g), unique(pg))
  if (length(lev) != 2L) {
    stop("`", fun, "()`: '", group_name, "' must have exactly 2 levels ",
         "among the persons in the model. Found: ", length(lev), ".",
         call. = FALSE)
  }
  list(index = match(pg, lev), levels = lev)
}

# Score distribution of a set of items: the convolution of their weight
# rows (n x C), scaled to a maximum of 1.
.esf_vector <- function(W) {
  out <- 1
  for (i in seq_len(nrow(W))) {
    out <- .conv_full(out, W[i, ])
    out <- out / max(out)
  }
  out
}

# Full (open) convolution of two non-negative vectors.
.conv_full <- function(a, b) {
  la <- length(a)
  out <- numeric(la + length(b) - 1L)
  for (j in seq_along(b)) {
    if (b[j] == 0) next
    idx <- j:(j + la - 1L)
    out[idx] <- out[idx] + b[j] * a
  }
  out
}

# Conditional mean and variance of each person's summed score in each
# block of items, given the person's total score. block maps the k item
# columns to 1..n_block. Returns list(E, V), n_persons x n_block, NA where
# a person has no items in a block.
.cond_block_moments <- function(st, block, n_block) {
  n_persons <- length(st$r)
  E <- V <- matrix(NA_real_, nrow = n_persons, ncol = n_block)
  for (u in seq_along(st$groups)) {
    g <- st$groups[[u]]
    na <- sum(g$answered)
    if (na == 0L) next
    pos_items <- st$pos_item[u, seq_len(na)]
    Wu <- matrix(st$W[u, seq_len(na), ], nrow = na)
    b_u <- block[pos_items]
    ub <- unique(b_u)
    gam <- lapply(ub, function(b) .esf_vector(Wu[b_u == b, , drop = FALSE]))
    idx <- match(st$r[g$members], g$r_vals)
    for (j in seq_along(ub)) {
      rest <- 1
      for (j2 in seq_along(ub)[-j]) {
        rest <- .conv_full(rest, gam[[j2]])
        rest <- rest / max(rest)
      }
      s <- seq_along(gam[[j]]) - 1L
      nr <- length(rest)
      P <- matrix(0, nrow = length(g$r_vals), ncol = length(s))
      for (si in seq_along(s)) {
        t <- g$r_vals - s[si]
        ok <- t >= 0L & t < nr
        P[ok, si] <- gam[[j]][si] * rest[t[ok] + 1L]
      }
      tot <- rowSums(P)
      if (any(!is.finite(tot) | tot <= 0)) {
        stop("Conditional probabilities underflowed. The test may have ",
             "too many items or too extreme thresholds for this method.",
             call. = FALSE)
      }
      P <- P / tot
      e <- as.vector(P %*% s)
      v <- as.vector(P %*% s^2) - e^2
      E[g$members, ub[j]] <- e[idx]
      V[g$members, ub[j]] <- pmax(v[idx], 0)
    }
  }
  list(E = E, V = V)
}

# Summed scores per person and block (n_persons x n_block), NA where a
# person has no items in the block.
.block_sums <- function(x, block, n_block) {
  B <- matrix(0, nrow = length(block), ncol = n_block)
  B[cbind(seq_along(block), block)] <- 1
  has <- (!is.na(x)) %*% B > 0
  x0 <- x
  x0[is.na(x0)] <- 0
  S <- x0 %*% B
  S[!has] <- NA
  S
}

# One draw of interaction_statistic(). For each layer (a partition of the
# item columns into blocks, optionally split by person group) returns
# obs and rep (T / I per element, higher-than-expected positive) and n
# (persons with information per element).
.interaction_draw <- function(prob, person_idx, item_idx, x_obs, layers,
                              gi = NULL) {
  k <- ncol(x_obs)
  st <- .cond_draw_setup(prob, person_idx, item_idx, x_obs)
  x_rep <- .cond_replicate(st)
  x_rep[is.na(x_obs)] <- NA
  mo <- NULL
  out <- lapply(layers, function(L) {
    if (is.null(L$block)) {
      if (is.null(mo)) mo <<- .cond_moments(st, k)
      E <- mo$E
      V <- mo$V
      S_obs <- x_obs
      S_rep <- x_rep
    } else {
      bm <- .cond_block_moments(st, L$block, L$n_block)
      E <- bm$E
      V <- bm$V
      S_obs <- .block_sums(x_obs, L$block, L$n_block)
      S_rep <- .block_sums(x_rep, L$block, L$n_block)
    }
    nb <- L$n_block
    n_elem <- if (L$split) 2L * nb else nb
    elem <- col(E)
    if (L$split) elem <- elem + (gi - 1L) * nb
    use <- which(!is.na(V) & V > 1e-12)
    e <- elem[use]
    sum_by <- function(v) {
      res <- numeric(n_elem)
      s <- rowsum(v, e)
      res[as.integer(rownames(s))] <- s[, 1L]
      res
    }
    info <- sum_by(V[use])
    n <- sum_by(rep(1, length(use)))
    info[info <= 0] <- NA
    list(obs = sum_by(S_obs[use] - E[use]) / info,
         rep = sum_by(S_rep[use] - E[use]) / info,
         n = as.integer(n))
  })
  names(out) <- names(layers)
  out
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
  for (v in c(person_name, facet_name, group_name)) {
    if (!v %in% names(src)) {
      stop("`", fun, "()`: variable '", v, "' not found in ",
           if (is.null(data)) "the model data" else "`data`", ".",
           if (is.null(data) && v == group_name)
             " Variables not in the model formula are dropped by brms, so pass the original data via `data`.",
           call. = FALSE)
    }
  }
  g <- src[[group_name]]
  if (!is.factor(g)) g <- factor(g)
  g <- droplevels(g)
  pid <- as.character(src[[person_name]])
  # brms would drop the ratings of persons without a group from the refit
  # without saying so; stop as the other interactions do
  in_model <- pid %in% as.character(model$data[[person_name]])
  no_group <- unique(pid[in_model & is.na(g)])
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
         "among every ", facet_name, " element's persons. ",
         "interaction = \"item_group\" works in such designs.",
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
  settings <- list(interaction = "group", prob = prob, rope = rope,
                   adjust = adjust, anchor = anchor, anchor_element = NULL,
                   item_var = item_name, facet_var = facet_name,
                   person_var = person_name, group_var = group_name,
                   group_levels = levels(g))

  # The facet takes the place of the item in dif_statistic()
  res <- suppressMessages(dif_statistic(
    model, group_var = !!rlang::sym(group_name),
    item_var = !!rlang::sym(facet_name),
    person_var = !!rlang::sym(person_name), data = src, anchor = "mean",
    prob = prob, rope = rope, refit = refit, ...
  ))
  if (!refit) {
    message("`", fun, "()`: refit model constructed but not fitted ",
            "(refit = FALSE).")
    return(list(summary = NULL, impact = NULL, common = NULL, draws = NULL,
                common_draws = NULL, impact_draws = NULL,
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
                        n_focal = as.integer(n_tab[, 2L]))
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
  list(summary = summ, impact = impact_tbl, common = NULL, draws = draws,
       common_draws = NULL, impact_draws = impact,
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
