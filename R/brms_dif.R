#' Differential Item Functioning (DIF) Analysis for Bayesian IRT Models
#'
#' Tests for differential item functioning (DIF) in Bayesian
#' Rasch-family models fitted with \pkg{brms} by comparing item
#' parameters across subgroups defined by an exogenous variable.
#' The function fits a DIF model that includes group-by-item
#' interactions and summarizes the posterior distribution of the
#' DIF effects.
#'
#' For polytomous models, two types of DIF can be tested:
#' \describe{
#'   \item{Uniform DIF (\code{dif_type = "uniform"}, default)}{
#'     A single location shift per item across groups, modelled as
#'     an item × group effect. This tests whether the average item
#'     difficulty differs between groups.}
#'   \item{Non-uniform / threshold-level DIF
#'     (\code{dif_type = "non-uniform"})}{Each item receives
#'     group-specific thresholds. DIF effects are the differences in
#'     each threshold between groups, revealing whether DIF affects
#'     specific response categories.}
#' }
#'
#' In all cases a difference between the groups' latent means
#' (impact) is estimated separately from DIF. DIF is defined relative to
#' an anchor: by default a single item chosen with the Gini criterion
#' (Strobl et al., 2021). See Details.
#'
#' DIF by a numeric person variable such as age is estimated without
#' cutting it into groups with \code{covariate_var}, as the difference
#' between two values of the variable.
#'
#' @param model A fitted \code{\link[brms]{brmsfit}} object from
#'   the baseline (no-DIF) model.
#' @param group_var An unquoted variable name identifying the
#'   grouping variable for DIF testing (e.g., \code{gender}).
#'   Must be a factor or character variable with exactly 2 levels
#'   in the current implementation. The second level (in factor
#'   level order) is the focal group, the first the reference group.
#'   Give either \code{group_var} or \code{covariate_var}.
#' @param item_var An unquoted variable name identifying the item
#'   grouping variable. Default is \code{item}.
#' @param person_var An unquoted variable name identifying the
#'   person grouping variable. Default is \code{id}.
#' @param data An optional data frame containing all variables
#'   needed for the DIF model, including the group variable. If
#'   \code{NULL} (the default), the function attempts to use
#'   \code{model$data}. Since the baseline model formula typically
#'   does not include the group variable, brms will have dropped
#'   it from the stored model data. In that case, you must supply
#'   the original data frame here.
#' @param dif_type Character. For polytomous ordinal models only.
#'   \code{"uniform"} (the default) tests for a uniform location
#'   shift per item via item × group effects. \code{"non-uniform"}
#'   fits group-specific
#'   thresholds per item and computes per-threshold DIF effects
#'   as the difference between groups. Ignored for dichotomous
#'   models.
#' @param anchor How DIF is anchored when \code{anchor_items} is
#'   \code{NULL}. \code{"gini"} (the default) uses the single item chosen
#'   with the Gini criterion (Strobl et al., 2021). \code{"mean"} uses the
#'   mean of all items, which can flag items without DIF when several items
#'   have DIF in the same direction. With fewer than three items the Gini
#'   criterion cannot choose, and \code{"mean"} is used with a message. See
#'   Identification in Details.
#' @param anchor_items Optional character vector of item names whose DIF
#'   is set to average zero. Overrides \code{anchor}. The anchor is
#'   applied to the posterior draws after fitting, so it does not change
#'   the fitted model. See Identification in Details.
#' @param prob Numeric in \eqn{(0, 1)}. Width of the credible
#'   intervals. Default is 0.95.
#' @param rope Numeric. Half-width of the Region of Practical
#'   Equivalence (ROPE) around zero for DIF effects, on the logit
#'   scale. Default is 0.5, corresponding to a practically
#'   negligible DIF effect. Set to 0 to skip ROPE analysis.
#' @param refit Logical. If \code{TRUE} (the default), the DIF
#'   model is fitted automatically by updating the baseline model
#'   via \code{\link[stats]{update}}, which reuses the compiled
#'   Stan code for faster sampling. If \code{FALSE}, the model is not
#'   fitted and the result holds what is needed to fit it yourself:
#'   \code{dif_formula}, \code{dif_data} (the data with the columns the
#'   function adds) and \code{dif_prior} (the priors of the DIF model,
#'   including those of the baseline model that apply), for example
#'   \code{brm(res$dif_formula, data = res$dif_data, prior =
#'   res$dif_prior, family = family(model))}.
#' @param covariate_var An unquoted name of a numeric person variable
#'   (e.g., \code{age}), used instead of \code{group_var}. DIF and impact
#'   are assumed to change linearly with it. Uniform and dichotomous DIF
#'   only. Persons without a value are left out with a message. See
#'   Continuous covariate in Details.
#' @param covariate_values The two values of \code{covariate_var} to
#'   compare, lower value first, for example \code{c(25, 65)}. DIF and
#'   impact are the differences between persons at the second and the first
#'   value. The default is the 10th and 90th percentiles over persons.
#' @param ... Additional arguments passed to
#'   \code{\link[brms]{update.brmsfit}} when refitting the DIF
#'   model (e.g., \code{cores}, \code{control}). A \code{prior} given
#'   here for a specific coefficient takes precedence over the function's
#'   prior on it (see Details). A prior on the whole class \code{"b"}
#'   does not reach the DIF and group effects.
#'
#' @return A list with the following elements:
#' \describe{
#'   \item{summary}{A \code{\link[tibble]{tibble}} with one row per
#'     item (for uniform DIF) or per item × threshold (for
#'     non-uniform DIF) containing: \code{item}, optionally
#'     \code{threshold}, \code{dif_estimate} (posterior mean),
#'     \code{dif_lower}, \code{dif_upper} (credible interval),
#'     \code{dif_sd} (posterior SD), \code{pd} (probability of
#'     direction), \code{rope_percentage} (proportion inside ROPE),
#'     \code{flag} (classification) and \code{anchor} (whether the
#'     item is one of the anchor items). Positive DIF means the
#'     focal group gives higher responses to the item (or is more likely
#'     to respond above the threshold) than the model implies given the
#'     impact. A single anchor item with
#'     uniform or dichotomous DIF has DIF zero by definition and the
#'     flag \code{"Anchor"}.}
#'   \item{impact}{A one-row \code{\link[tibble]{tibble}} with the
#'     posterior mean, SD and credible interval of the difference in
#'     latent means, focal minus reference group, in logits.}
#'   \item{spacing}{For \code{dif_type = "non-uniform"}, a
#'     \code{\link[tibble]{tibble}} with one row per pair of adjacent
#'     thresholds of each item: \code{item}, \code{thresholds} (e.g.
#'     \code{"1-2"}), \code{estimate}, \code{sd}, \code{lower},
#'     \code{upper}, \code{pd}, \code{rope_percentage} and \code{flag}.
#'     The estimate is the distance between the two thresholds in the
#'     focal group minus the same distance in the reference group, so
#'     positive means the focal group's thresholds are further apart.
#'     It does not depend on the anchor. Items with one threshold, and
#'     items whose groups do not use the same response categories, have
#'     no rows. \code{NULL} for the other DIF types or when no item has
#'     rows.}
#'   \item{dif_draws}{A matrix of posterior draws for the DIF
#'     effects (draws × effects), for further analysis.}
#'   \item{impact_draws}{The posterior draws of the impact, with the
#'     same anchor as \code{dif_draws}.}
#'   \item{spacing_draws}{The posterior draws behind \code{spacing},
#'     or \code{NULL}.}
#'   \item{anchor}{The anchor method used: \code{"gini"}, \code{"mean"}
#'     or \code{"items"} (from \code{anchor_items}).}
#'   \item{anchor_items}{The anchor items used (all items for
#'     \code{"mean"}).}
#'   \item{anchor_criterion}{A \code{\link[tibble]{tibble}} with one row
#'     per item: \code{item}, \code{dif} (posterior mean item DIF relative
#'     to the mean of all items, for threshold-level DIF the mean over the
#'     item's thresholds), \code{gini} (the Gini criterion when the groups
#'     are aligned at that item) and \code{gini_pick_percentage} (the
#'     percentage of posterior draws in which the item has the highest
#'     criterion). The Gini anchor is the item with the highest
#'     \code{gini}. \code{NULL} with fewer than three items.}
#'   \item{anchor_plot}{A \code{\link[ggplot2]{ggplot}} of the Gini
#'     criterion across alignment points (Strobl et al., 2021), or
#'     \code{NULL} with fewer than three items.}
#'   \item{settings}{A list with \code{prob}, \code{rope}, the items,
#'     the group levels and the DIF type, used by
#'     \code{\link{dif_reanchor}}. With \code{covariate_var} also
#'     \code{covariate}: its name, the mean over persons and the two
#'     values compared. With \code{refit = FALSE} it holds only
#'     \code{covariate}, or is \code{NULL} without \code{covariate_var}.}
#'   \item{dif_model}{The fitted DIF \code{brmsfit} object (if
#'     \code{refit = TRUE}), or \code{NULL}.}
#'   \item{dif_formula}{The \code{brmsformula} used for the DIF
#'     model.}
#'   \item{dif_data, dif_prior}{With \code{refit = FALSE} only: the data
#'     and the priors (a \code{brmsprior}, or \code{NULL} if there are no
#'     user-set priors) for fitting the DIF model yourself. For a fitted
#'     model, use \code{dif_model$data} and
#'     \code{\link[brms]{prior_summary}(dif_model)}.}
#'   \item{baseline_model}{The original baseline model.}
#'   \item{plot}{A \code{\link[ggplot2]{ggplot}} forest plot of
#'     DIF effects with credible intervals and ROPE.}
#' }
#'
#' @details
#' The function constructs a DIF model from the baseline model. In the
#' formulas below, \code{g} is a 0/1 indicator of the focal group and
#' \code{difc1}, ..., \code{difc(K-1)} are item × group contrasts that
#' the function adds to the data (see below):
#'
#' \itemize{
#'   \item \strong{Dichotomous models}
#'     (\code{family = bernoulli()}): The baseline
#'     \code{response ~ 1 + (1 | item) + (1 | id)} becomes
#'     \code{response ~ 1 + (1 | id) + item + g + difc1 + ... +
#'     difc(K-1)}.
#'   \item \strong{Polytomous uniform DIF}
#'     (\code{dif_type = "uniform"}): The baseline
#'     \code{response | thres(gr = item) ~ 1 + (1 | id)} becomes
#'     \code{response | thres(gr = item) ~ 1 + (1 | id) + g + difc1 +
#'     ... + difc(K-1)}.
#'   \item \strong{Polytomous non-uniform DIF}
#'     (\code{dif_type = "non-uniform"}): The baseline becomes
#'     \code{response | thres(gr = item_group) ~ 1 + (1 | id)}, where
#'     \code{item_group} identifies each item × group combination,
#'     which gets its own thresholds. The person distribution has
#'     mean 0 in both groups, so a difference in latent means moves
#'     all thresholds of the focal group by the same amount. For each
#'     posterior draw, the threshold differences between groups are
#'     centred on their mean across items (each item weighted
#'     equally). The mean is the impact and the centred differences,
#'     with sign reversed, are the DIF.
#' }
#'
#' In the dichotomous and uniform models, the DIF of the K items is
#' written as K - 1 sum-to-zero contrasts on an orthonormal basis, so the
#' effect of \code{g} is the impact relative to the mean of all items. The
#' contrasts have normal(0, 1) priors and \code{g} a normal(0,
#' \eqn{\sqrt{4 + 1/K}}) prior. This gives every pair of items the same
#' prior on their DIF difference, normal(0, \eqn{\sqrt{2}}), and is
#' equivalent to giving each item its own DIF effect with a normal(0, 1)
#' prior and \code{g} a normal(0, 2) prior. The anchor below then moves
#' the impact and DIF to the anchor items. To change these priors, set
#' them per coefficient, e.g. \code{set_prior("normal(0, 0.5)", class =
#' "b", coef = "difc1")}; the names are \code{difgroup} and \code{difc1}
#' to \code{difc<K-1>} (with an \code{x} appended if the data already
#' have such columns). Use \code{refit = FALSE} to see them in
#' \code{dif_prior}. A prior on the whole class \code{"b"} does not
#' change them, because brms gives coefficient-specific priors
#' precedence.
#'
#' A random item intercept \code{(1 | item)} in the baseline model is
#' replaced by fixed item effects in the DIF model (sum-to-zero contrasts
#' from \code{\link{contr_sum_zero}} with normal(0, 5) priors). A random
#' effect is shrunk toward zero, and what the shrinkage leaves out would
#' appear as DIF in the easiest and the most difficult items. In a small
#' simulation with 8 items this was about 0.13 logits for items at -1.5 and
#' 1.5 logits with 100 persons, and 0.04 with 400. If the baseline model has no
#' intercept (\code{0 + (1 | item)}), the DIF model gets one.
#'
#' The baseline model must not contain \code{group_var} for these two
#' models, since the DIF model adds the group effect itself.
#'
#' \strong{Identification.} DIF and a difference in latent means
#' cannot be told apart without a constraint, since shifting every
#' item for one group is the same as shifting that group's persons.
#' The data identify only impact plus DIF for each item. The anchor
#' fixes the split: in each posterior draw, the mean DIF of the anchor
#' items (for threshold-level DIF, the mean over each item's thresholds)
#' is subtracted from every DIF effect and added to the impact. This is
#' valid when the anchor items are free of DIF, which the data cannot
#' show. Interpret DIF as relative to the anchor, not as absolute.
#'
#' \emph{Gini anchor} (\code{anchor = "gini"}, the default). The anchor
#' point of Strobl et al. (2021): the groups are aligned at the item where
#' the Gini index of the absolute item DIF is largest, that is, where a
#' few items differ a lot and the rest overlap. The criterion is computed
#' on the posterior means of the item DIF, so the anchor is one item,
#' used in every draw. Its DIF is zero by definition (for threshold-level
#' DIF, the mean of its thresholds is zero). The method assumes that most
#' items are free of DIF. When a majority of items share the same DIF,
#' treating them as the reference is an equally valid solution (Strobl et
#' al., 2021). \code{anchor_criterion} shows the criterion at each item
#' and how often each item would be chosen across the posterior draws,
#' and \code{anchor_plot} shows the criterion across alignment points.
#' Several peaks of similar height mean that different sets of items
#' agree with each other.
#'
#' \emph{Mean anchor} (\code{anchor = "mean"}). DIF is zero on average
#' across items. The mean DIF of all items then becomes part of the
#' impact. When several items have DIF in the same direction, this moves
#' the DIF-free items in the other direction by that mean, and they can
#' be flagged. The same problem with the mean of all items as anchor is
#' documented for frequentist DIF tests (Wang, 2004).
#'
#' \emph{Named anchor items} (\code{anchor_items}). Anchor items can come
#' from substantive knowledge or from an anchor selection, for example
#' \code{easyRasch2::RMdifAnchor()}. With two or more anchor items, their
#' own DIF estimates show how much they disagree with each other.
#'
#' The anchor is applied to the posterior draws, so
#' \code{\link{dif_reanchor}} can change it without refitting the model,
#' for example to anchor on two items whose Gini criterion is about equally
#' high.
#'
#' In simulations of uniform DIF with a 3-category partial credit model,
#' 6 or 10 items, 400 or 800 persons and DIF of 0.8 logits in none or two
#' items, items without DIF were flagged (credible interval excluding
#' zero) in 4.0--5.5% of cases with the true anchor, 0.9--3.0% with the
#' Gini anchor and up to 72% with the mean anchor when both DIF items
#' favoured the same group. The Gini anchor detected DIF somewhat less
#' often than the true anchor at 400 persons. A smaller simulation of
#' threshold-level DIF gave the same pattern. The studies are reported in
#' full at
#' \url{https://pgmj.github.io/rasch_book/chapters/bayes-dif.html}.
#'
#' \strong{Continuous covariate.} With \code{covariate_var}, the 0/1
#' indicator \code{g} is replaced by \code{(covariate - mean) / (high -
#' low)}, where \code{low} and \code{high} are \code{covariate_values}.
#' One unit is then the step from \code{low} to \code{high}, so DIF and
#' impact are differences in logits between two kinds of persons, as for two
#' groups, and the priors, the ROPE and the anchors mean the same. The
#' values rescale the estimates, and values further apart make DIF larger
#' relative to the ROPE and the prior. Choose them for their meaning and
#' before seeing the results. The coefficient names in \code{dif_prior} are
#' \code{difvalue} and \code{difc1} to \code{difc<K-1>}. DIF that rises and
#' then falls with the covariate can be missed, since the model is linear.
#' Check this with \code{\link{plot_residual_covariate}}, applied to
#' \code{dif_model}.
#' The person distribution has the same variance at every covariate value.
#' In a simulation with 400 persons, 8 items with 4 categories and the Gini
#' anchor, 3.1--4.3% of the items without DIF had an interval that excluded
#' zero, also when the latent mean was curved or the latent variance changed
#' along the covariate. A linear DIF of 0.8 logits was found in 91% of
#' cases, and DIF that rose and then fell by the same amount in 2%. This
#' study is reported in the same chapter.
#'
#' \strong{Spacing.} For \code{dif_type = "non-uniform"}, the element
#' \code{spacing} compares the distances between adjacent thresholds
#' across groups. A common shift of all of an item's thresholds cancels
#' in these differences, so they need no anchor and are not affected by
#' impact. A spacing difference means that the groups use the response
#' categories of the item differently.
#'
#' \strong{Sign.} For every DIF type, positive DIF means that the focal
#' group (the second factor level) gives higher responses to the item
#' than the reference group at the same latent level (for
#' threshold-level DIF: is more likely to respond above that threshold),
#' and positive impact means the focal group has the higher latent mean.
#'
#' DIF effects are summarized using:
#' \describe{
#'   \item{Probability of Direction (pd)}{The proportion of the
#'     posterior on the dominant side of zero. Values > 0.975
#'     indicate strong directional evidence.}
#'   \item{ROPE}{The Region of Practical Equivalence (Kruschke,
#'     2018). If > 95% of the posterior falls inside the ROPE,
#'     the DIF effect is practically negligible. If > 95% falls
#'     outside, the effect is practically significant.}
#'   \item{Credible Interval}{If the CI excludes zero, there is
#'     evidence of DIF at the specified credibility level.}
#' }
#'
#' @references
#' Kruschke, J. K. (2018). Rejecting or accepting parameter values
#' in Bayesian estimation. \emph{Advances in Methods and Practices
#' in Psychological Science}, \emph{1}(2), 270--280.
#'
#' Bürkner, P.-C. (2021). Bayesian Item Response Modeling in R with
#' brms and Stan. \emph{Journal of Statistical Software}, \emph{100},
#' 1--54. \doi{10.18637/jss.v100.i05}
#'
#' Strobl, C., Kopf, J., Kohler, L., von Oertzen, T., & Zeileis, A.
#' (2021). Anchor point selection: Scale alignment based on an inequality
#' criterion. \emph{Applied Psychological Measurement}, \emph{45}(3),
#' 214--230. \doi{10.1177/0146621621990743}
#'
#' Wang, W.-C. (2004). Effects of anchor item methods on the detection of
#' differential item functioning within the family of Rasch models.
#' \emph{The Journal of Experimental Education}, \emph{72}(3), 221--261.
#' \doi{10.3200/JEXE.72.3.221-261}
#'
#' @seealso
#' \code{\link{infit_statistic}} for item fit,
#' \code{\link{q3_statistic}} for local dependence,
#' \code{\link[brms]{brm}},
#' \code{\link[brms]{hypothesis}}.
#'
#' @examples
#' \donttest{
#' library(brms)
#' library(dplyr)
#' library(tidyr)
#' library(tibble)
#'
#' # The first 200 persons with gender recorded
#' df_pcm <- na.omit(phq9[, 1:10])[1:200, ] %>%
#'   mutate(across(q1:q9, ~ .x + 1)) %>%
#'   rownames_to_column("id") %>%
#'   pivot_longer(!c(id, gender),
#'                names_to = "item", values_to = "response")
#'
#' fit_pcm <- brm(
#'   response | thres(gr = item) ~ 1 + (1 | id),
#'   data   = df_pcm,
#'   family = acat,
#'   chains = 4, 
#'   cores  = 2, # use more cores if you have
#'   iter   = 1000 # use at least 2000 
#' )
#'
#' # Uniform DIF (default): one shift per item, Gini anchor
#' dif_uni <- dif_statistic(fit_pcm, group_var = gender, data = df_pcm)
#' dif_uni$summary
#' dif_uni$plot
#' dif_uni$anchor_criterion
#' dif_uni$anchor_plot
#'
#' # Not run here, to save time:
#'
#' # Non-uniform DIF: threshold-level effects
#' # dif_nu <- dif_statistic(fit_pcm, group_var = gender, data = df_pcm,
#' #                         dif_type = "non-uniform")
#'
#' # DIF by age, comparing persons aged 65 and 25. The model has to be fitted
#' # to data with an age column, here called df_age.
#' # dif_age <- dif_statistic(fit_age, covariate_var = age, data = df_age,
#' #                          covariate_values = c(25, 65))
#'
#' # Dichotomous Rasch models work in the same way, for example
#' # brm(response ~ 1 + (1 | item) + (1 | id), data = df,
#' #     family = bernoulli())
#' }
#'
#' @importFrom brms brm bf as_draws_df ndraws
#' @importFrom rlang enquo as_name .data
#' @importFrom stats formula quantile sd update family as.formula
#' @importFrom tibble tibble
#' @export
dif_statistic <- function(
    model,
    group_var,
    item_var = item,
    person_var = id,
    data = NULL,
    dif_type = c("uniform", "non-uniform"),
    anchor = c("gini", "mean"),
    anchor_items = NULL,
    prob = 0.95,
    rope = 0.5,
    refit = TRUE,
    covariate_var,
    covariate_values = NULL,
    ...
) {

  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Package 'ggplot2' is required.", call. = FALSE)
  }
  if (!inherits(model, "brmsfit")) {
    stop("'model' must be a brmsfit object.", call. = FALSE)
  }

  dif_type    <- match.arg(dif_type)
  anchor      <- match.arg(anchor)
  item_name  <- rlang::as_name(rlang::enquo(item_var))
  person_name <- rlang::as_name(rlang::enquo(person_var))
  is_cov <- !missing(covariate_var)
  if (is_cov == !missing(group_var)) {
    stop("Give either 'group_var' or 'covariate_var'.", call. = FALSE)
  }
  if (!is_cov && !is.null(covariate_values)) {
    stop("'covariate_values' needs 'covariate_var'.", call. = FALSE)
  }
  # The grouping variable or the covariate, whichever is used.
  group_name <- rlang::as_name(
    if (is_cov) rlang::enquo(covariate_var) else rlang::enquo(group_var)
  )

  # --- Resolve data source ---
  if (is.null(data)) {
    dif_data <- model$data
  } else {
    dif_data <- as.data.frame(data)
  }

  if (!item_name %in% names(dif_data)) {
    stop("Item variable '", item_name, "' not found in data.",
         call. = FALSE)
  }
  if (!person_name %in% names(dif_data)) {
    stop("Person variable '", person_name, "' not found in data.",
         call. = FALSE)
  }
  if (!group_name %in% names(dif_data)) {
    stop(if (is_cov) "Covariate '" else "Group variable '",
         group_name, "' not found in data. ",
         "If '", group_name, "' was not part of the baseline model ",
         "formula, brms will have dropped it from model$data. ",
         "Please supply the original data frame via the 'data' ",
         "argument.", call. = FALSE)
  }

  if (!is_cov) {
    # Ensure group is factor
    is_num <- is.numeric(dif_data[[group_name]])
    if (!is.factor(dif_data[[group_name]])) {
      dif_data[[group_name]] <- as.factor(dif_data[[group_name]])
    }
    group_vals   <- dif_data[[group_name]]
    group_levels <- levels(group_vals)
    if (length(group_levels) != 2) {
      stop("'", group_name, "' must have exactly 2 levels. Found: ",
           length(group_levels), ".",
           if (is_num) " For a numeric variable, use 'covariate_var'.",
           call. = FALSE)
    }
  }

  family_name  <- stats::family(model)$family
  is_ordinal   <- grepl("acat|cumul|sratio|cratio",
                        family_name, ignore.case = TRUE)
  if (is_cov && is_ordinal && dif_type == "non-uniform") {
    stop("'covariate_var' needs dif_type = \"uniform\": thresholds per ",
         "item and group have no counterpart for a continuous covariate.",
         call. = FALSE)
  }
  # Rows without an item label carry no item information; brms would drop
  # them anyway, and NA must not become an item of its own.
  dif_data   <- dif_data[!is.na(dif_data[[item_name]]), , drop = FALSE]
  if (!is_cov) group_vals <- dif_data[[group_name]]
  unique_items <- unique(dif_data[[item_name]])

  if (length(unique_items) < 2L) {
    stop("DIF needs at least two items.", call. = FALSE)
  }

  resolved <- .resolve_dif_anchor(anchor, anchor_items, unique_items)
  anchor <- resolved$anchor
  anchor_items <- resolved$anchor_items

  base_formula <- formula(model)$formula
  resp_var <- as.character(base_formula[[2]])
  if (length(resp_var) > 1) resp_var <- resp_var[2]

  # Every item needs observed responses from both groups, or its DIF is
  # not identified by the data. Rows with a missing response are dropped
  # by brms, so they do not count.
  observed <- !is.na(dif_data[[resp_var]])
  covariate <- NULL
  if (is_cov) {
    covariate <- .dif_covariate(
      dif_data[[group_name]], dif_data[[person_name]], dif_data[[item_name]],
      observed, group_name, covariate_values
    )
    group_levels <- covariate$labels
    dif_data <- dif_data[covariate$keep, , drop = FALSE]
  } else {
    cells <- table(factor(dif_data[[item_name]][observed],
                          levels = unique_items),
                   group_vals[observed])
    empty <- rownames(cells)[rowSums(cells == 0) > 0]
    if (length(empty)) {
      stop("Item(s) ", paste(empty, collapse = ", "), " have no responses ",
           "in one of the groups, so their DIF cannot be estimated.",
           call. = FALSE)
    }
  }

  # ================================================================
  # CONSTRUCT DIF FORMULA
  # ================================================================

  # 0/1 indicator for the focal group (group_levels[2]). A numeric
  # indicator gives one coefficient per item in (0 + ind | item), where a
  # factor would give one per level and be collinear with the thresholds.
  # For a covariate, the scaled value: one unit is the step from the lower
  # to the higher comparison value.
  ind_name <- if (is_cov) "difvalue" else "difgroup"
  while (ind_name %in% names(dif_data)) ind_name <- paste0(ind_name, "x")
  dif_data[[ind_name]] <- if (is_cov) {
    covariate$x[covariate$keep]
  } else {
    as.numeric(group_vals == group_levels[2])
  }

  # The dichotomous and uniform models add the group effect to the
  # baseline formula, so a group term already there would be collinear
  # with it (or be a DIF model itself).
  if ((!is_ordinal || dif_type == "uniform") &&
      group_name %in% all.vars(base_formula[[3]])) {
    stop("The baseline model already contains '", group_name, "'. ",
         "Fit the baseline model without it; dif_statistic() adds the ",
         "effect.", call. = FALSE)
  }

  # Fixed item effects, so that shrinkage does not reach the DIF contrasts.
  # fit_model is the model that is updated; `model` is returned unchanged.
  fit_model <- model
  item_added <- FALSE
  if (!is_ordinal || dif_type == "uniform") {
    fx <- .fixed_main_effect(model, dif_data, item_name, "dif_statistic")
    fit_model <- fx$model
    dif_data <- fx$data
    item_added <- fx$added
    base_formula <- formula(fit_model)$formula
  }

  resp_text <- deparse(base_formula[[2]], width.cutoff = 500)
  rhs_text  <- deparse(base_formula[[3]], width.cutoff = 500)

  # Item x group DIF for the dichotomous and uniform models, as K - 1
  # sum-to-zero contrasts. Column m of the orthonormal basis B (K x (K - 1),
  # columns orthogonal to 1) gives the indicator difc<m> = g * B[item, m],
  # and the item DIF is B %*% beta, which sums to zero over items. The
  # group indicator's effect is then the impact relative to the mean of all
  # items, and every sampled coefficient is identified by the data. With
  # normal(0, 1) on beta and normal(0, sqrt(4 + 1/K)) on the group effect,
  # the prior on the centred DIF and that impact equals the one of K
  # dummies with normal(0, 1) and a group effect with normal(0, 2) (the
  # model in dev/dif-anchor-studies.qmd), without its ridge between the
  # group effect and the dummies. Named by index, so brms does not rename
  # them in parameter names.
  dif_prior <- NULL
  contrast_names <- NULL
  basis <- NULL
  if (!is_ordinal || dif_type == "uniform") {
    n_items <- length(unique_items)
    basis <- .stz_basis(n_items)
    con_prefix <- "difc"
    while (any(startsWith(names(dif_data), con_prefix))) {
      con_prefix <- paste0(con_prefix, "x")
    }
    contrast_names <- paste0(con_prefix, seq_len(n_items - 1L))
    item_index <- match(as.character(dif_data[[item_name]]),
                        as.character(unique_items))
    for (m in seq_along(contrast_names)) {
      dif_data[[contrast_names[m]]] <-
        dif_data[[ind_name]] * basis[item_index, m]
    }
    dif_formula_text <- paste0(
      resp_text, " ~ ", rhs_text, " + ", ind_name, " + ",
      paste(contrast_names, collapse = " + ")
    )
    dif_formula <- brms::bf(stats::as.formula(dif_formula_text))
    dif_prior <- do.call(rbind, c(
      list(brms::set_prior(
        sprintf("normal(0, %.6g)", sqrt(4 + 1 / n_items)),
        class = "b", coef = ind_name
      )),
      lapply(contrast_names, function(nm) {
        brms::set_prior("normal(0, 1)", class = "b", coef = nm)
      }),
      # Wide, but proper: with a flat prior, an item that all persons answer
      # in the same way would have no proper posterior
      if (item_added) list(.main_effect_prior(item_name, n_items))
    ))
  } else {
    # Non-uniform: thresholds per item x group. Labels are built from
    # indices so brms does not rename them in parameter names.
    ig_var <- "difitemgroup"
    while (ig_var %in% names(dif_data)) ig_var <- paste0(ig_var, "x")
    item_index  <- match(as.character(dif_data[[item_name]]),
                         as.character(unique_items))
    group_index <- match(as.character(group_vals), group_levels)
    dif_data[[ig_var]] <- factor(paste0("i", item_index, "g", group_index))

    dif_formula_text <- paste0(
      resp_var, " | thres(gr = ", ig_var, ") ~ 1 + (1 | ",
      person_name, ")"
    )
    dif_formula <- brms::bf(stats::as.formula(dif_formula_text))
  }

  # ================================================================
  # FIT DIF MODEL
  # ================================================================
  dif_model <- NULL

  # A prior given by the user comes first, so it wins over ours for the
  # same coefficient. A class-level "b" prior does not: brms ranks our
  # coefficient-specific priors above it.
  dots <- list(...)
  if (!is.null(dif_prior) && .has_class_b_prior(dots$prior)) {
    message("The prior on class \"b\" does not apply to the DIF and ",
            "group effects (or to the item effects that replace a ",
            "random item intercept), which keep their own priors. Set priors on ",
            "them by coefficient (see ?dif_statistic, Details).")
  }
  fit_prior <- .merge_priors(dots$prior, dif_prior)

  if (refit) {
    if (!is.null(fit_prior)) dots$prior <- fit_prior
    dif_model <- do.call(stats::update, c(
      list(fit_model, formula. = dif_formula, newdata = dif_data),
      dots
    ))
  }

  if (is.null(dif_model) && !refit) {
    message("DIF formula constructed but model not fitted ",
            "(refit = FALSE).")
    message("Formula: ",
            deparse(dif_formula$formula, width.cutoff = 500))
    # update() would also keep the baseline model's own priors. Add those
    # that apply to the DIF model, so brm() with dif_prior reproduces it.
    base_user <- if (!is.null(fit_model$prior) &&
                       "source" %in% names(fit_model$prior)) {
      fit_model$prior[fit_model$prior$source == "user", , drop = FALSE]
    }
    full_prior <- .merge_priors(fit_prior, base_user)
    if (!is.null(full_prior)) {
      full_prior <- .valid_priors(full_prior, dif_formula, dif_data,
                                  stats::family(model))
    }
    return(list(
      summary        = NULL,
      impact         = NULL,
      spacing        = NULL,
      dif_draws      = NULL,
      impact_draws   = NULL,
      spacing_draws  = NULL,
      anchor         = anchor,
      anchor_items   = anchor_items,
      anchor_criterion = NULL,
      anchor_plot    = NULL,
      settings       = if (is_cov) {
        list(covariate = covariate[c("name", "mean", "values")])
      },
      dif_model      = NULL,
      dif_formula    = dif_formula,
      dif_data       = dif_data,
      dif_prior      = full_prior,
      baseline_model = model,
      plot           = NULL
    ))
  }

  # ================================================================
  # EXTRACT DIF EFFECTS
  # ================================================================
  if (is_ordinal && dif_type == "non-uniform") {
    dif_info <- .extract_dif_threshold(
      brms::as_draws_df(dif_model), unique_items
    )
  } else {
    dif_info <- .extract_dif_fixed(dif_model, unique_items, contrast_names,
                                   basis, ind_name)
  }

  fin <- .dif_finish(
    draws_mat      = dif_info$draws_mat,
    impact_draws   = dif_info$impact,
    effect_labels  = dif_info$labels,
    spacing_draws  = dif_info$spacing_draws,
    spacing_labels = dif_info$spacing_labels,
    items          = as.character(unique_items),
    anchor         = anchor,
    anchor_items   = anchor_items,
    prob           = prob,
    rope           = rope,
    group_levels   = group_levels,
    dif_type       = if (is_ordinal) dif_type else "dichotomous"
  )
  if (is_cov) {
    fin$settings$covariate <- covariate[c("name", "mean", "values")]
  }
  c(fin[setdiff(names(fin), "plot")],
    list(dif_model = dif_model, dif_formula = dif_formula,
         baseline_model = model, plot = fin$plot))
}


#' Re-anchor a DIF result without refitting
#'
#' Applies a different anchor to the posterior draws of a
#' \code{\link{dif_statistic}} result. The anchor only moves the split
#' between impact and DIF in each draw, so the DIF model does not need to
#' be refitted. Use it to compare anchors, for example when the Gini
#' criterion is about as high for two items (see \code{anchor_criterion}
#' and \code{anchor_plot}) and you want to anchor on both.
#'
#' @param dif_result A result of \code{\link{dif_statistic}} with a fitted
#'   DIF model (\code{refit = TRUE}).
#' @param anchor \code{"gini"} or \code{"mean"}, as in
#'   \code{\link{dif_statistic}}. Ignored when \code{anchor_items} is
#'   given. When both are \code{NULL} (the default), the anchor of
#'   \code{dif_result} is kept.
#' @param anchor_items Optional character vector of item names to anchor
#'   on. Overrides \code{anchor}.
#' @param prob,rope Width of the credible intervals and half-width of the
#'   ROPE. \code{NULL} (the default) keeps the values of the original call.
#'
#' @return A list with the same elements as \code{\link{dif_statistic}},
#'   with \code{summary}, \code{impact}, \code{dif_draws},
#'   \code{impact_draws}, \code{anchor}, \code{anchor_items},
#'   \code{anchor_plot} and \code{plot} for the new anchor. The DIF model,
#'   the spacing contrasts (which need no anchor) and the anchor criterion
#'   are the same as in \code{dif_result}, except that \code{spacing}
#'   follows \code{prob} and \code{rope}.
#'
#' @seealso \code{\link{dif_statistic}}
#'
#' @examples
#' \donttest{
#' # dif_uni from the examples of dif_statistic():
#' # dif_both <- dif_reanchor(dif_uni, anchor_items = c("q6", "q7"))
#' # dif_both$summary
#' }
#' @export
dif_reanchor <- function(dif_result, anchor = NULL,
                         anchor_items = NULL, prob = NULL, rope = NULL) {
  needed <- c("dif_draws", "impact_draws", "summary", "settings")
  if (!is.list(dif_result) || !all(needed %in% names(dif_result)) ||
      is.null(dif_result$dif_draws)) {
    stop("'dif_result' must be a result of dif_statistic() with a fitted ",
         "DIF model, from easyRaschBayes 0.4.0.9003 or later.", call. = FALSE)
  }
  if (is.null(anchor) && is.null(anchor_items)) {
    # Keep the original anchor. An item anchor is passed on as items; a
    # Gini anchor is chosen again, which gives the same item.
    anchor <- dif_result$anchor
    if (identical(anchor, "items")) {
      anchor_items <- dif_result$anchor_items
      anchor <- NULL
    }
  }
  # Only a placeholder when anchor_items is given, which overrides it.
  if (is.null(anchor)) anchor <- "gini"
  anchor <- match.arg(anchor, c("gini", "mean"))
  st <- dif_result$settings
  if (is.null(prob)) prob <- st$prob
  if (is.null(rope)) rope <- st$rope
  resolved <- .resolve_dif_anchor(anchor, anchor_items, st$items)

  labels <- as.data.frame(
    dif_result$summary[intersect(c("item", "threshold"),
                                 names(dif_result$summary))],
    stringsAsFactors = FALSE
  )
  sp_labels <- if (!is.null(dif_result$spacing)) {
    as.data.frame(dif_result$spacing[c("item", "thresholds")],
                  stringsAsFactors = FALSE)
  }
  fin <- .dif_finish(
    draws_mat      = dif_result$dif_draws,
    impact_draws   = dif_result$impact_draws,
    effect_labels  = labels,
    spacing_draws  = dif_result$spacing_draws,
    spacing_labels = sp_labels,
    items          = st$items,
    anchor         = resolved$anchor,
    anchor_items   = resolved$anchor_items,
    prob           = prob,
    rope           = rope,
    group_levels   = st$group_levels,
    dif_type       = st$dif_type
  )
  fin$settings$covariate <- st$covariate
  c(fin[setdiff(names(fin), "plot")],
    dif_result[c("dif_model", "dif_formula", "baseline_model")],
    list(plot = fin$plot))
}


# ── Internal: check and scale a continuous covariate ─────────────
# All vectors have one element per row of the long data. The scaled value is
# (v - mean over persons) / (high - low), over persons with at least one
# observed response. `keep` marks the rows of persons with an ID and a value.
.dif_covariate <- function(v, person, item, observed, name, values = NULL) {
  if (!is.numeric(v)) {
    stop("'", name, "' must be numeric. Use 'group_var' for a grouping ",
         "variable.", call. = FALSE)
  }
  v <- as.numeric(v)
  if (any(is.infinite(v))) {
    stop("'", name, "' has infinite values.", call. = FALSE)
  }
  person <- as.character(person)
  # brms drops rows without a person, so they do not count here either.
  no_person <- is.na(person)
  if (any(no_person)) {
    message(sum(no_person), " rows without a person ID are left out.")
  }
  key <- unique(data.frame(person = person, v = v)[!no_person, ])
  if (anyDuplicated(key$person)) {
    stop("'", name, "' must have one value per person, the same in all ",
         "of the person's rows.", call. = FALSE)
  }
  n_missing <- sum(is.na(key$v))
  if (n_missing) {
    message(n_missing, " of ", nrow(key), " persons have no value of '",
            name, "' and are left out.")
  }
  keep <- !is.na(v) & !no_person
  used <- key$v[!is.na(key$v) & key$person %in% person[observed]]
  if (length(unique(used)) < 2L) {
    stop("'", name, "' does not vary between persons.", call. = FALSE)
  }
  # Without variation among an item's respondents its DIF is not identified.
  items <- unique(as.character(item))
  n_val <- vapply(items, function(i) {
    length(unique(v[keep & observed & as.character(item) == i]))
  }, integer(1))
  if (any(n_val < 2L)) {
    stop("Item(s) ", paste(items[n_val < 2L], collapse = ", "), " have no ",
         "variation in '", name, "' among the responses, so their DIF ",
         "cannot be estimated.", call. = FALSE)
  }
  if (is.null(values)) {
    values <- unname(stats::quantile(used, c(0.1, 0.9)))
    if (values[1] == values[2]) {
      stop("The 10th and 90th percentiles of '", name, "' are equal. Set ",
           "'covariate_values'.", call. = FALSE)
    }
  } else if (!is.numeric(values) || length(values) != 2L ||
             any(!is.finite(values)) || values[1] >= values[2]) {
    stop("'covariate_values' must be two numbers, the lower one first.",
         call. = FALSE)
  } else if (values[1] < min(used) || values[2] > max(used)) {
    warning("'covariate_values' go beyond the observed range of '", name,
            "' (", signif(min(used), 3), " to ", signif(max(used), 3),
            "), so the DIF is extrapolated.", call. = FALSE)
  }
  m <- mean(used)
  # Three digits, or as many as it takes to tell the two values apart
  for (digits in 3:15) {
    value_labels <- format(values, digits = digits, trim = TRUE)
    if (value_labels[1] != value_labels[2]) break
  }
  list(
    name   = name,
    mean   = m,
    values = as.numeric(values),
    labels = paste(name, value_labels),
    x      = (v - m) / (values[2] - values[1]),
    keep   = keep
  )
}


# ── Internal: check and resolve the anchor arguments ─────────────
#' @keywords internal
.resolve_dif_anchor <- function(anchor, anchor_items, items) {
  items <- as.character(items)
  if (!is.null(anchor_items)) {
    anchor_items <- unique(as.character(anchor_items))
    if (length(anchor_items) == 0L || anyNA(anchor_items)) {
      stop("'anchor_items' must name at least one item.", call. = FALSE)
    }
    unknown <- setdiff(anchor_items, items)
    if (length(unknown)) {
      stop("'anchor_items' not found among the items: ",
           paste(unknown, collapse = ", "), ".", call. = FALSE)
    }
    anchor <- "items"
  } else if (anchor == "gini" && length(items) < 3L) {
    message("The Gini anchor needs at least three items. Using the mean ",
            "of all items as anchor.")
    anchor <- "mean"
  }
  list(anchor = anchor, anchor_items = anchor_items)
}


# ── Internal: anchor, summaries and plots of the DIF draws ───────
# Shared by dif_statistic() and dif_reanchor(). `draws_mat` and
# `impact_draws` may already be anchored in any way: they are first
# centred on the mean of all items, which undoes any earlier anchor since
# an anchor only moves a common shift between impact and DIF per draw.
#' @keywords internal
.dif_finish <- function(draws_mat, impact_draws, effect_labels,
                        spacing_draws, spacing_labels, items, anchor,
                        anchor_items, prob, rope, group_levels, dif_type) {
  lower_prob <- (1 - prob) / 2
  upper_prob <- 1 - lower_prob

  # ================================================================
  # ANCHOR
  # ================================================================
  item_chr <- as.character(items)
  # Centre on the mean of all items first: the Gini criterion does not
  # depend on a common shift, and the criterion table reads as DIF
  # relative to the average item.
  centred <- .apply_dif_anchor(draws_mat, impact_draws,
                               effect_labels$item, item_chr)
  anchor_criterion <- NULL
  anchor_plot <- NULL
  if (length(item_chr) >= 3L) {
    item_draws <- .item_mean_draws(centred$draws_mat, effect_labels$item,
                                   item_chr)
    anchor_criterion <- .gini_criterion_table(item_draws)
  }
  anchor_items <- switch(
    anchor,
    gini  = anchor_criterion$item[which.max(anchor_criterion$gini)],
    mean  = item_chr,
    items = anchor_items
  )
  if (anchor == "gini" && length(anchor_items) == 0L) {
    # All Gini values are NA (every item has the same mean DIF), so there
    # is no item to pick.
    message("The Gini criterion could not be computed for any item. ",
            "Using the mean of all items as anchor.")
    anchor <- "mean"
    anchor_items <- item_chr
  }
  anchored <- .apply_dif_anchor(centred$draws_mat, centred$impact,
                                effect_labels$item, anchor_items)
  dif_draws_mat <- anchored$draws_mat
  impact_draws  <- anchored$impact
  if (!is.null(anchor_criterion) && any(!is.na(anchor_criterion$gini))) {
    anchor_plot <- .gini_criterion_plot(
      anchor_criterion,
      anchor_item = if (anchor == "gini") anchor_items else NULL,
      group_levels = group_levels
    )
  }
  impact <- tibble::tibble(
    estimate = mean(impact_draws),
    sd       = stats::sd(impact_draws),
    lower    = unname(stats::quantile(impact_draws, lower_prob)),
    upper    = unname(stats::quantile(impact_draws, upper_prob))
  )

  # ================================================================
  # SUMMARIZE DIF EFFECTS
  # ================================================================
  dif_sum <- .summarise_dif_draws(dif_draws_mat, prob, rope)
  is_anchor <- effect_labels$item %in% anchor_items
  # With a single anchor item (uniform or dichotomous DIF), its DIF is zero
  # in every draw by definition, so it gets no flag of its own.
  fixed_zero <- is_anchor & dif_sum$sd == 0
  dif_sum$pd[fixed_zero]       <- NA_real_
  dif_sum$rope_pct[fixed_zero] <- NA_real_
  dif_sum$flag[fixed_zero]     <- "Anchor"

  summary_df <- tibble::tibble(
    item            = effect_labels$item,
    dif_estimate    = dif_sum$estimate,
    dif_sd          = dif_sum$sd,
    dif_lower       = dif_sum$lower,
    dif_upper       = dif_sum$upper,
    pd              = dif_sum$pd,
    rope_percentage = dif_sum$rope_pct,
    flag            = dif_sum$flag,
    anchor          = is_anchor
  )

  # Anchor-free spacing contrasts (non-uniform DIF only)
  spacing_df <- NULL
  if (!is.null(spacing_draws)) {
    sp_sum <- .summarise_dif_draws(spacing_draws, prob, rope)
    spacing_df <- tibble::tibble(
      item            = spacing_labels$item,
      thresholds      = spacing_labels$thresholds,
      estimate        = sp_sum$estimate,
      sd              = sp_sum$sd,
      lower           = sp_sum$lower,
      upper           = sp_sum$upper,
      pd              = sp_sum$pd,
      rope_percentage = sp_sum$rope_pct,
      flag            = sp_sum$flag
    )
  }

  if ("threshold" %in% names(effect_labels)) {
    summary_df$threshold <- effect_labels$threshold
    summary_df <- summary_df[, c("item", "threshold",
                                 setdiff(names(summary_df),
                                         c("item", "threshold")))]
  }

  # ================================================================
  # FOREST PLOT
  # ================================================================
  has_threshold <- "threshold" %in% names(summary_df)

  if (has_threshold) {
    summary_df$label <- paste0(summary_df$item, " [t",
                               summary_df$threshold, "]")
    summary_df$label <- factor(
      summary_df$label,
      levels = rev(unique(summary_df$label))
    )
    y_var <- "label"

    # Map thresholds to shapes
    unique_thresh <- sort(unique(summary_df$threshold))
    shape_vals <- c(16, 17, 15, 18, 8, 3, 4, 1, 2, 0)
    shape_vals <- shape_vals[seq_along(unique_thresh)]
    names(shape_vals) <- unique_thresh
    summary_df$threshold_f <- factor(summary_df$threshold,
                                     levels = unique_thresh)
  } else {
    summary_df$item_f <- factor(
      summary_df$item,
      levels = summary_df$item[order(summary_df$dif_estimate)]
    )
    y_var <- "item_f"
  }

  flag_colors <- c(
    "DIF detected"  = "#D55E00",
    "DIF likely"    = "#E69F00",
    "Inconclusive"  = "#56B4E9",
    "Negligible"    = "#009E73",
    "Anchor"        = "grey40"
  )

  p <- ggplot2::ggplot(
    summary_df,
    ggplot2::aes(
      x      = .data$dif_estimate,
      y      = .data[[y_var]],
      colour = .data$flag
    )
  )

  # Alternating item background bands
  if (has_threshold) {
    band_items <- unique(summary_df$item)
    label_levels <- levels(summary_df$label)
    for (b in seq_along(band_items)) {
      if (b %% 2 == 0) {
        rows <- summary_df$item == band_items[b]
        positions <- match(summary_df$label[rows], label_levels)
        ymin_b <- min(positions) - 0.5
        ymax_b <- max(positions) + 0.5
        p <- p +
          ggplot2::annotate(
            "rect",
            xmin = -Inf, xmax = Inf,
            ymin = ymin_b, ymax = ymax_b,
            fill = "grey95", alpha = 0.6
          )
      }
    }
  } else {
    item_levels <- levels(summary_df$item_f)
    for (b in seq_along(item_levels)) {
      if (b %% 2 == 0) {
        p <- p +
          ggplot2::annotate(
            "rect",
            xmin = -Inf, xmax = Inf,
            ymin = b - 0.5, ymax = b + 0.5,
            fill = "grey95", alpha = 0.6
          )
      }
    }
  }

  if (rope > 0) {
    p <- p +
      ggplot2::annotate(
        "rect",
        xmin = -rope, xmax = rope,
        ymin = -Inf, ymax = Inf,
        fill = "grey85", alpha = 0.4
      )
  }

  p <- p +
    ggplot2::geom_vline(
      xintercept = 0, linetype = "dashed", colour = "grey50"
    ) +
    ggplot2::geom_linerange(
      ggplot2::aes(xmin = .data$dif_lower, xmax = .data$dif_upper),
      linewidth = 0.5
    )

  if (has_threshold) {
    p <- p +
      ggplot2::geom_point(
        ggplot2::aes(shape = .data$threshold_f),
        size = 2.5
      ) +
      ggplot2::scale_shape_manual(
        values = shape_vals,
        name   = "Threshold"
      )
  } else {
    p <- p +
      ggplot2::geom_point(size = 2.5)
  }

  p <- p +
    ggplot2::scale_colour_manual(
      values = flag_colors,
      name   = "DIF status"
    ) +
    ggplot2::labs(
      x = paste0("DIF effect (", group_levels[2], " vs. ",
                 group_levels[1], "), positive = higher responses for ",
                 group_levels[2], " at the same latent level"),
      y = NULL,
      subtitle = {
        parts <- c(
          if (has_threshold) "Threshold-level DIF",
          switch(
            anchor,
            gini  = paste0("Anchor: ", anchor_items, " (Gini)"),
            mean  = "Anchor: mean of all items",
            items = paste0("Anchor: ", paste(anchor_items, collapse = ", "))
          ),
          if (rope > 0) {
            paste0("ROPE = [", -rope, ", ", rope,
                   "], shaded region = negligible DIF")
          }
        )
        paste(parts, collapse = " | ")
      }
    ) +
    ggplot2::theme_bw() +
    ggplot2::theme(
      panel.background = ggplot2::element_rect(fill = "white"),
      plot.background  = ggplot2::element_rect(fill = "white",
                                               colour = NA),
      legend.position  = "bottom"
    )

  # Clean up temporary plot columns
  summary_df$label       <- NULL
  summary_df$item_f      <- NULL
  summary_df$threshold_f <- NULL

  list(
    summary          = summary_df,
    impact           = impact,
    spacing          = spacing_df,
    dif_draws        = dif_draws_mat,
    impact_draws     = impact_draws,
    spacing_draws    = spacing_draws,
    anchor           = anchor,
    anchor_items     = anchor_items,
    anchor_criterion = anchor_criterion,
    anchor_plot      = anchor_plot,
    settings         = list(prob = prob, rope = rope, items = item_chr,
                            group_levels = group_levels,
                            dif_type = dif_type),
    plot             = p
  )
}


# ── Internal: combine and check brms priors ──────────────────────
# Rows of `first` win over rows of `second` for the same parameter.
#' @keywords internal
.merge_priors <- function(first, second) {
  if (is.null(first) || !nrow(first)) return(if (!is.null(second) && nrow(second)) second)
  if (is.null(second) || !nrow(second)) return(first)
  pr <- rbind(first, second)
  key <- c("class", "coef", "group", "resp", "dpar", "nlpar")
  pr[!duplicated(as.data.frame(pr)[, key]), ]
}

# Does the user's prior have an entry for the whole class "b"?
#' @keywords internal
.has_class_b_prior <- function(prior) {
  if (!inherits(prior, "brmsprior")) return(FALSE)
  p <- as.data.frame(prior)
  any(p$class == "b" & p$coef == "" & p$dpar == "" & p$nlpar == "")
}

# Priors of the k - 1 sum-to-zero contrasts that .fixed_main_effect() adds
#' @keywords internal
.main_effect_prior <- function(var, k) {
  do.call(rbind, lapply(paste0(var, seq_len(k - 1L)), function(nm) {
    brms::set_prior("normal(0, 5)", class = "b", coef = nm)
  }))
}

# Keep the priors that correspond to a parameter of the model, as
# update.brmsfit() allows invalid ones but brm() does not.
#' @keywords internal
.valid_priors <- function(prior, formula, data, family) {
  def <- brms::default_prior(formula, data = data, family = family)
  key <- c("class", "coef", "group", "resp", "dpar", "nlpar")
  ok <- do.call(paste, c(as.data.frame(prior)[key], sep = "\r")) %in%
    do.call(paste, c(as.data.frame(def)[key], sep = "\r"))
  if (!any(ok)) return(NULL)
  prior[ok, ]
}


# ── Internal: sum-to-zero basis ──────────────────────────────────
# K x (K - 1) matrix with orthonormal columns that are orthogonal to the
# vector of ones (normalised Helmert contrasts).
#' @keywords internal
.stz_basis <- function(k) {
  b <- stats::contr.helmert(k)
  b <- sweep(b, 2L, sqrt(colSums(b^2)), "/")
  dimnames(b) <- NULL
  b
}

# ── Internal: extract DIF from the sum-to-zero contrasts ─────────
# Used for dichotomous and polytomous uniform DIF. The item DIF is
# basis %*% beta per draw (centred on the mean of all items) and the
# impact is the effect of the focal-group indicator `ind_name`. Positive
# coefficients mean higher responses for the focal group, which is the
# sign of DIF and impact in dif_statistic().
#' @keywords internal
.extract_dif_fixed <- function(dif_model, unique_items, contrast_names,
                               basis, ind_name) {
  fe <- brms::fixef(dif_model, summary = FALSE)
  missing_cols <- setdiff(c(ind_name, contrast_names), colnames(fe))
  if (length(missing_cols)) {
    stop("Could not find the group and item x group effects in the DIF ",
         "model.", call. = FALSE)
  }
  labels <- as.character(unique_items)
  dif_draws_mat <- fe[, contrast_names, drop = FALSE] %*% t(basis)
  dimnames(dif_draws_mat) <- list(NULL, labels)
  list(
    draws_mat = dif_draws_mat,
    labels    = data.frame(item = labels, stringsAsFactors = FALSE),
    impact    = as.numeric(fe[, ind_name])
  )
}


# ── Internal: extract threshold-level DIF ────────────────────────
# For non-uniform DIF with thres(gr = difitemgroup), where the grouping
# labels are "i<item index>g<group index>". Each item x group gets its own
# thresholds and the person distribution has mean 0 in both groups, so a
# difference in latent means moves every threshold of the focal group by
# the same amount. That common shift is the impact. DIF is identified by
# taking it out: per draw, the threshold differences are centred on their
# mean over items (each item weighted equally), so DIF averages zero across
# items. Signs follow the other DIF types: positive DIF means the threshold
# is easier (lower) for the focal group, positive impact means the focal
# group has the higher latent mean.
#' @keywords internal
.extract_dif_threshold <- function(draws, unique_items) {
  thresh_cols <- grep("^b_Intercept\\[i\\d+g[12],\\d+\\]$", names(draws),
                      value = TRUE)
  if (length(thresh_cols) == 0) {
    stop("Could not find item x group threshold parameters in the DIF ",
         "model.", call. = FALSE)
  }
  inner <- sub("^b_Intercept\\[(.+)\\]$", "\\1", thresh_cols)
  parsed <- data.frame(
    col    = thresh_cols,
    item   = as.integer(sub("^i(\\d+)g.*$", "\\1", inner)),
    group  = as.integer(sub("^i\\d+g(\\d),.*$", "\\1", inner)),
    thresh = as.integer(sub("^.*,(\\d+)$", "\\1", inner)),
    stringsAsFactors = FALSE
  )

  diffs <- list()
  result_items <- character(0)
  result_thresh <- character(0)
  item_of_col <- integer(0)
  uneven <- character(0)
  for (i in seq_along(unique_items)) {
    g1 <- parsed[parsed$item == i & parsed$group == 1L, ]
    g2 <- parsed[parsed$item == i & parsed$group == 2L, ]
    if (nrow(g1) == 0 || nrow(g2) == 0) {
      stop("Item '", unique_items[i], "' has no responses in one of the ",
           "groups, so its DIF cannot be estimated.", call. = FALSE)
    }
    g1 <- g1[order(g1$thresh), ]
    g2 <- g2[order(g2$thresh), ]
    if (nrow(g1) != nrow(g2)) uneven <- c(uneven, as.character(unique_items[i]))
    for (t in seq_len(min(nrow(g1), nrow(g2)))) {
      diffs[[length(diffs) + 1L]] <- draws[[g2$col[t]]] - draws[[g1$col[t]]]
      result_items  <- c(result_items, as.character(unique_items[i]))
      result_thresh <- c(result_thresh, as.character(t))
      item_of_col   <- c(item_of_col, i)
    }
  }
  if (length(uneven)) {
    warning("The two groups do not use the same response categories for ",
            "item(s) ", paste(uneven, collapse = ", "), ". Their thresholds ",
            "are compared up to the smaller number, which may pair ",
            "different category boundaries. They are left out of the ",
            "spacing contrasts.", call. = FALSE)
  }

  d <- do.call(cbind, diffs)
  item_means <- sapply(split(seq_len(ncol(d)), item_of_col),
                       function(cols) rowMeans(d[, cols, drop = FALSE]))
  shift <- rowMeans(matrix(item_means, nrow = nrow(d)))
  dif_draws_mat <- -(d - shift)
  colnames(dif_draws_mat) <- paste0(result_items, "_t", result_thresh)

  # Spacing contrasts: the distance between adjacent thresholds in the
  # focal group minus the same distance in the reference group,
  # (tau2[t+1] - tau2[t]) - (tau1[t+1] - tau1[t]) = d[t+1] - d[t].
  # A common shift of all thresholds cancels, so no anchor is needed.
  # Positive means the focal group's thresholds are further apart.
  # Items whose groups use different categories are left out, since their
  # thresholds are paired by position and may be different boundaries.
  sp_draws <- list()
  sp_items <- character(0)
  sp_pairs <- character(0)
  for (cols in split(seq_len(ncol(d)), item_of_col)) {
    if (length(cols) < 2L || result_items[cols[1L]] %in% uneven) next
    for (j in seq_len(length(cols) - 1L)) {
      sp_draws[[length(sp_draws) + 1L]] <- d[, cols[j + 1L]] - d[, cols[j]]
      sp_items <- c(sp_items, result_items[cols[j]])
      sp_pairs <- c(sp_pairs, paste0(result_thresh[cols[j]], "-",
                                     result_thresh[cols[j + 1L]]))
    }
  }
  spacing_draws <- NULL
  spacing_labels <- NULL
  if (length(sp_draws)) {
    spacing_draws <- do.call(cbind, sp_draws)
    colnames(spacing_draws) <- paste0(sp_items, "_s", sp_pairs)
    spacing_labels <- data.frame(item = sp_items, thresholds = sp_pairs,
                                 stringsAsFactors = FALSE)
  }

  list(
    draws_mat      = dif_draws_mat,
    labels         = data.frame(item = result_items, threshold = result_thresh,
                                stringsAsFactors = FALSE),
    impact         = -shift,
    spacing_draws  = spacing_draws,
    spacing_labels = spacing_labels
  )
}


# ── Internal: move the anchor to a set of items ──────────────────
# Only impact + DIF is identified for each item, so the split between them
# can be moved per draw without refitting: with c the mean DIF of the
# anchor items (each item weighted equally, the mean of its thresholds for
# threshold-level DIF), DIF' = DIF - c and impact' = impact + c. The anchor
# items then average zero DIF. `col_items` gives the item of each column.
#' @keywords internal
.apply_dif_anchor <- function(draws_mat, impact, col_items, anchor_items) {
  col_items <- as.character(col_items)
  item_means <- vapply(anchor_items, function(it) {
    rowMeans(draws_mat[, col_items == it, drop = FALSE])
  }, numeric(nrow(draws_mat)))
  shift <- rowMeans(matrix(item_means, nrow = nrow(draws_mat)))
  out <- draws_mat - shift
  # Exact zeros for a single anchor item, not floating-point remainders
  if (length(anchor_items) == 1L) {
    one <- col_items == anchor_items
    if (sum(one) == 1L) out[, one] <- 0
  }
  list(draws_mat = out, impact = impact + shift)
}


# ── Internal: item-level DIF draws ───────────────────────────────
# One column per item: the item's DIF, or for threshold-level DIF the
# mean over its thresholds. `col_items` gives the item of each column.
#' @keywords internal
.item_mean_draws <- function(draws_mat, col_items, items) {
  col_items <- as.character(col_items)
  out <- vapply(items, function(it) {
    rowMeans(draws_mat[, col_items == it, drop = FALSE])
  }, numeric(nrow(draws_mat)))
  out <- matrix(out, nrow = nrow(draws_mat))
  colnames(out) <- items
  out
}


# ── Internal: Gini anchor point (Strobl et al., 2021) ────────────
# Gini index of a non-negative vector, as easyRasch2:::.gini_index().
#' @keywords internal
.gini_index <- function(x) {
  k <- length(x)
  s <- sum(x)
  if (!is.finite(s) || s <= 0) return(NA_real_)
  2 * sum(seq_len(k) * sort(x)) / (k * s) - (k + 1) / k
}

# The same, for each row of a matrix
#' @keywords internal
.gini_rows <- function(x) {
  k <- ncol(x)
  s <- rowSums(x)
  xs <- if (k > 1L) t(apply(x, 1L, sort)) else x
  g <- 2 * as.vector(xs %*% seq_len(k)) / (k * s) - (k + 1) / k
  g[!is.finite(s) | s <= 0] <- NA_real_
  g
}

# Criterion per item: aligning the groups at item j gives the Gini index
# of |dif - dif_j|. Its local maxima lie at the items, and the highest is
# the anchor point. `item_draws` is draws x items. The anchor is chosen on
# the posterior means; gini_pick_percentage is how often each item has the
# highest criterion when it is computed in each draw.
#' @keywords internal
.gini_criterion_table <- function(item_draws) {
  dif <- colMeans(item_draws)
  gini <- vapply(dif, function(cc) .gini_index(abs(dif - cc)), numeric(1))
  per_draw <- vapply(seq_len(ncol(item_draws)), function(j) {
    .gini_rows(abs(item_draws - item_draws[, j]))
  }, numeric(nrow(item_draws)))
  per_draw <- matrix(per_draw, nrow = nrow(item_draws))
  pick <- apply(per_draw, 1L, function(r) {
    if (all(is.na(r))) NA_integer_ else which.max(r)
  })
  pct <- 100 * tabulate(pick[!is.na(pick)], ncol(item_draws)) /
    max(sum(!is.na(pick)), 1L)
  tibble::tibble(
    item = colnames(item_draws),
    dif = unname(dif),
    gini = unname(gini),
    gini_pick_percentage = pct
  )
}

# Criterion plot as in easyRasch2::RMdifAnchor(plot_type = "criterion"):
# the Gini index across alignment points, with the items marked.
#' @keywords internal
.gini_criterion_plot <- function(crit, anchor_item, group_levels) {
  loc <- crit$dif
  rng <- range(loc)
  pad <- 0.1 * max(diff(rng), 0.5)
  grid <- sort(unique(c(seq(rng[1L] - pad, rng[2L] + pad,
                            length.out = 400L), loc)))
  curve <- data.frame(
    shift = grid,
    gini = vapply(grid, function(cc) .gini_index(abs(loc - cc)), numeric(1))
  )
  best <- crit$item[which.max(crit$gini)]
  lab_a <- if (is.null(anchor_item)) "highest criterion" else "Gini anchor"
  lab_o <- "other item"
  pts <- data.frame(shift = loc, gini = crit$gini, item = crit$item,
                    stringsAsFactors = FALSE)
  pts$mark <- factor(ifelse(pts$item == best, lab_a, lab_o),
                     levels = c(lab_a, lab_o))
  caption <- paste0(
    "Gini index of the absolute item DIF (posterior means, ",
    group_levels[2], " vs. ", group_levels[1], ") when the groups are ",
    "aligned at each point on the x-axis (Strobl et al., 2021). Each local ",
    "maximum is an item at which the groups could be aligned. The highest ",
    "is at ", best, ", which has the highest criterion in ",
    round(crit$gini_pick_percentage[crit$item == best]), "% of posterior ",
    "draws. Several peaks of similar height mean that different sets of ",
    "items agree with each other. The x-axis is DIF relative to the mean ",
    "of all items.",
    if (is.null(anchor_item)) " The Gini anchor was not used." else ""
  )
  caption <- paste(strwrap(caption, width = 100), collapse = "\n")
  ggplot2::ggplot(curve, ggplot2::aes(x = .data$shift, y = .data$gini)) +
    ggplot2::geom_line(colour = "grey30") +
    ggplot2::geom_point(
      data = pts,
      ggplot2::aes(colour = .data$mark, shape = .data$mark),
      size = 2.4
    ) +
    ggplot2::geom_text(
      data = pts, ggplot2::aes(label = .data$item),
      vjust = -0.9, size = 3, check_overlap = TRUE
    ) +
    ggplot2::scale_colour_manual(
      values = stats::setNames(c("#0072B2", "black"), c(lab_a, lab_o))
    ) +
    ggplot2::scale_shape_manual(
      values = stats::setNames(c(15, 16), c(lab_a, lab_o))
    ) +
    ggplot2::scale_y_continuous(
      expand = ggplot2::expansion(mult = c(0.05, 0.15))
    ) +
    ggplot2::labs(
      title = "Anchor point criterion (Gini index)",
      x = "Alignment point: item DIF (logits)",
      y = "Gini index", colour = NULL, shape = NULL, caption = caption
    ) +
    ggplot2::theme_bw() +
    ggplot2::theme(legend.position = "bottom",
                   plot.caption = ggplot2::element_text(hjust = 0))
}


# ── Internal: posterior summaries and flags for DIF-type draws ───
#' @keywords internal
.summarise_dif_draws <- function(draws_mat, prob, rope) {
  lower_prob <- (1 - prob) / 2
  upper_prob <- 1 - lower_prob
  n_effects <- ncol(draws_mat)

  est   <- colMeans(draws_mat, na.rm = TRUE)
  sds   <- apply(draws_mat, 2, stats::sd, na.rm = TRUE)
  lower <- apply(draws_mat, 2, stats::quantile, probs = lower_prob,
                 na.rm = TRUE)
  upper <- apply(draws_mat, 2, stats::quantile, probs = upper_prob,
                 na.rm = TRUE)
  pd <- apply(draws_mat, 2, function(x) {
    p_pos <- mean(x > 0, na.rm = TRUE)
    max(p_pos, 1 - p_pos)
  })
  if (rope > 0) {
    rope_pct <- apply(draws_mat, 2, function(x) mean(abs(x) <= rope,
                                                     na.rm = TRUE))
  } else {
    rope_pct <- rep(NA_real_, n_effects)
  }

  flag <- character(n_effects)
  for (i in seq_len(n_effects)) {
    ci_excludes_zero <- (lower[i] > 0) | (upper[i] < 0)
    if (rope > 0) {
      mostly_outside_rope <- rope_pct[i] < 0.05
      mostly_inside_rope  <- rope_pct[i] > 0.95
    } else {
      mostly_outside_rope <- FALSE
      mostly_inside_rope  <- FALSE
    }
    if (ci_excludes_zero && mostly_outside_rope) {
      flag[i] <- "DIF detected"
    } else if (ci_excludes_zero) {
      flag[i] <- "DIF likely"
    } else if (mostly_inside_rope) {
      flag[i] <- "Negligible"
    } else {
      flag[i] <- "Inconclusive"
    }
  }

  list(estimate = unname(est), sd = unname(sds), lower = unname(lower),
       upper = unname(upper), pd = unname(pd), rope_pct = unname(rope_pct),
       flag = flag)
}


# ── Internal: fixed main effects in the refitted models ──────────
# Replace the random intercepts of `var` (the item in dif_statistic(), the
# facet in interaction_statistic(interaction = "group")) with fixed effects
# (sum-to-zero contrasts). A random effect is shrunk toward zero, and the
# group indicator is 0/1. The part of a level's location that shrinkage
# leaves out in the reference group is then taken up by the var x group
# contrasts, so easy items or lenient raters appear to favour the focal group
# (dev/interaction-group.qmd, dev/dif-anchor-plan.md).
# (1 | var), (1 || var) and (1 | gr(var)) are replaced, and (1 | var / x)
# becomes the fixed effect plus (1 | var:x). With thres(gr = var) or a fixed
# effect the main effect is not shrunk, and a random intercept is only
# removed. Priors of the removed term go with it. In a model without an
# intercept, R would give var one dummy per level instead of the contrasts, so
# the intercept is put back (.restore_intercept()). Returns the model, the data
# and whether a fixed effect was added.
#' @keywords internal
.fixed_main_effect <- function(model, data, var, fun) {
  terms <- .sum_terms(model$formula$formula[[3L]])
  is_bar <- function(x) {
    is.call(x) && as.character(x[[1L]])[1L] %in% c("|", "||")
  }
  bar <- function(x) {
    while (is.call(x) && identical(x[[1L]], as.name("("))) x <- x[[2L]]
    if (is_bar(x)) x else NULL
  }
  grp <- function(b) {
    g <- b[[3L]]
    # (1 | id | facet): the middle part is a correlation label
    if (is.call(g) && identical(g[[1L]], as.name("gr"))) g <- g[[2L]]
    g
  }
  removed <- FALSE
  keep <- list()
  for (tm in terms) {
    b <- bar(tm)
    g <- if (!is.null(b)) grp(b)
    nested <- is.call(g) && identical(g[[1L]], as.name("/")) &&
      identical(g[[2L]], as.name(var))
    if (is.null(b) || !(identical(g, as.name(var)) || nested)) {
      keep <- c(keep, list(tm))
      next
    }
    lhs <- if (is_bar(b[[2L]])) b[[2L]][[2L]] else b[[2L]]
    if (!identical(as.numeric(if (is.numeric(lhs)) lhs else NA), 1)) {
      # Random slopes: the intercept cannot be removed without changing them
      keep <- c(keep, list(tm))
      next
    }
    removed <- TRUE
    if (nested) {
      inner <- call(":", g[[2L]], g[[3L]])
      keep <- c(keep, list(call("(", call("|", 1, inner))))
    }
  }
  roles <- .formula_roles(model, var)
  if (removed) {
    model$formula$formula[[3L]] <- if (length(keep)) {
      Reduce(function(a, b) call("+", a, b), keep)
    } else 1
  }
  if (.formula_roles(model, var)$random) {
    message("`", fun, "()`: the model has a random term over ", var,
            " that is not a plain (1 | ", var, "), and it is kept in ",
            "the refit. Its shrinkage can appear as group differences in ",
            "the most extreme ", var, " levels.")
  }
  if (!removed) return(list(model = model, data = data, added = FALSE))
  added <- !roles$fixed && !roles$thres
  if (added) {
    data[[var]] <- droplevels(factor(data[[var]]))
    stats::contrasts(data[[var]]) <-
      contr_sum_zero(levels(data[[var]]))
    without <- model$formula$formula
    model$formula$formula[[3L]] <- call("+", without[[3L]], as.name(var))
    fixed <- Filter(function(tm) is.null(bar(tm)), keep)
    if (.no_intercept(fixed) &&
        .n_coef(model, model$formula$formula, data) -
          .n_coef(model, without, data) == nlevels(data[[var]])) {
      model <- .restore_intercept(model)
    }
  }
  if (!is.null(model$prior) && "group" %in% names(model$prior)) {
    model$prior <- model$prior[model$prior$group != var, ,
                               drop = FALSE]
  }
  list(model = model, data = data, added = added)
}

# Do these fixed terms (a list of calls) leave out the intercept?
#' @keywords internal
.no_intercept <- function(terms) {
  if (!length(terms)) return(FALSE)
  rhs <- Reduce(function(a, b) call("+", a, b), terms)
  attr(stats::terms(stats::as.formula(call("~", rhs))), "intercept") == 0L
}

# Number of population-level coefficients brms gives a formula
#' @keywords internal
.n_coef <- function(model, formula, data) {
  bf <- model$formula
  bf$formula <- formula
  p <- as.data.frame(brms::default_prior(bf, data = data,
                                         family = stats::family(model)))
  sum(p$class == "b" & p$coef != "" & p$dpar == "" & p$nlpar == "")
}

# Replace "0 +" with an ordinary intercept
#' @keywords internal
.restore_intercept <- function(model) {
  terms <- .sum_terms(model$formula$formula[[3L]])
  terms <- terms[!vapply(terms, is.numeric, logical(1))]
  model$formula$formula[[3L]] <-
    Reduce(function(a, b) call("+", a, b), terms, 1)
  model
}

# The addends of the right-hand side of a formula, as a list of calls. A
# final "- 1" becomes the term 0, which means the same. Other subtractions are
# kept as one term with what precedes them.
.sum_terms <- function(x) {
  if (is.call(x) && identical(x[[1L]], as.name("-")) && length(x) == 3L &&
      is.numeric(x[[3L]]) && x[[3L]] == 1) {
    return(c(.sum_terms(x[[2L]]), list(0)))
  }
  if (is.call(x) && identical(x[[1L]], as.name("+")) && length(x) == 3L) {
    return(c(.sum_terms(x[[2L]]), .sum_terms(x[[3L]])))
  }
  list(x)
}
