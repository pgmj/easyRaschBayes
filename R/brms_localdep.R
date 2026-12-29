#' Posterior Predictive Q3 Residual Correlations for Bayesian IRT Models
#'
#' Computes a Bayesian analogue of Yen's Q3 statistic (Yen, 1984) for
#' detecting local dependence between item pairs in Rasch-family models
#' fitted with \pkg{brms}. For each posterior draw, residual correlations
#' are computed for both observed and replicated data, yielding draw-level
#' Q3 values that can be summarized and visualized via
#' \code{\link{q3_post}}. By default (\code{method = "conditional"}) the
#' residuals are taken from the expected responses given each person's
#' total score, and the replicated data keep each person's observed total
#' score. With \code{method = "theta"} they are computed given each draw's
#' person locations instead.
#'
#' @param model A fitted \code{\link[brms]{brmsfit}} object. For
#'   \code{method = "conditional"} it must be a Rasch-family model in which
#'   the total score is sufficient for the person location:
#'   \code{family = acat} (partial credit or rating scale model) or
#'   \code{family = bernoulli()} (dichotomous Rasch model), both with the
#'   logit link, a person random intercept \code{(1 | id)}, and no
#'   \code{disc} term. \code{method = "theta"} accepts any ordinal or
#'   Bernoulli model.
#' @param item_var An unquoted variable name identifying the item grouping
#'   variable in the model data. Default is \code{item}.
#' @param person_var An unquoted variable name identifying the person
#'   grouping variable in the model data. Default is \code{id}.
#' @param ndraws_use Optional positive integer. If specified, a random
#'   subset of posterior draws of this size is used. If \code{NULL} (the
#'   default), all draws are used.
#' @param method Either \code{"conditional"} (the default), with expected
#'   responses conditional on the total score, or \code{"theta"}, with
#'   expected responses given each draw's person locations, as in
#'   easyRaschBayes 0.3.0.
#' @param facet_var Optional unquoted variable name of a third facet in a
#'   many-facet Rasch model, for example \code{rater}. Each item x facet
#'   combination (cell) is then treated as an item, and the output gets a
#'   \code{pair_type} column. See the section on many-facet models.
#'
#' @return A \code{\link[tibble]{tibble}} in long format with one row
#'   per draw per item pair, containing:
#' \describe{
#'   \item{draw}{Integer draw index.}
#'   \item{item_pair}{Character label of the item pair
#'     (\code{"item1 : item2"}).}
#'   \item{item_1}{First item in the pair.}
#'   \item{item_2}{Second item in the pair.}
#'   \item{q3}{Observed Q3 residual correlation for this draw.}
#'   \item{q3_rep}{Replicated Q3 residual correlation for this draw.}
#' }
#'
#' This long-format output parallels the structure of
#' \code{\link{infit_statistic}} and can be passed directly to
#' \code{\link{q3_post}} for summary tables and plots.
#'
#' @section Many-facet models:
#' With \code{facet_var}, for a model such as
#' \code{rating ~ 1 + item + (1 | rater) + (1 | id)}, each item x facet
#' combination (cell) is treated as an item, and Q3 is computed for every
#' pair of cells. \code{item_1} and \code{item_2} are then cell labels
#' (\code{"item:facet"}), and a \code{pair_type} column says whether the
#' two cells share the facet element (for example \code{"same rater"}:
#' two items scored by one rater), the item (\code{"same item"}: one item
#' scored by two raters), or neither.
#'
#' Positive Q3 for \code{"same rater"} pairs is the residual dependence
#' expected from a halo effect, where a rater's overall impression of a
#' person carries across items. If the model includes a person x facet
#' term such as \code{(1 | rater:id)}, the conditional method treats its
#' effects as known in each draw, and the theta method includes them in
#' the expected values, so Q3 then shows the dependence left after the
#' halo term. A message says so. In simulations with a halo term in the
#' data and the model, about 3% to 4% of fitting pairs had \code{q3_ppp}
#' outside the two-sided .05 limits instead of 5%, so some dependence may
#' be missed.
#'
#' Pairs of cells that no person has in common have no Q3 and are left
#' out. Pairs that only a few persons share are kept. Their Q3 is then
#' close to -1 or 1, but in simulations with 2 to 30 shared persons per
#' pair they did not raise the familywise rate of \code{q3_p_adj} or lower
#' its power for the other pairs, so no minimum number of shared persons is
#' applied. The facet variable must be in the model formula.
#'
#' Positive same-rater Q3 is not specific to a halo. In simulations, a
#' rater with central tendency also showed it when the model had common
#' thresholds, and so did some raters who shared persons with a halo rater
#' or with an inconsistent rater, while the inconsistent rater did not.
#' Rater infit (\code{\link{infit_statistic}} with \code{by = "facet"})
#' helps to separate these cases: in the simulations an inconsistent rater
#' underfitted, a rater with central tendency overfitted, and a halo left
#' infit near 1. When several raters have positive same-rater Q3 and infit
#' near 1, the one with the largest difference from the replicated values is
#' the most likely halo rater. Central tendency and halo can both give infit
#' above or below 1, depending on how much the items differ in difficulty
#' (Myford & Wolfe, 2004). A halo in a single
#' rater was flagged in about half of the simulated datasets with 300
#' persons and four categories, and rarely with dichotomous ratings. See
#' \code{vignette("mfrm-rasch-analysis", package = "easyRaschBayes")}. The
#' studies with raters are reported in full at
#' \url{https://pgmj.github.io/rasch_book/chapters/bayes-mfrm-fit.html}.
#'
#' @details
#' \strong{Conditional method.} Under a Rasch-family model the total score
#' is sufficient for the person location, so the distribution of a
#' person's responses given the total does not depend on the location. For
#' each posterior draw \eqn{s}, the expected response
#' \eqn{E^{(s)}(X_{vi} \mid R_v)} given the total score \eqn{R_v} is
#' computed from the item parameters of that draw with elementary
#' symmetric functions. The observed residuals are
#' \eqn{X_{vi} - E^{(s)}(X_{vi} \mid R_v)}. Replicated responses are
#' drawn given each person's total score, and their residuals use the same
#' expected values. Persons with the minimum or maximum total score have
#' no residual variation and do not contribute.
#'
#' Given the total score, a person's residuals sum to 0, so the observed
#' Q3 values centre on about \eqn{-1/(k-1)} with \eqn{k} items, not on 0
#' (Christensen et al., 2017). The replicated Q3 values have the same
#' centre, so the comparison of observed and replicated Q3 is not affected,
#' and \code{q3_diff} in \code{\link{q3_post}} centres on 0.
#'
#' \strong{Theta method.} For each draw, the expected responses
#' \eqn{E^{(s)}_{vi}} are computed from the category probabilities of
#' \code{\link[brms]{posterior_epred}}, given the draw's person locations.
#' The observed residuals are \eqn{X_{vi} - E^{(s)}_{vi}}, and the
#' replicated residuals use responses from
#' \code{\link[brms]{posterior_predict}} for the same draw. Because the
#' person locations are posterior draws rather than point estimates, the
#' observed Q3 values centre on 0 under the model, as the replicated values
#' do.
#'
#' With both methods, Q3 for an item pair is the Pearson correlation of
#' the residuals across all persons who responded to both items.
#'
#' \strong{Calibration.} In simulations under a fitting Rasch model
#' (dichotomous and partial credit models, 300 and 1000 persons, 8 or 10
#' items), the conditional ppp from \code{\link{q3_post}} was close to
#' uniform: 4.2% to 4.9% of item pairs had \code{q3_ppp} above .95. The
#' theta method flagged fewer pairs than that nominal 5%, 1.9% to
#' 3.1%, because the person
#' locations are drawn given the observed responses. With many item pairs,
#' some pair will usually exceed .95 by chance. The adjusted
#' \code{q3_p_adj} in \code{\link{q3_post}} accounts for this. Under the
#' conditional method, the proportion of simulated datasets with any pair
#' flagged by it at .05 was 3.5% to 5.3% (two runs of 200 datasets per
#' condition, pooled).
#'
#' Replication uses random numbers, so call \code{set.seed()} first for
#' reproducible results.
#'
#' @references
#' Yen, W. M. (1984). Effects of local item dependence on the fit and
#' equating performance of the three-parameter logistic model.
#' \emph{Applied Psychological Measurement}, \emph{8}(2), 125--145.
#' \doi{10.1177/014662168400800201}
#'
#' Christensen, K. B., Makransky, G. & Horton, M. (2017). Critical
#' values for Yen's Q3: Identification of local dependence in the
#' Rasch model using residual correlations.
#' \emph{Applied Psychological Measurement}, \emph{41}(3), 178--194.
#' \doi{10.1177/0146621616677520}
#'
#' Myford, C. M. & Wolfe, E. W. (2004). Detecting and measuring rater
#' effects using many-facet Rasch measurement: Part II. \emph{Journal of
#' Applied Measurement}, \emph{5}(2), 189--227.
#'
#' Bürkner, P.-C. (2021). Bayesian Item Response Modeling in R with
#' brms and Stan. \emph{Journal of Statistical Software}, \emph{100},
#' 1--54. \doi{10.18637/jss.v100.i05}
#'
#' @seealso
#' \code{\link{q3_post}} for postprocessing summaries and plots,
#' \code{\link{infit_statistic}} for Bayesian infit/outfit,
#' \code{\link[brms]{posterior_epred}},
#' \code{\link[brms]{posterior_predict}}.
#'
#' @examples
#' \donttest{
#' library(brms)
#' library(dplyr)
#' library(tidyr)
#' library(tibble)
#'
#' # --- Partial Credit Model ---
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
#' # Q3 residual correlations
#' q3_draws <- q3_statistic(fit_pcm, ndraws_use = 500)
#'
#' # Postprocess
#' result <- q3_post(q3_draws)
#' result$summary
#' result$hdi
#' result$plot
#'
#' # --- Dichotomous Rasch Model ---
#'
#' # PHQ-9 items dichotomised (any symptom vs none), for illustration only
#' df_rm <- phq9[1:200, 1:9] %>%
#'   mutate(across(everything(), ~ as.integer(.x > 0))) %>%
#'   rownames_to_column("id") %>%
#'   pivot_longer(!id, names_to = "item", values_to = "response")
#'
#' fit_rm <- brm(
#'   response ~ 1 + (1 | item) + (1 | id),
#'   data   = df_rm,
#'   family = bernoulli(),
#'   chains = 4,
#'   cores  = 1, # use more cores if you have
#'   iter   = 500 # use at least 2000 
#' )
#'
#' q3_draws <- q3_statistic(fit_rm, ndraws_use = 500)
#'
#' # Postprocess
#' result <- q3_post(q3_draws)
#' result$summary
#' result$hdi
#' result$plot
#' }
#'
#' @importFrom brms posterior_epred posterior_predict ndraws
#' @importFrom rlang enquo as_name .data
#' @importFrom stats formula cor
#' @importFrom tibble tibble
#' @export
q3_statistic <- function(model, item_var = item, person_var = id,
                         ndraws_use = NULL,
                         method = c("conditional", "theta"),
                         facet_var = NULL) {
  if (!inherits(model, "brmsfit")) {
    stop("'model' must be a brmsfit object.", call. = FALSE)
  }
  
  item_name   <- rlang::as_name(rlang::enquo(item_var))
  person_name <- rlang::as_name(rlang::enquo(person_var))
  
  resp_var <- as.character(formula(model)$formula[[2]])
  if (length(resp_var) > 1) resp_var <- resp_var[2]
  
  if (!resp_var %in% names(model$data)) {
    stop("Response variable '", resp_var, "' not found in model data.",
         call. = FALSE)
  }
  if (!item_name %in% names(model$data)) {
    stop("Item variable '", item_name, "' not found in model data.",
         call. = FALSE)
  }
  if (!person_name %in% names(model$data)) {
    stop("Person variable '", person_name, "' not found in model data.",
         call. = FALSE)
  }

  method <- match.arg(method)
  facet_name <- .optional_name(rlang::enquo(facet_var))
  if (!is.null(facet_name)) {
    fs <- .facet_setup(model, person_name, item_name, facet_name,
                       "q3_statistic")
    .facet_halo_message(fs$facet, "q3_statistic", method = method)
    # Only cell pairs that some person shares are computed. Of those,
    # pairs with no Q3 in any draw are left out as well.
    q3_fun <- if (method == "conditional") .q3_conditional else .q3_theta
    out <- q3_fun(fs$model, resp_var, .cell_col, person_name, ndraws_use,
                  shared_only = TRUE)
    shared <- tapply(!is.na(out$q3), out$item_pair, any)
    out <- out[shared[out$item_pair], ]
    return(.q3_pair_types(out, fs$facet, item_name, facet_name))
  }

  .check_unique_person_item(model$data[[person_name]], model$data[[item_name]],
                            person_name, item_name, "q3_statistic")

  if (method == "conditional") {
    return(.q3_conditional(model, resp_var, item_name, person_name,
                           ndraws_use))
  }
  .q3_theta(model, resp_var, item_name, person_name, ndraws_use)
}

# Theta branch of q3_statistic(): residuals from posterior_epred() and
# posterior_predict(). With shared_only = TRUE only item pairs that at
# least one person answered both are computed (many-facet cells).
.q3_theta <- function(model, resp_var, item_name, person_name, ndraws_use,
                      shared_only = FALSE) {
  # --- Determine posterior draw subset (all draws if ndraws_use is NULL) ---
  draw_ids <- .select_draw_ids(model, ndraws_use)
  
  # --- Posterior predictions ---
  epred_array <- brms::posterior_epred(model, draw_ids = draw_ids)
  yrep_mat    <- brms::posterior_predict(model, draw_ids = draw_ids)
  
  n_draws <- dim(epred_array)[1]
  n_obs   <- dim(epred_array)[2]
  obs_response <- model$data[[resp_var]]
  
  # --- Expected values ---
  if (length(dim(epred_array)) == 3) {
    n_cat <- dim(epred_array)[3]
    cat_values <- seq_len(n_cat)
    dim_orig <- dim(epred_array)
    ep_2d <- matrix(epred_array, nrow = dim_orig[1] * dim_orig[2],
                    ncol = dim_orig[3])
    E_vec <- ep_2d %*% cat_values
    E_mat <- matrix(E_vec, nrow = n_draws, ncol = n_obs)
  } else {
    E_mat <- epred_array
  }
  
  # --- Residuals ---
  obs_mat   <- matrix(obs_response, nrow = n_draws, ncol = n_obs,
                      byrow = TRUE)
  resid_obs <- obs_mat - E_mat
  resid_rep <- yrep_mat - E_mat
  
  # --- Person x item mapping ---
  items   <- model$data[[item_name]]
  persons <- model$data[[person_name]]
  unique_items   <- sort(unique(items))
  unique_persons <- sort(unique(persons))
  k <- length(unique_items)
  n_persons <- length(unique_persons)
  
  person_idx <- match(persons, unique_persons)
  item_idx   <- match(items, unique_items)
  lin_idx <- person_idx + (item_idx - 1L) * n_persons
  
  # --- Item pair indices (upper triangle) ---
  pair_grid <- expand.grid(j = seq_len(k), i = seq_len(k))
  pair_grid <- pair_grid[pair_grid$i < pair_grid$j, ]
  pair_grid <- pair_grid[order(pair_grid$i, pair_grid$j), ]
  if (shared_only) {
    pair_grid <- pair_grid[.q3_shared_pairs(person_idx, item_idx,
                                            n_persons, k), ]
  }
  n_pairs <- nrow(pair_grid)
  
  pair_labels <- paste0(unique_items[pair_grid$i], " : ",
                        unique_items[pair_grid$j])
  
  # --- Q3 per draw ---
  pair_idx <- cbind(pair_grid$i, pair_grid$j)
  q3_obs_draws <- matrix(NA_real_, nrow = n_draws, ncol = n_pairs)
  q3_rep_draws <- matrix(NA_real_, nrow = n_draws, ncol = n_pairs)
  
  for (s in seq_len(n_draws)) {
    resid_obs_wide <- matrix(NA_real_, nrow = n_persons, ncol = k)
    resid_rep_wide <- matrix(NA_real_, nrow = n_persons, ncol = k)
    resid_obs_wide[lin_idx] <- resid_obs[s, ]
    resid_rep_wide[lin_idx] <- resid_rep[s, ]
    
    cor_obs <- stats::cor(resid_obs_wide, use = "pairwise.complete.obs")
    cor_rep <- stats::cor(resid_rep_wide, use = "pairwise.complete.obs")
    
    q3_obs_draws[s, ] <- cor_obs[pair_idx]
    q3_rep_draws[s, ] <- cor_rep[pair_idx]
  }
  
  # --- Build long-format output (pairs in order, draws within pair) ---
  tibble::tibble(
    draw      = rep(seq_len(n_draws), times = n_pairs),
    item_pair = rep(pair_labels, each = n_draws),
    item_1    = rep(unique_items[pair_grid$i], each = n_draws),
    item_2    = rep(unique_items[pair_grid$j], each = n_draws),
    q3        = as.vector(q3_obs_draws),
    q3_rep    = as.vector(q3_rep_draws)
  )
}
