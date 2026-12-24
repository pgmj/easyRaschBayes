# plot_sumscore(): observed sum scores against those predicted for new persons.
# Plan and prototype results: dev/sumscore-ppc-plan.md.

#' Sum Score Predictive Check
#'
#' Compares the observed distribution of sum scores with the distribution
#' the model predicts for new persons, drawn from the estimated person
#' distribution. Item fit statistics are conditional on the person or on the
#' total score, so they say little about whether the normal distribution of
#' person locations fits. This plot does, and it can be used to compare a
#' partial credit model with a hurdle partial credit model.
#'
#' @param model A fitted \code{\link[brms]{brmsfit}} object with
#'   \code{family = acat} (partial credit or rating scale model),
#'   \code{family = bernoulli()} (dichotomous Rasch model) or the
#'   \code{\link{hurdle_acat}} custom family (hurdle partial credit model).
#'   The model type is read from the fit.
#' @param item_var An unquoted variable name identifying the item
#'   grouping variable in the model data. Default is \code{item}.
#' @param person_var An unquoted variable name identifying the person
#'   grouping variable in the model data. Default is \code{id}.
#' @param score \code{"sum"} (the default) uses the sum score, with the
#'   lowest category of each item scored 0. \code{"count"} uses the number
#'   of items answered above the lowest category. In a hurdle partial credit
#'   model the count depends on the hurdle part only. For dichotomous items
#'   the two are the same.
#' @param prob Width of the pointwise intervals. Default is 0.95.
#' @param ndraws_use Optional positive integer. Number of posterior draws to
#'   use. If \code{NULL} (the default), up to 1000 draws are used.
#' @param output \code{"ggplot"} (the default) returns the plot.
#'   \code{"data"} returns the plotted data.
#'
#' @return With \code{output = "ggplot"}, a \code{\link[ggplot2]{ggplot}}
#'   object. With \code{output = "data"}, a tibble with one row per possible
#'   score:
#'   \describe{
#'     \item{score}{The score.}
#'     \item{observed}{Number of persons with the score.}
#'     \item{predicted}{Posterior predictive median of that number.}
#'     \item{lower, upper}{Limits of the \code{prob} interval.}
#'     \item{outside}{\code{TRUE} when \code{observed} is outside the
#'       interval.}
#'   }
#'
#' @details
#' For each posterior draw, new persons are drawn from the person
#' distribution estimated in that draw, as many as in the data. They respond
#' to the same items, and the number of persons at each score is counted.
#' When the model has several person effects, as in the hurdle partial credit
#' model, they are drawn jointly with their estimated correlation. Predictions
#' for the persons in the data are not used, since their locations are
#' estimated from the same responses, which weakens the check.
#'
#' The plot is a discrete rootogram (Säilynoja et al., 2025; Kleiber &
#' Zeileis, 2016). The vertical axis has a square root scale, so that small
#' counts can be read, and shows the actual counts.
#'
#' \strong{Reading the plot.} The item thresholds and the standard deviation
#' of the person distribution are estimated from the same responses, so the
#' mean and spread of the scores will usually agree with the model. Look at
#' the shape: too many persons with the lowest or highest score, skewness, or
#' two groups. The intervals are pointwise, so a few scores can be outside
#' them under a correct model. Look for neighbouring scores that depart in
#' the same direction.
#'
#' A departure does not show that the person distribution is the cause. Local
#' dependence and items that discriminate differently also change the
#' distribution of sum scores, so check item fit and local dependence first.
#'
#' \strong{Missing responses.} Sum scores can only be compared between
#' persons who answered the same items. Persons who did not answer all items
#' are left out, with a message. Designs in which a person has several
#' responses to the same item, such as ratings by several raters, are not
#' supported.
#'
#' The predictions rely on random numbers. Use \code{\link{set.seed}} for
#' reproducible results.
#'
#' @references
#' Kleiber, C., & Zeileis, A. (2016). Visualizing count data regressions
#' using rootograms. \emph{The American Statistician, 70}(3), 296-303.
#' \doi{10.1080/00031305.2016.1173590}
#'
#' Säilynoja, T., Johnson, A. R., Martin, O. A., & Vehtari, A. (2025).
#' Recommendations for visual predictive checks in Bayesian workflow.
#' \emph{arXiv}. \doi{10.48550/arXiv.2503.01509}
#'
#' @seealso \code{\link{plot_calibration}}, \code{\link{plot_targeting}},
#'   \code{\link{hurdle_acat}}.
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
#' plot_sumscore(fit_pcm)
#'
#' # Number of symptoms reported at all
#' plot_sumscore(fit_pcm, score = "count")
#' }
#'
#' @export
plot_sumscore <- function(model,
                          item_var   = item,
                          person_var = id,
                          score      = c("sum", "count"),
                          prob       = 0.95,
                          ndraws_use = NULL,
                          output     = c("ggplot", "data")) {
  score  <- match.arg(score)
  output <- match.arg(output)
  item_name   <- rlang::as_name(rlang::enquo(item_var))
  person_name <- rlang::as_name(rlang::enquo(person_var))
  if (!inherits(model, "brmsfit")) {
    stop("'model' must be a brmsfit object.", call. = FALSE)
  }
  if (!is.numeric(prob) || length(prob) != 1L || is.na(prob) ||
      prob <= 0 || prob >= 1) {
    stop("'prob' must be a single number between 0 and 1.", call. = FALSE)
  }
  if (!is.null(ndraws_use) &&
      (!is.numeric(ndraws_use) || length(ndraws_use) != 1L ||
       is.na(ndraws_use) || ndraws_use < 1)) {
    stop("'ndraws_use' must be a positive integer.", call. = FALSE)
  }

  # brms versions differ in how they report a custom family
  family <- stats::family(model)$family
  is_hurdle <- family %in% c("hurdle_acat", "custom")
  if (!is_hurdle && !family %in% c("bernoulli", "acat")) {
    stop("plot_sumscore() supports family = acat, bernoulli() and ",
         "hurdle_acat(), not '", family, "'.", call. = FALSE)
  }
  model_data <- model$data
  for (v in c(item_name, person_name)) {
    if (!v %in% names(model_data)) {
      stop("Variable '", v, "' not found in the model data.", call. = FALSE)
    }
  }
  if (!person_name %in% names(brms::ngrps(model))) {
    stop("The model has no random effect for '", person_name, "', so new ",
         "persons cannot be drawn.", call. = FALSE)
  }

  item_levels <- as.character(.item_levels(model, item_name))
  item <- as.character(model_data[[item_name]])
  id   <- as.character(model_data[[person_name]])
  keep <- .sumscore_complete(id, item, length(item_levels), person_name)

  # Highest score of each item: number of thresholds, plus the hurdle
  tau <- .item_tau_draws(brms::as_draws_df(model), item_levels, item_name,
                         family != "bernoulli", other_vars = names(model_data))
  item_max <- vapply(tau, ncol, integer(1)) + as.integer(is_hurdle)
  max_score <- if (score == "sum") sum(item_max) else length(item_levels)

  resp_var <- as.character(stats::formula(model)$formula[[2]])
  if (length(resp_var) > 1) resp_var <- resp_var[2]
  y <- .sumscore_response(model_data[[resp_var]],
                          if (is_hurdle) "hurdle_acat" else family)

  # New levels of the person variable, so that persons are drawn from the
  # person distribution. The brms default for new levels resamples the
  # estimated persons instead.
  newdata <- model_data
  newdata[[person_name]] <- paste0("new_person_", id)
  newdata <- newdata[keep, , drop = FALSE]
  n_draws <- min(brms::ndraws(model),
                 if (is.null(ndraws_use)) 1000L else as.integer(ndraws_use))
  yrep <- brms::posterior_predict(
    model, newdata = newdata, ndraws = n_draws, allow_new_levels = TRUE,
    sample_new_levels = "gaussian"
  )
  if (family == "acat") yrep <- yrep - 1L

  d <- .sumscore_table(
    y    = .sumscore_persons(matrix(y[keep], nrow = 1L), id[keep], score)[1L, ],
    yrep = .sumscore_persons(yrep, id[keep], score),
    max_score = max_score, prob = prob
  )
  if (output == "data") return(d)
  .sumscore_plot(d, score, prob)
}

# TRUE for rows of persons with one response to every item. Says how many
# persons are left out, and stops when a person has repeated items.
#' @keywords internal
#' @noRd
.sumscore_complete <- function(id, item, n_items, person_name) {
  if (anyDuplicated(paste(id, item, sep = "\r"))) {
    stop("plot_sumscore() needs one response per person and item. Some levels ",
         "of '", person_name, "' have several responses to the same item, as ",
         "in a design with raters or time points.", call. = FALSE)
  }
  n_answered <- table(id)
  complete <- names(n_answered)[n_answered == n_items]
  n_out <- length(n_answered) - length(complete)
  if (length(complete) == 0L) {
    stop("No person answered all ", n_items, " items.", call. = FALSE)
  }
  if (n_out > 0L) {
    message(n_out, " of ", length(n_answered), " persons did not answer all ",
            "items and are left out of the sum score plot.")
  }
  id %in% complete
}

# Responses scored from 0, coded as brms codes them for each family.
#' @keywords internal
#' @noRd
.sumscore_response <- function(y, family) {
  if (family == "hurdle_acat") return(as.integer(.hpcm_response_scores(y)))
  if (family == "acat") return(as.integer(y) - 1L)
  # bernoulli: 0/1, logical, or two values with the second as 1
  if (is.logical(y) || (is.numeric(y) && all(y %in% c(0, 1)))) {
    return(as.integer(y))
  }
  as.integer(factor(y)) - 1L
}

# Draws x responses to draws x persons.
#' @keywords internal
#' @noRd
.sumscore_persons <- function(y, id, score) {
  if (score == "count") y <- 1L * (y > 0)
  t(rowsum(t(y), id, reorder = FALSE))
}

# Persons per score, observed and predicted.
#' @keywords internal
#' @noRd
.sumscore_table <- function(y, yrep, max_score, prob) {
  count <- function(x) tabulate(x + 1L, nbins = max_score + 1L)
  rep_n <- apply(yrep, 1L, count)
  a <- (1 - prob) / 2
  q <- apply(rep_n, 1L, stats::quantile, probs = c(a, 0.5, 1 - a),
             names = FALSE)
  obs <- count(y)
  tibble::tibble(score = 0:max_score, observed = obs, predicted = q[2L, ],
                 lower = q[1L, ], upper = q[3L, ],
                 outside = obs < q[1L, ] | obs > q[3L, ])
}

#' @keywords internal
#' @noRd
.sumscore_plot <- function(d, score, prob) {
  lv <- c("Inside the interval", "Outside the interval")
  d$where <- factor(ifelse(d$outside, lv[2L], lv[1L]), levels = lv)
  brk <- c(0, 1, 5, 10, 25, 50, 100, 150, 200, 300, 400, 600, 800, 1000,
           1500, 2000, 3000, 5000, 10000, 20000, 50000)
  top <- max(d$upper, d$observed)
  max_score <- max(d$score)
  x_breaks <- if (max_score <= 12) 0:max_score else
    unique(round(pretty(c(0, max_score), 8)))
  caption <- paste0(
    "Blue: median and ", prob * 100, "% pointwise interval of the number of ",
    "persons predicted at each score, for new persons drawn from the ",
    "estimated person distribution. Under a correct model some observed ",
    "counts can fall outside, so read the pattern. n = ", sum(d$observed),
    " persons."
  )
  ggplot2::ggplot(d, ggplot2::aes(x = .data$score)) +
    ggplot2::geom_linerange(ggplot2::aes(ymin = .data$lower,
                                         ymax = .data$upper),
                            colour = "#9ecae1", linewidth = 2.2) +
    ggplot2::geom_point(ggplot2::aes(y = .data$predicted),
                        colour = "#2171b5", shape = 95, size = 6) +
    ggplot2::geom_point(ggplot2::aes(y = .data$observed,
                                     colour = .data$where,
                                     shape = .data$where),
                        size = 2, show.legend = TRUE) +
    ggplot2::scale_x_continuous(breaks = x_breaks) +
    ggplot2::scale_y_sqrt(breaks = brk[brk <= top]) +
    ggplot2::scale_colour_manual("Observed", values = c("grey15", "#B2182B"),
                                 drop = FALSE) +
    ggplot2::scale_shape_manual("Observed", values = c(16, 17),
                                drop = FALSE) +
    ggplot2::labs(
      x = if (score == "sum") "Sum score" else
        "Number of items above the lowest category",
      y = "Persons (square root scale)",
      caption = .erb_caption(caption)
    ) +
    ggplot2::theme_bw() +
    .erb_caption_theme() +
    ggplot2::theme(legend.position = "bottom")
}
