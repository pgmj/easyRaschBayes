# plot_information(): test information, SEM or conditional reliability across
# the latent scale, with credible bands. Design: dev/information-curve-design.md.

#' Test Information Curve with Credible Band
#'
#' Shows how precisely the items measure at each point of the latent scale:
#' the test information, the standard error of measurement (SEM), or the
#' conditional reliability. The curve is calculated in each posterior draw,
#' so the band shows the uncertainty in the item parameters.
#'
#' @param model A fitted \code{\link[brms]{brmsfit}} object with
#'   \code{family = acat} (partial credit or rating scale model) or
#'   \code{family = bernoulli()} (dichotomous Rasch model), with the logit
#'   link. Models with a discrimination parameter (\code{disc}) are not
#'   supported.
#' @param item_var An unquoted variable name identifying the item
#'   grouping variable in the model data. Default is \code{item}.
#' @param person_var An unquoted variable name identifying the person
#'   grouping variable in the model data. Default is \code{id}.
#' @param statistic What the vertical axis shows: \code{"information"} (the
#'   default), \code{"sem"} (standard error of measurement, in logits) or
#'   \code{"reliability"} (conditional reliability, see Details).
#' @param items Optional character vector of item names. The curve is then
#'   based on these items only, on the same scale as for all items. Use it
#'   to compare a short form with the full scale. Default is all items.
#' @param center Logical. If \code{TRUE} (the default), the scale is shifted
#'   so that the mean of all item thresholds is zero, as in
#'   \code{\link{plot_targeting}} and \code{\link{item_parameters}}.
#' @param prob Width of the pointwise credible band. Default is 0.95.
#' @param xlim Numeric vector of length 2, the range of the latent scale.
#'   If \code{NULL} (the default), -4 to 4, extended to whole logits when
#'   persons are located outside it.
#' @param show_persons Logical. If \code{TRUE} (the default), the
#'   distribution of person locations (EAP) is drawn in grey at the bottom.
#'   It is left out when practically no persons are located within
#'   \code{xlim}.
#' @param ndraws_use Optional positive integer. Number of posterior draws to
#'   use. If \code{NULL} (the default), all draws are used.
#' @param output \code{"ggplot"} (the default) returns the plot.
#'   \code{"data"} returns the curve.
#'
#' @return With \code{output = "ggplot"}, a \code{\link[ggplot2]{ggplot}}
#'   object. With \code{output = "data"}, a tibble with one row per point on
#'   the latent scale (161 points):
#'   \describe{
#'     \item{theta}{Location on the latent scale, in logits.}
#'     \item{estimate}{Posterior median of the chosen \code{statistic}.}
#'     \item{lower, upper}{Limits of the \code{prob} credible interval.}
#'   }
#'
#' @details
#' \strong{Information and SEM.} The information of an item at location
#' \eqn{\theta} is the variance of the item score at that location, and the
#' test information \eqn{I(\theta)} is the sum over items. The standard error
#' of measurement is \eqn{SEM(\theta) = 1 / \sqrt{I(\theta)}}.
#'
#' \strong{Short scales.} The SEM is an approximation that improves with the
#' number of items. With few items, and for persons far from the item
#' thresholds, it can be clearly wrong, usually too high for persons far
#' from the thresholds. Bayesian estimation does not change this: the
#' formula is the same in every posterior draw, and the band shows the
#' uncertainty of the item parameters, not the error of the approximation.
#' The SEM is also not the posterior SD of a person's location (the
#' \code{eap_se} from \code{\link{person_parameters}}). That SD also uses the
#' person distribution, and is usually smaller, most clearly with few items.
#'
#' \strong{Conditional reliability} is
#' \deqn{\rho(\theta) = \frac{\sigma^2}{\sigma^2 + SEM(\theta)^2}}
#' where \eqn{\sigma} is the standard deviation of the person distribution in
#' the same posterior draw. It is always between 0 and 1. Another common
#' formula, \eqn{1 - SEM^2 / \sigma^2}, is negative when the SEM is larger
#' than \eqn{\sigma}, which happens with few items or a homogeneous sample.
#' Milanzi et al. (2015) found negative reliability with the version of it
#' that uses the mean of \eqn{SEM^2} over persons. Both formulas are about
#' locations on the logit scale, not about sum scores. Information and SEM
#' depend on the items only. The reliability also depends on how much the
#' persons in the sample differ. For one reliability value for the sample,
#' see \code{\link{RMUreliability}}.
#'
#' \strong{The band} is pointwise. It shows how uncertain the curve is,
#' given the model. It is not the uncertainty of a person's location, which
#' is what the SEM describes. A narrow band can therefore go together with
#' low precision. The mean of the person distribution is fixed in the model,
#' so the band includes the uncertainty about where the items are located
#' relative to the persons. This part is smaller in larger samples. The median and equal-tailed intervals are used, so that the
#' results for information and SEM agree with each other.
#'
#' \strong{All items answered.} The curve applies to a person who answers all
#' items (or all of \code{items}). Persons with missing responses are
#' measured with less precision. Designs in which a person has several
#' responses to the same item, such as ratings by several raters, are not
#' supported. In a model with DIF terms, the curve applies to persons for
#' whom these terms are zero.
#'
#' \strong{Local dependence} makes the information too high, since dependent
#' items are counted as if each gave separate information. Check
#' \code{\link{q3_statistic}} first.
#'
#' @references
#' Milanzi, E., Molenberghs, G., Alonso, A., Verbeke, G., & De Boeck, P.
#' (2015). Reliability measures in item response theory: Manifest versus
#' latent correlation functions. \emph{British Journal of Mathematical and
#' Statistical Psychology, 68}(1), 43-64. \doi{10.1111/bmsp.12033}
#'
#' @seealso \code{\link{plot_targeting}}, \code{\link{RMUreliability}},
#'   \code{\link{item_parameters}}, \code{\link{person_parameters}}.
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
#' plot_information(fit_pcm)
#'
#' # Standard error of measurement, in logits
#' plot_information(fit_pcm, statistic = "sem")
#'
#' # The first two items only
#' plot_information(fit_pcm, items = c("q1", "q2"))
#' }
#'
#' @export
plot_information <- function(model,
                             item_var     = item,
                             person_var   = id,
                             statistic    = c("information", "sem",
                                              "reliability"),
                             items        = NULL,
                             center       = TRUE,
                             prob         = 0.95,
                             xlim         = NULL,
                             show_persons = TRUE,
                             ndraws_use   = NULL,
                             output       = c("ggplot", "data")) {
  statistic <- match.arg(statistic)
  output    <- match.arg(output)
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
  if (!is.null(xlim) &&
      (!is.numeric(xlim) || length(xlim) != 2L || !all(is.finite(xlim)) ||
       xlim[1] >= xlim[2])) {
    stop("'xlim' must be two increasing numbers.", call. = FALSE)
  }

  # brms versions differ in how they report a custom family
  family <- stats::family(model)$family
  if (family %in% c("hurdle_acat", "custom")) {
    stop("plot_information() does not support the hurdle partial credit ",
         "model, which has two latent variables.", call. = FALSE)
  }
  non_rasch <- .non_rasch_reason(model)
  if (!is.null(non_rasch) || !family %in% c("acat", "bernoulli")) {
    stop("plot_information() requires bernoulli() or acat() with the logit ",
         "link and equal discrimination. The model uses ",
         if (is.null(non_rasch)) paste("the", family, "family") else non_rasch,
         ".", call. = FALSE)
  }
  for (v in c(item_name, person_name)) {
    if (!v %in% names(model$data)) {
      stop("Variable '", v, "' not found in the model data.", call. = FALSE)
    }
  }
  .check_unique_person_item(model$data[[person_name]],
                            model$data[[item_name]],
                            person_name, item_name, "plot_information")

  draws <- as.data.frame(brms::as_draws_df(model))
  tau <- .model_tau_draws(model, item_name, draws = draws)
  # The same constant for every draw, as in plot_targeting(). Based on all
  # items, so that a subset stays on the scale of the full set.
  shift <- if (center) mean(unlist(lapply(tau, colMeans))) else 0
  tau <- lapply(tau, function(m) m - shift)
  n_items <- length(tau)
  if (!is.null(items)) {
    items <- unique(as.character(items))
    unknown <- setdiff(items, names(tau))
    if (length(items) == 0L || length(unknown)) {
      stop("'items' must be item names in the model data. Not found: ",
           paste(unknown, collapse = ", "), ".", call. = FALSE)
    }
    tau <- tau[items]
  }

  sigma <- NULL
  if (statistic == "reliability") {
    sigma <- draws[[paste0("sd_", person_name, "__Intercept")]]
    if (is.null(sigma)) {
      stop("The model has no standard deviation for '", person_name,
           "', which the reliability needs.", call. = FALSE)
    }
  }
  if (!is.null(ndraws_use) && ndraws_use < nrow(draws)) {
    # Evenly spaced over the draws, so that no random numbers are used
    keep <- unique(round(seq(1, nrow(draws), length.out = ndraws_use)))
    tau <- lapply(tau, function(m) m[keep, , drop = FALSE])
    sigma <- sigma[keep]
  }

  persons <- NULL
  if (show_persons || is.null(xlim)) {
    re <- brms::ranef(model)[[person_name]]
    if (!is.null(re)) persons <- re[, "Estimate", "Intercept"] - shift
  }
  if (is.null(xlim)) {
    xlim <- c(min(-4, floor(min(persons, 0))), max(4, ceiling(max(persons, 0))))
  }

  theta <- seq(xlim[1], xlim[2], length.out = 161L)
  d <- .information_curve(tau, theta, statistic, prob, sigma)
  if (output == "data") return(d)
  .information_plot(d, statistic, prob, center,
                    persons = if (show_persons) persons,
                    n_used = length(tau), n_items = n_items)
}

# Item information per draw: the variance of the item score at theta.
# tau: draws x thresholds. Returns one value per draw.
#' @keywords internal
#' @noRd
.item_info_draws <- function(tau, theta) {
  # Log numerators of the categories: 0, theta - tau1, 2 theta - tau1 - tau2 ...
  eta <- matrix(0, nrow(tau), ncol(tau) + 1L)
  for (k in seq_len(ncol(tau))) eta[, k + 1L] <- eta[, k] + theta - tau[, k]
  p <- exp(eta - do.call(pmax, as.data.frame(eta)))
  p <- p / rowSums(p)
  score <- seq_len(ncol(p)) - 1
  # Squared deviations, since E(X^2) - E(X)^2 loses all precision far from
  # the thresholds
  dev <- outer(-drop(p %*% score), score, "+")
  rowSums(p * dev^2)
}

# Median and equal-tailed interval of the statistic at each theta.
#' @keywords internal
#' @noRd
.information_curve <- function(tau, theta, statistic, prob, sigma = NULL) {
  a <- (1 - prob) / 2
  q <- vapply(theta, function(th) {
    info <- Reduce(`+`, lapply(tau, .item_info_draws, theta = th))
    x <- switch(statistic,
                information = info,
                sem         = 1 / sqrt(info),
                reliability = sigma^2 * info / (sigma^2 * info + 1))
    stats::quantile(x, c(a, 0.5, 1 - a), names = FALSE)
  }, numeric(3))
  tibble::tibble(theta = theta, estimate = q[2L, ], lower = q[1L, ],
                 upper = q[3L, ])
}

# Whole logits, or finer steps in a range with fewer than two of them.
#' @keywords internal
#' @noRd
.logit_breaks <- function(l) {
  whole <- c(ceiling(l[1L]), floor(l[2L]))
  if (whole[2L] > whole[1L]) seq(whole[1L], whole[2L], by = 1) else pretty(l)
}

#' @keywords internal
#' @noRd
.information_plot <- function(d, statistic, prob, center, persons, n_used,
                              n_items) {
  top <- if (statistic == "reliability") 1 else max(d$upper)
  has_persons <- length(persons) > 1L && stats::sd(persons) > 0
  if (has_persons) {
    dens <- stats::density(persons, from = min(d$theta), to = max(d$theta))
    # Relative to the peak of the whole distribution, which can be outside
    # the plotted range
    dens_y <- dens$y / max(dens$y, stats::density(persons)$y)
    has_persons <- max(dens_y) > 0.005
  }
  caption <- paste0(
    "Line and band: posterior median and ", prob * 100, "% pointwise ",
    "credible interval, for a person who answers ",
    if (n_used < n_items) paste0(n_used, " of the ", n_items, " items.") else
      paste0("all ", n_items, " items."),
    if (has_persons) paste0(" Grey: distribution of the locations of ",
                            length(persons), " persons (EAP). The height of the ",
                            "grey area has no scale.")
  )
  p <- ggplot2::ggplot(d, ggplot2::aes(x = .data$theta))
  if (has_persons) {
    # Below the curve: the SEM is lowest where most persons usually are
    height <- top / 4
    if (statistic == "sem") height <- min(height, 0.7 * min(d$lower))
    p <- p + ggplot2::geom_area(
      data = data.frame(theta = dens$x, y = dens_y * height),
      ggplot2::aes(y = .data$y), fill = "grey80"
    )
  }
  p +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$lower, ymax = .data$upper),
                         fill = "#9ecae1", alpha = 0.7) +
    ggplot2::geom_line(ggplot2::aes(y = .data$estimate), colour = "#2171b5",
                       linewidth = 0.9) +
    ggplot2::scale_x_continuous(
      breaks = .logit_breaks,
      minor_breaks = NULL
    ) +
    ggplot2::coord_cartesian(ylim = c(0, top)) +
    ggplot2::labs(
      x = if (center) "Centred location (logit scale)" else
        "Location (logit scale)",
      y = switch(statistic,
                 information = "Test information",
                 sem         = "Standard error of measurement (logits)",
                 reliability = "Conditional reliability"),
      caption = .erb_caption(caption)
    ) +
    ggplot2::theme_bw() +
    .erb_caption_theme()
}
