# Item residuals smoothed over a continuous person covariate. Background and
# choices: dev/covariate-residuals-plan.md, dev/dif-continuous-design.md.

#' Item Residuals Along a Continuous Covariate
#'
#' Plots the observed minus the expected item score, smoothed over a numeric
#' person variable such as age, with one panel per item. A curve that departs
#' from 0 shows where along the variable persons score higher or lower on the
#' item than the model expects. Use it to look for differential item
#' functioning (DIF) without cutting the variable into groups, and to check
#' whether the linear DIF model of \code{\link{dif_statistic}} with
#' \code{covariate_var} is enough.
#'
#' @param model A fitted \code{\link[brms]{brmsfit}} object with
#'   \code{family = acat}, \code{bernoulli()} or \code{\link{hurdle_acat}}:
#'   the model without DIF, or the \code{dif_model} of a
#'   \code{\link{dif_statistic}} result.
#' @param covariate_var An unquoted name of a numeric person variable, for
#'   example \code{age}.
#' @param data An optional data frame with the person variable and
#'   \code{covariate_var}, in long format or with one row per person. Needed
#'   when the covariate is not in the model, since brms then drops it from
#'   the model data. Persons are matched by \code{person_var}.
#' @param item_var An unquoted variable name identifying the item
#'   grouping variable in the model data. Default is \code{item}.
#' @param person_var An unquoted variable name identifying the person
#'   grouping variable in the model data. Default is \code{id}.
#' @param items An optional character vector of item names to include. If
#'   \code{NULL} (the default), all items are included.
#' @param span Numeric in \eqn{(0, 1]}. Share of the item's responses, those
#'   nearest in the covariate, that each point of the curve is based on.
#'   Smaller values show more local detail and more noise. Default is 0.6.
#' @param loo Logical. If \code{TRUE} (the default), the expected scores are
#'   leave-one-out (LOO) predictions, computed with the \pkg{loo} package. If
#'   \code{FALSE}, they are in-sample, and each response is then used in its
#'   own prediction.
#' @param prob Numeric in \eqn{(0, 1)}. Share of the simulated curves of an
#'   item that lie entirely within its band. Default is 0.95.
#' @param B Integer. Number of replicated datasets for the band. Default is
#'   1000.
#' @param ndraws_use Optional positive integer, the number of posterior
#'   draws used. If \code{NULL} (the default), up to 1000 are used.
#' @param ncol Integer. Number of columns of panels.
#' @param output \code{"ggplot"} (the default) returns the plot.
#'   \code{"data"} returns the plotted data.
#'
#' @return With \code{output = "ggplot"}, a \code{\link[ggplot2]{ggplot}}
#'   object. With \code{output = "data"}, a tibble with 40 rows per item: the
#'   item and the covariate value (named after \code{item_var} and
#'   \code{covariate_var}), \code{residual} (the smoothed observed minus
#'   expected score), \code{lower}, \code{upper} (the band) and
#'   \code{outside} (whether the residual is outside the band). These four
#'   are \code{NA} at covariate values outside the range of the item's
#'   responses.
#'
#' @details
#' The residuals are in score points and are smoothed with a local linear
#' regression (tricube weights). The curve runs from the 2nd to the 98th
#' percentile of the covariate over persons. For an item answered only in
#' part of that range, it stops at the lowest and highest covariate value
#' among the item's responses.
#'
#' The band shows where the curves fall for responses simulated from the
#' model's predictions. The model has been fitted to the observed responses,
#' so each item's residuals are already close to 0 on average, and with the
#' linear DIF model for the same covariate they also have almost no linear
#' trend. The simulated curves are corrected for this: what the model would
#' have fitted to the simulated responses, the item's location and, for
#' that DIF model, its linear change with the covariate, is removed from
#' them.
#'
#' The band is simultaneous over the covariate: with \code{prob = 0.95}, 95%
#' of an item's simulated curves lie within it at all covariate values. It
#' covers one item at a time, so with several items the chance that some
#' curve leaves its band without DIF is higher than 5%. Read the shape and
#' size of a departure as well.
#'
#' In a simulation with 400 persons, 8 items with 4 categories and no DIF, the
#' linear DIF model gave a curve outside the band for about 5% of the items,
#' and for at least one item in about one dataset of three. When one item had
#' DIF that rose and then fell along the covariate, by 0.8 logits, its curve
#' left the band in 82% of the datasets. About 7% of the items without DIF
#' then did so, and also when there was no DIF but the latent mean was not
#' linear in the covariate. The simulation study is reported at
#' \url{https://pgmj.github.io/rasch_book/chapters/bayes-dif.html}.
#'
#' A difference in the latent variable along the covariate is not DIF. The
#' expected scores follow each person's responses to the other items, so
#' such a difference has little effect on the curves. DIF in one item can
#' affect the curves of the others, and DIF in the same direction in most
#' items cannot be told apart from a latent difference.
#'
#' With the \code{dif_model} of \code{\link{dif_statistic}}, the curves
#' should be close to 0. A remaining bend in an item's curve means that its
#' DIF is not linear in the covariate, so the DIF estimate, the difference
#' between two values, does not describe it well.
#'
#' For the hurdle partial credit model, the score combines the two
#' submodels. If persons have several responses to the same item (raters or
#' time points), all are used, and the covariate must have one value per
#' person.
#'
#' The band relies on random numbers. Use \code{\link{set.seed}} for
#' reproducible results.
#'
#' @seealso \code{\link{dif_statistic}}, \code{\link{plot_calibration}}
#'
#' @examples
#' \donttest{
#' library(brms)
#' library(dplyr)
#' library(tidyr)
#' library(tibble)
#'
#' df_age <- na.omit(phq9[, c(paste0("q", 1:9), "age")])[1:200, ] %>%
#'   mutate(across(q1:q9, ~ .x + 1)) %>%
#'   rownames_to_column("id") %>%
#'   pivot_longer(!c(id, age), names_to = "item", values_to = "response")
#'
#' fit_pcm <- brm(
#'   response | thres(gr = item) ~ 1 + (1 | id),
#'   data   = df_age,
#'   family = acat,
#'   chains = 4,
#'   cores  = 1, # use more cores if you have
#'   iter   = 500 # use at least 2000
#' )
#'
#' set.seed(1)
#' plot_residual_covariate(fit_pcm, age, data = df_age)
#'
#' # The same plot for the model with linear DIF by age
#' dif_age <- dif_statistic(fit_pcm, covariate_var = age, data = df_age)
#' plot_residual_covariate(dif_age$dif_model, age, data = df_age)
#' }
#'
#' @export
plot_residual_covariate <- function(model,
                                    covariate_var,
                                    data       = NULL,
                                    item_var   = item,
                                    person_var = id,
                                    items      = NULL,
                                    span       = 0.6,
                                    loo        = TRUE,
                                    prob       = 0.95,
                                    B          = 1000,
                                    ndraws_use = NULL,
                                    ncol       = NULL,
                                    output     = c("ggplot", "data")) {
  output <- match.arg(output)
  if (!inherits(model, "brmsfit")) {
    stop("'model' must be a brmsfit object.", call. = FALSE)
  }
  if (missing(covariate_var)) {
    stop("'covariate_var' is needed.", call. = FALSE)
  }
  cov_name    <- rlang::as_name(rlang::enquo(covariate_var))
  item_name   <- rlang::as_name(rlang::enquo(item_var))
  person_name <- rlang::as_name(rlang::enquo(person_var))
  one_num <- function(x) is.numeric(x) && length(x) == 1L && !is.na(x)
  if (!one_num(prob) || prob <= 0 || prob >= 1) {
    stop("'prob' must be a single number between 0 and 1.", call. = FALSE)
  }
  if (!one_num(span) || span <= 0 || span > 1) {
    stop("'span' must be a single number above 0 and at most 1.",
         call. = FALSE)
  }
  if (!one_num(B) || B < 2) {
    stop("'B' must be an integer of at least 2.", call. = FALSE)
  }
  if (!is.logical(loo) || length(loo) != 1L || is.na(loo)) {
    stop("'loo' must be TRUE or FALSE.", call. = FALSE)
  }
  if (!is.null(ndraws_use) && (!one_num(ndraws_use) || ndraws_use < 1)) {
    stop("'ndraws_use' must be a positive integer.", call. = FALSE)
  }
  clash <- intersect(c(item_name, cov_name),
                     c("residual", "lower", "upper", "outside"))
  if (length(clash)) {
    stop("The output has a column '", clash[1L], "', so 'item_var' and ",
         "'covariate_var' cannot have that name.", call. = FALSE)
  }

  # brms versions differ in how they report a custom family
  family <- stats::family(model)$family
  if (family == "custom") family <- "hurdle_acat"
  if (!family %in% c("bernoulli", "acat", "hurdle_acat")) {
    stop("plot_residual_covariate() supports family = acat, bernoulli() and ",
         "hurdle_acat(), not '", family, "'.", call. = FALSE)
  }
  model_data <- model$data
  for (v in c(item_name, person_name)) {
    if (!v %in% names(model_data)) {
      stop("Variable '", v, "' not found in the model data.", call. = FALSE)
    }
  }
  item <- as.character(model_data[[item_name]])
  item_levels <- as.character(.item_levels(model, item_name))
  if (!is.null(items)) {
    unknown <- setdiff(items, item_levels)
    if (length(unknown)) {
      stop("Items not found in model data: ",
           paste(unknown, collapse = ", "), call. = FALSE)
    }
    item_levels <- item_levels[item_levels %in% items]
  }
  id <- as.character(model_data[[person_name]])
  x <- .person_covariate(if (is.null(data)) model_data else data,
                         person_name, cov_name, unique(id),
                         from_model = is.null(data))[id]

  resp_var <- as.character(stats::formula(model)$formula[[2]])
  if (length(resp_var) > 1) resp_var <- resp_var[2]
  y <- .sumscore_response(model_data[[resp_var]], family)

  n_draws <- min(brms::ndraws(model),
                 if (is.null(ndraws_use)) 1000L else as.integer(ndraws_use))
  draw_ids <- sort(.select_draw_ids(model, n_draws))
  w <- NULL
  if (loo) {
    ll <- brms::log_lik(model, draw_ids = draw_ids)
    # A random subset of draws has no autocorrelation to account for
    r_eff <- if (n_draws == brms::ndraws(model)) .loo_r_eff(model, ll) else NA
    lw <- .calib_loo_weights(ll, r_eff = r_eff)
    rm(ll)
    w <- lw$w
    used <- item %in% item_levels & !is.na(x)
    k_max <- min(1 - 1 / log10(n_draws), 0.7)
    n_high <- sum(lw$pareto_k[used] > k_max)
    if (n_draws < 100L) {
      warning("The LOO weights are based on only ", n_draws, " posterior ",
              "draws, so they are unreliable. Use at least 100 draws or ",
              "loo = FALSE.", call. = FALSE)
    } else if (n_high > 0L) {
      message(n_high, " of ", sum(used), " responses have Pareto k above ",
              round(k_max, 2), ", so their LOO predictions are unreliable.")
    }
  }
  P <- .category_probs(brms::posterior_epred(model, draw_ids = draw_ids), w)

  d <- .residual_curves(P, y, item, x, item_levels,
                        grid = .covariate_grid(x[!duplicated(id)]),
                        span = span, prob = prob, B = as.integer(B),
                        trend = .has_linear_dif(model_data, x))
  names(d)[1:2] <- c(item_name, cov_name)
  if (output == "data") return(d)
  .residual_covariate_plot(d, item_name, cov_name, ncol, span, prob, B, loo)
}

# One covariate value per person in `ids`, named by person. Persons without
# a value are NA and are counted in a message.
#' @keywords internal
#' @noRd
.person_covariate <- function(data, person_name, cov_name, ids,
                              from_model = FALSE) {
  for (v in c(person_name, cov_name)) {
    if (!v %in% names(data)) {
      stop("Variable '", v, "' not found in ",
           if (from_model) "the model data. Give the data frame that has it in 'data'."
           else "'data'.", call. = FALSE)
    }
  }
  if (!is.numeric(data[[cov_name]])) {
    stop("'", cov_name, "' must be numeric.", call. = FALSE)
  }
  key <- unique(data.frame(id = as.character(data[[person_name]]),
                           x = as.numeric(data[[cov_name]])))
  key <- key[key$id %in% ids, ]
  if (nrow(key) == 0L) {
    stop("No person in 'data' matches the model's '", person_name, "'.",
         call. = FALSE)
  }
  if (anyDuplicated(key$id)) {
    stop("'", cov_name, "' must have one value per person, the same in all ",
         "of the person's rows.", call. = FALSE)
  }
  out <- stats::setNames(key$x[match(ids, key$id)], ids)
  if (any(is.infinite(out))) {
    stop("'", cov_name, "' has infinite values.", call. = FALSE)
  }
  if (length(unique(out[!is.na(out)])) < 2L) {
    stop("'", cov_name, "' does not vary between persons.", call. = FALSE)
  }
  if (anyNA(out)) {
    message(sum(is.na(out)), " of ", length(ids), " persons have no value ",
            "of '", cov_name, "' and are left out.")
  }
  out
}

#' @keywords internal
#' @noRd
.covariate_grid <- function(x, n = 40L) {
  r <- stats::quantile(x, c(0.02, 0.98), na.rm = TRUE, names = FALSE)
  if (r[1L] == r[2L]) r <- range(x, na.rm = TRUE)
  seq(r[1L], r[2L], length.out = n)
}

# Category probabilities, responses x categories, averaged over draws with
# optional LOO weights (draws x responses, columns summing to 1).
#' @keywords internal
#' @noRd
.category_probs <- function(epred, w = NULL) {
  avg <- function(m) if (is.null(w)) colMeans(m) else colSums(w * m)
  if (length(dim(epred)) == 2L) {
    p <- avg(epred)
    return(unname(cbind(1 - p, p)))
  }
  P <- vapply(seq_len(dim(epred)[3L]),
              function(k) avg(matrix(epred[, , k], nrow = dim(epred)[1L])),
              numeric(dim(epred)[2L]))
  P / rowSums(P)
}

# Local linear smoother as a matrix, grid x observations: tricube weights
# over the nearest `span` share of the observations. Where the values in the
# window do not vary, the local mean.
#' @keywords internal
#' @noRd
.smoother_matrix <- function(x, grid, span) {
  k <- max(2L, ceiling(span * length(x)))
  t(vapply(grid, function(g) {
    d <- abs(x - g)
    h <- sort(d)[min(k, length(d))] * (1 + 1e-6)
    w <- if (h > 0) pmax(0, 1 - (d / h)^3)^3 else as.numeric(d == 0)
    w <- w / sum(w)
    m <- sum(w * x)
    v <- sum(w * (x - m)^2)
    if (v <= 1e-10 * stats::var(x)) return(w)
    w * (1 + (g - m) * (x - m) / v)
  }, numeric(length(x))))
}

# Is the model the linear DIF model of dif_statistic(covariate_var = ) for
# this covariate? Its scaled covariate `difvalue` is then a line in x.
#' @keywords internal
#' @noRd
.has_linear_dif <- function(model_data, x) {
  v <- model_data[["difvalue"]]
  ok <- !is.na(x)
  if (!is.numeric(v) || !"difc1" %in% names(model_data) ||
      length(unique(x[ok])) < 3L) {
    return(FALSE)
  }
  isTRUE(abs(stats::cor(v[ok], x[ok])) > 1 - 1e-8)
}

# The smoother for simulated residuals, corrected for what the model would
# have fitted if it had been estimated from the simulated responses: the
# item's location and, with `trend`, its linear change with x. A shift of the
# item location changes the expected score by the score variance v times the
# shift, so the estimated part of the residuals is
# v Z (Z' diag(v) Z)^-1 Z' r (one Newton step), with Z = 1 or (1, x). An item
# without score variance has nothing to estimate, and one with variance at a
# single x has no slope.
#' @keywords internal
#' @noRd
.refit_smoother <- function(s, v, x, trend) {
  Z <- cbind(rep(1, length(x)), if (trend) (x - mean(x)) / stats::sd(x))
  if (sum(v) < 1e-8) return(s)
  A <- crossprod(Z, v * Z)
  if (trend && rcond(A) < 1e-10) return(.refit_smoother(s, v, x, FALSE))
  s - (s %*% (v * Z)) %*% solve(A, t(Z))
}

# Simultaneous band for simulated curves (grid x B): mean -/+ c SD at each grid
# point, with c the prob quantile of each curve's largest standardised
# distance from the mean. Returns lower and upper limits as rows.
#' @keywords internal
#' @noRd
.curve_band <- function(curves, prob) {
  m <- rowMeans(curves)
  s <- apply(curves, 1L, stats::sd)
  # Curves without variation at a grid point have no distance there
  z <- abs(curves - m) / ifelse(s > 1e-12, s, Inf)
  crit <- stats::quantile(apply(z, 2L, max), prob, names = FALSE)
  rbind(m - crit * s, m + crit * s)
}

# Smoothed observed minus expected score per item, with a simultaneous band
# from responses drawn from P. y is scored from 0. NA at grid points outside
# the item's own covariate range, where the smoother would extrapolate.
# trend: does the model have a linear effect of x for each item?
#' @keywords internal
#' @noRd
.residual_curves <- function(P, y, item, x, item_levels, grid, span, prob, B,
                             trend = FALSE) {
  K <- ncol(P)
  expected <- drop(P %*% (seq_len(K) - 1L))
  score_var <- drop(P %*% (seq_len(K) - 1L)^2) - expected^2
  cum <- P
  for (k in seq_len(K)[-1L]) cum[, k] <- cum[, k - 1L] + P[, k]
  cum <- cum[, -K, drop = FALSE]
  out <- lapply(item_levels, function(i) {
    r <- which(item == i & !is.na(x))
    if (length(unique(x[r])) < 2L) {
      stop("The covariate does not vary among the responses to item '", i,
           "'.", call. = FALSE)
    }
    inside <- grid >= min(x[r]) & grid <= max(x[r])
    d <- tibble::tibble(item = factor(i, levels = item_levels), x = grid,
                        residual = NA_real_, lower = NA_real_,
                        upper = NA_real_, outside = NA)
    if (!any(inside)) {
      message("No curve for item '", i, "': its responses cover too little ",
              "of the covariate's range.")
      return(d)
    }
    n <- length(r)
    s <- .smoother_matrix(x[r], grid[inside], span)
    # n x B responses: number of cumulative probabilities below a uniform
    u <- matrix(stats::runif(n * B), n)
    yrep <- matrix(0, n, B)
    for (k in seq_len(K - 1L)) yrep <- yrep + (u > cum[r, k])
    s_rep <- .refit_smoother(s, score_var[r], x[r], trend)
    q <- .curve_band(s_rep %*% (yrep - expected[r]), prob)
    e <- drop(s %*% (y[r] - expected[r]))
    d$residual[inside] <- e
    d$lower[inside] <- q[1L, ]
    d$upper[inside] <- q[2L, ]
    # Tolerance for items without score variance, where the band has no width
    d$outside[inside] <- e < q[1L, ] - 1e-8 | e > q[2L, ] + 1e-8
    d
  })
  dplyr::bind_rows(out)
}

#' @keywords internal
#' @noRd
.residual_covariate_plot <- function(d, item_name, cov_name, ncol, span, prob,
                                     B, loo) {
  caption <- paste0(
    "Blue: observed minus expected item score, smoothed over ", cov_name,
    " (nearest ", round(100 * span), "% of the responses). Grey: ",
    prob * 100, "% simultaneous band, one item at a time, from ", B,
    " datasets simulated from the ", if (loo) "LOO" else "in-sample",
    " predictions."
  )
  d <- d[!is.na(d$residual), ]
  ggplot2::ggplot(d, ggplot2::aes(x = .data[[cov_name]])) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$lower,
                                      ymax = .data$upper), fill = "grey85") +
    ggplot2::geom_hline(yintercept = 0, colour = "grey40",
                        linetype = "dotted") +
    ggplot2::geom_line(ggplot2::aes(y = .data$residual), colour = "#1c5cab",
                       linewidth = 0.7) +
    ggplot2::facet_wrap(ggplot2::vars(.data[[item_name]]), ncol = ncol) +
    ggplot2::labs(x = cov_name, y = "Observed minus expected score",
                  caption = .erb_caption(caption)) +
    ggplot2::theme_bw() +
    .erb_caption_theme()
}
