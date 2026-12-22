#' Facet Map (Wright Map) for a Many-Facet Rasch Model
#'
#' Shows persons, the elements of a facet (for example raters), items and
#' the rating scale on one logit scale, the many-facet version of a Wright
#' map. Higher values mean more able persons, more severe raters and more
#' difficult items, so a person meets a severe rater and a difficult item
#' further to the right.
#'
#' @param model A fitted \code{\link[brms]{brmsfit}} many-facet Rasch model
#'   with family \code{acat} (logit link) or \code{bernoulli}, and the facet
#'   as a random intercept, a fixed effect or a threshold group, as in
#'   \code{\link{facet_parameters}}.
#' @param facet_var Unquoted name of the facet variable, for example
#'   \code{rater}.
#' @param item_var Unquoted name of the item variable. Default \code{item}.
#' @param person_var Unquoted name of the person variable. Default
#'   \code{id}.
#' @param prob Width of the equal-tailed credible intervals of the facet
#'   elements, items and thresholds. Default 0.95. \code{NULL} hides them.
#' @param sort_elements \code{"location"} (default) sorts the facet
#'   elements and items by location within each panel, \code{"data"} keeps
#'   the order of the factor levels.
#' @param xlim Numeric vector of length 2. Range of the logit axis, widened
#'   to fit all estimates. Default \code{c(-4, 4)}.
#' @param bins Number of bins of the person histogram. Default as in
#'   \code{\link{plot_targeting}}.
#' @param category_labels Optional labels for the response categories, one
#'   per category. Default: the category values in the data.
#' @param person_fill Fill colour of the person histogram.
#' @param viridis_option,viridis_begin,viridis_end Palette of the category
#'   bands, as in \code{\link{plot_targeting}}.
#' @param height_ratios Optional relative heights of the panels (persons,
#'   facet elements, items and, for ordinal models, the rating scale).
#'   Default chosen from the number of rows.
#' @param output \code{"patchwork"} (default) returns the combined plot,
#'   \code{"list"} the panels and the tables behind them.
#'
#' @return With \code{output = "patchwork"}, a \code{patchwork} object.
#'   With \code{output = "list"}, a list with \code{p1} (persons),
#'   \code{p2} (facet elements), \code{p3} (items), \code{p4} (rating
#'   scale, or \code{NULL} for dichotomous models), \code{persons} (person
#'   locations), \code{elements} (one row per facet element and item:
#'   \code{facet}, \code{element}, \code{location}, \code{lower},
#'   \code{upper}) and \code{scale} (one row per scale row and threshold).
#'
#' @details
#' \strong{Scale.} The model is read as
#' \eqn{\theta_v - \delta_i - \lambda_j - \tau_k}, with person location
#' \eqn{\theta_v}, item location \eqn{\delta_i}, facet element location
#' \eqn{\lambda_j} and the thresholds \eqn{\tau_k} relative to them. In each
#' posterior draw the item locations and the facet locations are centred
#' on their means, and the persons are shifted by the same amount, so the
#' relations between persons, items and raters are those of the model. The
#' facet locations are those of \code{\link{facet_parameters}}.
#'
#' \strong{Persons} are the posterior means of the person random effects
#' (EAP), on this scale. Person x facet (halo) effects are not included.
#'
#' \strong{Rating scale.} The bottom panel shows where each response
#' category is the most likely rating, as in \code{\link{plot_targeting}}.
#' With one set of thresholds (rating scale model), there is one row, for an
#' average item rated by an average facet element. With thresholds by item
#' (\code{thres(gr = item)}) there is one row per item, and with thresholds
#' by facet element (\code{thres(gr = rater)}) one row per element, each for
#' the average of the other facet. Points and intervals under the bars are
#' the thresholds with their credible intervals. Dichotomous models have no
#' rating scale panel.
#'
#' @references
#' Linacre, J. M. (1989). \emph{Many-facet Rasch measurement}. MESA Press.
#'
#' Wright, B. D. & Stone, M. H. (1979). \emph{Best Test Design}.
#' MESA Press.
#'
#' @seealso \code{\link{facet_parameters}}, \code{\link{plot_targeting}},
#'   \code{\link{interaction_statistic}}
#'
#' @examples
#' \donttest{
#' library(brms)
#' # Simulated ratings: 60 persons, 3 items, 4 raters, two raters per
#' # person, 4 categories
#' set.seed(1)
#' d <- do.call(rbind, lapply(1:60, function(p) {
#'   expand.grid(id = p, item = c("i1", "i2", "i3"),
#'               rater = paste0("R", c((p - 1) %% 4 + 1, p %% 4 + 1)),
#'               stringsAsFactors = FALSE)
#' }))
#' theta <- rnorm(60)
#' sev <- c(R1 = -0.5, R2 = 0, R3 = 0.2, R4 = 0.6)
#' eta <- theta[d$id] - sev[d$rater]
#' d$rating <- 1 + rbinom(nrow(d), 3, plogis(eta))
#'
#' fit <- brm(rating ~ 1 + item + (1 | rater) + (1 | id), data = d,
#'            family = acat, chains = 2, iter = 1000)
#' plot_facet_map(fit, facet_var = rater)
#' }
#' @export
plot_facet_map <- function(model, facet_var, item_var = item,
                           person_var = id, prob = 0.95,
                           sort_elements = c("location", "data"),
                           xlim = c(-4, 4), bins, category_labels = NULL,
                           person_fill = "#0072B2", viridis_option = "G",
                           viridis_begin = 0.9, viridis_end = 0.2,
                           height_ratios = NULL,
                           output = c("patchwork", "list")) {
  fun <- "plot_facet_map"
  for (pkg in c("ggplot2", "patchwork")) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      stop("Package '", pkg, "' is required.", call. = FALSE)
    }
  }
  if (!inherits(model, "brmsfit")) {
    stop("'model' must be a brmsfit object.", call. = FALSE)
  }
  sort_elements <- match.arg(sort_elements)
  output <- match.arg(output)
  facet_name  <- .optional_name(rlang::enquo(facet_var))
  if (is.null(facet_name)) {
    stop("`", fun, "()`: `facet_var` is required.", call. = FALSE)
  }
  item_name   <- rlang::as_name(rlang::enquo(item_var))
  person_name <- rlang::as_name(rlang::enquo(person_var))
  show_ci <- !is.null(prob)
  ci_prob <- if (show_ci) prob else 0.95
  lo_q <- (1 - ci_prob) / 2

  fam <- stats::family(model)
  if (!fam$family %in% c("acat", "bernoulli") ||
      !identical(fam$link, "logit")) {
    stop("`", fun, "()` supports acat() and bernoulli() with the logit ",
         "link. The model uses '", fam$family, "' ('", fam$link, "').",
         call. = FALSE)
  }
  ordinal <- fam$family == "acat"
  if (ordinal) .ordinal_linkinv(model, fun)

  fr <- .resolve_facet(model, person_name, item_name, facet_name, fun)
  if (!any(unlist(fr$roles))) {
    stop("`", fun, "()`: '", facet_name, "' is not in the model as a ",
         "fixed effect, a random intercept or a threshold group.",
         call. = FALSE)
  }
  all_draws <- as.data.frame(brms::as_draws_df(model))
  .facet_map_core(model, all_draws, facet_name, item_name, person_name, fr,
                  ordinal, show_ci, ci_prob, sort_elements, xlim,
                  if (missing(bins)) NULL else bins, category_labels,
                  person_fill, viridis_option, viridis_begin, viridis_end,
                  height_ratios, output)
}

# Everything after the draws are extracted, separated so that tests can
# supply draws for a model shell.
.facet_map_core <- function(model, all_draws, facet_name, item_name,
                            person_name, fr, ordinal, show_ci, ci_prob,
                            sort_elements, xlim, bins, category_labels,
                            person_fill, viridis_option, viridis_begin,
                            viridis_end, height_ratios, output) {
  fun <- "plot_facet_map"
  lo_q <- (1 - ci_prob) / 2
  pr <- .facet_draws(all_draws, model, facet_name, item_name, person_name,
                     fr, ordinal, fun)
  item_lev <- as.character(.item_levels(model, item_name))
  facet_lev <- pr$levels
  n_i <- length(item_lev)
  n_j <- length(facet_lev)
  n_draws <- nrow(all_draws)

  # Mean threshold of each item x element combination, per draw
  M <- array(NA_real_, c(n_draws, n_i, n_j))
  for (i in seq_len(n_i)) for (j in seq_len(n_j)) {
    M[, i, j] <- rowMeans(as.matrix(pr$tau[[i]][[j]]))
  }
  grand <- apply(M, 1L, mean)
  item_loc <- apply(M, c(1L, 2L), mean) - grand
  facet_loc <- apply(M, c(1L, 3L), mean) - grand
  colnames(item_loc) <- item_lev
  colnames(facet_loc) <- facet_lev

  # Persons on the same scale
  p_pat <- paste0("^r_", person_name, "\\[(.+),Intercept\\]$")
  p_cols <- grep(p_pat, names(all_draws), value = TRUE)
  if (!length(p_cols)) {
    stop("`", fun, "()`: no person random effects (1 | ", person_name,
         ") found in the model.", call. = FALSE)
  }
  theta <- colMeans(as.matrix(all_draws[, p_cols, drop = FALSE])) -
    mean(grand)
  persons <- tibble::tibble(person = sub(p_pat, "\\1", p_cols),
                            location = unname(theta))

  # Facet elements and items
  summ_loc <- function(m, type) {
    tibble::tibble(
      facet = type,
      element = colnames(m),
      location = unname(colMeans(m)),
      lower = unname(apply(m, 2L, stats::quantile, probs = lo_q)),
      upper = unname(apply(m, 2L, stats::quantile, probs = 1 - lo_q))
    )
  }
  elements <- rbind(summ_loc(facet_loc, facet_name),
                    summ_loc(item_loc, item_name))

  # Rating scale rows: draws x K thresholds per row, on the map's scale
  steps <- NULL
  if (ordinal) {
    by_item <- isTRUE(.formula_roles(model, item_name)$thres)
    if (isTRUE(fr$roles$thres)) {
      steps <- lapply(seq_len(n_j), function(j) {
        Reduce(`+`, lapply(seq_len(n_i), function(i) pr$tau[[i]][[j]])) /
          n_i - grand
      })
      names(steps) <- facet_lev
    } else if (by_item) {
      steps <- lapply(seq_len(n_i), function(i) {
        Reduce(`+`, pr$tau[[i]]) / n_j - grand
      })
      names(steps) <- item_lev
    } else {
      all_t <- unlist(pr$tau, recursive = FALSE)
      steps <- list(Reduce(`+`, all_t) / length(all_t) - grand)
      names(steps) <- "Rating scale"
    }
    steps <- lapply(steps, function(m) unname(as.matrix(m)))
  }

  # ---- Axis --------------------------------------------------------------
  vals <- c(theta, elements$location)
  if (show_ci) vals <- c(vals, elements$lower, elements$upper)
  scale_tbl <- NULL
  if (!is.null(steps)) {
    scale_tbl <- do.call(rbind, lapply(names(steps), function(nm) {
      m <- steps[[nm]]
      data.frame(Item = nm, k = seq_len(ncol(m)),
                 Threshold = paste0("T", seq_len(ncol(m))),
                 Location = colMeans(m),
                 CI_low = apply(m, 2L, stats::quantile, probs = lo_q),
                 CI_high = apply(m, 2L, stats::quantile, probs = 1 - lo_q),
                 stringsAsFactors = FALSE)
    }))
    vals <- c(vals, scale_tbl$Location)
    if (show_ci) vals <- c(vals, scale_tbl$CI_low, scale_tbl$CI_high)
  }
  xlim[1] <- min(xlim[1], floor(min(vals, na.rm = TRUE)))
  xlim[2] <- max(xlim[2], ceiling(max(vals, na.rm = TRUE)))
  x_breaks <- seq(xlim[1], xlim[2], by = 1)
  x_label <- "Location (logit scale, items and facet centred)"

  # Every panel is labelled by a horizontal y-axis title on the left.
  # patchwork gives the titles one shared column, so they line up (facet
  # strips would not: each sits next to its own tick labels).
  cap1 <- function(x) paste0(toupper(substr(x, 1, 1)), substring(x, 2))
  lab_facet <- cap1(facet_name)
  lab_item <- paste0(cap1(item_name), "\naverage")
  left_title <- ggplot2::theme(
    axis.title.y.left = ggplot2::element_text(angle = 0, vjust = 0.5,
                                              margin = ggplot2::margin(r = 8))
  )

  # ---- Persons -------------------------------------------------------------
  if (is.null(bins)) bins <- max(11L, ceiling(n_i * n_j / 2))
  p_mean <- mean(theta)
  p_sd <- stats::sd(theta)
  p1 <- ggplot2::ggplot(persons, ggplot2::aes(x = .data$location)) +
    ggplot2::geom_histogram(bins = bins, fill = person_fill,
                            colour = "white", alpha = 0.85) +
    ggplot2::geom_vline(xintercept = p_mean, linewidth = 0.8,
                        linetype = "dashed", colour = "grey20") +
    ggplot2::annotate("text", x = p_mean, y = Inf, vjust = -0.5,
                      label = paste0("Mean = ", round(p_mean, 2), ", SD = ",
                                     round(p_sd, 2)),
                      size = 3.2, colour = "grey20") +
    ggplot2::scale_x_continuous(breaks = x_breaks, expand = c(0, 0)) +
    ggplot2::coord_cartesian(xlim = xlim, clip = "off") +
    ggplot2::labs(x = NULL, y = "Persons") +
    ggplot2::theme_bw() +
    ggplot2::theme(axis.text.x = ggplot2::element_blank(),
                   axis.ticks.x = ggplot2::element_blank(),
                   plot.margin = ggplot2::margin(18, 5, 0, 5)) +
    left_title +
    .erb_caption_theme()

  # ---- Facet elements and items -------------------------------------------
  # One panel each; the first level is on top
  element_panel <- function(type, levs, colour, shape, title, last) {
    d <- elements[elements$facet == type, ]
    ord <- if (sort_elements == "location") d$element[order(d$location)] else
      rev(levs)
    d$element <- factor(d$element, levels = ord)
    p <- ggplot2::ggplot(d, ggplot2::aes(x = .data$location,
                                         y = .data$element))
    if (show_ci) {
      p <- p + ggplot2::geom_errorbar(
        ggplot2::aes(xmin = .data$lower, xmax = .data$upper),
        width = 0.3, linewidth = 0.5, orientation = "y", colour = colour)
    }
    p <- p +
      ggplot2::geom_point(size = 2.5, colour = colour, shape = shape) +
      ggplot2::scale_x_continuous(breaks = x_breaks, expand = c(0, 0)) +
      ggplot2::coord_cartesian(xlim = xlim) +
      ggplot2::labs(x = if (last) x_label else NULL, y = title) +
      ggplot2::theme_bw() +
      ggplot2::theme(plot.margin = ggplot2::margin(0, 5, 0, 5)) +
      left_title +
      .erb_caption_theme()
    if (!last) {
      p <- p + ggplot2::theme(axis.text.x = ggplot2::element_blank(),
                              axis.ticks.x = ggplot2::element_blank())
    }
    list(plot = p, order = ord)
  }
  pf <- element_panel(facet_name, facet_lev, "#E69F00", 16, lab_facet,
                      last = FALSE)
  pit <- element_panel(item_name, item_lev, "#009E73", 17, lab_item,
                      last = is.null(steps))
  p2 <- pf$plot
  p3 <- pit$plot

  ci_txt <- if (show_ci) {
    sprintf(" Intervals are %d%% credible intervals.", round(ci_prob * 100))
  } else ""
  base_caption <- paste0(
    "Persons (EAP), ", facet_name, " and ", item_name, " locations on one ",
    "logit scale. Higher values mean more able persons, more severe ",
    facet_name, " elements and more difficult ", item_name, " elements. ",
    "The ", facet_name, " and ", item_name, " locations are centred on 0.",
    ci_txt, " n = ", nrow(persons), " persons."
  )

  # ---- Rating scale ------------------------------------------------------
  p4 <- NULL
  if (!is.null(steps)) {
    n_cat <- ncol(steps[[1]]) + 1L
    resp_var <- as.character(stats::formula(model)$formula[[2]])
    if (length(resp_var) > 1) resp_var <- resp_var[2]
    cat_offset <- as.integer(min(model$data[[resp_var]], na.rm = TRUE))
    if (is.null(category_labels)) {
      category_labels <- as.character(seq_len(n_cat) - 1L + cat_offset)
    } else if (length(category_labels) != n_cat) {
      stop("`category_labels` must have one label per response category. ",
           "The model has ", n_cat, " categories and ",
           length(category_labels), " labels were supplied.", call. = FALSE)
    }
    fills <- scales::viridis_pal(option = viridis_option,
                                 begin = viridis_begin,
                                 end = viridis_end)(n_cat)
    cat_post <- .category_posterior(steps, ci_prob)
    # Same order as the element panel, listed from the bottom row up
    scale_order <- if (length(steps) == 1L) names(steps) else {
      as.character(if (isTRUE(fr$roles$thres)) pf$order else pit$order)
    }
    revs <- .threshold_reversals(scale_tbl, scale_order)
    bd <- .category_bands(scale_tbl, scale_order, xlim)
    n_rev_max <- if (is.null(revs)) 0L else max(table(revs$Item))
    row_gap <- 1 + 0.3 * (!is.null(bd$drops)) + 0.36 * n_rev_max
    scale_what <- if (length(steps) == 1L) {
      paste0("for an average ", item_name, " and an average ", facet_name,
             " element")
    } else if (isTRUE(fr$roles$thres)) {
      paste0("per ", facet_name, " element, for an average ", item_name)
    } else {
      paste0("per ", item_name, ", for an average ", facet_name, " element")
    }
    band_caption <- paste0(
      "Bands span the locations at which each response category is the ",
      "most likely rating, ", scale_what, ", from the posterior mean ",
      "thresholds. Outer bands fade because they are open-ended."
    )
    if (show_ci) {
      band_caption <- paste(band_caption,
                            "Points and intervals below each bar are the thresholds.")
    }
    if (!is.null(bd$drops) || !is.null(revs)) {
      band_caption <- paste(band_caption,
                            "Red marks show disordered thresholds, as in plot_targeting().")
    }
    p4 <- .targeting_category_panel(
      thr = scale_tbl, item_order = scale_order, xlim = xlim,
      category_labels = category_labels, fills = fills, show_ci = show_ci,
      row_gap = row_gap,
      caption_text = .erb_caption(paste(base_caption, band_caption)),
      x_label = x_label, drop_prob = cat_post$categories,
      rev_prob = cat_post$disordered, cat_offset = cat_offset
    ) +
      ggplot2::labs(y = paste0(if (isTRUE(fr$roles$thres)) lab_facet else
        cap1(item_name), "\nthresholds")) +
      left_title
    # One row needs no row label: the axis title names it
    if (length(steps) == 1L) {
      p4 <- p4 + ggplot2::theme(axis.text.y = ggplot2::element_blank(),
                                axis.ticks.y = ggplot2::element_blank())
    }
  } else {
    p3 <- p3 + ggplot2::labs(caption = .erb_caption(base_caption))
  }

  if (output == "list") {
    if (!is.null(scale_tbl)) names(scale_tbl) <- tolower(names(scale_tbl))
    return(list(p1 = p1, p2 = p2, p3 = p3, p4 = p4, persons = persons,
                elements = elements,
                scale = if (is.null(scale_tbl)) NULL else
                  tibble::as_tibble(scale_tbl)))
  }
  if (is.null(height_ratios)) {
    height_ratios <- c(3, max(1.2, 0.45 * n_j), max(1.2, 0.45 * n_i))
    if (!is.null(p4)) height_ratios <- c(height_ratios,
                                         max(1.6, 0.9 * length(steps)) + 1)
  }
  plots <- if (is.null(p4)) list(p1, p2, p3) else list(p1, p2, p3, p4)
  patchwork::wrap_plots(plots, ncol = 1) +
    patchwork::plot_layout(heights = height_ratios)
}
