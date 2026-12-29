# Descriptives for many-facet data, from the raw long data (no model).
# Design and choices: dev/facet-descriptives-design.qmd.

#' Descriptives for Many-Facet Data
#'
#' Tables that describe ratings from several raters (or another facet)
#' before a model is fitted: the rating design, the ratings of each rater,
#' and the agreement of each pair of raters who rated the same persons.
#'
#' @param data A data frame in long format, with one row per rating. Rows
#'   with a missing response are left out.
#' @param facet_var Unquoted name of the facet variable, for example
#'   \code{rater}. Its levels are called facet elements below.
#' @param response_var Unquoted name of the response variable, for example
#'   \code{rating}. Whole numbers or an ordered factor. The levels of an
#'   ordered factor are numbered from 1. For whole numbers, the categories
#'   run from the lowest to the highest rating in the data. If the lowest or
#'   highest category of the scale was never used, give an ordered factor
#'   with all categories as levels, so that it is included.
#' @param item_var Unquoted name of the item variable. Default \code{item}.
#' @param person_var Unquoted name of the person variable. Default
#'   \code{id}.
#'
#' @return A list with three elements:
#' \describe{
#'   \item{\code{design}}{Tibble with columns \code{statistic} and
#'     \code{value} (text): the type of rating design, the number of
#'     persons, facet elements, items and ratings, and how the facet
#'     elements are linked.}
#'   \item{\code{facets}}{Tibble with one row per facet element: the
#'     element (named after \code{facet_var}), \code{n_persons},
#'     \code{n_ratings}, \code{pct_shared} (percent of its persons who were
#'     also rated by another element), \code{mean}, \code{sd},
#'     \code{pct_lowest} and \code{pct_highest} (percent of ratings in the
#'     lowest and highest category) and \code{unused} (categories the
#'     element never used).}
#'   \item{\code{pairs}}{Tibble with one row per pair of facet elements that
#'     rated the same persons on the same items: the two elements (for
#'     example \code{rater_1} and \code{rater_2}), \code{n_persons},
#'     \code{n_ratings} (the number of person x item combinations rated by
#'     both), \code{mean_diff} (first minus second), \code{pct_exact}
#'     (percent identical ratings) and, with more than two categories,
#'     \code{pct_within1} (percent that differ by at most one category).
#'     \code{NULL}, with a message, if there are no such pairs.}
#' }
#'
#' @details
#' \strong{Design.} The type is one of: fully crossed (every person is rated
#' by every facet element on every item), partly crossed and connected,
#' nested (one facet element per person), disconnected (groups of facet
#' elements that share no persons), or not connected because some items and
#' facet elements are only observed together. The severity of raters can be
#' compared through the persons they share, directly or through other
#' raters. "Missing links" is 0 when the design separates the facet and item
#' effects from the person locations.
#'
#' \strong{Facet elements.} A rater with a low mean may be severe, or may
#' have rated persons with lower locations. The \code{facets} table does not
#' separate the two, unless all raters rated the same persons or persons
#' were assigned to raters at random.
#'
#' \strong{Pairs.} Both ratings are of the same person on the same item, so
#' differences between persons do not affect \code{mean_diff}. It can differ
#' from 0 because of severity, but also because two raters use the rating
#' scale differently, see \code{\link{plot_facet_categories}}. Agreement
#' depends on how the ratings are distributed over the categories, so there
#' is no general value that is high enough.
#'
#' @seealso \code{\link{plot_facet_design}},
#'   \code{\link{plot_facet_categories}}, \code{\link{plot_facet_profile}},
#'   and \code{\link{facet_parameters}} for severity estimated by a model.
#'
#' @examples
#' # Simulated ratings: 60 persons, 3 items, 4 raters, two raters per person
#' set.seed(1)
#' d <- do.call(rbind, lapply(1:60, function(p) {
#'   expand.grid(id = p, item = c("i1", "i2", "i3"),
#'               rater = paste0("R", c((p - 1) %% 4 + 1, p %% 4 + 1)),
#'               stringsAsFactors = FALSE)
#' }))
#' severity <- c(R1 = -0.5, R2 = 0, R3 = 0.2, R4 = 0.6)
#' theta <- rnorm(60)
#' d$rating <- 1 + rbinom(nrow(d), 3, plogis(theta[d$id] - severity[d$rater]))
#'
#' facet_descriptives(d, facet_var = rater, response_var = rating)
#'
#' @importFrom rlang enquo as_name
#' @export
facet_descriptives <- function(data, facet_var, response_var,
                               item_var = item, person_var = id) {
  fun <- "facet_descriptives"
  .need_facet_args(missing(facet_var), missing(response_var), fun)
  facet_name <- rlang::as_name(rlang::enquo(facet_var))
  d <- .facet_long(data, facet_name,
                   rlang::as_name(rlang::enquo(response_var)),
                   rlang::as_name(rlang::enquo(item_var)),
                   rlang::as_name(rlang::enquo(person_var)), fun)
  des <- .facet_design(d)
  m <- des$rated
  shared <- crossprod(m * 1)
  pair_n <- shared[upper.tri(shared)]
  n_cells <- nlevels(d$item) * nlevels(d$facet)
  empty <- sum(table(d$item, d$facet) == 0)
  multi <- rowSums(m) > 1

  type <- switch(
    des$type,
    crossed = "Fully crossed",
    partial = "Partly crossed, connected",
    nested = paste0("Nested, one ", facet_name, " per person"),
    disconnected = paste0("Disconnected, ", length(des$groups),
                          " groups share no persons"),
    items = paste0("Not connected, some items and ", facet_name,
                   " levels are only observed together")
  )
  rng <- function(x) {
    if (min(x) == max(x)) return(format(min(x)))
    paste0(format(stats::median(x)), " (", min(x), " to ", max(x), ")")
  }
  # Only a complete 100% (or 0%) is shown as such
  pct <- function(x) {
    if (x < 1 && round(100 * x) == 100) return("> 99%")
    if (x > 0 && round(100 * x) == 0) return("< 1%")
    paste0(round(100 * x), "%")
  }
  design <- c(
    "Design", type,
    "Persons", nrow(m),
    paste0("Levels of ", facet_name), ncol(m),
    "Items", nlevels(d$item),
    "Ratings", nrow(d),
    paste0("Levels of ", facet_name, " per person, median (range)"),
    rng(rowSums(m)),
    paste0("Persons per level of ", facet_name, ", median (range)"),
    rng(colSums(m)),
    paste0("Persons with 2 or more levels of ", facet_name),
    paste0(sum(multi), " (", pct(mean(multi)), ")"),
    paste0("Observed person x item x ", facet_name, " combinations"),
    pct(nrow(d) / (nrow(m) * n_cells)),
    paste0("Item x ", facet_name, " combinations without ratings"),
    paste(empty, "of", n_cells),
    paste0("Pairs of ", facet_name, " levels that share persons"),
    paste(sum(pair_n > 0), "of", length(pair_n)),
    paste0("Groups of ", facet_name, " levels linked by persons"),
    length(des$groups),
    "Missing links", des$deficiency
  )
  design <- matrix(design, ncol = 2, byrow = TRUE)
  design <- tibble::tibble(statistic = design[, 1], value = design[, 2])

  cats <- attr(d, "categories")
  facets <- do.call(rbind, lapply(levels(d$facet), function(f) {
    y <- d$y[d$facet == f]
    unused <- setdiff(cats, y)
    tibble::tibble(
      facet = f,
      n_persons = sum(m[, f]),
      n_ratings = length(y),
      pct_shared = 100 * mean(multi[m[, f]]),
      mean = mean(y),
      sd = stats::sd(y),
      pct_lowest = 100 * mean(y == min(cats)),
      pct_highest = 100 * mean(y == max(cats)),
      unused = if (length(unused)) paste(unused, collapse = ", ") else "none"
    )
  }))
  names(facets)[1] <- facet_name

  pairs <- .facet_pairs(d, facet_name, length(cats) > 2L)
  if (is.null(pairs)) {
    message("`", fun, "()`: no person was rated on the same item by two ",
            "levels of ", facet_name, ", so `pairs` is NULL.")
  }
  list(design = design, facets = facets, pairs = pairs)
}

#' Plot the Rating Design of Many-Facet Data
#'
#' Shows how raters (or the elements of another facet) are linked by the
#' persons they rated: the number of persons shared by each pair of raters,
#' or a map of who rated whom.
#'
#' @inheritParams facet_descriptives
#' @param type \code{"shared"} shows the number of persons rated by both
#'   elements of each pair, \code{"map"} shows which persons each element
#'   rated. \code{"auto"} (default) uses \code{"map"} for nested designs,
#'   where no persons are shared, and \code{"shared"} otherwise.
#' @param text_size Size of the numbers in the \code{"shared"} plot.
#' @param viridis_option Viridis palette of the \code{"shared"} plot.
#'
#' @return A \code{\link[ggplot2]{ggplot}} object.
#'
#' @details
#' The severity of two raters can be compared if they rated some of the same
#' persons, or if other raters link them. The raters must also have items in
#' common: if some items were only rated by some of the raters, severity may
#' not be separable from the item locations. The caption says so when this
#' is the case. In the map, a person with marks in two rows links those
#' raters. Persons are sorted by the combination of raters they had.
#'
#' @seealso \code{\link{facet_descriptives}}
#'
#' @examples
#' d <- expand.grid(id = 1:40, item = c("i1", "i2"),
#'                  rater = c("R1", "R2", "R3"))
#' d$rating <- rep(1:4, length.out = nrow(d))
#'
#' # R1 and R2 share 10 persons, R2 and R3 share 5
#' linked <- subset(d, (rater == "R1" & id <= 20) |
#'                     (rater == "R2" & id > 10 & id <= 30) |
#'                     (rater == "R3" & id > 25))
#' plot_facet_design(linked, facet_var = rater, response_var = rating)
#' plot_facet_design(linked, facet_var = rater, response_var = rating,
#'                   type = "map")
#'
#' @importFrom rlang .data
#' @export
plot_facet_design <- function(data, facet_var, response_var, item_var = item,
                              person_var = id,
                              type = c("auto", "shared", "map"),
                              text_size = 3.5, viridis_option = "G") {
  fun <- "plot_facet_design"
  type <- match.arg(type)
  .need_facet_args(missing(facet_var), missing(response_var), fun)
  facet_name <- rlang::as_name(rlang::enquo(facet_var))
  d <- .facet_long(data, facet_name,
                   rlang::as_name(rlang::enquo(response_var)),
                   rlang::as_name(rlang::enquo(item_var)),
                   rlang::as_name(rlang::enquo(person_var)), fun)
  des <- .facet_design(d)
  m <- des$rated
  lev <- levels(d$facet)
  if (type == "auto") type <- if (des$type == "nested") "map" else "shared"

  n_groups <- length(des$groups)
  link_text <- if (des$type == "nested") {
    paste0("No person was rated by more than one level of ", facet_name, ".")
  } else if (n_groups > 1L) {
    paste0("The levels of ", facet_name, " form ", n_groups, " groups that ",
           "share no persons: ",
           paste0("{", vapply(des$groups, paste, character(1),
                              collapse = ", "), "}", collapse = ", "), ".")
  } else if (des$deficiency > 0L) {
    paste0("The levels of ", facet_name, " are linked by shared persons, but ",
           "some items and levels are only observed together, so differences ",
           "between some levels cannot be separated from differences between ",
           "items.")
  } else {
    paste0("All levels of ", facet_name, " are linked by shared persons, ",
           "directly or through other levels.")
  }

  if (type == "map") {
    ord <- do.call(order, lapply(seq_len(ncol(m)), function(j) !m[, j]))
    idx <- which(m[ord, , drop = FALSE], arr.ind = TRUE)
    pd <- data.frame(person = unname(idx[, 1]),
                     facet = factor(lev[idx[, 2]], levels = rev(lev)))
    return(
      ggplot2::ggplot(pd, ggplot2::aes(x = .data$person, y = .data$facet)) +
        ggplot2::geom_tile(fill = "#0072B2", height = 0.7, width = 1) +
        ggplot2::scale_x_continuous(expand = ggplot2::expansion(0.01)) +
        ggplot2::labs(
          title = "Who rated whom",
          x = paste0("Persons, sorted by ", facet_name, " combination"),
          y = NULL,
          caption = .wrap_caption("Each mark is a person rated by that ",
                                  facet_name, ". ", link_text)
        ) +
        ggplot2::theme_bw() +
        ggplot2::theme(panel.grid.major.x = ggplot2::element_blank(),
                       panel.grid.minor = ggplot2::element_blank()) +
        .erb_caption_theme()
    )
  }

  s <- crossprod(m * 1)
  pd <- data.frame(
    a = factor(rep(lev, times = length(lev)), levels = lev),
    b = factor(rep(lev, each = length(lev)), levels = rev(lev)),
    n = as.vector(s)
  )
  own <- as.character(pd$a) == as.character(pd$b)
  link <- !own & pd$n > 0
  top <- max(1, pd$n[!own])
  pal <- scales::viridis_pal(begin = 0.2, end = 0.95, direction = -1,
                             option = viridis_option)(101)
  pd$text_col <- "black"
  pd$text_col[link] <-
    .contrast_text_color(pal[1 + round(100 * pd$n[link] / top)])

  p <- ggplot2::ggplot(pd, ggplot2::aes(x = .data$a, y = .data$b)) +
    ggplot2::geom_tile(data = pd[own, ], fill = "grey88", colour = "white",
                       linewidth = 1)
  if (any(link)) {
    p <- p +
      ggplot2::geom_tile(data = pd[link, ], ggplot2::aes(fill = .data$n),
                         colour = "white", linewidth = 1) +
      ggplot2::scale_fill_gradientn("Shared\npersons", colours = pal,
                                    limits = c(0, top))
  }
  p +
    ggplot2::geom_text(ggplot2::aes(label = .data$n,
                                    colour = .data$text_col),
                       size = text_size) +
    ggplot2::scale_colour_identity() +
    ggplot2::scale_x_discrete(position = "top", drop = FALSE) +
    ggplot2::scale_y_discrete(drop = FALSE) +
    ggplot2::coord_equal() +
    ggplot2::labs(
      title = "Persons rated by both",
      x = NULL, y = NULL,
      caption = .wrap_caption("Grey diagonal: persons rated by each ",
                              facet_name, ". ", link_text, width = 75)
    ) +
    ggplot2::theme_bw() +
    ggplot2::theme(panel.grid = ggplot2::element_blank()) +
    .erb_caption_theme()
}

#' Plot Category Use by Rater
#'
#' Stacked bars of how each rater (or element of another facet) used the
#' response categories, for all items together or by item. Shows, for example,
#' raters who mostly use the middle categories or never use the highest one.
#'
#' @inheritParams facet_descriptives
#' @param by_item Logical. If \code{TRUE}, one panel per item. Default
#'   \code{FALSE}.
#' @param percent Logical. If \code{TRUE} (default), bars show the percent
#'   of the ratings of each facet element. If \code{FALSE}, the number of
#'   ratings.
#' @param category_labels Optional labels for the response categories, one
#'   per category from the lowest to the highest.
#' @param min_label Bar segments that take up a smaller share of the x axis
#'   than this have no label. Default 0.06, or 0.15 with
#'   \code{by_item = TRUE}. Use 1.01 for no labels.
#' @param text_size Size of the labels.
#' @param ncol Number of columns of panels with \code{by_item = TRUE}.
#' @param viridis_option,viridis_end Viridis palette, as in
#'   \code{\link{plot_stackedbars}}.
#'
#' @return A \code{\link[ggplot2]{ggplot}} object.
#'
#' @details
#' When raters did not rate the same persons on the same items, a difference
#' in category use can come from the raters, the persons or the items. The
#' caption says so. With \code{by_item = TRUE}, raters are compared within
#' items, and only the persons can differ.
#'
#' @seealso \code{\link{facet_descriptives}}, and
#'   \code{\link{plot_stackedbars}} for data in wide format.
#'
#' @examples
#' set.seed(1)
#' d <- expand.grid(id = 1:40, item = c("i1", "i2"),
#'                  rater = c("R1", "R2", "R3"))
#' d$rating <- 1 + rbinom(nrow(d), 3, 0.5)
#'
#' plot_facet_categories(d, facet_var = rater, response_var = rating)
#' plot_facet_categories(d, facet_var = rater, response_var = rating,
#'                       by_item = TRUE)
#'
#' @importFrom rlang .data
#' @export
plot_facet_categories <- function(data, facet_var, response_var,
                                  item_var = item, person_var = id,
                                  by_item = FALSE, percent = TRUE,
                                  category_labels = NULL, min_label = NULL,
                                  text_size = 3, ncol = NULL,
                                  viridis_option = "D",
                                  viridis_end = 0.99) {
  fun <- "plot_facet_categories"
  .need_facet_args(missing(facet_var), missing(response_var), fun)
  facet_name <- rlang::as_name(rlang::enquo(facet_var))
  d <- .facet_long(data, facet_name,
                   rlang::as_name(rlang::enquo(response_var)),
                   rlang::as_name(rlang::enquo(item_var)),
                   rlang::as_name(rlang::enquo(person_var)), fun)
  cats <- attr(d, "categories")
  labs <- category_labels
  if (is.null(labs)) labs <- attr(d, "labels")
  if (length(labs) != length(cats)) {
    stop("`", fun, "()`: `category_labels` must have one label for each of ",
         "the ", length(cats), " categories (", min(cats), " to ", max(cats),
         ").", call. = FALSE)
  }
  if (is.null(min_label)) min_label <- if (by_item) 0.15 else 0.06

  panel <- if (by_item) d$item else factor(rep("all", nrow(d)))
  pd <- as.data.frame(table(cat = factor(d$y, levels = cats),
                            facet = d$facet, panel = panel),
                      responseName = "n", stringsAsFactors = FALSE)
  total <- stats::ave(pd$n, pd$facet, pd$panel, FUN = sum)
  pd$x <- if (percent) ifelse(total > 0, pd$n / total, 0) else pd$n
  width <- if (percent) 1 else max(total)
  pd$label <- if (percent) paste0(round(100 * pd$x), "%") else pd$n
  pd$label[pd$n == 0 | pd$x / width < min_label] <- ""
  pd$facet <- factor(pd$facet, levels = rev(levels(d$facet)))
  pd$panel <- factor(pd$panel, levels = levels(panel))
  # Lowest category to the left, as in plot_stackedbars()
  pd$cat <- factor(pd$cat, levels = rev(cats))
  fills <- scales::viridis_pal(end = viridis_end, direction = -1,
                               option = viridis_option)(length(cats))
  names(fills) <- levels(pd$cat)
  pd$text_col <- .contrast_text_color(fills[as.character(pd$cat)])

  differ <- .facet_differ(d, by_item)
  caption <- if (any(differ)) {
    same <- if (all(differ)) {
      "persons and items"
    } else if (differ[["items"]]) {
      "items for each person"
    } else if (by_item) {
      "persons on each item"
    } else {
      "persons"
    }
    .wrap_caption("Not all levels of ", facet_name, " rated the same ", same,
                  ", so differences between them can also be differences ",
                  "between ", paste(names(differ)[differ], collapse = " or "),
                  ".")
  }
  p <- ggplot2::ggplot(pd, ggplot2::aes(x = .data$x, y = .data$facet,
                                        fill = .data$cat)) +
    ggplot2::geom_col(width = 0.8) +
    # group keeps the stacking order, which the text colour would change
    ggplot2::geom_text(ggplot2::aes(label = .data$label,
                                    colour = .data$text_col,
                                    group = .data$cat),
                       position = ggplot2::position_stack(vjust = 0.5),
                       size = text_size) +
    ggplot2::scale_colour_identity() +
    ggplot2::scale_fill_manual(
      "Response\ncategory", values = fills,
      labels = stats::setNames(rev(labs), rev(as.character(cats))),
      guide = ggplot2::guide_legend(reverse = TRUE)
    ) +
    ggplot2::labs(
      title = paste("Category use by", facet_name),
      x = if (percent) "Percent of ratings" else "Number of ratings",
      y = NULL, caption = caption
    ) +
    ggplot2::theme_bw() +
    ggplot2::theme(panel.spacing.x = ggplot2::unit(0.9, "cm")) +
    .erb_caption_theme()
  if (percent) {
    p <- p + ggplot2::scale_x_continuous(
      labels = function(x) paste0(100 * x, "%"),
      breaks = if (by_item) c(0, 0.5, 1) else seq(0, 1, 0.25),
      expand = ggplot2::expansion(0.01)
    )
  }
  if (by_item) p <- p + ggplot2::facet_wrap(~panel, ncol = ncol)
  p
}

#' Plot Item Profiles by Rater
#'
#' Shows for each rater (or element of another facet) which items got higher
#' or lower ratings than that rater's other items, compared with the average
#' of all raters. A rater whose line departs from the average line at one
#' item rated that item differently from the other raters.
#'
#' @inheritParams facet_descriptives
#' @param ncol Number of columns of panels.
#'
#' @return A \code{\link[ggplot2]{ggplot}} object. Its \code{data} has one
#'   row per item and facet element, with the mean rating (\code{mean}), the
#'   number of ratings (\code{n}), the mean minus the element's own mean
#'   over its items (\code{deviation}), and the same for the average of all
#'   elements (\code{average}). Items that an element did not rate have
#'   \code{n = 0} and \code{NA}.
#'
#' @details
#' The mean over the rater's items is subtracted, which removes the rater's
#' overall level: both the severity of the rater and the locations of the
#' persons the rater rated. The profile can therefore also be used in nested
#' designs, where each person has one rater. The removal is approximate,
#' since differences between items are smaller when many ratings are in the
#' lowest or highest category.
#'
#' The comparison requires that a rater rated the same persons on all of the
#' rater's items. Otherwise differences between items can be differences
#' between persons, and a message says so. When a rater did not rate all
#' items, the average line in that panel covers the rater's items only. It
#' is based on the item effects of an additive item + rater model for the
#' item means, with equal weight for each mean. The lines have gaps at items
#' the rater did not rate.
#'
#' An item that only one rater rated cannot be compared with other raters,
#' and neither can the items of a rater who has at most one item in common
#' with the others. The average is then left out (\code{NA}), and a message
#' and the caption say so.
#'
#' With few ratings per item and rater, the lines differ by chance. Use
#' \code{\link{interaction_statistic}} to test for rater x item bias.
#'
#' @seealso \code{\link{facet_descriptives}},
#'   \code{\link{interaction_statistic}}
#'
#' @examples
#' # Each rater rates 20 persons of their own. R2 is severe on i3
#' set.seed(1)
#' d <- expand.grid(id = 1:60, item = c("i1", "i2", "i3", "i4"))
#' d$rater <- paste0("R", (d$id - 1) %/% 20 + 1)
#' theta <- rnorm(60)
#' bias <- ifelse(d$rater == "R2" & d$item == "i3", 1.5, 0)
#' d$rating <- 1 + rbinom(nrow(d), 3, plogis(theta[d$id] - bias))
#'
#' plot_facet_profile(d, facet_var = rater, response_var = rating)
#'
#' @importFrom rlang .data
#' @export
plot_facet_profile <- function(data, facet_var, response_var,
                               item_var = item, person_var = id,
                               ncol = NULL) {
  fun <- "plot_facet_profile"
  .need_facet_args(missing(facet_var), missing(response_var), fun)
  facet_name <- rlang::as_name(rlang::enquo(facet_var))
  d <- .facet_long(data, facet_name,
                   rlang::as_name(rlang::enquo(response_var)),
                   rlang::as_name(rlang::enquo(item_var)),
                   rlang::as_name(rlang::enquo(person_var)), fun)
  if (nlevels(d$item) < 2L) {
    stop("`", fun, "()`: at least two items are needed.", call. = FALSE)
  }

  # Did each element rate all its persons on all its items?
  n_items <- colSums(table(d$item, d$facet) > 0)
  n_persons <- colSums(.facet_design(d)$rated)
  uneven <- names(n_items)[table(d$facet) < n_items * n_persons]
  if (length(uneven)) {
    message("`", fun, "()`: some persons were not rated on all items by ",
            facet_name, " ", paste(uneven, collapse = ", "), ". Differences ",
            "between items can there also be differences between persons.")
  }

  pd <- .facet_profile(d)
  alone <- unique(as.character(pd$facet[pd$n > 0 & is.na(pd$average)]))
  if (length(alone)) {
    message("`", fun, "()`: the average is left out for some or all items of ",
            facet_name, " ", paste(alone, collapse = ", "), ", because too ",
            "few items were also rated by others.")
  }
  col <- c("Average" = "grey45", "This one" = "#0072B2")
  names(col) <- c("Average of all", paste("This", facet_name))
  key <- names(col)
  ggplot2::ggplot(pd, ggplot2::aes(x = .data$item, group = 1)) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey75", linewidth = 0.4) +
    ggplot2::geom_line(ggplot2::aes(y = .data$average, colour = key[1],
                                    linetype = key[1]), linewidth = 0.8,
                       na.rm = TRUE) +
    ggplot2::geom_line(ggplot2::aes(y = .data$deviation, colour = key[2],
                                    linetype = key[2]), linewidth = 0.8,
                       na.rm = TRUE) +
    ggplot2::geom_point(ggplot2::aes(y = .data$average, colour = key[1],
                                     shape = key[1]),
                        size = 2.2, stroke = 0.9, fill = "white",
                        na.rm = TRUE) +
    ggplot2::geom_point(ggplot2::aes(y = .data$deviation, colour = key[2],
                                     shape = key[2]),
                        size = 2, na.rm = TRUE) +
    ggplot2::scale_colour_manual(NULL, values = col) +
    ggplot2::scale_linetype_manual(
      NULL, values = stats::setNames(c("22", "solid"), key)
    ) +
    ggplot2::scale_shape_manual(
      NULL, values = stats::setNames(c(21, 16), key)
    ) +
    ggplot2::facet_wrap(~facet, ncol = ncol) +
    ggplot2::labs(
      title = paste("Item profile by", facet_name), x = NULL,
      y = paste0("Item mean minus the\n", facet_name, "'s own mean"),
      caption = .wrap_caption("The overall level of each ", facet_name,
                              " is removed, so only differences between ",
                              "items remain.",
                              if (length(alone)) {
                                paste(" No average is shown where too few",
                                      "items were also rated by others.")
                              })
    ) +
    ggplot2::theme_bw() +
    ggplot2::theme(
      legend.position = "top",
      axis.text.x = ggplot2::element_text(angle = 90, vjust = 0.5,
                                          hjust = 1)
    ) +
    .erb_caption_theme()
}

# ── Helpers ─────────────────────────────────────────────────────

.need_facet_args <- function(no_facet, no_response, fun_name) {
  if (no_facet || no_response) {
    stop("`", fun_name, "()`: ",
         paste(c("`facet_var`", "`response_var`")[c(no_facet, no_response)],
               collapse = " and "),
         " must be given, for example `facet_var = rater, ",
         "response_var = rating`.", call. = FALSE)
  }
}

.wrap_caption <- function(..., width = 95) {
  paste(strwrap(paste0(...), width), collapse = "\n")
}

# Checked long data with columns person, item, facet (factors, unused levels
# dropped) and y (whole numbers). Attributes: categories (all from the
# lowest to the highest) and labels.
.facet_long <- function(data, facet_name, response_name, item_name,
                        person_name, fun_name) {
  if (!is.data.frame(data)) {
    stop("`", fun_name, "()`: `data` must be a data frame in long format, ",
         "with one row per rating.", call. = FALSE)
  }
  vars <- c(person_name, item_name, facet_name, response_name)
  absent <- setdiff(vars, names(data))
  if (length(absent)) {
    stop("`", fun_name, "()`: variable",
         if (length(absent) > 1L) "s", " not found in `data`: ",
         paste0("'", absent, "'", collapse = ", "), ".", call. = FALSE)
  }
  if (anyDuplicated(vars)) {
    stop("`", fun_name, "()`: `person_var`, `item_var`, `facet_var` and ",
         "`response_var` must be four different variables.", call. = FALSE)
  }
  y <- data[[response_name]]
  labels <- NULL
  if (is.ordered(y)) {
    labels <- levels(y)
    y <- as.integer(y)
  }
  if (!is.numeric(y) || any(!is.finite(y[!is.na(y)])) ||
      any(y != round(y), na.rm = TRUE)) {
    stop("`", fun_name, "()`: '", response_name, "' must contain whole ",
         "numbers or be an ordered factor.", call. = FALSE)
  }
  d <- data.frame(person = data[[person_name]], item = data[[item_name]],
                  facet = data[[facet_name]], y = as.numeric(y))
  no_id <- is.na(d$person) | is.na(d$item) | is.na(d$facet)
  if (any(no_id & !is.na(d$y))) {
    stop("`", fun_name, "()`: ", sum(no_id & !is.na(d$y)), " rating(s) have ",
         "a missing value in '", person_name, "', '", item_name, "' or '",
         facet_name, "'.", call. = FALSE)
  }
  d <- d[!is.na(d$y), , drop = FALSE]
  if (!nrow(d)) {
    stop("`", fun_name, "()`: '", response_name, "' has no ratings.",
         call. = FALSE)
  }
  for (v in c("person", "item", "facet")) d[[v]] <- factor(d[[v]])
  if (nlevels(d$facet) < 2L) {
    stop("`", fun_name, "()`: '", facet_name, "' must have at least two ",
         "levels with ratings.", call. = FALSE)
  }
  dup <- duplicated(d[c("person", "item", "facet")])
  if (any(dup)) {
    first <- d[which(dup)[1L], ]
    stop("`", fun_name, "()`: ", sum(dup), " row(s) repeat a ", person_name,
         " x ", item_name, " x ", facet_name, " combination (for example ",
         person_name, " '", first$person, "', ", item_name, " '", first$item,
         "', ", facet_name, " '", first$facet, "'). With another facet, such ",
         "as occasions, use one of its levels at a time.", call. = FALSE)
  }
  rownames(d) <- NULL
  cats <- if (is.null(labels)) seq(min(d$y), max(d$y)) else seq_along(labels)
  attr(d, "categories") <- cats
  attr(d, "labels") <- if (is.null(labels)) as.character(cats) else labels
  d
}

# Who was rated by whom (logical person x facet matrix), and how the design
# is connected.
.facet_design <- function(d) {
  rated <- unclass(table(d$person, d$facet)) > 0
  groups <- .person_facet_groups(d$person, d$facet)
  deficiency <- .design_rank_deficiency(d$person, d$item, d$facet)
  full <- nlevels(d$person) * nlevels(d$item) * nlevels(d$facet)
  type <- if (nrow(d) == full) {
    "crossed"
  } else if (all(rowSums(rated) == 1)) {
    "nested"
  } else if (length(groups) > 1L) {
    "disconnected"
  } else if (deficiency > 0L) {
    "items"
  } else {
    "partial"
  }
  list(rated = rated, groups = groups, deficiency = deficiency, type = type)
}

# Number of the person x item combination of each rating. Not from pasted
# labels, which can be the same for different combinations.
.facet_cell <- function(d) {
  cell <- (as.integer(d$person) - 1) * nlevels(d$item) + as.integer(d$item)
  match(cell, sort(unique(cell)))
}

# Can differences between facet elements come from the persons or the items
# they rated? Within items if by_item, else for all items together.
.facet_differ <- function(d, by_item) {
  n <- table(d$item, d$facet)
  in_cell <- tabulate(.facet_cell(d))[.facet_cell(d)]
  if (by_item) {
    on_item <- rowSums(n > 0)[as.integer(d$item)]
    return(c(persons = any(in_cell < on_item), items = FALSE))
  }
  persons <- any(table(d$person, d$facet) == 0)
  share <- prop.table(n, 2)
  items <- any(abs(share - share[, 1]) > 1e-8) ||
    (!persons && any(in_cell < nlevels(d$facet)))
  c(persons = persons, items = items)
}

# Comparison of facet elements on the same person and item, or NULL.
.facet_pairs <- function(d, facet_name, within1) {
  cell <- .facet_cell(d)
  y <- matrix(NA_real_, max(cell), nlevels(d$facet))
  y[cbind(cell, as.integer(d$facet))] <- d$y
  person <- integer(max(cell))
  person[cell] <- as.integer(d$person)
  both <- which(crossprod(!is.na(y)) > 0, arr.ind = TRUE)
  both <- both[both[, 1] < both[, 2], , drop = FALSE]
  if (!nrow(both)) return(NULL)
  both <- both[order(both[, 1], both[, 2]), , drop = FALSE]
  lev <- levels(d$facet)
  out <- do.call(rbind, lapply(seq_len(nrow(both)), function(k) {
    diff <- y[, both[k, 1]] - y[, both[k, 2]]
    ok <- !is.na(diff)
    tibble::tibble(
      a = lev[both[k, 1]], b = lev[both[k, 2]],
      n_persons = length(unique(person[ok])),
      n_ratings = sum(ok),
      mean_diff = mean(diff[ok]),
      pct_exact = 100 * mean(diff[ok] == 0),
      pct_within1 = 100 * mean(abs(diff[ok]) <= 1)
    )
  }))
  if (!within1) out$pct_within1 <- NULL
  names(out)[1:2] <- paste0(facet_name, "_", 1:2)
  out
}

# Item means per facet element, minus the element's mean over its items, and
# the average profile over the same items. Cells without ratings are NA.
.facet_profile <- function(d) {
  n <- table(item = d$item, facet = d$facet)
  all_cells <- as.data.frame(n, responseName = "n")
  all_cells$mean <- as.vector(tapply(d$y, list(d$item, d$facet), mean))
  pd <- all_cells[all_cells$n > 0, ]
  own_mean <- function(x) x - stats::ave(x, pd$facet)
  pd$deviation <- own_mean(pd$mean)
  # Item effects of the additive model. Aliased effects (NA) are set to 0:
  # the differences between the items of one element are still estimated,
  # and only these remain after centring.
  x <- cbind(stats::model.matrix(~ 0 + facet, pd),
             stats::model.matrix(~ item, pd)[, -1L, drop = FALSE])
  fit <- stats::lm.fit(x, pd$mean)
  b <- fit$coefficients
  b[is.na(b)] <- 0
  item_eff <- c(0, b[-seq_len(nlevels(pd$facet))])
  pd$average <- own_mean(unname(item_eff[as.integer(pd$item)]))
  # Leverage 1: the model reproduces this mean whatever it is, so there is
  # nothing to compare it with
  q <- qr.Q(fit$qr)[, seq_len(fit$rank), drop = FALSE]
  pd$average[rowSums(q^2) > 1 - 1e-8] <- NA
  used <- all_cells$n > 0
  all_cells$deviation <- all_cells$average <- NA_real_
  all_cells$deviation[used] <- pd$deviation
  all_cells$average[used] <- pd$average
  tibble::as_tibble(all_cells[c("facet", "item", "n", "mean", "deviation",
                                "average")])
}
