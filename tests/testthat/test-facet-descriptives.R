# Tests for facet_descriptives() and the plots of raw many-facet data.

fd_data <- function(persons_by_rater, items = c("i1", "i2", "i3")) {
  d <- do.call(rbind, lapply(names(persons_by_rater), function(r) {
    expand.grid(id = persons_by_rater[[r]], item = items, rater = r,
                stringsAsFactors = FALSE)
  }))
  d$rating <- rep(c(1, 3, 2, 4, 2), length.out = nrow(d))
  d
}
partial <- fd_data(list(R1 = 1:6, R2 = 4:9, R3 = c(8:12)))
nested <- fd_data(list(R1 = 1:4, R2 = 5:8, R3 = 9:12))
val <- function(res, pattern) {
  res$design$value[grepl(pattern, res$design$statistic)]
}
fd <- function(d) facet_descriptives(d, rater, rating)

test_that("the design type is identified", {
  type <- function(d) .facet_design(
    .facet_long(d, "rater", "rating", "item", "id", "t"))$type
  expect_equal(type(partial), "partial")
  expect_equal(type(nested), "nested")
  expect_equal(type(fd_data(list(R1 = 1:5, R2 = 1:5))), "crossed")
  expect_equal(type(fd_data(list(R1 = 1:5, R2 = 1:5, R3 = 6:9, R4 = 6:9))),
               "disconnected")
  # Same persons, but each rater has items of their own
  own <- subset(fd_data(list(R1 = 1:5, R2 = 1:5), paste0("i", 1:4)),
                (rater == "R1") == (item %in% c("i1", "i2")))
  expect_equal(type(own), "items")
})

test_that("design table counts persons, links and empty cells", {
  res <- fd(partial)
  expect_equal(val(res, "^Persons$"), "12")
  expect_equal(val(res, "2 or more"), "5 (42%)")
  expect_equal(val(res, "Pairs of"), "2 of 3")
  expect_equal(val(res, "Groups of"), "1")
  expect_equal(val(res, "Missing links"), "0")
  expect_equal(val(res, "without ratings"), "0 of 9")
  res <- fd(subset(partial, !(rater == "R3" & item == "i1")))
  expect_equal(val(res, "without ratings"), "1 of 9")
})

test_that("facets table matches direct calculation", {
  d <- partial
  d$rating[d$rater == "R2" & d$rating == 4] <- 3
  f <- fd(d)$facets
  y <- d$rating[d$rater == "R2"]
  r2 <- f[f$rater == "R2", ]
  expect_equal(r2$mean, mean(y))
  expect_equal(r2$sd, sd(y))
  expect_equal(r2$pct_lowest, 100 * mean(y == 1))
  expect_equal(r2$unused, "4")
  expect_equal(f$unused[1], "none")
  expect_equal(f$pct_shared, 100 * c(3 / 6, 5 / 6, 2 / 5))
})

test_that("pairs match a merge of the data, in any row order", {
  set.seed(1)
  p <- fd(partial[sample(nrow(partial)), ])$pairs
  expect_equal(paste(p$rater_1, p$rater_2), c("R1 R2", "R2 R3"))
  m <- merge(subset(partial, rater == "R1"), subset(partial, rater == "R2"),
             by = c("id", "item"))
  diff <- m$rating.x - m$rating.y
  expect_equal(p$n_persons[1], 3L)
  expect_equal(p$n_ratings[1], 9L)
  expect_equal(p$mean_diff[1], mean(diff))
  expect_equal(p$pct_exact[1], 100 * mean(diff == 0))
  expect_equal(p$pct_within1[1], 100 * mean(abs(diff) <= 1))
})

test_that("nested data give no pairs, dichotomous data no pct_within1", {
  expect_message(res <- fd(nested), "`pairs` is NULL")
  expect_null(res$pairs)
  d <- partial
  d$rating <- as.integer(d$rating > 2)
  expect_false("pct_within1" %in% names(fd(d)$pairs))
})

test_that("input: missing ratings, ordered factors, other names, errors", {
  # A person whose ratings from R2 are all missing is not shared
  d <- partial
  d$rating[d$rater == "R2" & d$id == 4] <- NA
  expect_equal(fd(d)$pairs$n_persons[1], 2L)

  o <- partial
  o$rating <- factor(o$rating, levels = 1:5, ordered = TRUE)
  expect_equal(fd(o)$facets$mean, fd(partial)$facets$mean)
  expect_true(all(grepl("5", fd(o)$facets$unused)))

  n <- setNames(partial, c("pid", "crit", "judge", "score"))
  res <- facet_descriptives(n, judge, score, item_var = crit,
                            person_var = pid)
  expect_equal(names(res$facets)[1], "judge")

  expect_error(facet_descriptives(partial, rater), "`response_var` must be")
  expect_error(facet_descriptives(partial, judge, rating), "'judge'")
  expect_error(fd(rbind(partial, partial[1, ])), "repeat a id x item x rater")
  expect_error(fd(subset(partial, rater == "R1")), "at least two levels")
  d <- partial
  d$rating <- d$rating + 0.5
  expect_error(fd(d), "whole numbers")
  d <- partial
  d$rater[1] <- NA
  expect_error(fd(d), "missing value")
})

test_that("plot_facet_design shows shared persons, or a map when nested", {
  p <- plot_facet_design(partial, rater, rating)
  n <- p$data
  expect_equal(n$n[n$a == "R1" & n$b == "R2"], 3)
  expect_equal(n$n[n$a == "R1" & n$b == "R3"], 0)
  expect_equal(n$n[n$a == "R2" & n$b == "R2"], 6)
  expect_no_error(ggplot2::ggplotGrob(p))
  p <- plot_facet_design(nested, rater, rating)
  expect_equal(p$labels$title, "Who rated whom")
  expect_equal(nrow(p$data), 12)
  expect_match(p$labels$caption, "No person was rated by more than one")
  # No links to colour
  expect_no_error(ggplot2::ggplotGrob(
    plot_facet_design(nested, rater, rating, type = "shared")))
})

test_that("plot_facet_categories puts each label in its own segment", {
  for (percent in c(TRUE, FALSE)) {
    p <- plot_facet_categories(partial, rater, rating, percent = percent,
                               min_label = 0)
    bars <- ggplot2::layer_data(p, 1)
    text <- ggplot2::layer_data(p, 2)
    text <- text[text$label != "", ]
    m <- match(paste(text$y, round(text$x, 6)),
               paste(bars$y, round((bars$xmin + bars$xmax) / 2, 6)))
    expect_false(anyNA(m))
    w <- (bars$xmax - bars$xmin)[m]
    expect_equal(text$label,
                 if (percent) paste0(round(100 * w), "%") else
                   as.character(round(w)))
    expect_equal(text$colour, .contrast_text_color(bars$fill[m]))
  }
  expect_match(p$labels$caption, "differences between persons",
               fixed = FALSE)
  crossed <- plot_facet_categories(fd_data(list(R1 = 1:5, R2 = 1:5)), rater,
                                   rating, by_item = TRUE)
  expect_null(crossed$labels$caption)
  expect_error(plot_facet_categories(partial, rater, rating,
                                     category_labels = c("a", "b")),
               "one label for each of the 4")
})

test_that("item profile removes the rater's level", {
  d <- nested
  p1 <- plot_facet_profile(d, rater, rating)$data
  d$rating[d$rater == "R2"] <- d$rating[d$rater == "R2"] + 1
  p2 <- plot_facet_profile(d, rater, rating)$data
  expect_equal(p1$deviation, p2$deviation)
  # Complete data: the average line is the mean deviation per item
  expect_equal(p1$average, ave(p1$deviation, p1$item))
})

test_that("a rater without some items is compared on the rater's own items", {
  # Additive means: every rater follows the average line, also R3 with two
  # of the four items
  eff <- c(i1 = 0, i2 = 1, i3 = 2, i4 = 4)
  d <- fd_data(list(R1 = 1:4, R2 = 5:8, R3 = 9:12), names(eff))
  d <- subset(d, rater != "R3" | item %in% c("i3", "i4"))
  d$rating <- eff[d$item] + (d$rater == "R2") + 1
  p <- plot_facet_profile(d, rater, rating)$data
  expect_equal(p$average, p$deviation)
  # Items R3 did not rate are kept as NA, so that the lines break
  expect_equal(p$deviation[p$facet == "R3"], c(NA, NA, -1, 1))
  expect_equal(p$n[p$facet == "R3"], c(0, 0, 4, 4))
  # Raters with no items in common have nothing to be compared with
  d <- subset(d, rater == "R3" | (rater == "R1" & item %in% c("i1", "i2")))
  expect_message(p <- plot_facet_profile(d, rater, rating), "rater R1, R3,")
  expect_true(all(is.na(p$data$average)))
  expect_no_warning(ggplot2::ggplotGrob(p))
})

test_that("an item with one rater has no average", {
  d <- subset(fd_data(list(R1 = 1:5, R2 = 1:5, R3 = 1:5), paste0("i", 1:4)),
              rater == "R3" | item != "i4")
  expect_message(p <- plot_facet_profile(d, rater, rating), "rater R3,")
  expect_match(gsub("\\s+", " ", p$labels$caption), "No average is shown")
  p <- p$data
  rated <- p[p$n > 0, ]
  expect_equal(is.na(rated$average), rated$item == "i4")
  expect_false(anyNA(rated$deviation))
})

test_that("averages have points, also between two gaps", {
  d <- subset(fd_data(list(R1 = 1:5, R2 = 1:5, R3 = 1:5)),
              rater != "R2" | item != "i2")
  p <- plot_facet_profile(d, rater, rating)
  pts <- ggplot2::layer_data(p, 4)
  expect_true(all(pts$shape == 21))
  r2 <- pts[pts$PANEL == 2 & !is.na(pts$y), ]
  expect_equal(as.numeric(r2$x), c(1, 3))
  expect_equal(sum(!is.na(pts$y)), 8)
  expect_no_match(gsub("\\s+", " ", p$labels$caption), "No average")
  expect_no_warning(ggplot2::ggplotGrob(p))
})

test_that("pairs keep combinations whose pasted labels are the same", {
  d <- expand.grid(id = c("1", "1.1"), item = c("1", "1.1", "2"),
                   rater = c("R1", "R2"), stringsAsFactors = FALSE)
  d$rating <- c(1, 2, 3, 4, 1, 2, 1, 2, 1, 3, 1, 2)
  p <- fd(d)$pairs
  expect_equal(p$n_ratings, 6L)
  expect_equal(p$mean_diff, mean(d$rating[1:6] - d$rating[7:12]))
})

test_that("incomplete designs are not shown as 100%, or as 0%", {
  d <- fd_data(list(R1 = 1:200, R2 = 1:200))
  expect_equal(val(fd(d), "^Observed"), "100%")
  expect_equal(val(fd(d[-1, ]), "^Observed"), "> 99%")
  d <- fd_data(list(R1 = 1:300, R2 = 300:600))
  expect_equal(val(fd(d), "2 or more"), "1 (< 1%)")
})

test_that("captions say when raters rated different items", {
  cap <- function(p) gsub("\n", " ", p$labels$caption)
  full <- fd_data(list(R1 = 1:5, R2 = 1:5), paste0("i", 1:4))
  own <- subset(full, (rater == "R1") == (item %in% c("i1", "i2")))
  expect_match(cap(plot_facet_design(own, rater, rating)),
               "only observed together")
  expect_match(cap(plot_facet_design(full, rater, rating)),
               "All levels of rater are linked")
  bars <- function(d, ...) cap(plot_facet_categories(d, rater, rating, ...))
  expect_match(bars(own), "same items for each person.*between items\\.")
  # One rater per item: nothing to compare within items
  expect_length(bars(own, by_item = TRUE), 0)
  # The same person x item combination missing for both raters
  expect_length(bars(subset(full, !(id == 1 & item == "i1"))), 0)
  one <- full[-1, ]
  expect_match(bars(one), "between items\\.")
  expect_match(bars(one, by_item = TRUE), "persons on each item.*persons\\.")
  expect_match(bars(subset(own, rater == "R1" | id > 1)),
               "between persons or items\\.")
})

test_that("plot_facet_profile notes persons not rated on all items", {
  expect_message(plot_facet_profile(nested[-1, ], rater, rating),
                 "by rater R1\\.")
  expect_no_message(plot_facet_profile(nested, rater, rating))
})
