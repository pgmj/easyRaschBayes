test_that(".contrast_text_color picks the higher-contrast text color", {
  f <- easyRaschBayes:::.contrast_text_color
  expect_equal(f(c("white", "black", "#FDE725", "#440154")),
               c("black", "white", "black", "white"))
})

test_that("plot_bars puts counts above the bars in one dark color", {
  p <- plot_bars(phq9[, 1:4])
  ld <- ggplot2::layer_data(p, 2)
  expect_true(all(ld$colour == "grey20"))
  expect_true(all(ld$vjust == -0.4))
  expect_equal(sort(as.numeric(ld$label)),
               sort(unlist(lapply(phq9[, 1:4], function(x) {
                 as.integer(table(factor(x, levels = 0:3)))
               }), use.names = FALSE)))
})

test_that("plot_bars warns that text_y is ignored", {
  expect_warning(plot_bars(phq9[, 1:4], text_y = 6), "deprecated")
})

test_that("plot_bars uses viridis_option for the bar fill", {
  fill_d <- unique(ggplot2::layer_data(plot_bars(phq9[, 1:4]), 1)$fill)
  fill_a <- unique(ggplot2::layer_data(
    plot_bars(phq9[, 1:4], viridis_option = "A"), 1)$fill)
  expect_false(identical(fill_d, fill_a))
})

test_that("plot_stackedbars text contrasts with each segment", {
  p <- plot_stackedbars(phq9[, 1:4])
  fills <- ggplot2::layer_data(p, 1)
  texts <- ggplot2::layer_data(p, 2)
  # Text sits at the midpoint of its segment
  m <- match(paste(texts$y, round(texts$x, 6)),
             paste(fills$y, round((fills$xmin + fills$xmax) / 2, 6)))
  expect_false(anyNA(m))
  expect_equal(texts$colour,
               easyRaschBayes:::.contrast_text_color(fills$fill[m]))
  # An explicit text_color still wins
  p2 <- plot_stackedbars(phq9[, 1:4], text_color = "red")
  expect_true(all(ggplot2::layer_data(p2, 2)$colour == "red"))
})
