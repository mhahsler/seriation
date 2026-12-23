
test_that("get_config() and plot_config() accept results of plot functions", {
  data(SupremeCourt)
  d <- as.dist(SupremeCourt)
  o <- seriate(d, "sammon")
  pdf(NULL)
  on.exit(dev.off(), add = TRUE)

  # the coordinates of order_plot() are the configuration
  r <- suppressMessages(order_plot(d, order = o, sample = NULL))
  expect_equal(get_config(r), r$coordinates)
  expect_no_error(plot_config(r))

  # the configuration of the order is used if the result contains it
  r1 <- list(order = o, coordinates = matrix(0, 9, 2))
  expect_equal(get_config(r1), get_config(o))

  r2 <- suppressMessages(order_plot(d, order = "OLO", sample = NULL))
  expect_equal(get_config(r2), r2$coordinates)
  expect_no_error(plot_config(r2))

  # other forms
  expect_no_error(plot_config(o))
  expect_no_error(plot_config(o[[1]]))
  expect_error(plot_config(seriate(d, "OLO")), "no configuration")
})
