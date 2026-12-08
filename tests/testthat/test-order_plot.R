test_that("order_plot() works", {
  set.seed(1234)
  x <- rbind(matrix(rnorm(40, 0, .3), ncol = 2), matrix(rnorm(40, 5, .3), ncol = 2))
  d <- dist(x)
  pdf(NULL)
  on.exit(dev.off())

  # 2 columns: plotted as they are
  r <- order_plot(x, order = "TSP")
  expect_equal(r$coordinates, unname(x))
  expect_setequal(r$order, 1:40)

  # dist: MDS
  r <- order_plot(d, order = "OLO")
  expect_equal(dim(r$coordinates), c(40L, 2L))
  expect_equal(abs(unname(dist(r$coordinates))), abs(unname(d)), tolerance = 1e-6, ignore_attr = TRUE)

  # more than 2 columns: PCA
  x5 <- cbind(x, matrix(rnorm(120, sd = .1), ncol = 3))
  r <- order_plot(x5)
  expect_equal(dim(r$coordinates), c(40L, 2L))

  # existing order, options
  o <- seriate(d, "GW")
  r <- order_plot(d, order = o, line_args = list(col = "blue", lwd = 2), main = "x")
  expect_equal(r$order, as.integer(get_order(o)))
  expect_no_error(order_plot(x, order = 40:1))
  expect_error(order_plot(d, order = 1:10))
  expect_error(order_plot(1:10))
  expect_error(order_plot(x, order = c("a", "b")))

  # sampling
  expect_equal(nrow(order_plot(x, sample = 20)$coordinates), 20L)
})

test_that("ggorder_plot() works", {
  skip_if_not_installed("ggplot2")
  set.seed(1234)
  x <- rbind(matrix(rnorm(40, 0, .3), ncol = 2), matrix(rnorm(40, 5, .3), ncol = 2))
  d <- dist(x)

  o <- seriate(d, "OLO")
  g <- ggorder_plot(x, order = o)
  expect_s3_class(g, "ggplot")
  expect_no_error(ggplot2::ggplot_build(g))
  # the path layer follows the order
  path <- ggplot2::layer_data(g, 1)
  expect_equal(nrow(path), 40L)
  expect_equal(path$x, x[as.integer(get_order(o)), 1])

  expect_s3_class(ggorder_plot(d, order = "OLO", line_args = list(color = "blue"), size = 2), "ggplot")
  expect_error(ggorder_plot(d, order = 1:10))
})

test_that("order_plot() reports the explained variance", {
  skip_if_not_installed("ggplot2")
  set.seed(1234)
  x <- matrix(rnorm(300), ncol = 3)
  x[, 1] <- x[, 1] * 5
  pdf(NULL)
  on.exit(dev.off())

  # PCA
  r <- order_plot(x)
  ev <- prcomp(x)$sdev^2
  expect_equal(r$explained, sum(ev[1:2]) / sum(ev))

  # MDS of Euclidean distances gives the same value
  expect_equal(order_plot(dist(x))$explained, r$explained)

  # no projection for 2 columns
  expect_true(is.na(order_plot(x[, 1:2])$explained))

  # subtitle in the ggplot
  g <- ggorder_plot(x)
  expect_match(g$labels$subtitle, "Explained variance: \\d+\\.\\d%")
  expect_null(ggorder_plot(x[, 1:2])$labels$subtitle)
})

test_that("order_plot() returns the sample and order", {
  set.seed(1234)
  x <- matrix(rnorm(200), ncol = 2)
  pdf(NULL)
  on.exit(dev.off())

  r <- order_plot(x[, 1:2], order = "OLO")
  expect_named(r, c("coordinates", "order", "sample", "explained"))
  expect_equal(r$sample, 1:100)

  expect_message(r <- order_plot(x, sample = 30), "random sample")
  expect_length(r$sample, 30L)
  expect_equal(r$coordinates, unname(x[r$sample, ]))
  expect_equal(nrow(r$coordinates), 30L)
  # order in terms of the rows of x
  expect_length(r$sample[r$order], 30L)

  d <- dist(x)
  expect_message(r <- order_plot(d, sample = 20), "random sample")
  expect_length(r$sample, 20L)
})
