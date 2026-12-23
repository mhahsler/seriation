test_that("order_plot() works", {
  set.seed(1234)
  x <- rbind(matrix(rnorm(40, 0, .3), ncol = 2), matrix(rnorm(40, 5, .3), ncol = 2))
  d <- dist(x)
  pdf(NULL)
  on.exit(dev.off())

  # 2 columns: plotted as they are
  r <- order_plot(x, order = "TSP")
  expect_equal(r$coordinates, unname(x))
  expect_setequal(get_order(r$order), 1:40)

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
  # the same type as the result of seriate() including the dendrogram
  expect_s3_class(r$order, "ser_permutation")
  expect_s3_class(r$order[[1]], "ser_permutation_vector")
  expect_s3_class(r$order[[1]], "hclust")
  expect_identical(get_method(r$order[[1]]), "GW")
  expect_equal(as.integer(get_order(r$order)), as.integer(get_order(o)))
  # no dendrogram for an integer order
  expect_false(inherits(order_plot(x, order = 40:1)$order[[1]], "hclust"))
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
  expect_named(r, c("order", "coordinates", "sample", "explained", "dist_measure"))
  expect_equal(r$sample, 1:100)

  expect_message(r <- order_plot(x, sample = 30), "random sample")
  expect_length(r$sample, 30L)
  expect_equal(r$coordinates, unname(x[r$sample, ]))
  expect_equal(nrow(r$coordinates), 30L)
  # order in terms of the rows of x
  expect_length(r$sample[get_order(r$order)], 30L)

  d <- dist(x)
  expect_message(r <- order_plot(d, sample = 20), "random sample")
  expect_length(r$sample, 20L)
})

test_that("order_plot() returns the distance measure and shows a subtitle", {
  set.seed(1234)
  x <- matrix(rnorm(80), ncol = 4)
  pdf(NULL)
  on.exit(dev.off())

  expect_identical(order_plot(x)$dist_measure, "euclidean")
  expect_identical(order_plot(x, dist_measure = "manhattan")$dist_measure, "manhattan")
  # a function: the method of the returned dist object is used (or "custom")
  expect_identical(order_plot(x, dist_measure = function(x) dist(x))$dist_measure, "euclidean")
  expect_identical(order_plot(x, dist_measure = function(x) as.dist(as.matrix(dist(x))))$dist_measure, "custom")
  expect_identical(order_plot(dist(x, "manhattan"))$dist_measure, "manhattan")

  # the subtitle is drawn with mtext(): trace the calls to find the text
  texts <- function(...) {
    options(seriation_test_mtext = NULL)
    suppressMessages(trace("mtext",
      quote(options(seriation_test_mtext =
          c(getOption("seriation_test_mtext"), text))),
      where = asNamespace("graphics"), print = FALSE))
    on.exit({
      suppressMessages(untrace("mtext", where = asNamespace("graphics")))
      options(seriation_test_mtext = NULL)
    })
    order_plot(...)
    getOption("seriation_test_mtext")
  }
  expect_identical(texts(x), "Euclidean distance \u00b7 GW_single order")
  expect_identical(texts(x, order = "OLO", dist_measure = "manhattan"),
    "Manhattan distance \u00b7 OLO order")
  expect_identical(texts(x, order = 20:1), "Euclidean distance \u00b7 given order")
  expect_identical(texts(x, sub = "My subtitle"), "My subtitle")
  expect_null(texts(x, sub = ""))
})

test_that("show_direction marks the start and the end of the order", {
  set.seed(1)
  x <- matrix(rnorm(40), ncol = 2)
  pdf(NULL); on.exit(dev.off())

  expect_true("show_direction" %in% names(formals(order_plot)))
  expect_false("show_start" %in% names(formals(order_plot)))
  expect_no_error(order_plot(x, order = "Identity", show_direction = FALSE))

  # circle: points() at the first object; arrow head: arrows() to the last object
  options(os_pts = NULL, os_arr = NULL)
  on.exit(options(os_pts = NULL, os_arr = NULL), add = TRUE)
  suppressMessages(trace(graphics::points, print = FALSE, where = asNamespace("seriation"),
    tracer = quote(options(os_pts = c(getOption("os_pts"), list(list(x, ..1, list(...)$col)))))))
  suppressMessages(trace(graphics::arrows, print = FALSE, where = asNamespace("seriation"),
    tracer = quote(options(os_arr = list(c(x0, y0, x1, y1))))))
  on.exit({
    suppressMessages(untrace(graphics::points, where = asNamespace("seriation")))
    suppressMessages(untrace(graphics::arrows, where = asNamespace("seriation")))
  }, add = TRUE)

  r <- order_plot(x, order = c(5:20, 1:4))
  p <- getOption("os_pts")
  # first (large) and last (small) object are marked
  expect_length(p, 2)
  expect_equal(c(p[[1]][[1]], p[[1]][[2]]), unname(r$coordinates[5, ]))
  expect_equal(c(p[[2]][[1]], p[[2]][[2]]), unname(r$coordinates[4, ]))
  expect_equal(p[[1]][[3]], "red")
  expect_equal(getOption("os_arr")[[1]],
    c(r$coordinates[3, ], r$coordinates[4, ]))

  # the circle uses the color of the path
  options(os_pts = NULL)
  order_plot(x, order = "Identity", line_args = list(col = "blue"))
  expect_equal(getOption("os_pts")[[1]][[3]], "blue")

  options(os_pts = NULL, os_arr = NULL)
  order_plot(x, order = "Identity", show_direction = FALSE)
  expect_null(getOption("os_pts"))
  expect_null(getOption("os_arr"))

  skip_if_not_installed("ggplot2")
  p1 <- ggorder_plot(x, order = "Identity")
  p0 <- ggorder_plot(x, order = "Identity", show_direction = FALSE)
  expect_length(p1$layers, length(p0$layers) + 3L)
  expect_no_error(ggplot2::ggplot_build(p1))
})

test_that("order_plot uses sample weights for symbol size", {
  set.seed(1)
  x <- create_mixture_data(300, k = 3, sd = .5)
  cex <- NULL
  suppressMessages(trace(graphics::plot, print = FALSE, where = asNamespace("graphics"),
    tracer = quote(options(.t_cex = list(...)$cex))))
  on.exit(suppressMessages(untrace(graphics::plot, where = asNamespace("graphics"))))
  pdf(NULL)
  r <- order_plot(x, order = "TSP", sample = sample_kmeans(x, 30))
  expect_length(r$weight, 30)
  expect_length(getOption(".t_cex"), 30)
  expect_true(diff(range(getOption(".t_cex"))) > 0)
  options(.t_cex = NULL)
  r <- order_plot(x, order = "TSP", sample = sample_random(x, 30))
  expect_null(r$weight)
  expect_null(getOption(".t_cex"))
  dev.off()
})

test_that("order_plot() marks jumps and the last object", {
  set.seed(1)
  x <- create_mixture_data(60, k = 3, sd = .3, outliers = 0)
  pdf(NULL); on.exit(dev.off())
  o <- order_plot(x, order = "Identity", mark_jumps = 1)
  expect_s3_class(o, "plot_order")
  expect_no_error(order_plot(x, order = "TSP", mark_jumps = 100))
  expect_error(order_plot(x, mark_jumps = "a"), "mark_jumps")
  expect_equal(seriation:::.is_jump(cbind(c(0, 1, 5), 0), 2), c(FALSE, TRUE))
  expect_equal(seriation:::.is_jump(cbind(c(0, 1, 5), 0), NULL), c(FALSE, FALSE))
  skip_if_not_installed("ggplot2")
  expect_s3_class(ggorder_plot(x, order = "Identity", mark_jumps = 1), "ggplot")
})

test_that("order_plot() uses jump_args for jumps", {
  set.seed(1)
  x <- create_mixture_data(60, k = 3, sd = .3, outliers = 0)
  pdf(NULL); on.exit(dev.off())
  options(os_lty = NULL)
  on.exit(options(os_lty = NULL), add = TRUE)
  suppressMessages(trace(graphics::segments, print = FALSE, where = asNamespace("seriation"),
    tracer = quote(options(os_lty = c(getOption("os_lty"), as.character(lty))))))
  on.exit(suppressMessages(untrace(graphics::segments, where = asNamespace("seriation"))), add = TRUE)

  order_plot(x, order = "Identity", mark_jumps = 1, jump_args = list(lty = "dotted"),
    line_args = list(lty = "solid"))
  expect_true("dotted" %in% getOption("os_lty"))
  expect_true("solid" %in% getOption("os_lty"))

  # default is dashed
  options(os_lty = NULL)
  order_plot(x, order = "Identity", mark_jumps = 1)
  expect_true("dashed" %in% getOption("os_lty"))

  skip_if_not_installed("ggplot2")
  g <- ggorder_plot(x, order = "Identity", mark_jumps = 1,
    jump_args = list(linetype = "dotted"))
  expect_true("dotted" %in% unlist(lapply(g$layers, function(l) l$aes_params$linetype)))
  expect_no_error(ggplot2::ggplot_build(g))
})

test_that("order_plot() shows the method of a heatmap seriation of a matrix", {
  set.seed(1)
  x <- matrix(rnorm(60), nrow = 10)
  o <- seriate(x, method = "Heatmap")
  pdf(NULL); on.exit(dev.off())
  r <- order_plot(x, order = o)
  expect_identical(get_method(r$order[[1]]), "OLO_complete")
  expect_identical(get_method(profile_plot(x, order = o)$order[[1]]), "OLO_complete")
  expect_identical(seriation:::.order_method(o), "OLO_complete")
})

test_that("order_plot() does not calculate distances for data with a given order", {
  set.seed(1234)
  x <- create_mixture_data(300, k = 3, outliers = 5)
  o <- sample(300)
  pdf(NULL); on.exit(dev.off())

  sizes <- NULL
  suppressMessages(trace(stats::dist, print = FALSE, where = asNamespace("seriation"),
    tracer = quote(options(os_dist = c(getOption("os_dist"), nrow(as.matrix(x)))))))
  on.exit(suppressMessages(untrace(stats::dist, where = asNamespace("seriation"))), add = TRUE)
  on.exit(options(os_dist = NULL), add = TRUE)

  options(os_dist = NULL)
  r <- order_plot(x, order = o, sample = NULL)
  # only the first rows are used to find the name of the distance measure
  expect_true(all(getOption("os_dist") <= 2L))
  expect_identical(r$dist_measure, "euclidean")
  expect_equal(as.integer(get_order(r$order)), o)
  expect_equal(r$sample, 1:300)
  expect_no_error(ggorder_plot(x, order = o))

  # a function for the distance measure gives its name
  expect_identical(order_plot(x, order = o,
    dist_measure = function(x) dist(x, "manhattan"))$dist_measure, "manhattan")
  # invalid measures are still reported
  expect_error(order_plot(x, order = o, dist_measure = "no_measure"))
  expect_error(order_plot(x, order = 1:10), "length")
})
