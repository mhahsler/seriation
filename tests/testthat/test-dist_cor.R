test_that("dist_cor() calculates sqrt(2 (1 - correlation))", {
  data("Wood")
  d <- dist_cor(Wood)
  expect_s3_class(d, "dist")
  expect_equal(attr(d, "Size"), nrow(Wood))
  expect_equal(attr(d, "method"), "correlation distance")
  expect_equal(attr(d, "Labels"), rownames(Wood))

  # same as the direct calculation
  ref <- as.dist(sqrt(2 * (1 - cor(t(Wood)))))
  expect_equal(c(d), c(ref))

  # equal to the Euclidean distance of the standardized objects (scale() uses
  # the standard deviation with n - 1) divided by sqrt(n - 1)
  z <- t(scale(t(Wood)))
  expect_equal(c(d), c(dist(z)) / sqrt(ncol(Wood) - 1))

  # profiles that differ only in mean and scale have distance 0
  x <- rbind(a = 1:5, b = 2 * (1:5) + 3, c = c(5, 1, 4, 2, 3))
  d <- dist_cor(x)
  expect_lt(as.matrix(d)["a", "b"], 1e-6) # sqrt of a rounding error
  expect_gt(as.matrix(d)["a", "c"], 0)
  # perfectly negatively correlated objects have the largest distance 2
  expect_equal(c(dist_cor(rbind(1:5, 5:1))), 2)

  # data.frames and the columns (transposed data)
  expect_equal(dist_cor(as.data.frame(Wood)), dist_cor(Wood))
  expect_equal(attr(dist_cor(t(Wood)), "Size"), ncol(Wood))

  # missing x returns a function for use as dist_measure
  f <- dist_cor()
  expect_true(is.function(f))
  expect_equal(f(Wood), dist_cor(Wood))

  # errors
  expect_error(dist_cor(dist(Wood)), "data set")
  expect_error(dist_cor(matrix(letters[1:6], 2)), "numeric")
  expect_error(dist_cor(rbind(1:5, rep(1, 5), c(2, 1, 4, 3, 5))), "non-constant")
  x <- Wood
  x[1, 1] <- NA
  expect_error(dist_cor(x), "missing")
})

test_that("dist_cor() works as dist_measure", {
  data("Wood")
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())

  expect_no_error(r <- order_plot(Wood, dist_measure = dist_cor))
  expect_equal(r$dist_measure, "correlation distance")
  expect_no_error(VAT(Wood, dist_measure = dist_cor))
  expect_no_error(hmap_dist(Wood, dist_measure = dist_cor))
  expect_no_error(hmap_dendrogram(Wood, dist_measure = dist_cor))
})

test_that("dist_cor() subtitle does not repeat distance", {
  data("Wood")
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())

  expect_equal(.dist_label_sub("correlation distance"), "Correlation distance")
  expect_equal(.dist_label_sub("euclidean"), "Euclidean distance")

  texts <- mtext_texts(order_plot(Wood, dist_measure = dist_cor))
  expect_true(any(grepl("^Correlation distance ", texts)))
  expect_false(any(grepl("distance distance", texts)))
  texts <- mtext_texts(hmap_dendrogram(Wood, dist_measure = dist_cor))
  expect_true("Correlation distance \u00b7 OLO_complete order" %in% texts)
})
