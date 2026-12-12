test_that("sample_random() returns valid, reproducible samples", {
  set.seed(1234)
  x <- matrix(rnorm(400), ncol = 2)

  take <- sample_random(x, 50)
  expect_length(take, 50)
  expect_false(anyDuplicated(take) > 0)
  expect_true(all(take %in% 1:200))
  expect_equal(take, sort(take))

  set.seed(1); a <- sample_random(x, 50)
  set.seed(1); b <- sample_random(dist(x), 50)
  expect_identical(a, b)

  expect_identical(sample_random(x, 200), 1:200)
  expect_identical(sample_random(dist(x), 500), 1:200)

  expect_error(sample_random(x, 1))
})

test_that("sample_mmrs() returns valid, reproducible samples", {
  set.seed(1234)
  x <- matrix(rnorm(400), ncol = 2)

  take <- sample_mmrs(x, 50)
  expect_length(take, 50)
  expect_false(anyDuplicated(take) > 0)
  expect_true(all(take %in% 1:200))
  expect_equal(take, sort(take))

  # reproducible with a seed
  set.seed(1); a <- sample_mmrs(x, 50)
  set.seed(1); b <- sample_mmrs(x, 50)
  expect_identical(a, b)

  # all objects if the sample is not smaller than the data
  expect_identical(sample_mmrs(x, 200), 1:200)
  expect_identical(sample_mmrs(x, 500), 1:200)

  # k is limited by the sample size
  expect_length(sample_mmrs(x, 5, k = 50), 5)
  expect_length(sample_mmrs(x, 10, k = 10), 10)

  expect_error(sample_mmrs(x, 1))
  expect_error(sample_mmrs(x, 10, k = 0))
  expect_error(sample_mmrs(x, 10, dist_measure = "canberra"), "supports")
  expect_error(sample_mmrs(x, 10, dist_measure = function(x) dist(x)), "supports")
})

test_that("sample_mmrs() is the same for dist objects and data", {
  set.seed(1234)
  x <- matrix(rnorm(300), ncol = 3)
  for (m in c("euclidean", "manhattan", "maximum")) {
    set.seed(5); a <- sample_mmrs(x, 30, dist_measure = m)
    set.seed(5); b <- sample_mmrs(dist(x, method = m), 30)
    expect_identical(a, b, info = m)
  }
  # data frames
  set.seed(5); a <- sample_mmrs(as.data.frame(x), 30)
  set.seed(5); expect_identical(a, sample_mmrs(x, 30))
})

test_that("sample_mmrs() keeps outliers and small clusters", {
  set.seed(1234)
  # one big cluster and 3 far away objects
  x <- rbind(matrix(rnorm(2000, sd = .1), ncol = 2),
    matrix(c(10, 10, -10, 10, 10, -10), ncol = 2, byrow = TRUE))
  far <- 1001:1003

  # MMRS with k = 5 distinguished objects always finds the 3 outliers
  for (i in 1:5) {
    take <- sample_mmrs(x, 20, k = 5)
    expect_true(all(far %in% take))
  }
  # random sampling of 20 almost never does
  hits <- replicate(50, all(far %in% sample.int(1003, 20)))
  expect_lt(mean(hits), .05)
})

test_that("sample_mmrs() handles identical objects", {
  x <- matrix(0, nrow = 30, ncol = 2)
  take <- sample_mmrs(x, 10, k = 3)
  expect_length(take, 10)
  expect_false(anyDuplicated(take) > 0)
})

test_that("plots accept sample_method = 'mmrs'", {
  set.seed(1234)
  x <- matrix(rnorm(300), ncol = 2)
  d <- dist(x)
  pdf(NULL); on.exit(dev.off())

  r <- suppressMessages(VAT(x, sample = 40, sample_method = "mmrs"))
  expect_length(r$sample, 40)
  r <- suppressMessages(iVAT(d, sample = 40, sample_method = "MMRS"))
  expect_length(r$sample, 40)
  r <- suppressMessages(profile_plot(x, sample = 40, sample_method = "mmrs"))
  expect_length(r$sample, 40)
  r <- suppressMessages(order_plot(x, sample = 40, sample_method = "mmrs"))
  expect_length(r$sample, 40)
  r <- suppressMessages(order_plot(d, sample = 40, sample_method = "mmrs"))
  expect_length(r$sample, 40)
  r <- suppressMessages(copheneticVAT(x, sample = 40, sample_method = "mmrs"))
  expect_length(r$sample, 40)
  a <- suppressMessages(dissplot(x, sample = 40, sample_method = "mmrs"))
  expect_equal(attr(a$x_reordered, "Size"), 40)

  expect_message(VAT(x, sample = 40, sample_method = "mmrs"), "MMRS")
  expect_message(VAT(x, sample = 40), "random sample")
  expect_error(VAT(x, sample = 40, sample_method = "x"), "random")

  # no sampling needed
  expect_no_message(VAT(x, sample = 500, sample_method = "mmrs"))

  # a custom distance function needs random sampling
  expect_error(VAT(x, sample = 40, sample_method = "mmrs",
    dist_measure = function(x) dist(x)), "supports")

  skip_if_not_installed("ggplot2")
  expect_no_error(suppressMessages(ggVAT(x, sample = 40, sample_method = "mmrs")))
  expect_no_error(suppressMessages(ggdissplot(x, sample = 40, sample_method = "mmrs")))
  expect_no_error(suppressMessages(ggorder_plot(x, sample = 40, sample_method = "mmrs")))
  expect_no_error(suppressMessages(ggprofile_plot(x, sample = 40, sample_method = "mmrs")))
  expect_no_error(suppressMessages(ggcopheneticVAT(x, sample = 40, sample_method = "mmrs")))
})
test_that("sample_kmeans() returns representative objects", {
  set.seed(1234)
  x <- matrix(rnorm(2000), ncol = 2)

  take <- sample_kmeans(x, 50)
  expect_lte(length(take), 50)
  expect_gt(length(take), 40)
  expect_false(anyDuplicated(take) > 0)
  expect_true(all(take %in% 1:1000))
  expect_equal(take, sort(take))

  # reproducible with a seed
  set.seed(1); a <- sample_kmeans(x, 50)
  set.seed(1); b <- sample_kmeans(x, 50)
  expect_identical(a, b)

  # data frames
  set.seed(1); expect_identical(sample_kmeans(as.data.frame(x), 50), a)

  # all objects if the sample is not smaller than the data
  expect_identical(sample_kmeans(x, 1000), 1:1000)
  expect_identical(sample_kmeans(x, 5000), 1:1000)

  # the sample spreads over the data: every object is close to a sampled object
  d_to_sample <- apply(as.matrix(dist(x))[, take], 1, min)
  set.seed(1)
  rnd <- sample.int(1000, length(take))
  d_to_random <- apply(as.matrix(dist(x))[, rnd], 1, min)
  expect_lt(mean(d_to_sample), mean(d_to_random))

  expect_error(sample_kmeans(dist(x), 50), "dist")
  expect_error(sample_kmeans(x, 1))
  x[1, 1] <- NA
  expect_error(sample_kmeans(x, 50), "missing")
})

test_that("sample_kmeans() handles duplicated objects", {
  x <- rbind(matrix(0, 50, 2), matrix(1, 50, 2), matrix(2, 50, 2))
  # only 3 distinct objects
  expect_identical(sample_kmeans(x, 10), c(1L, 51L, 101L))

  set.seed(1)
  x <- rbind(x, matrix(rnorm(40), ncol = 2))
  take <- sample_kmeans(x, 10)
  expect_lte(length(take), 10)
})

test_that("plots accept sample_method = 'kmeans' only for Euclidean data", {
  set.seed(1234)
  x <- matrix(rnorm(300), ncol = 2)
  d <- dist(x)
  pdf(NULL); on.exit(dev.off())

  r <- suppressMessages(VAT(x, sample = 30, sample_method = "kmeans"))
  expect_lte(length(r$sample), 30)
  expect_gt(length(r$sample), 20)
  expect_message(VAT(x, sample = 30, sample_method = "kmeans"), "k-means")
  r <- suppressMessages(profile_plot(x, sample = 30, sample_method = "kmeans"))
  expect_lte(length(r$sample), 30)
  r <- suppressMessages(order_plot(x, sample = 30, sample_method = "KMeans"))
  expect_lte(length(r$sample), 30)
  a <- suppressMessages(dissplot(x, sample = 30, sample_method = "kmeans"))
  expect_lte(attr(a$x_reordered, "Size"), 30)

  # no sampling needed
  expect_no_message(VAT(x, sample = 500, sample_method = "kmeans"))

  # not available for dist objects or other distance measures
  expect_error(VAT(d, sample = 30, sample_method = "kmeans"), "data matrix")
  expect_error(VAT(x, sample = 30, sample_method = "kmeans",
    dist_measure = "manhattan"), "Euclidean")
  expect_error(VAT(x, sample = 30, sample_method = "kmeans",
    dist_measure = function(x) dist(x)), "Euclidean")
  expect_error(VAT(x, sample = 30, sample_method = "x"), "kmeans")
})
test_that("sample_d2() returns valid, reproducible samples", {
  set.seed(1234)
  x <- matrix(rnorm(400), ncol = 2)

  take <- sample_d2(x, 50)
  expect_length(take, 50)
  expect_false(anyDuplicated(take) > 0)
  expect_true(all(take %in% 1:200))
  expect_equal(take, sort(take))

  set.seed(1); a <- sample_d2(x, 50)
  set.seed(1); b <- sample_d2(x, 50)
  expect_identical(a, b)

  expect_identical(sample_d2(x, 200), 1:200)
  expect_identical(sample_d2(x, 500), 1:200)

  expect_error(sample_d2(x, 1))
  expect_error(sample_d2(x, 10, dist_measure = "canberra"), "supports")
})

test_that("sample_d2() is the same for dist objects and data", {
  set.seed(1234)
  x <- matrix(rnorm(300), ncol = 3)
  for (m in c("euclidean", "manhattan", "maximum")) {
    set.seed(5); a <- sample_d2(x, 30, dist_measure = m)
    set.seed(5); b <- sample_d2(dist(x, method = m), 30)
    expect_identical(a, b, info = m)
  }
})

test_that("sample_d2() favors distant objects", {
  set.seed(1234)
  # one big cluster and 3 far away objects
  x <- rbind(matrix(rnorm(2000, sd = .1), ncol = 2),
    matrix(c(10, 10, -10, 10, 10, -10), ncol = 2, byrow = TRUE))
  far <- 1001:1003

  hits <- replicate(30, all(far %in% sample_d2(x, 20)))
  expect_gt(mean(hits), .9)
  hits <- replicate(50, all(far %in% sample.int(1003, 20)))
  expect_lt(mean(hits), .05)
})

test_that("sample_d2() handles identical objects", {
  x <- rbind(matrix(0, nrow = 20, ncol = 2), matrix(1, nrow = 20, ncol = 2))
  take <- sample_d2(x, 10)
  expect_length(take, 10)
  expect_false(anyDuplicated(take) > 0)
})

test_that("plots accept sample_method = 'd2'", {
  set.seed(1234)
  x <- matrix(rnorm(300), ncol = 2)
  d <- dist(x)
  pdf(NULL); on.exit(dev.off())

  r <- suppressMessages(VAT(x, sample = 40, sample_method = "d2"))
  expect_length(r$sample, 40)
  r <- suppressMessages(iVAT(d, sample = 40, sample_method = "D2"))
  expect_length(r$sample, 40)
  r <- suppressMessages(profile_plot(x, sample = 40, sample_method = "d2"))
  expect_length(r$sample, 40)
  r <- suppressMessages(order_plot(d, sample = 40, sample_method = "d2"))
  expect_length(r$sample, 40)
  r <- suppressMessages(copheneticVAT(x, sample = 40, sample_method = "d2"))
  expect_length(r$sample, 40)
  a <- suppressMessages(dissplot(x, sample = 40, sample_method = "d2"))
  expect_equal(attr(a$x_reordered, "Size"), 40)

  expect_message(VAT(x, sample = 40, sample_method = "d2"), "D2")
  expect_no_message(VAT(x, sample = 500, sample_method = "d2"))
  expect_error(VAT(x, sample = 40, sample_method = "d2",
    dist_measure = function(x) dist(x)), "supports")

  skip_if_not_installed("ggplot2")
  expect_no_error(suppressMessages(ggVAT(x, sample = 40, sample_method = "d2")))
  expect_no_error(suppressMessages(ggdissplot(x, sample = 40, sample_method = "d2")))
})
