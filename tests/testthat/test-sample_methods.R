test_that("sample_random() returns valid, reproducible samples", {
  set.seed(1234)
  x <- matrix(rnorm(400), ncol = 2)

  take <- sample_random(x, 50)
  expect_length(take, 50)
  expect_false(anyDuplicated(take) > 0)
  expect_true(all(take %in% 1:200))
  expect_equal(as.vector(take), sort(as.vector(take)))

  set.seed(1); a <- sample_random(x, 50)
  set.seed(1); b <- sample_random(dist(x), 50)
  expect_identical(a, b)

  expect_identical(as.vector(sample_random(x, 200)), 1:200)
  expect_warning(expect_identical(as.vector(sample_random(dist(x), 500)), 1:200), "larger than")

  expect_error(sample_random(x, 1))
  expect_identical(sample_random(x, 50, dist_measure = "manhattan") |> length(), 50L)
})

test_that("sample_mmrs() returns valid, reproducible samples", {
  set.seed(1234)
  x <- matrix(rnorm(400), ncol = 2)

  take <- sample_mmrs(x, 50)
  expect_length(take, 50)
  expect_false(anyDuplicated(take) > 0)
  expect_true(all(take %in% 1:200))
  expect_equal(as.vector(take), sort(as.vector(take)))

  # reproducible with a seed
  set.seed(1); a <- sample_mmrs(x, 50)
  set.seed(1); b <- sample_mmrs(x, 50)
  expect_identical(a, b)

  # all objects if the sample is not smaller than the data
  expect_identical(as.vector(sample_mmrs(x, 200)), 1:200)
  expect_warning(expect_identical(as.vector(sample_mmrs(x, 500)), 1:200), "larger than")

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

test_that("plots accept sample = sample_mmrs()", {
  set.seed(1234)
  x <- matrix(rnorm(300), ncol = 2)
  d <- dist(x)
  pdf(NULL); on.exit(dev.off())

  r <- suppressMessages(VAT(x, sample = sample_mmrs(x, 40)))
  expect_length(r$sample, 40)
  r <- suppressMessages(iVAT(d, sample = sample_mmrs(d, 40)))
  expect_length(r$sample, 40)
  r <- suppressMessages(profile_plot(x, sample = sample_mmrs(x, 40)))
  expect_length(r$sample, 40)
  r <- suppressMessages(order_plot(x, sample = sample_mmrs(x, 40)))
  expect_length(r$sample, 40)
  r <- suppressMessages(order_plot(d, sample = sample_mmrs(d, 40)))
  expect_length(r$sample, 40)
  r <- suppressMessages(copheneticVAT(x, sample = sample_mmrs(x, 40)))
  expect_length(r$sample, 40)
  a <- suppressMessages(dissplot(x, sample = sample_mmrs(x, 40)))
  expect_equal(attr(a$x_reordered, "Size"), 40)

  expect_message(VAT(x, sample = sample_mmrs(x, 40)), "MMRS")
  expect_message(VAT(x, sample = 40), "random sample")

  # no sampling needed
  expect_warning(expect_no_message(VAT(x, sample = sample_mmrs(x, 500))), "larger than")

  # a custom distance function is not supported
  expect_error(sample_mmrs(x, 40, dist_measure = function(x) dist(x)), "supports")

  skip_if_not_installed("ggplot2")
  expect_no_error(suppressMessages(ggVAT(x, sample = sample_mmrs(x, 40))))
  expect_no_error(suppressMessages(ggdissplot(x, sample = sample_mmrs(x, 40))))
  expect_no_error(suppressMessages(ggorder_plot(x, sample = sample_mmrs(x, 40))))
  expect_no_error(suppressMessages(ggprofile_plot(x, sample = sample_mmrs(x, 40))))
  expect_no_error(suppressMessages(ggcopheneticVAT(x, sample = sample_mmrs(x, 40))))
})
test_that("sample_kmeans() returns representative objects", {
  set.seed(1234)
  x <- matrix(rnorm(2000), ncol = 2)

  take <- sample_kmeans(x, 50)
  expect_lte(length(take), 50)
  expect_gt(length(take), 40)
  expect_false(anyDuplicated(take) > 0)
  expect_true(all(take %in% 1:1000))
  expect_equal(as.vector(take), sort(as.vector(take)))

  # reproducible with a seed
  set.seed(1); a <- sample_kmeans(x, 50)
  set.seed(1); b <- sample_kmeans(x, 50)
  expect_identical(a, b)

  # data frames
  set.seed(1); expect_identical(sample_kmeans(as.data.frame(x), 50), a)

  # all objects if the sample is not smaller than the data
  expect_identical(as.vector(sample_kmeans(x, 1000)), 1:1000)
  expect_warning(expect_identical(as.vector(sample_kmeans(x, 5000)), 1:1000), "larger than")

  # the sample spreads over the data: every object is close to a sampled object
  d_to_sample <- apply(as.matrix(dist(x))[, take], 1, min)
  set.seed(1)
  rnd <- sample.int(1000, length(take))
  d_to_random <- apply(as.matrix(dist(x))[, rnd], 1, min)
  expect_lt(mean(d_to_sample), mean(d_to_random))

  expect_error(sample_kmeans(dist(x), 50), "dist")
  expect_error(sample_kmeans(x, 1))
  expect_error(sample_kmeans(x, 50, dist_measure = "manhattan"), "Euclidean")
  expect_no_error(sample_kmeans(x, 50, dist_measure = "euclidean"))
  x[1, 1] <- NA
  expect_error(sample_kmeans(x, 50), "missing")
})

test_that("sample_kmeans() handles duplicated objects", {
  x <- rbind(matrix(0, 50, 2), matrix(1, 50, 2), matrix(2, 50, 2))
  # only 3 distinct objects
  expect_warning(expect_identical(as.vector(sample_kmeans(x, 10)), c(1L, 51L, 101L)), "larger than")

  set.seed(1)
  x <- rbind(x, matrix(rnorm(40), ncol = 2))
  take <- sample_kmeans(x, 10)
  expect_lte(length(take), 10)
})

test_that("plots accept sample = sample_kmeans()", {
  set.seed(1234)
  x <- matrix(rnorm(300), ncol = 2)
  d <- dist(x)
  pdf(NULL); on.exit(dev.off())

  r <- suppressMessages(VAT(x, sample = sample_kmeans(x, 30)))
  expect_lte(length(r$sample), 30)
  expect_gt(length(r$sample), 20)
  expect_message(VAT(x, sample = sample_kmeans(x, 30)), "k-means")
  r <- suppressMessages(profile_plot(x, sample = sample_kmeans(x, 30)))
  expect_lte(length(r$sample), 30)
  r <- suppressMessages(order_plot(x, sample = sample_kmeans(x, 30)))
  expect_lte(length(r$sample), 30)
  a <- suppressMessages(dissplot(x, sample = sample_kmeans(x, 30)))
  expect_lte(attr(a$x_reordered, "Size"), 30)

  # no sampling needed
  expect_warning(expect_no_message(VAT(x, sample = sample_kmeans(x, 500))), "larger than")

  # not available for dist objects or other distance measures
  expect_error(sample_kmeans(d, 30), "data matrix")
  expect_error(sample_kmeans(x, 30, dist_measure = "manhattan"), "Euclidean")
  expect_error(sample_kmeans(x, 30, dist_measure = function(x) dist(x)), "Euclidean")
})
test_that("sample_d2() returns valid, reproducible samples", {
  set.seed(1234)
  x <- matrix(rnorm(400), ncol = 2)

  take <- sample_d2(x, 50)
  expect_length(take, 50)
  expect_false(anyDuplicated(take) > 0)
  expect_true(all(take %in% 1:200))
  expect_equal(as.vector(take), sort(as.vector(take)))

  set.seed(1); a <- sample_d2(x, 50)
  set.seed(1); b <- sample_d2(x, 50)
  expect_identical(a, b)

  expect_identical(as.vector(sample_d2(x, 200)), 1:200)
  expect_warning(expect_identical(as.vector(sample_d2(x, 500)), 1:200), "larger than")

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

test_that("plots accept sample = sample_d2()", {
  set.seed(1234)
  x <- matrix(rnorm(300), ncol = 2)
  d <- dist(x)
  pdf(NULL); on.exit(dev.off())

  r <- suppressMessages(VAT(x, sample = sample_d2(x, 40)))
  expect_length(r$sample, 40)
  r <- suppressMessages(iVAT(d, sample = sample_d2(d, 40)))
  expect_length(r$sample, 40)
  r <- suppressMessages(profile_plot(x, sample = sample_d2(x, 40)))
  expect_length(r$sample, 40)
  r <- suppressMessages(order_plot(d, sample = sample_d2(d, 40)))
  expect_length(r$sample, 40)
  r <- suppressMessages(copheneticVAT(x, sample = sample_d2(x, 40)))
  expect_length(r$sample, 40)
  a <- suppressMessages(dissplot(x, sample = sample_d2(x, 40)))
  expect_equal(attr(a$x_reordered, "Size"), 40)

  expect_message(VAT(x, sample = sample_d2(x, 40)), "D2")
  expect_warning(expect_no_message(VAT(x, sample = sample_d2(x, 500))), "larger than")
  expect_error(sample_d2(x, 40, dist_measure = function(x) dist(x)), "supports")

  skip_if_not_installed("ggplot2")
  expect_no_error(suppressMessages(ggVAT(x, sample = sample_d2(x, 40))))
  expect_no_error(suppressMessages(ggdissplot(x, sample = sample_d2(x, 40))))
})

test_that("sample_random() supports stratification", {
  set.seed(1234)
  x <- create_mixture_data(1000, k = 3, size = c(10, 5, 1), outliers = 10)
  cl <- attr(x, "id")

  take <- sample_random(x, 100, cluster = cl)
  expect_length(take, 100)
  expect_false(anyDuplicated(take) > 0)
  expect_equal(as.vector(take), sort(as.vector(take)))
  tab <- table(cl[take])
  # proportional (within rounding) and all clusters represented
  expect_equal(as.vector(tab), as.vector(round(100 * table(cl) / 1000)), tolerance = 0.1)
  expect_equal(sort(names(tab)), sort(names(table(cl))))

  # list input (like kmeans) and dist
  expect_length(sample_random(dist(x), 100, cluster = list(cluster = cl)), 100)

  take <- sample_random(x, 100, cluster = cl, outliers = "remove")
  expect_false(any(cl[take] == 0))
  expect_length(take, 100)

  take <- sample_random(x, 100, cluster = cl, remove_small_clusters = 11)
  expect_false(any(cl[take] == 0)) # 10 outliers
  take <- sample_random(x, 100, cluster = cl, remove_small_clusters = 100)
  expect_true(all(cl[take] %in% as.integer(names(which(table(cl) >= 100)))))

  # everything left is returned if not more than size
  expect_warning(expect_equal(length(sample_random(x, 2000, cluster = cl, outliers = "remove")),
    sum(cl != 0)), "larger than")

  # at least one object per cluster for a small sample
  expect_setequal(cl[sample_random(x, 4, cluster = cl)], 0:3)

  expect_error(sample_random(x, 10, cluster = 1:5), "one entry")
  expect_error(sample_random(x, 10, outliers = "remove"), "need a clustering")
  expect_error(sample_random(x, 10, cluster = cl, remove_small_clusters = 0))

  set.seed(1); a <- sample_random(x, 50, cluster = cl)
  set.seed(1); b <- sample_random(x, 50, cluster = cl)
  expect_identical(a, b)
})

test_that("sample can be a take vector or a function", {
  set.seed(1)
  x <- create_mixture_data(300, k = 3, size = c(10, 10, 1), outliers = 5)
  d <- dist(x)

  take <- sample_mmrs(x, 40)
  expect_message(VAT(x, sample = take), "MMRS) sample of 40 of 300")
  r <- suppressMessages(VAT(x, sample = take))
  expect_identical(r$sample, as.vector(take))
  expect_identical(attr(r$dist, "Size"), 40L)

  r <- suppressMessages(VAT(d, sample = function(x) sample_random(x, 30)))
  expect_length(r$sample, 30)
  r <- suppressMessages(VAT(x, sample = function(x) c(5, 3, 100, 7)))
  expect_identical(r$sample, c(3L, 5L, 7L, 100L))

  # function with a cluster argument
  cl <- attr(x, "id")
  fun <- function(x, cluster) sample_random(x, 30, cluster = cluster)
  a <- suppressMessages(dissplot(x, cluster = cl, sample = fun, outliers = "remove",
    options = list(plot = FALSE)))
  expect_equal(attr(a$x_reordered, "Size"), 30L)
  expect_false(any(a$labels == 0))

  # take vector refers to the objects before removal
  take <- c(which(cl == 0)[1:2], which(cl == 1)[1:5], which(cl == 2)[1:5],
    which(cl == 3)[1:5])
  a <- suppressMessages(dissplot(x, cluster = cl, sample = take,
    outliers = "remove", options = list(plot = FALSE)))
  expect_equal(attr(a$x_reordered, "Size"), 15L)

  # all objects: no sampling message
  expect_no_message(VAT(x[1:20, ], sample = 1:20))

  expect_error(VAT(x, sample = c(1, 1, 2)), "indices")
  expect_error(VAT(x, sample = c(1, 2, 1000)), "indices")
  expect_error(VAT(x, sample = function(x) 1), "indices")
  expect_error(order_plot(x, "MST_VAT", sample = c(0, 2)), "indices")

  # other plot functions
  expect_length(suppressMessages(profile_values(x, sample = function(x) sample_d2(x, 20))), 20)
})

test_that("sample_* results have the attribute sample_method", {
  set.seed(1)
  x <- matrix(rnorm(400), ncol = 2)
  expect_identical(attr(sample_random(x, 20), "sample_method"), "random")
  expect_identical(attr(sample_mmrs(x, 20), "sample_method"), "mmrs")
  expect_identical(attr(sample_kmeans(x, 20), "sample_method"), "kmeans")
  expect_identical(attr(sample_d2(x, 20), "sample_method"), "d2")
  # also if all objects are returned
  expect_warning(expect_identical(attr(sample_mmrs(x, 500), "sample_method"), "mmrs"), "larger than")

  # used in the message of the plots
  expect_message(VAT(x, sample = sample_mmrs(x, 20)), "maximin random \\(MMRS\\) sample of 20 of 200")
  expect_message(VAT(x, sample = sample_d2(x, 20)), "D2 sample of 20 of 200")
  expect_message(VAT(x, sample = sample_random(x, 20)), "random sample of 20 of 200")
  expect_message(VAT(x, sample = function(x) sample_kmeans(x, 20)),
    "k-means representative sample of 20 of 200")
  # no attribute
  expect_message(VAT(x, sample = 1:20), "user-defined sample of 20 of 200")
  # the attribute is not returned in the sample element
  r <- suppressMessages(VAT(x, sample = sample_mmrs(x, 20)))
  expect_null(attributes(r$sample))
})

test_that("sample_random() can keep all outliers", {
  set.seed(1234)
  x <- create_mixture_data(1000, k = 3, size = c(10, 5, 1), outliers = 10)
  cl <- attr(x, "id")

  take <- sample_random(x, 100, cluster = cl, outliers = "keep")
  expect_length(take, 100)
  expect_true(all(which(cl == 0) %in% take))
  expect_equal(as.vector(take), sort(as.vector(take)))
  expect_false(anyDuplicated(take) > 0)
  # the other clusters are still represented
  expect_setequal(cl[take], 0:3)

  # default samples outliers like any cluster
  expect_equal(sum(cl[sample_random(x, 100, cluster = cl)] == 0), 1)

  # too many outliers
  expect_warning(take <- sample_random(x, 8, cluster = cl, outliers = "keep"), "outliers")
  expect_length(take, 8)
  expect_true(all(cl[take] == 0))

  expect_error(sample_random(x, 10, outliers = "keep"), "need a clustering")
  expect_error(sample_random(x, 10, cluster = cl, outliers = "x"))
  expect_error(sample_random(x, 10, cluster = cl, remove_small_clusters = 0))
})

test_that("sample_kmeans() can remove small clusters", {
  set.seed(1234)
  x <- create_mixture_data(1000, k = 3, size = c(10, 5, 1), outliers = 10)
  cl <- attr(x, "id")

  set.seed(1); all <- sample_kmeans(x, 30)
  set.seed(1); some <- sample_kmeans(x, 30, remove_small_clusters = 5)
  expect_lt(length(some), length(all))
  expect_true(all(some %in% all))
  expect_equal(as.vector(some), sort(as.vector(some)))
  expect_identical(attr(some, "sample_method"), "kmeans")

  # no effect for 1
  set.seed(1); expect_identical(sample_kmeans(x, 30, remove_small_clusters = 1), all)

  # duplicated objects count as members
  xd <- rbind(x[1:100, ], x[1:100, ][rep(1:5, 20), ])
  set.seed(1)
  expect_no_warning(sample_kmeans(xd, 10, remove_small_clusters = 2))

  expect_warning(r <- sample_kmeans(x, 30, remove_small_clusters = 1e6), "No objects")
  expect_length(r, 0)
  expect_error(sample_kmeans(x, 30, remove_small_clusters = 0))
  # not used if all objects are returned
  expect_warning(expect_length(sample_kmeans(x, 2000, remove_small_clusters = 5), 1000), "larger than")
})

test_that("VAT and dissplot use the weights of the sample", {
  set.seed(1)
  x <- create_mixture_data(500, k = 3, size = c(10, 5, 1), outliers = 5)
  cl <- attr(x, "id")
  pdf(NULL); on.exit(dev.off())

  # random sample: equal weights, no weighted plot
  r <- suppressMessages(VAT(x, sample = 50))
  expect_null(r$weight)

  # k-means and MMRS samples have weights that add up to n
  take <- sample_kmeans(x, 50)
  r <- suppressMessages(VAT(x, sample = take))
  expect_equal(r$weight, attr(take, "weight"))
  expect_equal(sum(r$weight), 500)
  r <- suppressMessages(iVAT(x, sample = function(x) sample_mmrs(x, 50)))
  expect_equal(sum(r$weight), 500)
  r <- suppressMessages(sVAT(x, sample = 50))
  expect_equal(sum(r$weight), 500)
  r <- suppressMessages(siVAT(dist(x), sample = 50))
  expect_equal(sum(r$weight), 500)

  # user can switch it off or give weights
  r <- suppressMessages(VAT(x, sample = take, weight = NULL))
  expect_equal(r$weight, attr(take, "weight")) # still reported
  expect_no_error(suppressMessages(VAT(x, sample = take, weight = NULL)))
  expect_no_error(suppressMessages(VAT(x, sample = 50, weight = rep(1:2, 25))))

  # the weighted image has the total weight as scale
  usr <- function(...) image_usr(suppressMessages(VAT(..., key = FALSE)))
  expect_equal(usr(x, sample = take)[1:2], c(0, 500))
  expect_equal(usr(x, sample = take, weight = NULL)[1:2], c(.5, 50.5))

  # dissplot: stratified sampling gives weights
  a <- suppressMessages(dissplot(x, cluster = ifelse(cl == 0, 4L, cl), sample = 50,
    options = list(plot = FALSE)))
  expect_equal(sum(a$weight), 500)
  expect_length(a$weight, 50)
  a0 <- suppressMessages(dissplot(x, sample = 50, options = list(plot = FALSE)))
  expect_null(a0$weight)

  # plotting with weights (reverse columns, axes, no weights)
  cl4 <- ifelse(cl == 0, 4L, cl)
  for (opt in list(list(), list(reverse_columns = TRUE),
    list(use_sample_weights = FALSE), list(axes = "y"), list(axes = "both")))
    expect_no_error(suppressMessages(dissplot(x, cluster = cl4, sample = 50, options = opt)))

  # the plot area has the total weight as scale and weights follow the order
  usr <- image_usr(suppressMessages(a <- dissplot(x, cluster = cl4, sample = 50,
    options = list(key = FALSE))))
  expect_equal(usr[1:2], c(0, 500))
  usr <- image_usr(suppressMessages(dissplot(x, cluster = cl4, sample = 50,
    use_sample_weights = FALSE, options = list(key = FALSE))))
  expect_equal(usr[1:2], c(.5, 50.5))
  w_take <- attr(sample_random(x, 50, cluster = cl4), "weight")
  expect_equal(sort(a$weight), sort(w_take))
  # weights of the objects in a cluster are the same
  for (l in unique(a$labels))
    expect_length(unique(a$weight[a$labels == l]), 1)
})

test_that("sample_leader() returns valid, reproducible samples", {
  set.seed(1234)
  x <- matrix(rnorm(600), ncol = 2)

  take <- sample_leader(x, 40)
  expect_true(length(take) <= 40 && length(take) > 20)
  expect_false(anyDuplicated(take) > 0)
  expect_equal(as.vector(take), sort(as.vector(take)))
  expect_identical(attr(take, "sample_method"), "leader")
  # weights add up to the number of objects
  expect_equal(sum(attr(take, "weight")), 300)

  set.seed(1); a <- sample_leader(x, 40)
  set.seed(1); b <- sample_leader(x, 40)
  expect_identical(a, b)

  expect_identical(as.vector(sample_leader(x, 300)), 1:300)
  expect_warning(expect_identical(as.vector(sample_leader(x, 500)), 1:300), "larger than")

  expect_error(sample_leader(x))
  expect_error(sample_leader(x, 1))
  expect_error(sample_leader(x, radius = -1), "radius")
  expect_error(sample_leader(x, 10, dist_measure = "canberra"), "supports")
})

test_that("sample_leader() with a radius covers all objects", {
  set.seed(1234)
  x <- matrix(rnorm(600), ncol = 2)
  take <- sample_leader(x, radius = .5)
  expect_equal(attr(take, "radius"), .5)
  d <- as.matrix(dist(x))
  # every object is within the radius of a leader, leaders are > radius apart
  expect_true(all(apply(d[, take, drop = FALSE], 1, min) <= .5))
  dl <- d[take, take]
  expect_true(all(dl[upper.tri(dl)] > .5))
  expect_equal(sum(attr(take, "weight")), 300)

  # a huge radius gives a single leader, radius 0 gives all distinct objects
  expect_length(sample_leader(x, radius = 100), 1L)
  expect_length(sample_leader(x, radius = 0), 300L)
})

test_that("sample_leader() is the same for dist objects and data", {
  set.seed(1234)
  x <- matrix(rnorm(300), ncol = 3)
  for (m in c("euclidean", "manhattan", "maximum")) {
    set.seed(5); a <- sample_leader(x, 30, dist_measure = m)
    set.seed(5); b <- sample_leader(dist(x, method = m), 30)
    expect_identical(a, b, info = m)
  }
})

test_that("sample_leader() represents small clusters and outliers", {
  set.seed(1234)
  x <- rbind(matrix(rnorm(2000, sd = .1), ncol = 2),
    matrix(c(10, 10, -10, 10, 10, -10), ncol = 2, byrow = TRUE))
  take <- sample_leader(x, 20)
  expect_true(all(1001:1003 %in% take))

  # identical objects
  expect_length(sample_leader(matrix(1, 50, 2), 10), 1L)
})

test_that("plots accept a function that creates the sample", {
  set.seed(1)
  x <- create_mixture_data(300, k = 3, sd = .5)
  cl <- attr(x, "id")

  pdf(NULL)
  on.exit(dev.off())
  r <- VAT(x, sample = \(x) sample_mmrs(x, size = 30))
  expect_length(r$sample, 30)
  r <- order_plot(x, sample = \(x) sample_kmeans(x, size = 30))
  expect_length(r$sample, 30)
  r <- sVAT(x, sample = 30)
  expect_length(r$sample, 30)

  # a number is stratified by the cluster given to dissplot
  a <- suppressMessages(dissplot(x, cluster = cl, sample = 30))
  expect_equal(sum(table(a$labels)), 30)
  expect_equal(length(table(a$labels)), 3)

  # sampling functions need x (no lazy sampling)
  expect_error(sample_mmrs(size = 30))

  # messages and no sampling
  expect_message(VAT(x, sample = 40), "random sample of 40 of 300")
  expect_message(VAT(x, sample = \(x) sample_d2(x, 40)), "D2 sample")
  expect_message(VAT(x, sample = c(1, 5, 9, 40)), "user-defined sample")
  expect_no_message(VAT(x, sample = NULL))
  expect_error(VAT(x, sample = c(1, 1, 2)), "different object indices")
  expect_error(VAT(x, sample = c(1, 400)), "between 1 and 300")
})

test_that("sampling more objects than available gives a warning", {
  set.seed(1)
  x <- matrix(rnorm(60), ncol = 2)  # 30 objects
  for (f in list(sample_random, sample_mmrs, sample_kmeans, sample_d2,
    sample_leader)) {
    expect_warning(take <- f(x, 50), "larger than the number")
    expect_identical(as.vector(take), 1:30)
    # exactly all objects is fine
    expect_no_warning(f(x, 30))
  }
  expect_warning(sample_random(x, 50, cluster = rep(1:3, 10)), "larger than")
})

test_that("weights are only used for images with up to use_sample_weights objects", {
  set.seed(1)
  x <- create_mixture_data(1500, k = 3, size = c(10, 10, 1), outliers = 10)
  pdf(NULL); on.exit(dev.off())

  # evaluate expr and return its value and the messages about the weights
  run <- function(expr) {
    msg <- character()
    r <- withCallingHandlers(expr, message = function(m) {
      if (grepl("Sample weights are not used", conditionMessage(m)))
        msg <<- c(msg, conditionMessage(m))
      invokeRestart("muffleMessage")
    })
    list(r = r, msg = msg)
  }

  # up to 500 objects: weighted (no message)
  o <- run(VAT(x, sample = \(x) sample_mmrs(x, 100)))
  expect_length(o$msg, 0)
  expect_false(is.null(o$r$weight))

  # more than 500: unweighted with a message
  o <- run(VAT(x, sample = \(x) sample_mmrs(x, 600)))
  expect_length(o$msg, 1)
  expect_null(o$r$weight)

  # TRUE always uses weights, a larger number moves the limit
  o <- run(VAT(x, sample = \(x) sample_mmrs(x, 600), use_sample_weights = TRUE))
  expect_length(o$msg, 0)
  expect_false(is.null(o$r$weight))
  o <- run(VAT(x, sample = \(x) sample_mmrs(x, 600), use_sample_weights = 1000))
  expect_length(o$msg, 0)
  expect_false(is.null(o$r$weight))
  o <- run(VAT(x, sample = \(x) sample_mmrs(x, 100), use_sample_weights = FALSE))
  expect_length(o$msg, 0)
  expect_null(o$r$weight)

  # no weights (all objects) gives no message
  expect_length(run(VAT(x[1:200, ], sample = NULL))$msg, 0)

  expect_error(VAT(x, use_sample_weights = "yes"), "use_sample_weights")

  # iVAT(), copheneticVAT() and dissplot() use the same rule
  expect_length(run(iVAT(x, sample = \(x) sample_mmrs(x, 600)))$msg, 1)
  expect_length(run(copheneticVAT(x, sample = \(x) sample_mmrs(x, 600)))$msg, 1)
  expect_length(run(dissplot(x, sample = \(x) sample_mmrs(x, 600)))$msg, 1)
})
