test_that("profile_plot() works", {
  pdf(NULL)
  on.exit(dev.off())
  set.seed(1234)
  x <- rbind(
    cbind(rnorm(40, 0, .3), rnorm(40, 0, .3)),
    cbind(rnorm(40, 5, .3), rnorm(40, 5, .3)),
    cbind(rnorm(40, 10, .3), rnorm(40, 0, .3))
  )
  x <- x[sample(nrow(x)), ]
  d <- dist(x)

  pdf(NULL)
  on.exit(dev.off())

  # data and dist give the same profile, the first element is NA
  r <- profile_plot(x)
  expect_named(r, c("order", "profile", "sample", "dist_measure"))
  p <- r$profile
  expect_equal(length(p), 120L)
  expect_equal(r$sample, 1:120)
  expect_setequal(get_order(r$order), 1:120)
  expect_s3_class(r$order, "ser_permutation")
  expect_s3_class(r$order[[1]], "hclust")
  expect_true(is.na(p[1]))
  expect_equal(r, profile_plot(d))

  # the VAT profile contains the MST edges, so the 2 edges between the three
  # well separated clusters are the largest values and much larger than the rest
  s <- sort(p, decreasing = TRUE)
  expect_gt(s[2] / s[3], 3)

  # types
  expect_no_error(profile_plot(x, type = "l"))
  expect_no_error(profile_plot(x, type = "h", log = "y"))
  expect_error(profile_plot(x, type = "p"))

  # order given as a method name, a permutation, or an integer vector
  expect_no_error(profile_plot(x, order = "OLO"))
  o <- seriate(d, "GW")
  # (the dendrogram contains the call of seriate())
  r1 <- profile_plot(d, order = o)
  r2 <- profile_plot(d, order = "GW")
  expect_equal(r1[names(r1) != "order"], r2[names(r2) != "order"])
  expect_equal(get_order(r1), get_order(r2))
  expect_equal(profile_plot(d, order = o)$profile,
    profile_plot(d, order = get_order(o))$profile)
  expect_equal(as.integer(get_order(profile_plot(d, order = o)$order)),
    as.integer(get_order(profile_plot(d, order = get_order(o))$order)))

  # wrong length
  expect_error(profile_plot(d, order = 1:10))
})

test_that(".profile() matches a brute-force calculation", {
  set.seed(1)
  d <- dist(matrix(rnorm(60), ncol = 2))
  o <- sample(30)
  m <- as.matrix(d)
  expected <- c(NA, vapply(2:30, function(i) min(m[o[i], o[1:(i - 1)]]), numeric(1)))
  expect_equal(.profile(d, o, bandwidth = Inf), expected)

  # bandwidth: minimum over the previous bandwidth objects
  for (b in c(1, 2, 5, 29, 100)) {
    exp_b <- c(NA, vapply(2:30, function(i)
      min(m[o[i], o[max(1, i - b):(i - 1)]]), numeric(1)))
    expect_equal(.profile(d, o, bandwidth = b), exp_b)
  }
  # default: distance between consecutive objects
  expect_equal(.profile(d, o), c(NA, m[cbind(o[-1], o[-30])]))
  expect_equal(.profile(d, o, bandwidth = 1), .profile(d, o))
  # a larger bandwidth never increases the values
  expect_true(all(.profile(d, o, 3) <= .profile(d, o, 1), na.rm = TRUE))
  expect_error(.profile(d, o, bandwidth = 0))
  expect_error(.profile(d, o, bandwidth = "a"))
  expect_error(.profile(d, o, bandwidth = c(1, 2)))
})

test_that("bandwidth is used by the plot functions", {
  pdf(NULL)
  on.exit(dev.off())
  set.seed(1)
  x <- matrix(rnorm(80), ncol = 2)
  d <- dist(x)
  expect_equal(profile_values(x, order = "GW", bandwidth = Inf),
    .profile(d, as.integer(get_order(profile_plot(x, order = "GW")$order)), Inf))
  expect_equal(profile_plot(x, order = "GW", bandwidth = Inf)$profile,
    profile_values(x, order = "GW", bandwidth = Inf))
  expect_false(isTRUE(all.equal(profile_values(x, order = "GW", bandwidth = Inf),
    profile_values(x, order = "GW"))))
  expect_error(profile_plot(x, bandwidth = 0), "bandwidth")
  skip_if_not_installed("ggplot2")
  g <- ggprofile_plot(x, order = "GW", type = "l", bandwidth = 3)
  expect_equal(ggplot2::layer_data(g)$y,
    na.omit(profile_values(x, order = "GW", bandwidth = 3)), ignore_attr = TRUE)
})

test_that("profile_values() returns the profile without plotting", {
  set.seed(1234)
  x <- rbind(matrix(rnorm(40, 0, .3), ncol = 2), matrix(rnorm(40, 5, .3), ncol = 2))
  d <- dist(x)
  p <- profile_values(d, order = "GW")
  expect_length(p, 40L)
  expect_true(is.na(p[1]))
  expect_equal(p, profile_plot(d, order = "GW")$profile)
  expect_equal(profile_values(x, order = seq_len(40)), .profile(d, 1:40))
  expect_error(profile_values(d, order = 1:10))
})

test_that("ggprofile_plot() works", {
  skip_if_not_installed("ggplot2")
  set.seed(1234)
  x <- rbind(matrix(rnorm(40, 0, .3), ncol = 2), matrix(rnorm(40, 5, .3), ncol = 2))

  for (type in c("h", "l")) {
    g <- ggprofile_plot(x, type = type)
    expect_s3_class(g, "ggplot")
    expect_no_error(ggplot2::ggplot_build(g))
  }
  # plotted values are the profile (without the NA)
  g <- ggprofile_plot(x, order = "GW", type = "l", color = "blue")
  expect_equal(ggplot2::layer_data(g)$y, na.omit(profile_values(x, order = "GW")), ignore_attr = TRUE)
  expect_error(ggprofile_plot(x, type = "p"))
})

test_that("profile_plot() returns the sample", {
  set.seed(1234)
  x <- matrix(rnorm(200), ncol = 2)
  pdf(NULL)
  on.exit(dev.off())

  expect_message(r <- profile_plot(x, sample = 30), "random sample")
  expect_length(r$sample, 30L)
  expect_true(all(r$sample %in% 1:100))
  expect_false(anyDuplicated(r$sample) > 0)
  # the profile is the profile of the sampled objects in the returned order
  d <- dist(x[r$sample, ])
  expect_equal(r$profile, .profile(d, as.integer(get_order(r$order))))
  expect_equal(r$profile, profile_values(x[r$sample, ], order = r$order))
})

test_that("profile_plot() returns the distance measure and shows a subtitle", {
  set.seed(1234)
  x <- matrix(rnorm(80), ncol = 2)
  pdf(NULL)
  on.exit(dev.off())

  expect_identical(profile_plot(x)$dist_measure, "euclidean")
  expect_identical(profile_plot(x, dist_measure = "manhattan")$dist_measure, "manhattan")
  # a function: the method of the returned dist object is used (or "custom")
  expect_identical(profile_plot(x, dist_measure = function(x) dist(x))$dist_measure, "euclidean")
  expect_identical(profile_plot(x, dist_measure = function(x) as.dist(as.matrix(dist(x))))$dist_measure, "custom")
  expect_identical(profile_plot(dist(x, "manhattan"))$dist_measure, "manhattan")

  sub_text <- .profile_sub
  expect_identical(sub_text("euclidean", "GW_single"), "Euclidean distance \u00b7 GW_single order")
  expect_identical(sub_text("custom", NULL), "Custom distance \u00b7 given order")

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
    profile_plot(...)
    getOption("seriation_test_mtext")
  }
  expect_identical(texts(x), "Euclidean distance \u00b7 GW_single order")
  expect_identical(texts(x, order = "OLO", dist_measure = "manhattan"),
    "Manhattan distance \u00b7 OLO order")
  expect_identical(texts(x, sub = "My subtitle"), "My subtitle")
  expect_null(texts(x, sub = ""))
})

test_that("profile_plot uses sample weights for bar width", {
  set.seed(1)
  x <- create_mixture_data(300, k = 3, sd = .5)
  pdf(NULL)
  r <- profile_plot(x, sample = sample_kmeans(x, 30))
  expect_length(r$weight, 30)
  expect_equal(sum(r$weight), 300)
  r <- profile_plot(x, sample = sample_kmeans(x, 30), type = "l")
  expect_length(r$weight, 30)
  r <- profile_plot(x, sample = sample_random(x, 30))
  expect_null(r$weight)
  dev.off()
})

test_that("use_sample_weights = FALSE turns off weighting", {
  set.seed(1)
  x <- create_mixture_data(300, k = 3, sd = .5)
  s <- sample_kmeans(x, 30)
  pdf(NULL)
  expect_null(profile_plot(x, sample = s, use_sample_weights = FALSE)$weight)
  expect_null(order_plot(x, sample = s, use_sample_weights = FALSE)$weight)
  dev.off()
})

test_that("bandwidth_aggregation is used", {
  pdf(NULL)
  on.exit(dev.off())
  set.seed(1)
  d <- dist(matrix(rnorm(60), ncol = 2))
  o <- sample(30)
  m <- as.matrix(d)
  win <- function(i, b) m[o[i], o[max(1, i - b):(i - 1)]]
  for (b in c(1, 3, 10, Inf)) {
    for (f in c("mean", "max", "median", "min")) {
      expect_equal(.profile(d, o, b, f),
        c(NA, vapply(2:30, function(i) match.fun(f)(win(i, b)), numeric(1))))
    }
  }
  # function and name are the same, min is the default
  expect_equal(.profile(d, o, 3, mean), .profile(d, o, 3, "mean"))
  expect_equal(.profile(d, o, 3), .profile(d, o, 3, min))
  expect_equal(.profile(d, o, 3, function(x) min(x)), .profile(d, o, 3, min))
  # with a bandwidth of 1 all aggregations are the same
  expect_equal(.profile(d, o, 1, max), .profile(d, o, 1, min))
  # ordering of the aggregations
  expect_true(all(.profile(d, o, 5, min) <= .profile(d, o, 5, mean) + 1e-12, na.rm = TRUE))
  expect_true(all(.profile(d, o, 5, mean) <= .profile(d, o, 5, max) + 1e-12, na.rm = TRUE))
  expect_error(.profile(d, o, 3, function(x) x))
  expect_error(.profile(d, o, 3, "no_such_function"))

  x <- matrix(rnorm(80), ncol = 2)
  expect_equal(profile_plot(x, order = "GW", bandwidth = 4,
    bandwidth_aggregation = "mean")$profile,
    profile_values(x, order = "GW", bandwidth = 4, bandwidth_aggregation = mean))
  expect_false(isTRUE(all.equal(
    profile_values(x, order = "GW", bandwidth = 4, bandwidth_aggregation = max),
    profile_values(x, order = "GW", bandwidth = 4))))
  skip_if_not_installed("ggplot2")
  g <- ggprofile_plot(x, order = "GW", type = "l", bandwidth = 3, bandwidth_aggregation = mean)
  expect_equal(ggplot2::layer_data(g)$y,
    na.omit(profile_values(x, order = "GW", bandwidth = 3, bandwidth_aggregation = mean)),
    ignore_attr = TRUE)
})

test_that("the y label shows bandwidth and aggregation", {
  pdf(NULL)
  on.exit(dev.off())
  set.seed(1)
  x <- matrix(rnorm(80), ncol = 2)

  lab <- function(...) {
    out <- NULL
    suppressMessages(trace(graphics::plot, print = FALSE, where = asNamespace("seriation"),
      tracer = quote(options(os_ylab = list(...)$ylab))))
    on.exit(suppressMessages(untrace(graphics::plot, where = asNamespace("seriation"))))
    options(os_ylab = NULL)
    profile_plot(x, order = "GW", ...)
    getOption("os_ylab")
  }
  expect_identical(.profile_ylab(1, quote(min), min), "Distance")
  expect_identical(.profile_ylab(10, quote(median), median), "Distance (bandwidth 10, median)")
  expect_identical(.profile_ylab(Inf, quote(min), min), "Distance (bandwidth Inf, min)")
  expect_identical(.profile_ylab(3, quote("mean"), "mean"), "Distance (bandwidth 3, mean)")
  expect_identical(.profile_ylab(3, quote(function(x) 1), function(x) 1), "Distance (bandwidth 3, custom)")
  expect_identical(.profile_ylab(3, quote(stats::median), median), "Distance (bandwidth 3, stats::median)")

  expect_identical(lab(), "Distance")
  expect_identical(lab(bandwidth = 10, bandwidth_aggregation = median),
    "Distance (bandwidth 10, median)")
  expect_identical(lab(bandwidth = 5, bandwidth_aggregation = "max"),
    "Distance (bandwidth 5, max)")
  expect_identical(lab(bandwidth = 5, ylab = "own"), "own")

  skip_if_not_installed("ggplot2")
  g <- ggprofile_plot(x, order = "GW", bandwidth = 10, bandwidth_aggregation = median)
  expect_identical(g$labels$y, "Distance (bandwidth 10, median)")
  expect_identical(ggprofile_plot(x, order = "GW")$labels$y, "Distance")
})

test_that("profile_plot() does not calculate all distances for data with a given order", {
  set.seed(1234)
  x <- create_mixture_data(400, k = 3, outliers = 5)
  d <- dist(x)
  o <- sample(400)

  # the profile is the same for blocks and for all distances
  for (b in c(1, 2, 5, 40)) {
    for (f in c("min", "mean", "max", "median")) {
      expect_equal(.profile_blocks(x, o, "euclidean", b, match.fun(f), block = 37),
        .profile(d, o, b, match.fun(f)))
    }
  }
  expect_equal(.profile_blocks(x, o, "euclidean", Inf, block = 37), .profile(d, o, Inf))
  expect_equal(.profile_blocks(x, o, "euclidean", 1, block = 1000), .profile(d, o, 1))
  expect_equal(.profile_blocks(x[1, , drop = FALSE], 1L, "euclidean"), NA_real_)
  expect_equal(.profile_blocks(x[1:2, ], 2:1, "euclidean", 1), c(NA, d[1]))

  # the plot function uses blocks if all distances are not needed
  big <- x[rep(1:400, 4), ]
  o_big <- sample(1600)
  pdf(NULL); on.exit(dev.off())
  suppressMessages(trace(stats::dist, print = FALSE, where = asNamespace("seriation"),
    tracer = quote(options(os_dist = c(getOption("os_dist"), nrow(as.matrix(x)))))))
  on.exit(suppressMessages(untrace(stats::dist, where = asNamespace("seriation"))), add = TRUE)
  on.exit(options(os_dist = NULL), add = TRUE)
  options(os_dist = NULL)
  r <- profile_plot(big, order = o_big)
  expect_lt(max(getOption("os_dist")), 1600L)
  expect_equal(r$profile, .profile(dist(big), o_big, 1))
  expect_equal(profile_values(big, order = o_big, bandwidth = 5, bandwidth_aggregation = mean),
    .profile(dist(big), o_big, 5, mean))
  expect_identical(r$dist_measure, "euclidean")

  # all distances are needed for the infinite bandwidth and for seriation
  options(os_dist = NULL)
  invisible(profile_values(big, order = o_big, bandwidth = Inf))
  expect_equal(max(getOption("os_dist")), 1600L)
  expect_error(profile_plot(x, order = o[1:10]))
})

test_that("profile_plot() and order_plot() use an order of a sample", {
  set.seed(1234)
  x <- create_mixture_data(300, k = 3)
  s <- sample_mmrs(x, 40)
  o_s <- seriate(dist(x[s, ]), "OLO")
  pdf(NULL)
  on.exit(dev.off())

  p <- suppressMessages(profile_plot(x, order = o_s, sample = s))
  expect_identical(p$sample, as.integer(s))
  expect_identical(get_method(p$order[[1]]), "OLO")
  expect_equal(sum(p$weight), 300)
  expect_identical(p$sample[get_order(p$order)], as.integer(s)[get_order(o_s)])
  expect_length(profile_values(x, order = o_s, sample = s), 40L)
  expect_no_error(suppressMessages(order_plot(x, order = o_s, sample = s)))

  # a sample of the wrong length does not match the order
  expect_error(profile_plot(x, order = o_s, sample = s[1:20]), "does not match")
})

test_that("profile_plot() mark_jumps colors large distances red", {
  pdf(NULL)
  on.exit(dev.off())
  set.seed(1234)
  x <- rbind(
    cbind(rnorm(40, 0, .3), rnorm(40, 0, .3)),
    cbind(rnorm(40, 5, .3), rnorm(40, 5, .3))
  )
  x <- x[sample(nrow(x)), ]
  r <- profile_plot(x)
  expect_true(any(r$profile > 2, na.rm = TRUE))

  # the result does not change
  r2 <- profile_plot(x, order = r, mark_jumps = 2)
  expect_equal(r2$profile, r$profile)
  expect_no_error(profile_plot(x, order = r, mark_jumps = 2, type = "l"))
  expect_no_error(profile_plot(x, mark_jumps = 1e6))
  # weighted bars
  expect_no_error(profile_plot(x, sample = \(x) sample_kmeans(x, 30),
    mark_jumps = 2))
  expect_no_error(profile_plot(x, sample = \(x) sample_kmeans(x, 30),
    mark_jumps = 2, type = "l"))

  expect_error(profile_plot(x, mark_jumps = "a"), "mark_jumps")
  expect_error(profile_plot(x, mark_jumps = c(1, 2)), "mark_jumps")

  skip_if_not_installed("ggplot2")
  expect_s3_class(ggprofile_plot(x, mark_jumps = 2), "ggplot")
  expect_s3_class(ggprofile_plot(x, mark_jumps = 2, type = "l"), "ggplot")
  expect_s3_class(ggprofile_plot(x, mark_jumps = 1e6), "ggplot")
})

test_that("profile_plot() bandwidth_pairs window uses a centered window", {
  pdf(NULL)
  on.exit(dev.off())
  set.seed(1234)
  x <- rbind(
    cbind(rnorm(30, 0, .3), rnorm(30, 0, .3)),
    cbind(rnorm(30, 5, .3), rnorm(30, 5, .3))
  )
  x <- x[sample(nrow(x)), ]
  d <- dist(x)
  o <- seq_len(nrow(x))
  n <- length(o)
  m <- as.matrix(d)

  # bandwidth 1: both versions are the distance between consecutive objects
  p1 <- profile_values(d, order = o, bandwidth = 1)
  expect_equal(profile_values(d, order = o, bandwidth = 1, bandwidth_pairs = "window",
    bandwidth_aggregation = mean), p1)

  # window: mean of all pairwise distances among the bandwidth + 1 objects of
  # a window centered on the object (truncated at the ends)
  for (b in c(2, 3, 4)) {
    pw <- profile_values(d, order = o, bandwidth = b, bandwidth_aggregation = mean,
      bandwidth_pairs = "window")
    expect_length(pw, n)
    for (i in c(1, 2, 3, 10, 59, 60)) {
      w <- max(1, i - ceiling(b / 2)):min(n, i + floor(b / 2))
      expect_equal(pw[i], mean(m[w, w][upper.tri(m[w, w])]))
    }
  }
  pmax <- profile_values(d, order = o, bandwidth = 4, bandwidth_aggregation = max,
    bandwidth_pairs = "window")
  expect_equal(pmax[10], max(m[8:12, 8:12]))

  # a border between two clusters peaks at the border (not b/2 after it)
  xb <- rbind(cbind(rnorm(30, 0, .1), 0), cbind(rnorm(30, 10, .1), 0))
  pb <- profile_values(xb, order = seq_len(60), bandwidth = 10,
    bandwidth_aggregation = mean, bandwidth_pairs = "window", sample = NULL)
  expect_true(which.max(pb) %in% 30:31)

  # previous (default) is unchanged
  expect_equal(profile_values(d, order = o, bandwidth = 4, bandwidth_aggregation = mean),
    profile_values(d, order = o, bandwidth = 4, bandwidth_aggregation = mean,
      bandwidth_pairs = "previous"))

  # data (blocks) gives the same result as the distance matrix
  for (b in c(4, 5)) {
    pw <- profile_values(d, order = o, bandwidth = b, bandwidth_aggregation = mean,
      bandwidth_pairs = "window")
    expect_equal(profile_values(x, order = o, bandwidth = b,
      bandwidth_aggregation = mean, bandwidth_pairs = "window", sample = NULL), pw)
  }

  # small blocks (the window needs objects after the position)
  for (b in c(1, 2, 4, 5)) {
    for (agg in list(mean, max)) {
      expect_equal(
        seriation:::.profile_blocks(x, o, "euclidean", b, agg, "window", block = 12L),
        seriation:::.profile(d, o, b, agg, "window"))
    }
  }
  expect_equal(
    seriation:::.profile_blocks(x, o, "euclidean", 3, mean, "previous", block = 12L),
    seriation:::.profile(d, o, 3, mean, "previous"))

  # min is not informative for a window, the bandwidth needs to be finite
  expect_warning(profile_values(d, order = o, bandwidth = 4, bandwidth_pairs = "window"),
    "not informative")
  expect_error(profile_values(d, order = o, bandwidth = Inf, bandwidth_aggregation = mean,
    bandwidth_pairs = "window"), "finite")
  expect_error(profile_values(d, order = o, bandwidth_pairs = "x"))

  expect_no_error(profile_plot(d, order = o, bandwidth = 4, bandwidth_aggregation = mean,
    bandwidth_pairs = "window", type = "l"))
  skip_if_not_installed("ggplot2")
  expect_s3_class(ggprofile_plot(d, order = o, bandwidth = 4, bandwidth_aggregation = mean,
    bandwidth_pairs = "window"), "ggplot")
})
