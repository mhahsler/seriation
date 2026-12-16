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
  expect_setequal(r$order, 1:120)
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
  expect_equal(profile_plot(d, order = o), profile_plot(d, order = "GW"))
  expect_equal(profile_plot(d, order = o)$profile,
    profile_plot(d, order = get_order(o))$profile)
  expect_equal(as.integer(profile_plot(d, order = o)$order),
    as.integer(profile_plot(d, order = get_order(o))$order))

  # wrong length
  expect_error(profile_plot(d, order = 1:10))
})

test_that(".profile() matches a brute-force calculation", {
  set.seed(1)
  d <- dist(matrix(rnorm(60), ncol = 2))
  o <- sample(30)
  m <- as.matrix(d)
  expected <- c(NA, vapply(2:30, function(i) min(m[o[i], o[1:(i - 1)]]), numeric(1)))
  expect_equal(seriation:::.profile(d, o), expected)
})

test_that("profile_values() returns the profile without plotting", {
  set.seed(1234)
  x <- rbind(matrix(rnorm(40, 0, .3), ncol = 2), matrix(rnorm(40, 5, .3), ncol = 2))
  d <- dist(x)
  p <- profile_values(d, order = "GW")
  expect_length(p, 40L)
  expect_true(is.na(p[1]))
  expect_equal(p, profile_plot(d, order = "GW")$profile)
  expect_equal(profile_values(x, order = seq_len(40)), seriation:::.profile(d, 1:40))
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
  expect_equal(r$profile, seriation:::.profile(d, r$order))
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

  sub_text <- seriation:::.profile_sub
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
  expect_null(VAT(x, sample = s, use_sample_weights = FALSE)$weight)
  expect_length(VAT(x, sample = s)$weight, 30)
  dev.off()
})
