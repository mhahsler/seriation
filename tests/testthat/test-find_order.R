test_that("find_order() handles all kinds of order specifications", {
  set.seed(1234)
  d <- dist(matrix(rnorm(40), ncol = 2))

  expect_equal(get_order(find_order(d, FALSE)), 1:20)
  expect_s3_class(find_order(d, TRUE), "ser_permutation")
  expect_equal(get_order(find_order(d, "olo")), get_order(seriate(d, "OLO")))
  expect_equal(get_order(find_order(d, "MST_VAT", control = list(start = 1))),
    get_order(seriate(d, "MST_VAT", control = list(start = 1))))

  # functions
  f <- function(d) seriate(d, "MST_VAT", control = list(start = 1))
  o <- find_order(d, f)
  expect_s3_class(o, "ser_permutation")
  expect_equal(get_order(o), get_order(f(d)))
  expect_equal(get_order(find_order(d, function(d) 20:1)), 20:1)

  # existing orders
  expect_equal(get_order(find_order(d, 20:1)), 20:1)
  expect_identical(find_order(d, o), o)

  expect_error(find_order(d, NULL))
  expect_error(find_order(d, c("OLO", "GW")))
  expect_error(find_order(d, NA))

  # lists with an element order (returned by plot functions) are unpacked
  expect_equal(get_order(find_order(d, list(order = 20:1, sample = 1:20))), 20:1)
  expect_identical(find_order(d, list(order = o)), o)
})

test_that("profile_plot() and order_plot() accept functions and TRUE/FALSE", {
  set.seed(1234)
  x <- matrix(rnorm(60), ncol = 2)
  d <- dist(x)
  pdf(NULL); on.exit(dev.off())

  f <- function(d) seriate(d, "MST_VAT", control = list(start = 1L))
  for (plot in list(profile_plot, order_plot)) {
    r <- plot(x, order = f, sample = NULL)
    expect_equal(as.integer(r$order), as.integer(get_order(f(dist(x)))))
    expect_identical(get_method(r$order), "MST_VAT")

    expect_equal(as.integer(plot(x, order = FALSE)$order), 1:30)
    expect_s3_class(plot(x, order = TRUE)$order, "ser_permutation_vector")
    expect_equal(as.integer(plot(x, order = 30:1)$order), 30:1)
    expect_error(plot(x, order = 5:1), "length")
  }

  # sampling is applied to functions but not to existing orders
  r <- profile_plot(x, order = function(d) seq_len(attr(d, "Size")), sample = 10)
  expect_length(r$order, 10)
  expect_length(r$sample, 10)
})

test_that("plot results with weights are honored", {
  set.seed(1)
  x <- create_mixture_data(500, k = 3, sd = .5)
  take <- suppressMessages(sample_kmeans(x, 40))
  w <- attr(take, "weight")
  expect_true(diff(range(w)) > 0)
  pdf(NULL)
  on.exit(dev.off())

  r <- VAT(x, sample = take)
  expect_equal(r$weight, w)
  d <- r$dist

  # weights are only found in a list with an order and the right length
  expect_equal(seriation:::.order_weight(r, 40), w)
  expect_null(seriation:::.order_weight(r, 41))
  expect_null(seriation:::.order_weight(r$order, 40))
  expect_null(seriation:::.order_weight(list(order = 1:40), 40))
  expect_null(seriation:::.order_weight(1:40, 40))

  # pimage() uses the weights: the plot is not the same as with equal weights
  usr <- function(...) {
    options(seriation_test_usr = NULL)
    suppressMessages(trace("plot.window", exit = quote(options(seriation_test_usr = par("usr"))),
      where = asNamespace("graphics"), print = FALSE))
    on.exit(suppressMessages(untrace("plot.window", where = asNamespace("graphics"))))
    force(...)
    getOption("seriation_test_usr")
  }
  u_w <- usr(pimage(d, r))
  u_e <- usr(pimage(d, r$order))
  expect_equal(u_w[2] - u_w[1], sum(w))
  expect_equal(u_e[2] - u_e[1], 40)
  # an explicit weight takes precedence
  u_x <- usr(pimage(d, r, weight = rep(2, 40)))
  expect_equal(u_x[2] - u_x[1], 80)

  # order_plot() and profile_plot()
  rp <- order_plot(d, order = r)
  expect_equal(rp$weight, w)
  rp <- profile_plot(d, order = r)
  expect_equal(rp$weight, w)
  expect_null(profile_plot(d, order = r$order)$weight)
  expect_null(order_plot(d, order = r$order)$weight)

  # the weights of dissplot() are in the order of the plot
  ds <- suppressMessages(dissplot(d, method = "OLO", sample = NULL))
  ds$weight <- seq_len(40)
  expect_equal(seriation:::.order_weight(ds, 40)[as.integer(ds$order)], seq_len(40))
})

test_that("the sample in a plot result is used", {
  set.seed(1)
  x <- create_mixture_data(1000, k = 3, size = c(10, 10, 1), outliers = 10)
  pdf(NULL)
  on.exit(dev.off())

  o <- suppressMessages(sVAT(x, sample = 50))
  expect_equal(seriation:::.order_sample(o, 1000), as.integer(o$sample),
    ignore_attr = TRUE)
  expect_equal(attr(seriation:::.order_sample(o, 1000), "weight"), o$weight)
  # only if x contains more objects than the order
  expect_null(seriation:::.order_sample(o, 50))
  expect_null(seriation:::.order_sample(o$order, 1000))
  expect_null(seriation:::.order_sample(list(order = o$order), 1000))

  r <- suppressMessages(order_plot(x, order = o))
  expect_equal(r$sample, o$sample)
  expect_length(r$order, 50)
  expect_equal(r$weight, o$weight)
  expect_equal(nrow(r$coordinates), 50)
  expect_equal(r$coordinates, suppressMessages(order_plot(x[o$sample, ], order = o))$coordinates)

  p <- suppressMessages(profile_plot(x, order = o))
  expect_equal(p$sample, o$sample)
  expect_equal(p$weight, o$weight)
  expect_length(p$profile, 50)

  # works with a dist object and ggplot2 functions
  d <- dist(x)
  r <- suppressMessages(order_plot(d, order = o))
  expect_equal(r$sample, o$sample)
})

test_that("plot results have class plot_order and a print method", {
  set.seed(1)
  x <- create_mixture_data(300, k = 3, sd = .5)
  pdf(NULL)
  on.exit(dev.off())

  r <- suppressMessages(sVAT(x, sample = 30))
  expect_s3_class(r, "plot_order")
  expect_named(r, c("order", "sample", "weight", "dist"))
  expect_equal(attr(r, "plot"), "sVAT")
  expect_equal(attr(r, "n"), 300)
  expect_equal(attr(r, "sample_method"), "mmrs")
  out <- capture.output(print(r))
  expect_match(out[1], "sVAT()", fixed = TRUE)
  expect_true(any(grepl("objects in the order: 30", out)))
  expect_true(any(grepl("30 of 300 objects (maximin random (MMRS) sample)", out, fixed = TRUE)))
  expect_true(any(grepl("weights:", out)))
  expect_identical(print(r), r)

  # all objects
  r <- VAT(x, sample = NULL)
  expect_equal(attr(r, "n"), 300)
  out <- capture.output(print(r))
  expect_true(any(grepl("none (all objects are used)", out, fixed = TRUE)))

  for (r in list(iVAT(x, sample = NULL), copheneticVAT(x, sample = NULL),
    order_plot(x, sample = NULL), profile_plot(x, sample = NULL))) {
    expect_s3_class(r, "plot_order")
    expect_false(is.null(attr(r, "plot")))
    expect_length(capture.output(print(r)), 6L)
  }
  r <- suppressMessages(profile_plot(x, sample = 100))
  expect_match(capture.output(print(r))[5], "100 of 300 objects \\(random sample\\)")

  # it can still be used as an order
  expect_s3_class(find_order(dist(x), VAT(x, sample = NULL)), "ser_permutation")
  expect_s3_class(
    suppressMessages(order_plot(x, order = sVAT(x, sample = 30))), "plot_order")
})
