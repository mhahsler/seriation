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
