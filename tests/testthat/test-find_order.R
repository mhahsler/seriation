test_that("find_order() handles all kinds of order specifications", {
  set.seed(1234)
  d <- dist(matrix(rnorm(40), ncol = 2))

  expect_equal(get_order(find_order(d, FALSE)), 1:20)
  expect_s3_class(find_order(d, TRUE), "ser_permutation")
  expect_equal(get_order(find_order(d, "olo")), get_order(seriate(d, "OLO")))
  expect_equal(get_order(find_order(d, "MST", control = list(start = 1))),
    get_order(seriate(d, "MST", control = list(start = 1))))

  # functions
  f <- function(d) seriate(d, "MST", control = list(start = 1))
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

test_that("plot results with weights are honored", {
  set.seed(1)
  x <- create_mixture_data(500, k = 3, sd = .5)
  take <- suppressMessages(sample_kmeans(x, 40))
  w <- attr(take, "weight")
  expect_true(diff(range(w)) > 0)
  pdf(NULL)
  on.exit(dev.off())

  d <- dist(x[take, ])
  r <- list(order = seriate(d, "OLO")[[1]], sample = as.integer(take), weight = w, dist = d)

  # weights are only found in a list with an order and the right length
  expect_equal(seriation:::.order_weight(r, 40), w)
  expect_null(seriation:::.order_weight(r, 41))
  expect_null(seriation:::.order_weight(r$order, 40))
  expect_null(seriation:::.order_weight(list(order = 1:40), 40))
  expect_null(seriation:::.order_weight(1:40, 40))

  # pimage() uses the weights: the plot is not the same as with equal weights
  u_w <- image_usr(pimage(d, r))
  u_e <- image_usr(pimage(d, r$order))
  expect_equal(u_w[2] - u_w[1], sum(w))
  expect_equal(u_e[2] - u_e[1], 40)
  # an explicit weight takes precedence
  u_x <- image_usr(pimage(d, r, weight = rep(2, 40)))
  expect_equal(u_x[2] - u_x[1], 80)

  # the weights of dissplot() are in the order of the plot
  ds <- suppressMessages(dissplot(d, method = "OLO", sample = NULL))
  ds$weight <- seq_len(40)
  expect_equal(seriation:::.order_weight(ds, 40)[as.integer(get_order(ds$order))], seq_len(40))
})

