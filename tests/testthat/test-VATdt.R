test_that("VATdt estimates the number of clusters", {
  set.seed(1234)
  x <- create_mixture_data(400, k = 4, sd = .3)
  res <- VATdt(x)
  expect_s3_class(res, "plot_order")
  expect_equal(length(res$d), 400)
  expect_equal(res$k, 4L)
  expect_equal(length(res$borders), 3L)
  expect_equal(VATdt_k(x), 4L)

  # iris: Hu (2012) reports two clusters (two of the species overlap)
  set.seed(1234)
  expect_equal(VATdt_k(as.matrix(iris[, 1:4])), 2L)
})

test_that("VATdt is invariant to scaling and returns the curves", {
  set.seed(1234)
  x <- create_mixture_data(200, k = 3, sd = .3)
  # MST_VAT starts with a random object of the largest distance
  set.seed(1); r1 <- VATdt(x)
  set.seed(1); r2 <- VATdt(x * 10)
  expect_equal(r1$d, r2$d)
  expect_equal(r1$parameters$m, 10)
  expect_equal(r1$parameters$M, 50)
  expect_equal(r1$parameters$w, 30)
  # m = 1 is the r-curve
  r3 <- VATdt(x, m = 1)
  expect_equal(r3$m, r3$r)
  expect_equal(r1$d, r1$m - r1$M)
})

test_that("VATdt checks its arguments", {
  x <- matrix(rnorm(40), ncol = 2)
  expect_error(VATdt(x, ceiling = 0, floor = 0.1))
  expect_error(VATdt(x, m = 0))
  expect_error(VATdt(x[1:2, ]))
})
