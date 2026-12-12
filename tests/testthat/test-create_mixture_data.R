test_that("create_mixture_data() creates mixtures with outliers", {
  set.seed(1234)
  x <- create_mixture_data(1000, k = 3, size = c(10, 5, 1), outliers = 5)
  expect_s3_class(x, "data.frame")
  expect_equal(dim(x), c(1000L, 2L))
  expect_named(x, c("x", "y"))
  id <- attr(x, "id")
  expect_length(id, 1000)
  expect_equal(sum(id == 0), 5)
  expect_equal(sort(unique(id)), 0:3)
  # sizes are proportional (outliers are not part of the components)
  tab <- as.vector(table(id[id > 0]))
  expect_equal(sum(tab), 995)
  expect_equal(tab, c(622L, 311L, 62L), tolerance = 0.01)

  # outliers are far away from all components
  centers <- sapply(1:3, function(i) colMeans(x[id == i, ]))
  dmin <- apply(x[id == 0, ], 1, function(p) min(sqrt(colSums((centers - p)^2))))
  expect_true(all(dmin > 4))

  # no outliers by default, other dimensions, a single component
  x <- create_mixture_data(100, k = 1)
  expect_equal(dim(x), c(100L, 2L))
  expect_true(all(attr(x, "id") == 1))
  x <- create_mixture_data(120, k = 4, dim = 5, sd = c(1, 2, 1, .5))
  expect_equal(dim(x), c(120L, 5L))
  expect_named(x, paste0("x", 1:5))
  expect_equal(as.vector(table(attr(x, "id"))), rep(30L, 4))

  # reproducible
  set.seed(1); a <- create_mixture_data(50, outliers = 2)
  set.seed(1); expect_identical(a, create_mixture_data(50, outliers = 2))

  expect_error(create_mixture_data(10, k = 3, outliers = 10))
  expect_error(create_mixture_data(10, k = 3, size = c(1, 2)))
  expect_error(create_mixture_data(10, dim = 1))
  expect_error(create_mixture_data(5, k = 10))
})
