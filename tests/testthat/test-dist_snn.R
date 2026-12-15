test_that("dist_snn() calculates shared nearest neighbor dissimilarities", {
  set.seed(1234)
  x <- matrix(rnorm(120), ncol = 2)
  d <- dist(x)
  k <- 5

  s <- dist_snn(d, k)
  expect_s3_class(s, "dist")
  expect_identical(attr(s, "Size"), attr(d, "Size"))
  expect_identical(attr(s, "method"), "shared nearest neighbor")
  expect_true(all(s >= 0 & s <= 1))
  # only k + 1 different values
  expect_true(all(round(c(s) * k, 8) %in% 0:k))

  # compare with a direct calculation
  m <- as.matrix(d)
  diag(m) <- Inf
  nn <- lapply(1:60, function(i) order(m[i, ])[1:k])
  ref <- matrix(0, 60, 60)
  for (i in 1:60) for (j in 1:60) ref[i, j] <- 1 - length(intersect(nn[[i]], nn[[j]])) / k
  expect_equal(as.matrix(s)[upper.tri(ref)], ref[upper.tri(ref)])

  # data and dist give the same result
  expect_equal(c(dist_snn(x, k)), c(s))
  expect_equal(c(dist_snn(x, k, dist_measure = "manhattan")),
    c(dist_snn(dist(x, method = "manhattan"), k)))

  expect_error(dist_snn(d), "'k'")
  expect_error(dist_snn(d, 0), "'k'")
  expect_error(dist_snn(d, 60), "'k'")
  expect_error(dist_snn(d, 2.5), "'k'")
})

test_that("dist_snn() separates clusters", {
  set.seed(1)
  x <- rbind(matrix(rnorm(100, 0, .2), ncol = 2), matrix(rnorm(100, 5, .2), ncol = 2))
  s <- as.matrix(dist_snn(x, 10))
  expect_true(all(s[1:50, 51:100] == 1))
  expect_true(mean(s[1:50, 1:50]) < 1)
})

test_that("dist_measure accepts a dist object for all rows (sampling first)", {
  set.seed(1)
  x <- create_mixture_data(200, k = 3, sd = .5)
  d <- dist_snn(x, 5)
  pdf(NULL)
  s <- sample_random(x, 50)
  r <- VAT(x, dist_measure = d, sample = s)
  expect_equal(r$sample, as.integer(s))
  expect_identical(attr(r$dist, "method"), attr(d, "method"))
  expect_equal(unname(as.matrix(r$dist)), unname(as.matrix(d)[s, s]))
  expect_no_error(VAT(x, dist_measure = d, sample = NULL))
  expect_no_error(order_plot(x, dist_measure = d, sample = s))
  expect_no_error(profile_plot(x, dist_measure = d, sample = s))
  expect_error(VAT(x, dist_measure = dist_snn(x[1:20, ], 5)), "all rows")
  dev.off()
})

test_that("dist functions without x return a function for the sample", {
  set.seed(1)
  x <- create_mixture_data(200, k = 3, sd = .5)
  f <- dist_snn(k = 5)
  expect_true(is.function(f))
  expect_equal(f(x), dist_snn(x, 5))
  expect_equal(dist_cophenetic(hclust_method = "average")(x),
    dist_cophenetic(x, hclust_method = "average"))
  expect_equal(dist_gaussian_kernel(sigma = 2)(x), dist_gaussian_kernel(x, 2))
  expect_equal(dist_path()(x), dist_path(x))
  set.seed(2); a <- dist_isolation_kernel(psi = 8, t = 20)(x)
  set.seed(2); b <- dist_isolation_kernel(x, 8, 20)
  expect_equal(a, b)
  pdf(NULL)
  r <- VAT(x, dist_measure = dist_snn(k = 5), sample = 50)
  expect_equal(attr(r$dist, "Size"), 50L)
  dev.off()
})
