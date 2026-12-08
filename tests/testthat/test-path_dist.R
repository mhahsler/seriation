test_that("path_dist() is the cophenetic distance of single linkage", {
  set.seed(1234)
  d <- dist(matrix(rnorm(200), ncol = 2))
  expect_equal(as.matrix(path_dist(d)),
    as.matrix(cophenetic(hclust(d, method = "single"))),
    ignore_attr = TRUE)

  # the minimax distance is never larger than the direct distance
  expect_true(all(path_dist(d) <= d + 1e-12))
})

test_that("cophenetic_dist() works", {
  set.seed(1234)
  x <- matrix(rnorm(200), ncol = 2)
  d <- dist(x)

  # default is single linkage, which is the path distance
  expect_s3_class(cophenetic_dist(d), "dist")
  expect_equal(c(cophenetic_dist(d)), c(path_dist(d)))
  # data are converted with dist_measure
  expect_equal(cophenetic_dist(x), cophenetic_dist(d))
  expect_equal(c(cophenetic_dist(x, dist_measure = "manhattan")),
    c(path_dist(dist(x, method = "manhattan"))))

  # other linkage methods
  expect_equal(c(cophenetic_dist(d, hclust_method = "complete")),
    c(cophenetic(hclust(d, method = "complete"))))
  expect_error(cophenetic_dist(d, hclust_method = "nope"))

  d_na <- d
  d_na[1] <- NA
  expect_error(cophenetic_dist(d_na))
})
