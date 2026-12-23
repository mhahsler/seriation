test_that("MST ties = \"closest_to_last\" breaks ties by the most recently added object", {
  # Bezdek and Hathaway (2002): among tied candidates, prefer the object
  # whose minimal distance is to the most recently added object.
  m <- matrix(9, 5, 5)
  diag(m) <- 0
  m[1, 5] <- m[5, 1] <- 10 # longest edge: start at object 5
  m[5, 2] <- m[2, 5] <- 1
  m[5, 3] <- m[3, 5] <- 5
  m[5, 4] <- m[4, 5] <- 5
  m[2, 4] <- m[4, 2] <- 5 # 4 is tied with 3 but close to the last added (2)
  d <- as.dist(m)
  expect_equal(as.integer(get_order(seriate(d, "MST", control = list(start = 5)))), c(5L, 2L, 4L, 3L, 1L))
  # smallest index (as OPTICS)
  expect_equal(as.integer(get_order(seriate(d, "MST",
    control = list(start = 5, ties = "lower_id")))), c(5L, 2L, 3L, 4L, 1L))
  expect_error(seriate(d, "MST", control = list(ties = "x")))
})

test_that("dissplot() returns the order as a ser_permutation_vector", {
  set.seed(1234)
  x <- matrix(rnorm(80), ncol = 2, dimnames = list(paste0("o", 1:40), NULL))
  d <- dist(x)
  pdf(NULL)
  on.exit(dev.off())

  o <- dissplot(d)$order
  # the same type as the result of seriate()
  expect_s3_class(o, "ser_permutation")
  expect_s3_class(o[[1]], "ser_permutation_vector")
  expect_identical(get_method(o[[1]]), "GW_single")
  expect_setequal(as.integer(get_order(o)), 1:40)
  # the dendrogram is available if the whole matrix is reordered
  expect_s3_class(o[[1]], "hclust")
  # names are the labels of the objects in the order
  expect_identical(names(get_order(o)), rownames(x)[as.integer(get_order(o))])

  # the capitalization of the method name in the registry is used
  expect_identical(get_method(seriate(d, "olo")[[1]]), "OLO")
})

test_that("ser_dist() sets the method attribute", {
  set.seed(1234)
  o <- ser_permutation(ser_permutation_vector(sample(8)), ser_permutation_vector(sample(8)),
    ser_permutation_vector(sample(8)))
  for (m in c("spearman", "kendall", "manhattan", "euclidean", "hamming", "ppc", "aprd"))
    for (rev in c(TRUE, FALSE))
      expect_identical(attr(ser_dist(o, method = m, reverse = rev), "method"), m)
})


