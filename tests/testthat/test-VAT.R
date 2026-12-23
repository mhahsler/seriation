test_that("VAT, iVAT and path_dist work", {
  set.seed(1234)
  x <- matrix(rnorm(60), ncol = 2)
  d <- dist(x)

  expect_no_warning(VAT(d))
  expect_no_warning(iVAT(d))
  expect_no_warning(pd <- path_dist(d))
  expect_error(VAT(x))

  expect_s3_class(pd, "dist")
  expect_equal(attr(pd, "Size"), attr(d, "Size"))
  # path distances never exceed the original distances
  expect_true(all(pd <= d + 1e-12))
})

test_that("ggVAT and ggiVAT return ggplot objects", {
  skip_if_not_installed("ggplot2")
  set.seed(1234)
  d <- dist(matrix(rnorm(40), ncol = 2))
  expect_no_warning(p <- ggVAT(d))
  expect_s3_class(p, "ggplot")
  expect_no_warning(p <- ggiVAT(d))
  expect_s3_class(p, "ggplot")
})

test_that("create_lines_data() works", {
  set.seed(1234)
  expect_no_warning(x <- create_lines_data(50))
  expect_equal(nrow(x), 50L)
})
