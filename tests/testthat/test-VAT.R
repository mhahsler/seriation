test_that("VAT, iVAT and path_dist work and are deprecated (moved to VAT)", {
  set.seed(1234)
  x <- matrix(rnorm(60), ncol = 2)
  d <- dist(x)

  expect_warning(VAT(d), "moved to package VAT")
  expect_warning(iVAT(d), "VAT::iVAT")
  expect_warning(pd <- path_dist(d), "VAT::dist_path")
  expect_warning(expect_error(VAT(x)), "moved to package VAT")

  expect_s3_class(pd, "dist")
  expect_equal(attr(pd, "Size"), attr(d, "Size"))
  # path distances never exceed the original distances
  expect_true(all(pd <= d + 1e-12))
})

test_that("ggVAT and ggiVAT return ggplot objects and are deprecated", {
  skip_if_not_installed("ggplot2")
  set.seed(1234)
  d <- dist(matrix(rnorm(40), ncol = 2))
  expect_warning(p <- ggVAT(d), "VAT::ggVAT")
  expect_s3_class(p, "ggplot")
  expect_warning(p <- ggiVAT(d), "VAT::ggiVAT")
  expect_s3_class(p, "ggplot")
})

test_that("create_lines_data() is deprecated", {
  set.seed(1234)
  expect_warning(x <- create_lines_data(50), "VAT::create_lines_data")
  expect_equal(nrow(x), 50L)
})
