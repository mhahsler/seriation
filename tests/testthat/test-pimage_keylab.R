test_that("pimage_grid() makes room for the key label", {
  pdf(NULL)
  on.exit(dev.off())
  d <- dist(matrix(rnorm(60), ncol = 2))

  # label position: traditional 4 lines for narrow tick labels, further right for wide ones
  w <- function(range)
    grid::convertWidth(seriation:::.colorkey_label_x(range, grid::unit(1, "lines")),
      "lines", valueOnly = TRUE)
  expect_equal(w(c(0, 4)), 4)
  expect_gt(w(c(0, 4e7)), 4)
  expect_gt(w(c(0, 4e7)), w(c(0, 4000)))

  expect_no_error(pimage_grid(d, keylab = "a rather long label"))
  expect_no_error(pimage_grid(d * 1e7, keylab = "a rather long label"))
  expect_no_error(pimage_grid(d, keylab = ""))
  # single value: no key axis
  expect_no_error(pimage_grid(matrix(1, 3, 3), keylab = "x"))
})
