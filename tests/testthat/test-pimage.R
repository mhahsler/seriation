
test_that("pimage invisibly returns the order used", {
  pdf(NULL); on.exit(dev.off())
  set.seed(1)
  m <- matrix(rnorm(30), 6, 5)
  expect_invisible(o <- pimage(m, "PCA"))
  expect_s3_class(o, "ser_permutation")
  expect_equal(get_order(o, 1), get_order(seriate(m, "PCA"), 1))
  expect_equal(get_order(pimage(m), 1), 1:6)
  d <- dist(m)
  o <- pimage(d, "OLO")
  expect_equal(length(get_order(o)), 6)
})
