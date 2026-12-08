test_that("copheneticVAT() works", {
  set.seed(1234)
  x <- rbind(matrix(rnorm(40, 0, .3), ncol = 2), matrix(rnorm(40, 5, .3), ncol = 2))
  d <- dist(x)
  pdf(NULL)
  on.exit(dev.off())

  m <- seriation:::.copheneticVAT_matrix(d, "single", "OLO", NULL, "euclidean")
  expect_equal(dim(m), c(40L, 40L))

  # lower triangle (incl. diagonal): ordered distances; upper: cophenetic distances
  o <- get_order(seriate(d, "OLO_single"))
  expect_equal(m[lower.tri(m, diag = TRUE)],
    as.matrix(d)[o, o][lower.tri(m, diag = TRUE)])
  expect_equal(m[upper.tri(m)], as.matrix(path_dist(d))[o, o][upper.tri(m)])

  # data give the same matrix
  expect_equal(seriation:::.copheneticVAT_matrix(x, "single", "OLO", NULL, "euclidean"), m)

  # rank transform: off-diagonal values are ranks in [0, 1], order is preserved
  mr <- seriation:::.copheneticVAT_matrix(d, "single", "OLO", NULL, "euclidean", transform = "rank")
  off <- row(m) != col(m)
  expect_true(all(mr[off] >= 0 & mr[off] <= 1))
  expect_equal(max(mr[off]), 1)
  expect_equal(unname(diag(mr)), rep(0, 40))
  expect_equal(unname(rank(mr[off])), unname(rank(m[off])))
  ms <- seriation:::.copheneticVAT_matrix(d, "single", "OLO", NULL, "euclidean", transform = "sqrt")
  expect_equal(ms, sqrt(m))
  # stretch: the cophenetic triangle has the range of the lower triangle
  for (h in c("single", "complete")) {
    m0 <- seriation:::.copheneticVAT_matrix(d, h, "OLO", NULL, "euclidean")
    mst <- seriation:::.copheneticVAT_matrix(d, h, "OLO", NULL, "euclidean", transform = "stretch")
    expect_equal(mst[lower.tri(mst, diag = TRUE)], m0[lower.tri(m0, diag = TRUE)])
    expect_equal(range(mst[upper.tri(mst)]), range(m0[lower.tri(m0)]))
    # linear: order of the cophenetic distances is preserved
    expect_equal(unname(rank(mst[upper.tri(mst)])), unname(rank(m0[upper.tri(m0)])))
  }
  expect_no_error(copheneticVAT(d, transform = "stretch"))
  expect_no_error(copheneticVAT(d, transform = "rank"))
  expect_no_error(copheneticVAT(d, transform = "sqrt", keylab = "x"))
  expect_error(copheneticVAT(d, transform = "log"))

  # any hclust linkage method; the dendrogram is used for order and distances
  for (h in c("single", "complete", "average", "ward.D2", "ward.D", "mcquitty", "median", "centroid")) {
    mh <- seriation:::.copheneticVAT_matrix(d, h, "GW", NULL, "euclidean")
    o <- get_order(reorder(hclust(d, h), d, method = "GW"))
    expect_equal(mh[upper.tri(mh)],
      as.matrix(cophenetic(hclust(d, h)))[o, o][upper.tri(mh)])
    expect_equal(mh[lower.tri(mh, diag = TRUE)],
      as.matrix(d)[o, o][lower.tri(mh, diag = TRUE)])
  }

  # every transform has a key label
  for (tr in c("stretch", "none", "rank", "sqrt"))
    expect_match(seriation:::.copheneticVAT_keylab(tr), "distance|rank")
  expect_length(unique(sapply(c("stretch", "none", "rank", "sqrt"),
    seriation:::.copheneticVAT_keylab)), 4L)

  # default transform is "stretch"; all transforms can be selected
  for (tr in c("stretch", "none", "rank", "sqrt"))
    expect_no_error(copheneticVAT(d, transform = tr))
  expect_no_error(copheneticVAT(d))

  for (h in c("single", "average", "complete", "ward.D2", "mcquitty"))
    expect_no_error(copheneticVAT(d, hclust_method = h))
  expect_no_error(copheneticVAT(x, reordering = "GW"))
  expect_error(copheneticVAT(d, hclust_method = "nope"))
  expect_error(copheneticVAT(d, reordering = "nope"))
  expect_error(copheneticVAT(1:10))

  # cophenetic distance of the clustering used for the order
  m <- seriation:::.copheneticVAT_matrix(d, "complete", "GW", NULL, "euclidean")
  o <- get_order(seriate(d, "GW_complete"))
  expect_equal(m[upper.tri(m)],
    as.matrix(cophenetic(hclust(d, "complete")))[o, o][upper.tri(m)])
})

test_that("ggcopheneticVAT() works", {
  skip_if_not_installed("ggplot2")
  set.seed(1234)
  x <- rbind(matrix(rnorm(40, 0, .3), ncol = 2), matrix(rnorm(40, 5, .3), ncol = 2))
  g <- ggcopheneticVAT(dist(x), hclust_method = "average")
  expect_s3_class(g, "ggplot")
  expect_no_error(ggplot2::ggplot_build(g))
  expect_s3_class(ggcopheneticVAT(x), "ggplot")
  for (tr in c("rank", "sqrt", "stretch"))
    expect_no_error(ggplot2::ggplot_build(ggcopheneticVAT(x, transform = tr)))
})

test_that("copheneticVAT() returns the order, sample, and dendrogram", {
  set.seed(1234)
  x <- rbind(matrix(rnorm(40, 0, .3), ncol = 2), matrix(rnorm(40, 5, .3), ncol = 2))
  pdf(NULL)
  on.exit(dev.off())

  r <- copheneticVAT(x, hclust_method = "average", reordering = "GW")
  expect_named(r, c("order", "sample", "hclust", "cophenetic"))
  expect_equal(r$sample, 1:40)
  expect_setequal(r$order, 1:40)
  expect_s3_class(r$hclust, "hclust")
  expect_s3_class(r$cophenetic, "dist")
  expect_equal(r$cophenetic, cophenetic(hclust(dist(x), "average")))
  expect_equal(r$order, as.integer(get_order(reorder(hclust(dist(x), "average"), dist(x), method = "GW"))))

  expect_message(r <- copheneticVAT(x, sample = 25), "random sample")
  expect_length(r$sample, 25L)
  expect_s3_class(r$hclust, "hclust")
  expect_equal(attr(r$cophenetic, "Size"), 25L)
})
