test_that("get_hclust() returns the dendrogram of an order", {
  set.seed(1234)
  x <- matrix(rnorm(80), ncol = 2, dimnames = list(paste0("o", 1:40), NULL))
  d <- dist(x)
  pdf(NULL)
  on.exit(dev.off())

  # seriation results
  o <- seriate(d, "GW")
  hc <- get_hclust(o)
  expect_identical(class(hc), "hclust")
  expect_equal(hc$order, as.integer(get_order(o)), ignore_attr = TRUE)
  expect_identical(class(get_hclust(o[[1]])), "hclust")
  expect_equal(get_hclust(o[[1]])$merge, hc$merge)
  expect_no_error(plot(hc))

  # the results of the plot functions
  for (r in list(order_plot(x, order = "OLO"), profile_plot(x, order = "OLO"),
    order_plot(d, order = o), profile_plot(d, order = o))) {
    h <- get_hclust(r)
    expect_s3_class(h, "hclust")
    expect_equal(as.integer(h$order), as.integer(get_order(r)))
  }
  expect_equal(get_hclust(order_plot(d, order = o))$merge, hc$merge)

  # dissplot without clusters has the dendrogram, with clusters not
  ds <- dissplot(d, order = "GW", sample = NULL)
  expect_s3_class(get_hclust(ds), "hclust")
  expect_error(get_hclust(dissplot(d, cluster = rep(1:2, each = 20), sample = NULL)),
    "No dendrogram")

  # no dendrogram available
  expect_error(get_hclust(seriate(d, "TSP")), "No dendrogram")
  expect_error(get_hclust(seriate(d, "TSP")[[1]]), "TSP")
  expect_error(get_hclust(order_plot(x, order = "TSP")), "No dendrogram")
  expect_error(get_hclust(profile_plot(x, order = sample(40))), "No dendrogram")
  expect_error(get_hclust(ser_permutation(sample(10))), "No dendrogram")
})

test_that("get_order() works for the results of the plot functions", {
  set.seed(1234)
  x <- matrix(rnorm(80), ncol = 2, dimnames = list(paste0("o", 1:40), NULL))
  pdf(NULL)
  on.exit(dev.off())

  r <- order_plot(x, order = "GW")
  expect_equal(get_order(r), get_order(r$order))
  expect_setequal(get_order(r), 1:40)
  expect_equal(get_order(profile_plot(x, order = 40:1)), get_order(40:1), ignore_attr = TRUE)
  ds <- dissplot(dist(x), order = "OLO", sample = NULL)
  expect_equal(get_order(ds), get_order(ds$order))
  expect_equal(get_rank(r), get_rank(r$order))
  expect_error(get_order(structure(list(a = 1), class = "plot_order")), "order")
})

test_that("hclust objects have the call of seriate() and the seriation method", {
  set.seed(1234)
  x <- matrix(rnorm(80), ncol = 2)
  d <- dist(x)

  hc <- get_hclust(seriate(d, "GW_single"))
  expect_identical(hc$method, "GW_single")
  expect_identical(deparse(hc$call), 'seriate(x = d, method = "GW_single")')
  expect_identical(hc$dist.method, "euclidean")
  expect_identical(get_hclust(seriate(d, "OLO"))$method, "OLO")

  # heatmap seriation of a matrix
  hm <- seriate(x, "Heatmap")
  expect_identical(deparse(get_hclust(hm)$call), 'seriate(x = x, method = "Heatmap")')
  expect_identical(get_hclust(hm)$method, "OLO_complete")
  expect_identical(get_hclust(hm, dim = 2)$method, "OLO_complete")

  # a user supplied dendrogram is not changed
  my <- hclust(d, "single")
  o <- seriate(d, "GW", hclust = my)
  expect_identical(get_hclust(o)$call, my$call)
  expect_identical(get_hclust(o)$method, "single")

  # the labels of plot() come from the call
  pdf(NULL); on.exit(dev.off())
  expect_no_error(plot(hc))
  expect_output(print(hc), "seriate")
})

test_that("get_hclust() works for matrices (dim) and has a default error", {
  data("Wood")
  o <- seriate(Wood, "Heatmap")
  h1 <- get_hclust(o)
  h2 <- get_hclust(o, dim = 2)
  expect_s3_class(h1, "hclust")
  expect_s3_class(h2, "hclust")
  expect_length(h1$order, nrow(Wood))
  expect_length(h2$order, ncol(Wood))
  expect_equal(as.integer(h2$order), as.integer(get_order(o, 2)))
  expect_error(get_hclust(1:10), "No dendrogram accessor")
})
