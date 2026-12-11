
test_that("dissplot() shows a subtitle with the distance measure and methods", {
  set.seed(1234)
  x <- matrix(rnorm(60), ncol = 2)
  l <- rep(1:3, each = 10)
  pdf(NULL); on.exit(dev.off())

  a <- dissplot(x, plot = FALSE)
  expect_equal(a$dist_measure, "euclidean")
  expect_equal(seriation:::.dissplot_sub(a), "Euclidean distance · GW_single order")

  a <- dissplot(x, l, plot = FALSE)
  expect_equal(seriation:::.dissplot_sub(a),
    "Euclidean distance · QAP_LS cluster order · GW_single within clusters")

  a <- dissplot(dist(x, method = "manhattan"), l, method = list(inter_cluster = "Identity", intra_cluster = NA),
    plot = FALSE)
  expect_equal(a$dist_measure, "manhattan")
  expect_false(grepl("within", seriation:::.dissplot_sub(a)))

  # custom subtitles and no subtitle
  expect_no_error(dissplot(x, l))
  expect_no_error(dissplot(x, l, sub = "My subtitle"))
  expect_no_error(dissplot(x, l, sub = ""))
  expect_no_error(dissplot(x, l, silhouettes = TRUE))
})

test_that("dissplot() unpacks the cluster labels from clustering results", {
  set.seed(1234)
  x <- rbind(matrix(rnorm(40), ncol = 2), matrix(rnorm(40, 5), ncol = 2))
  pdf(NULL); on.exit(dev.off())

  km <- kmeans(x, 2)
  a <- dissplot(x, km, plot = FALSE)
  expect_equal(a$k, 2)
  expect_equal(sort(unique(a$labels)), c(1, 2))
  expect_equal(a$description$size, as.vector(table(km$cluster))[a$description$label])

  # element clustering (as in cluster::pam)
  expect_equal(dissplot(x, list(clustering = km$cluster), plot = FALSE)$labels, a$labels)

  # also with sampling and for ggdissplot
  expect_no_error(dissplot(x, km, sample = 20))
  skip_if_not_installed("ggplot2")
  expect_no_error(ggdissplot(x, km))
})
