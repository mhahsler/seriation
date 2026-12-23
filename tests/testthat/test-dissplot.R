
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
  expect_warning(dissplot(x, l, silhouettes = TRUE), "silhouette panel was removed")
  expect_warning(dissplot(x, l, newpage = FALSE), "not used anymore")
})

test_that("dissplot() uses base graphics and can be combined with mfrow", {
  set.seed(1234)
  x <- rbind(matrix(rnorm(40), ncol = 2), matrix(rnorm(40, 5), ncol = 2))
  l <- rep(1:2, each = 20)
  pdf(NULL); on.exit(dev.off())

  par(mfrow = c(1, 2))
  dissplot(x, l)
  f1 <- par("fig")
  dissplot(x, l, options = list(reverse_columns = TRUE))
  expect_equal(f1, c(0, .5, 0, 1))
  expect_equal(par("fig"), c(.5, 1, 0, 1))
  expect_equal(par("mfrow"), c(1, 2))
  par(mfrow = c(1, 1))

  # re-plotting the returned object
  a <- dissplot(x, l, options = list(plot = FALSE))
  expect_no_error(plot(a, main = "other", options = list(key = FALSE)))
  expect_no_error(plot(a, col = grDevices::gray(seq(1, 0, length.out = 10)), zlim = c(0, 5)))
  expect_no_error(plot(a, threshold = 3))
  expect_no_error(plot(a, cluster_lines = FALSE, cluster_labels = FALSE))
  # grid graphical parameters for lines and labels are translated
  expect_no_error(plot(a, gp_lines = grid::gpar(col = "red", lwd = 2),
    gp_labels = grid::gpar(col = "blue", fontsize = 8)))

  # labels of the clusters and the objects
  txt <- function(...) {
    options(dp_text = NULL)
    suppressMessages(trace("text", print = FALSE, where = asNamespace("graphics"),
      tracer = quote(options(dp_text = c(getOption("dp_text"), list(list(...)$labels))))))
    on.exit({suppressMessages(untrace("text", where = asNamespace("graphics")))
      options(dp_text = NULL)})
    force(...)
    getOption("dp_text")
  }
  res <- txt(plot(a, key = FALSE))
  expect_length(res, 2)  # top and left cluster labels
  expect_equal(as.character(res[[1]]), c("1", "2"))
  res <- txt(plot(a, key = FALSE, cluster_labels = FALSE))
  expect_length(res, 0)

  # without clusters
  expect_no_error(dissplot(x))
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

test_that("dissplot() threshold keeps zlim and whites out the key above it", {
  set.seed(1)
  x <- as.matrix(iris[sample(150), 1:4])
  args <- NULL
  pdf(NULL)
  # add = TRUE: do not remove the handler that undoes the mocked binding
  on.exit(dev.off(), add = TRUE)
  local_mocked_bindings(.pimage_impl = function(m, ..., zlim, .key_threshold) {
    args <<- list(zlim = zlim, threshold = .key_threshold)
    expect_true(all(m[!is.na(m)] <= 2))
    invisible(NULL)
  })

  dissplot(x, options = list(threshold = 2))
  # zlim is the range of the whole matrix (before the threshold is applied)
  expect_equal(args$zlim, range(dist(x)))
  expect_gt(args$zlim[2], 2)
  expect_equal(args$threshold, 2)

  # a given zlim is kept
  dissplot(x, options = list(threshold = 2, zlim = c(0, 1)))
  expect_equal(args$zlim, c(0, 1))
})
