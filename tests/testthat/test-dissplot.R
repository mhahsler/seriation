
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
    "Euclidean distance · QAP_LS/GW_single order")

  a <- dissplot(dist(x, method = "manhattan"), l, order = list(inter_cluster = "Identity", intra_cluster = NA),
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

test_that("dissplot() accepts the deprecated argument 'method'", {
  set.seed(1)
  x <- matrix(rnorm(60), ncol = 2)
  pdf(NULL)
  on.exit(dev.off(), add = TRUE)
  expect_warning(a <- dissplot(x, method = "OLO", sample = NULL,
    options = list(plot = FALSE)), "deprecated")
  b <- dissplot(x, order = "OLO", sample = NULL, options = list(plot = FALSE))
  expect_equal(get_order(a$order), get_order(b$order))
  expect_warning(g <- ggdissplot(x, method = "OLO", sample = NULL), "deprecated")
  expect_s3_class(g, "ggplot")
})

test_that("dissplot() accepts orders like the other plot functions", {
  set.seed(1)
  x <- matrix(rnorm(80), ncol = 2)
  d <- dist(x)
  np <- list(plot = FALSE)
  f <- function(...) suppressMessages(dissplot(..., sample = NULL, options = np))

  # method name, FALSE/NA, TRUE
  expect_equal(as.integer(get_order(f(d, order = "OLO")$order)),
    as.integer(get_order(seriate(d, "OLO"))))
  # no reordering (and no order in the result without clusters)
  expect_null(f(d, order = FALSE)$order)
  expect_null(f(d, order = NA)$order)
  expect_no_error(f(d, order = TRUE))

  # existing orders
  o <- seriate(d, "OLO")
  expect_equal(as.integer(get_order(f(d, order = o)$order)), as.integer(get_order(o)))
  expect_equal(as.integer(get_order(f(d, order = get_order(o))$order)),
    as.integer(get_order(o)))
  a <- f(d, order = \(d) seriate(d, "GW"))
  expect_equal(as.integer(get_order(a$order)), as.integer(get_order(seriate(d, "GW"))))
  # result of a plot function
  pdf(NULL)
  on.exit(dev.off(), add = TRUE)
  op <- suppressMessages(order_plot(d, order = "OLO", sample = NULL))
  expect_equal(as.integer(get_order(f(d, order = op)$order)),
    as.integer(get_order(op$order)))
  # data matrix
  expect_equal(as.integer(get_order(f(x, order = o)$order)), as.integer(get_order(o)))

  # a dendrogram is kept for a hierarchical order
  expect_s3_class(f(d, order = seriate(d, "GW"))$order[[1]], "ser_permutation_vector")

  # wrong length / not a permutation
  expect_error(f(d, order = 1:10), "length")
  expect_error(f(d, order = rep(1L, 40)))

  # clusters: an order must keep them together
  l <- rep(1:2, each = 20)
  expect_error(f(d, l, order = sample(40)), "together")
  oc <- c(21:40, 20:1)
  a <- f(d, l, order = oc)
  expect_equal(as.integer(get_order(a$order)), oc)
  expect_equal(a$k, 2L)

  expect_no_error(suppressMessages(ggdissplot(d, order = o, sample = NULL)))
  expect_error(dissplot(d, order = NULL), "NULL")
})

test_that("print() of dissplot() results lists the elements", {
  set.seed(1)
  a <- dissplot(dist(matrix(rnorm(60), ncol = 2)), sample = NULL,
    options = list(plot = FALSE))
  out <- capture.output(print(a))
  expect_true(any(grepl("^  elements: +x_reordered, .*order", out)))
  expect_true(any(grepl("^dissplot\\(\\)", out)))
  expect_true(any(grepl("sample: +none", out)))

  x <- create_mixture_data(300, k = 3)
  a <- suppressMessages(dissplot(x, sample = 60, options = list(plot = FALSE)))
  expect_true(any(grepl("60 of 300", capture.output(print(a)))))
})

test_that("dissplot() triangle, cluster and weight arguments are options", {
  set.seed(1)
  x <- create_mixture_data(60, k = 2)
  l <- rep(1:2, each = 30)
  pdf(NULL)
  on.exit(dev.off(), add = TRUE)
  f <- function(...) suppressMessages(dissplot(x, l, sample = NULL, ...))

  expect_no_error(f(options = list(upper_tri = FALSE, lower_tri = TRUE, diag = FALSE)))
  expect_no_error(f(options = list(cluster_labels = FALSE, cluster_lines = FALSE,
    reverse_columns = TRUE, use_sample_weights = FALSE)))
  a <- f(options = list(plot = FALSE))
  expect_no_error(plot(a, options = list(upper_tri = "average", lower_tri = FALSE)))
  expect_no_error(plot(a, upper_tri = FALSE))

  # the former arguments are still accepted with a warning
  expect_warning(f(upper_tri = FALSE), "moved to 'options'")
  expect_warning(f(cluster_labels = FALSE, reverse_columns = TRUE), "were moved")
  # and are not arguments anymore
  expect_false(any(c("upper_tri", "lower_tri", "diag", "cluster_labels",
    "cluster_lines", "reverse_columns", "use_sample_weights") %in%
      names(formals(dissplot))))
  # ggdissplot() has the same options mechanism
  expect_false(any(c("upper_tri", "lower_tri", "diag", "cluster_labels",
    "cluster_lines", "reverse_columns") %in% names(formals(ggdissplot))))
  g <- function(...) suppressMessages(ggdissplot(x, l, sample = NULL, ...))
  expect_s3_class(g(options = list(upper_tri = FALSE, lower_tri = TRUE, diag = FALSE,
    cluster_labels = FALSE, cluster_lines = FALSE, reverse_columns = TRUE)),
    "ggplot")
  # triangles are shown or blanked out
  d_all <- g()$data
  d_lower <- g(options = list(upper_tri = FALSE))$data
  expect_gt(sum(is.na(d_lower$x)), sum(is.na(d_all$x)))
  # no cluster lines and labels
  expect_length(g(options = list(cluster_lines = FALSE))$layers,
    length(g()$layers) - 2L)
  # still accepted in ... with a warning
  expect_warning(g(upper_tri = FALSE), "moved to 'options'")
  # other arguments are passed on to ggpimage()
  expect_s3_class(g(zlim = c(0, 5)), "ggplot")
})
