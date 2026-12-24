## the orders of a seriation (the calls stored in the dendrograms differ)
.orders <- function(o) lapply(o, function(v) as.integer(get_order(v)))

test_that("hmap() with distance margins works with par(mfrow)", {
  Wood <- small_wood()
  op <- par(mfrow = c(1, 2), mar = c(5, 4, 4, 2) + .1, xpd = FALSE)
  on.exit(par(op))
  mar <- par("mar")

  expect_no_error(r <- hmap(Wood, plot_margins = "distances", main = "A"))
  expect_equal(par("mfg")[1:2], c(1L, 1L))
  expect_no_error(hmap(Wood, plot_margins = "distances", asp = 1,
    showdist = "row", order = "MDS_angle"))
  expect_equal(par("mfg")[1:2], c(1L, 2L))

  # graphics parameters are restored
  expect_equal(par("mar"), mar)
  expect_false(par("xpd"))
  expect_s3_class(r$o, "ser_permutation")
})

test_that("hmap() options for distance margins", {
  Wood <- small_wood()
  for (sd in c("none", "row", "column", "both"))
    expect_no_error(hmap(Wood, plot_margins = "distances", showdist = sd))
  expect_error(hmap(Wood, plot_margins = "distances", showdist = "x"), "showdist")
  expect_no_error(hmap(Wood, plot_margins = "distances", margins = c(3, 4),
    keylab = "z", key = FALSE))
  expect_no_error(hmap(Wood, plot_margins = "none"))
  d <- dist(Wood[1:30, ])
  expect_no_error(hmap(d, plot_margins = "distances", asp = 1))
})

test_that("hmap() key options", {
  Wood <- small_wood()
  # key is passed on to pimage() (key of the image); margin_parameter$key
  # controls the keys of the distance matrices
  for (k in c(FALSE, TRUE)) {
    expect_no_error(hmap(Wood, plot_margins = "distances", key = k))
    expect_no_error(hmap_dist(Wood, margin_parameter = list(key = k)))
  }
  expect_no_error(hmap(Wood, plot_margins = "distances", showdist = "none",
    key = TRUE))

  # which keys are drawn: each key bar and each panel is drawn with rect()
  n_rect <- function(...) {
    options(seriation_test_rect = 0)
    suppressMessages(trace("rect",
      quote(options(seriation_test_rect = getOption("seriation_test_rect") + 1)),
      where = asNamespace("graphics"), print = FALSE))
    on.exit({
      suppressMessages(untrace("rect", where = asNamespace("graphics")))
      options(seriation_test_rect = NULL)
    })
    hmap_dist(Wood, ...)
    getOption("seriation_test_rect")
  }
  none <- n_rect(key = FALSE, margin_parameter = list(key = FALSE))
  matrix <- n_rect(margin_parameter = list(key = FALSE))
  both <- n_rect()
  expect_lt(none, matrix)
  expect_lt(matrix, both)
})

test_that("margin_parameter and arguments passed on to pimage()", {
  Wood <- small_wood()
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())

  # col_dist of hmap() is margin_parameter$col
  expect_no_error(hmap(Wood, plot_margins = "distances",
    col_dist = greens(50)))
  expect_no_error(hmap_dist(Wood, margin_parameter = list(col = greens(50))))
  expect_no_error(hmap(Wood, plot_margins = "distances",
    margin_parameter = list(col = greens(50), key = FALSE)))

  # zlim, keylab and sub go to pimage(); the data has negative values after scaling
  expect_no_error(hmap_dist(Wood, zlim = c(0, 1), keylab = "z", sub = "s"))
  expect_no_error(hmap_dist(Wood, showdist = "none", zlim = c(0, 1)))
  expect_no_error(hmap_dist(Wood, margins = c(3, 4), main = "A"))

  # control is only available in hmap()
  expect_false("control" %in% names(formals(hmap_dist)))
  expect_false("control" %in% names(formals(hmap_dendrogram)))
  expect_no_error(hmap(Wood, plot_margins = "distances",
    control = list(seriation_method = "OLO_ward")))
})

test_that("hmap_dist() and hmap_dendrogram() match hmap()", {
  Wood <- small_wood()
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())

  r_hmap <- hmap(Wood, plot_margins = "distances")
  r_dist <- hmap_dist(Wood)
  expect_identical(r_dist, r_hmap)
  expect_s3_class(r_dist$o, "ser_permutation")
  expect_equal(r_dist$seriation_method, "OLO_complete")

  r_hmap <- hmap(Wood, plot_margins = "dendrogram")
  r_dend <- hmap_dendrogram(Wood)
  expect_identical(r_dend, r_hmap)
  expect_true(all(sapply(r_dend$o, inherits, "hclust")))

  # options are passed on
  expect_no_error(hmap_dist(Wood, order = "MDS_angle", showdist = "row",
    asp = 1, keylab = "z"))
  expect_no_error(hmap_dendrogram(Wood, order = "OLO_ward", scale = "row",
    main = "A"))

  # dist objects
  d <- dist(Wood[1:30, ])
  expect_identical(hmap_dist(d), hmap(d, plot_margins = "distances"))
  expect_no_error(hmap_dendrogram(d))
})

test_that("hmap_dendrogram() needs a method that produces dendrograms", {
  Wood <- small_wood()
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())

  expect_error(hmap_dendrogram(Wood, order = "MDS_angle"), "dendrogram")

  # hmap() falls back to distance matrices with a warning
  expect_warning(hmap(Wood, order = "MDS_angle", plot_margins = "dendrogram"),
    "Dendrogramms")
  # ... and in "auto" mode silently
  expect_no_warning(hmap(Wood, order = "MDS_angle"))
})

test_that("hmap_dist() uses a symmetric zlim for negative data", {
  Wood <- small_wood()
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())

  zlim_used <- NULL
  local_mocked_bindings(pimage = function(x, ..., zlim = NULL) {
    zlim_used <<- zlim
    invisible(NULL)
  })

  x <- as.matrix(Wood)
  expect_true(any(x < 0))
  hmap_dist(x, showdist = "none")
  expect_equal(zlim_used, max(abs(range(x))) * c(-1, 1))
  hmap_dist(x, showdist = "both")
  expect_equal(zlim_used, max(abs(range(x))) * c(-1, 1))

  hmap_dist(abs(x), showdist = "none")
  expect_null(zlim_used)  # all values are positive: pimage() uses the range
  hmap_dist(x, zlim = c(0, 2), showdist = "none")
  expect_equal(zlim_used, c(0, 2))
})

test_that("hmap_dist() shows the distance and the seriation method as subtitle", {
  Wood <- small_wood()
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())

  # texts drawn with text() in the plot
  texts <- function(...) {
    options(seriation_test_text = NULL)
    suppressMessages(trace("text.default",
      quote(options(seriation_test_text =
          c(getOption("seriation_test_text"), as.character(labels)))),
      where = asNamespace("graphics"), print = FALSE))
    on.exit({
      suppressMessages(untrace("text.default", where = asNamespace("graphics")))
      options(seriation_test_text = NULL)
    })
    force(...)
    getOption("seriation_test_text")
  }

  expect_true("Euclidean distance · OLO_complete order" %in%
      texts(hmap_dist(Wood, main = "A")))
  expect_true("Euclidean distance · MDS_angle order" %in%
      texts(hmap_dist(Wood, order = "MDS_angle")))
  expect_true("Euclidean distance · OLO_complete order" %in%
      texts(hmap(Wood, plot_margins = "distances")))

  # custom and no subtitle
  expect_true("my sub" %in% texts(hmap_dist(Wood, sub = "my sub")))
  expect_false(any(grepl("distance", texts(hmap_dist(Wood, sub = "")))))

  # without distance matrices the subtitle is drawn by pimage()
  sub_used <- NULL
  local_mocked_bindings(pimage = function(x, ..., sub = NULL) {
    sub_used <<- sub
    invisible(NULL)
  })
  hmap_dist(Wood, showdist = "none")
  expect_equal(sub_used, "Euclidean distance · OLO_complete order")
  # dist objects: the method of the dist object is used
  d <- dist(Wood[1:30, ], method = "manhattan")
  hmap_dist(d, showdist = "none", order = "OLO_single")
  expect_equal(sub_used, "Manhattan distance · OLO_single order")
  hmap_dist(as.dist(as.matrix(d)), showdist = "none")
  expect_equal(sub_used, "Given distance · OLO_complete order")
})

test_that("order can be a seriation result and method is deprecated", {
  Wood <- small_wood()
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())

  # a given order gives the same result as the method name
  o <- seriate(Wood, "Heatmap", seriation_method = "OLO_ward")
  r_name <- hmap_dist(Wood, order = "OLO_ward")
  r_given <- hmap_dist(Wood, order = o)
  expect_identical(.orders(r_given$o), .orders(r_name$o))
  expect_identical(.orders(hmap(Wood, order = o)$o), .orders(r_name$o))
  expect_no_error(hmap_dendrogram(Wood, order = o))
  expect_no_error(hmap(Wood, order = o, plot_margins = "none"))

  # order without dendrograms
  o2 <- seriate(Wood, "Heatmap", seriation_method = "MDS_angle")
  expect_error(hmap_dendrogram(Wood, order = o2), "dendrograms")
  expect_no_error(hmap_dist(Wood, order = o2))

  # one permutation for a dist object; plot results and functions work too
  d <- dist(Wood[1:30, ])
  od <- seriate(d, "OLO_single")
  expect_no_error(hmap_dist(d, order = od))
  expect_no_error(hmap_dist(d, order = \(x) seriate(x, "MDS_angle")))
  expect_equal(hmap_dist(d, order = od)$o[[1]], od[[1]])

  # wrong dimensions
  expect_error(hmap_dist(Wood, order = od), "rows and the columns")

  # the subtitle shows the method of a given order
  sub_used <- NULL
  local_mocked_bindings(pimage = function(x, ..., sub = NULL) {
    sub_used <<- sub
    invisible(NULL)
  })
  hmap_dist(Wood, order = o2, showdist = "none")
  expect_equal(sub_used, "Euclidean distance \u00b7 MDS_angle order")
  # an order without a method: only the distance is shown
  hmap_dist(d, order = ser_permutation(ser_permutation_vector(1:30)),
    showdist = "none")
  expect_equal(sub_used, "Euclidean distance")

  # method is deprecated
  for (f in list(hmap, hmap_dist, hmap_dendrogram)) {
    expect_warning(r <- f(Wood, method = "OLO_ward"), "deprecated")
    expect_identical(.orders(r$o), .orders(r_name$o))
    expect_equal(r$seriation_method, "OLO_ward")
  }
  expect_error(suppressWarnings(hmap(Wood, order = "OLO", method = "OLO")),
    "only 'order'")
  # positional use: order is the second argument of hmap_dist()/hmap_dendrogram()
  # (as in pimage()) and the third argument of hmap()
  expect_identical(.orders(hmap_dist(Wood, o)$o), .orders(r_name$o))
  expect_identical(.orders(hmap_dendrogram(Wood, o)$o), .orders(r_name$o))
  expect_identical(.orders(hmap(Wood, stats::dist, "OLO_ward")$o), .orders(r_name$o))
})

test_that("gghmap() accepts a method name or an order like hmap()", {
  skip_if_not_installed("ggplot2")
  Wood <- small_wood()

  g <- gghmap(Wood)
  expect_s3_class(g, "ggplot")

  # same plot data for a method name and the equivalent order
  o <- seriate(Wood, "Heatmap", seriation_method = "OLO_ward")
  g_name <- gghmap(Wood, order = "OLO_ward")
  g_o <- gghmap(Wood, order = o)
  expect_s3_class(g_o, "ggplot")
  expect_identical(g_o$data, g_name$data)

  # positional use is the same as for hmap(): x, distfun, order
  expect_identical(gghmap(Wood, stats::dist, o)$data, g_name$data)
  expect_identical(gghmap(Wood, stats::dist, "OLO_ward", NULL, "none", 1)$data,
    gghmap(Wood, order = "OLO_ward", asp = 1)$data)

  # dist objects (one permutation) and functions
  d <- dist(Wood[1:30, ])
  expect_s3_class(gghmap(d), "ggplot")
  expect_s3_class(gghmap(d, order = seriate(d, "OLO_single")), "ggplot")
  expect_s3_class(gghmap(d, order = \(x) seriate(x, "MDS_angle")), "ggplot")

  # method is deprecated
  expect_warning(g_old <- gghmap(Wood, method = "OLO_ward"), "deprecated")
  expect_identical(g_old$data, g_name$data)
  expect_error(suppressWarnings(gghmap(Wood, order = "OLO", method = "OLO")),
    "only 'order'")
})

test_that("hmap_dendrogram() shows the distance and the seriation method as subtitle", {
  Wood <- small_wood()
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  sub_default <- "Euclidean distance · OLO_complete order"

  texts <- mtext_texts(hmap_dendrogram(Wood))
  expect_true(sub_default %in% texts)
  expect_true(sub_default %in% mtext_texts(hmap(Wood)))
  expect_true("Euclidean distance · OLO_ward order" %in%
      mtext_texts(hmap_dendrogram(Wood, "OLO_ward")))

  # the title is kept (drawn in the outer margin with the subtitle)
  texts <- mtext_texts(hmap_dendrogram(Wood, main = "My title"))
  expect_true(all(c("My title", sub_default) %in% texts))

  # custom subtitle and no subtitle (the title is then drawn by heatmap())
  expect_true("my sub" %in% mtext_texts(hmap_dendrogram(Wood, sub = "my sub")))
  expect_true("my sub" %in% mtext_texts(hmap(Wood, sub = "my sub")))
  texts <- mtext_texts(hmap_dendrogram(Wood, sub = "", main = "My title"))
  expect_false(any(grepl("distance", texts)))

  # dist objects and orders
  d <- dist(Wood[1:30, ], method = "manhattan")
  expect_true("Manhattan distance · OLO_single order" %in%
      mtext_texts(hmap_dendrogram(d, "OLO_single")))
  o <- seriate(Wood, "Heatmap", seriation_method = "OLO_ward")
  expect_true("Euclidean distance · OLO_ward order" %in%
      mtext_texts(hmap_dendrogram(Wood, o)))

  # the outer margins are restored
  oma <- par("oma")
  hmap_dendrogram(Wood, main = "A")
  expect_equal(par("oma"), oma)
})

test_that("hmap_dist() and hmap_dendrogram() use sample and dist_measure like order_plot()", {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  set.seed(1234)
  x <- matrix(rnorm(300 * 5), ncol = 5)

  # signature as in order_plot()
  for (f in list(hmap_dist, hmap_dendrogram))
    expect_equal(names(formals(f))[1:4], c("x", "order", "sample", "dist_measure"))

  # a sample of the rows is shown
  expect_msg(r <- hmap_dist(x, sample = 50), "sample")
  expect_equal(length(r$o[[1]]), 50)
  expect_equal(length(r$o[[2]]), 5)
  expect_msg(r <- hmap_dendrogram(x, sample = 40), "sample")
  expect_equal(length(r$o[[1]]), 40)

  # no sampling for small data, NULL, and for an existing order
  expect_no_msg(r <- hmap_dist(x, sample = 1000))
  expect_equal(length(r$o[[1]]), 300)
  expect_no_msg(r <- hmap_dist(x, sample = NULL))
  expect_equal(length(r$o[[1]]), 300)
  o <- seriate(x, "Heatmap", seriation_method = "OLO_ward")
  expect_no_msg(r <- hmap_dist(x, o, sample = 50))
  expect_equal(length(r$o[[1]]), 300)

  # take vector and function
  expect_equal(length(suppressMessages(hmap_dist(x, sample = 1:20))$o[[1]]), 20)
  expect_equal(length(suppressMessages(hmap_dist(x, sample = \(x) 1:30))$o[[1]]), 30)

  # dist objects are sampled too
  d <- dist(x)
  expect_equal(length(suppressMessages(hmap_dist(d, sample = 25))$o[[1]]), 25)

  # dist_measure: name or function (used for rows and columns)
  expect_equal(hmap_dist(x, dist_measure = "manhattan")$o[[2]],
    hmap_dist(x, dist_measure = \(x) dist(x, method = "manhattan"))$o[[2]])
  expect_error(hmap_dist(x, dist_measure = "unknown"))
  expect_error(hmap_dist(x, dist_measure = d), "name of a distance measure or a function")
  expect_error(hmap_dist(x, dist_measure = \(x) 1), "dist object")

  # the subtitle shows the distance measure
  sub_used <- NULL
  local_mocked_bindings(pimage = function(x, ..., sub = NULL) {
    sub_used <<- sub
    invisible(NULL)
  })
  hmap_dist(x, dist_measure = "manhattan", showdist = "none")
  expect_equal(sub_used, "Manhattan distance · OLO_complete order")
  hmap_dist(x, dist_measure = \(x) dist(x, method = "manhattan"), showdist = "none")
  expect_equal(sub_used, "Manhattan distance · OLO_complete order")
  hmap_dist(x, dist_measure = \(x) as.dist(1 - cor(t(x))), showdist = "none")
  expect_equal(sub_used, "Custom distance · OLO_complete order")
})

test_that("distfun was replaced by dist_measure in hmap_dist() and hmap_dendrogram()", {
  Wood <- small_wood()
  expect_error(hmap_dist(Wood, distfun = dist), "dist_measure")
  expect_error(hmap_dendrogram(Wood, distfun = dist), "dist_measure")

  dist_cor <- function(x) as.dist(sqrt(2 * (1 - cor(t(x)))))
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  expect_no_error(hmap_dendrogram(Wood, dist_measure = dist_cor))
  expect_no_error(hmap_dist(Wood, dist_measure = dist_cor))
  # hmap() still uses distfun
  expect_no_error(hmap(Wood, distfun = dist_cor))
})

test_that("order can be a vector with two method names for rows and columns", {
  Wood <- small_wood()

  expect_no_error(r <- hmap_dendrogram(Wood, order = c("OLO_complete", "GW_average")))
  expect_identical(get_method(r$o[[1]]), "OLO_complete")
  expect_identical(get_method(r$o[[2]]), "GW_average")
  expect_equal(r$seriation_method, "OLO_complete/GW_average")
  expect_equal(get_order(r$o, 1),
    get_order(seriate(Wood, "Heatmap", seriation_method = "OLO_complete"), 1))

  expect_no_error(hmap_dist(Wood, order = c("MDS_angle", "TSP")))
  expect_no_error(hmap(Wood, order = c("OLO_complete", "GW_average"),
    plot_margins = "none"))
  expect_s3_class(gghmap(Wood, order = c("OLO_complete", "GW_average")), "ggplot")

  # not for dist objects
  expect_error(hmap_dist(dist(Wood[1:20, ]), order = c("OLO", "GW")), "single")
})
