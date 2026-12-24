
test_that("pimage invisibly returns the order used", {
  pdf(NULL); on.exit(dev.off())
  set.seed(1)
  m <- matrix(rnorm(30), 6, 5)
  expect_invisible(o <- pimage_grid(m, "PCA"))
  expect_s3_class(o, "ser_permutation")
  expect_equal(get_order(o, 1), get_order(seriate(m, "PCA"), 1))
  expect_equal(get_order(pimage_grid(m), 1), 1:6)
  d <- dist(m)
  o <- pimage_grid(d, "OLO")
  expect_equal(length(get_order(o)), 6)
})

test_that("pimage_grid() shows an optional subtitle", {
  set.seed(1234)
  x <- matrix(rnorm(40), ncol = 4)
  d <- dist(x)
  pdf(NULL)
  on.exit(dev.off())

  # no subtitle by default
  expect_null(formals(pimage_grid)$sub)

  for (key in c(TRUE, FALSE)) {
    expect_no_error(pimage_grid(x, main = "Title", sub = "Subtitle", key = key))
    expect_no_error(pimage_grid(d, main = "Title", sub = "Subtitle", key = key))
    expect_no_error(pimage_grid(d, sub = NULL, key = key))
    expect_no_error(pimage_grid(d, sub = "", key = key))
  }

  # the subtitle is drawn as text below the title
  pimage_grid(d, main = "Title", sub = "Subtitle", pop = FALSE)
  txt <- grid::grid.ls(print = FALSE, grobs = TRUE)$name
  grobs <- grid::grid.get(grid::gPath(".*"), grep = TRUE, global = TRUE)
  labels <- unlist(lapply(grobs, function(g) if (inherits(g, "text")) g$label))
  expect_true(all(c("Title", "Subtitle") %in% labels))

  # also available for the VAT plots via ...
})

test_that("pimage() has the interface of pimage_grid() and returns the order", {
  set.seed(1)
  m <- matrix(rnorm(30), 6, 5)
  d <- dist(m)
  pdf(NULL); on.exit(dev.off())

  expect_equal(names(formals(pimage)),
    setdiff(names(formals(pimage_grid)), c("newpage", "pop", "gp")))

  expect_invisible(o <- pimage(m, "PCA"))
  expect_equal(get_order(o, 1), get_order(seriate(m, "PCA"), 1))
  expect_equal(get_order(pimage(m), 1), 1:6)
  expect_equal(get_order(pimage(d, "OLO")), get_order(pimage_grid(d, "OLO")))

  for (key in c(TRUE, FALSE)) {
    expect_no_error(pimage(m, main = "T", sub = "S", xlab = "x", ylab = "y", key = key, keylab = "k"))
    expect_no_error(pimage(d, order = TRUE, upper_tri = FALSE, diag = FALSE, key = key))
    expect_no_error(pimage(m > 0, key = key))
    expect_no_error(pimage(scale(m), flip_axes = TRUE, reverse_columns = TRUE, key = key))
  }
  expect_error(pimage(m, diag = FALSE), "square")
})

test_that("pimage() asp = 1 gives square cells for non-square matrices", {
  m <- matrix(rnorm(40 * 4), 40, 4)
  pdf(NULL, width = 7, height = 7); on.exit(dev.off())
  options(pb_geom = list())
  on.exit(options(pb_geom = NULL), add = TRUE)
  # par() is restored on exit, so capture the plot geometry from image()
  suppressMessages(trace(graphics::image, print = FALSE, where = asNamespace("seriation"),
    exit = quote(options(pb_geom = c(getOption("pb_geom"), list(c(par("pin"), par("usr"))))))))
  on.exit(suppressMessages(untrace(graphics::image, where = asNamespace("seriation"))), add = TRUE)
  for (key in c(TRUE, FALSE)) pimage(m, asp = 1, key = key)
  res <- getOption("pb_geom")
  # image() is called once for each plot (the key is drawn in the margin)
  expect_length(res, 2)
  for (g in res)
    expect_equal(g[1] / diff(g[3:4]), g[2] / diff(g[5:6]), tolerance = 1e-3)
})

test_that("pimage() can be used with mfrow, layout and split.screen", {
  m <- matrix(rnorm(60), 10, 6)
  d <- dist(m)
  pdf(NULL, width = 8, height = 6); on.exit(dev.off())

  for (key in c(TRUE, FALSE)) for (asp in c(1, NA)) {
    # mfrow: the layout is not changed and each plot uses the next figure
    par(mfrow = c(2, 2))
    figs <- list()
    for (i in 1:4) {
      pimage(if (i %% 2) m else d, key = key, asp = asp, main = i,
        weight = if (i == 4) 1:10)
      figs[[i]] <- par("fig")
    }
    expect_equal(par("mfrow"), c(2, 2))
    expect_equal(par("mfg"), c(2, 2, 2, 2))
    expect_equal(length(unique(sapply(figs, paste, collapse = " "))), 4)
    # the plots are in the cells of the layout
    expect_equal(figs[[1]], c(0, .5, .5, 1))
    expect_equal(figs[[4]], c(.5, 1, 0, .5))
    par(mfrow = c(1, 1))

    # unequal figures from layout()
    layout(matrix(1:2, 1), widths = c(2, 1))
    pimage(m, key = key, asp = asp)
    f1 <- par("fig")
    pimage(m, key = key, asp = asp)
    f2 <- par("fig")
    expect_equal(f1, c(0, 2 / 3, 0, 1))
    expect_equal(f2, c(2 / 3, 1, 0, 1))
    layout(1)
  }

  # split.screen
  s <- split.screen(c(1, 2))
  screen(s[1]); expect_no_error(pimage(m))
  screen(s[2]); expect_no_error(pimage(d, asp = 1))
  close.screen(all.screens = TRUE)

  # the graphics parameters are restored
  op <- par(c("mar", "pty", "xpd"))
  pimage(m, asp = 1)
  expect_equal(par(c("mar", "pty", "xpd")), op)
})

test_that("pimage_grid() and pimage() support weights", {
  set.seed(1)
  m <- matrix(rnorm(12), 4, 3)
  wr <- c(1, 2, 3, 4)
  wc <- c(2, 1, 1)
  d <- dist(m)
  pdf(NULL); on.exit(dev.off(), add = TRUE)

  # default: no weights (same as before)
  expect_equal(names(formals(pimage)), names(formals(pimage_grid))[
    names(formals(pimage_grid)) %in% names(formals(pimage))])
  expect_identical(get_order(pimage_grid(m)), get_order(pimage_grid(m, weight = NULL)))

  # grid: scale of the image viewport is the total weight
  scale <- function(...) {
    pimage_grid(..., pop = FALSE, key = FALSE, asp = NA)
    on.exit(grid::grid.newpage())
    grid::downViewport("image")
    c(grid::current.viewport()$xscale, grid::current.viewport()$yscale)
  }
  expect_equal(scale(m), c(.5, 3.5, 4.5, .5))
  expect_equal(scale(m, weight = list(wr, wc)), c(0, 4, 10, 0))
  expect_equal(scale(m, weight = wr), c(0, 3, 10, 0))
  expect_equal(scale(d, weight = c(1, 1, 2, 2))[c(2, 3)], c(6, 6))

  for (key in c(TRUE, FALSE)) {
    expect_no_error(pimage_grid(m, weight = list(wr, wc), key = key))
    expect_no_error(pimage_grid(m, weight = wr, order = "PCA", key = key, asp = 1))
    expect_no_error(pimage_grid(d, weight = 1:4, order = "OLO", upper_tri = FALSE, key = key))
    expect_no_error(pimage_grid(m, weight = list(wr, wc), flip_axes = TRUE,
      reverse_columns = TRUE, key = key))
    expect_no_error(pimage(m, weight = list(wr, wc), key = key))
    expect_no_error(pimage(d, weight = 1:4, order = "OLO", key = key, asp = 1))
    expect_no_error(pimage(m > 0, weight = wr, flip_axes = TRUE, key = key))
  }

  # base: weighted cells are drawn as rectangles, otherwise image() is used
  options(pb_w = NULL)
  suppressMessages(trace(graphics::rect, print = FALSE, where = asNamespace("seriation"),
    tracer = quote(options(pb_w = c(getOption("pb_w"),
      list(list(xleft = xleft, ybottom = ybottom, xright = xright, ytop = ytop)))))))
  on.exit(suppressMessages(untrace(graphics::rect, where = asNamespace("seriation"))), add = TRUE)
  pimage(m, weight = list(wr, wc), key = FALSE)
  res <- getOption("pb_w")[[1]]
  expect_length(res$xleft, 12)
  expect_equal(sort(unique(res$xleft)), c(0, cumsum(wc))[-4])
  expect_equal(sort(unique(res$xright)), cumsum(wc))
  # rows are plotted top to bottom
  expect_equal(sort(unique(res$ytop)), cumsum(rev(wr)))
  expect_equal(sort(unique(res$ybottom)), c(0, cumsum(rev(wr)))[-5])

  options(pb_w = NULL)
  pimage(m, key = FALSE)
  expect_null(getOption("pb_w"))   # raster image() without rect()

  # the weights are reordered with the objects
  o <- find_order(m, "PCA", margin = 1:2)
  pimage(m, order = o, weight = list(wr, wc), key = FALSE)
  res <- getOption("pb_w")[[1]]
  expect_equal(sort(unique(res$xright)), cumsum(wc[get_order(o, 2)]))
  expect_equal(sort(unique(res$ytop)), cumsum(rev(wr[get_order(o, 1)])))
  options(pb_w = NULL)

  # errors
  expect_error(pimage_grid(m, weight = 1:3), "positive")
  expect_error(pimage_grid(m, weight = c(1, 2, 0, 1)), "positive")
  expect_error(pimage_grid(m, weight = c(1, 2, NA, 1)), "positive")
  expect_error(pimage_grid(d, weight = 1:3), "positive")
  expect_error(pimage(m, weight = "a"), "positive")
  expect_error(pimage_grid(m, weight = list(1, 2, 3)), "list")
})

test_that("sample_* results have weights", {
  set.seed(1)
  x <- create_mixture_data(500, k = 3, size = c(10, 5, 1), outliers = 5)
  cl <- attr(x, "id")

  chk <- function(take, n = 500) {
    w <- attr(take, "weight")
    expect_length(w, length(take))
    expect_true(all(w > 0))
    expect_equal(sum(w), n)
  }
  chk(sample_random(x, 50))
  chk(sample_random(x, 50, cluster = cl))
  chk(sample_random(x, 50, cluster = cl, outliers = "keep"))
  chk(sample_random(x, 50, cluster = cl, outliers = "remove"), sum(cl != 0))
  chk(sample_mmrs(x, 50))
  chk(sample_mmrs(dist(x), 50))
  chk(sample_mmrs(x, 10))
  chk(sample_kmeans(x, 30))
  chk(sample_d2(x, 30))
  chk(sample_d2(dist(x), 30))

  # all objects
  expect_warning(expect_equal(attr(sample_d2(x, 1000), "weight"), rep(1, 500)), "larger than")
  expect_warning(expect_equal(attr(sample_random(x, 1000), "weight"), rep(1, 500)), "larger than")

  # k-means: duplicated objects count and small clusters are removed
  xd <- rbind(x[1:100, ], x[rep(1:5, 20), ])
  chk(sample_kmeans(xd, 20), 200)
  s <- sample_kmeans(x, 30, remove_small_clusters = 10)
  expect_true(all(attr(s, "weight") >= 10))

  # weights follow the sorted objects
  s <- sample_mmrs(x, 50)
  expect_equal(as.vector(s), sort(as.vector(s)))
  # outliers represent only themselves in the stratified sample
  s <- sample_random(x, 50, cluster = cl, outliers = "keep")
  expect_true(all(attr(s, "weight")[cl[s] == 0] == 1))
})

test_that("pimage() draws a box around the image also for asp = 1", {
  m <- matrix(rnorm(40 * 4), 40, 4)
  pdf(NULL); on.exit(dev.off())
  n_box <- function(...) {
    options(seriation_test_box = 0)
    suppressMessages(trace("box", print = FALSE, where = asNamespace("seriation"),
      tracer = quote(options(seriation_test_box = getOption("seriation_test_box") + 1))))
    on.exit({
      suppressMessages(untrace("box", where = asNamespace("seriation")))
      options(seriation_test_box = NULL)
    })
    force(...)
    getOption("seriation_test_box")
  }
  for (asp in c(1, NA))
    for (key in c(TRUE, FALSE))
      expect_equal(n_box(pimage(m, asp = asp, key = key)), 1)
})

test_that("asp sets the aspect ratio of the cells and prop is deprecated", {
  m <- matrix(rnorm(40 * 4), 40, 4)
  d <- dist(m)
  pdf(NULL, width = 7, height = 7); on.exit(dev.off())

  # the ratio of the plot region (height / width) is asp * rows / columns
  ratio <- function(asp) {
    suppressMessages(trace(graphics::box, print = FALSE,
      where = asNamespace("seriation"), exit = quote(options(pb_pin = par("pin")))))
    on.exit(suppressMessages(untrace(graphics::box, where = asNamespace("seriation"))))
    pimage(m, asp = asp, key = FALSE)
    pin <- getOption("pb_pin")
    pin[2] / pin[1]
  }
  expect_equal(ratio(1), 40 / 4, tolerance = 1e-3)
  expect_equal(ratio(0.5), 40 / 4 * 0.5, tolerance = 1e-3)
  options(pb_pin = NULL)

  # defaults and checks
  expect_no_error(pimage(d))
  expect_no_error(pimage(m, asp = 2))
  expect_no_error(pimage_grid(m, asp = 2))
  expect_error(pimage(m, asp = -1), "asp")
  expect_error(pimage(m, asp = c(1, 2)), "asp")
  expect_error(pimage(m, asp = "a"), "asp")

  # prop is deprecated
  expect_warning(pimage(m, prop = TRUE), "deprecated")
  expect_warning(pimage(m, prop = FALSE), "asp = NA")
  expect_warning(pimage_grid(m, prop = TRUE), "deprecated")
  expect_warning(hmap_dist(m[1:20, ], prop = TRUE), "deprecated")
  expect_warning(g <- ggpimage(m, prop = TRUE), "deprecated")
  expect_equal(g$theme$aspect.ratio, 10)
  # a number in prop is used as asp
  expect_warning(g <- ggpimage(m, prop = 1), "deprecated")
  expect_equal(g$theme$aspect.ratio, 10)
  # asp has precedence
  expect_equal(suppressWarnings(ggpimage(m, prop = TRUE, asp = 2))$theme$aspect.ratio, 20)
  expect_equal(ggpimage(m, asp = 0.5)$theme$aspect.ratio, 5)
  expect_null(ggpimage(m, asp = NA)$theme$aspect.ratio)
})
