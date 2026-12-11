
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

test_that("pimage() shows an optional subtitle", {
  set.seed(1234)
  x <- matrix(rnorm(40), ncol = 4)
  d <- dist(x)
  pdf(NULL)
  on.exit(dev.off())

  # no subtitle by default
  expect_null(formals(seriation:::pimage.matrix)$sub)
  expect_null(formals(seriation:::pimage.dist)$sub)

  for (key in c(TRUE, FALSE)) {
    expect_no_error(pimage(x, main = "Title", sub = "Subtitle", key = key))
    expect_no_error(pimage(d, main = "Title", sub = "Subtitle", key = key))
    expect_no_error(pimage(d, sub = NULL, key = key))
    expect_no_error(pimage(d, sub = "", key = key))
  }

  # the subtitle is drawn as text below the title
  pimage(d, main = "Title", sub = "Subtitle", pop = FALSE)
  txt <- grid::grid.ls(print = FALSE, grobs = TRUE)$name
  grobs <- grid::grid.get(grid::gPath(".*"), grep = TRUE, global = TRUE)
  labels <- unlist(lapply(grobs, function(g) if (inherits(g, "text")) g$label))
  expect_true(all(c("Title", "Subtitle") %in% labels))

  # also available for the VAT plots via ...
  expect_no_error(VAT(x, sub = "Subtitle"))
})

test_that("pimage_base() has the interface of pimage() and returns the order", {
  set.seed(1)
  m <- matrix(rnorm(30), 6, 5)
  d <- dist(m)
  pdf(NULL); on.exit(dev.off())

  expect_equal(names(formals(pimage_base)),
    setdiff(names(formals(pimage.matrix)), c("newpage", "pop", "gp")))

  expect_invisible(o <- pimage_base(m, "PCA"))
  expect_equal(get_order(o, 1), get_order(seriate(m, "PCA"), 1))
  expect_equal(get_order(pimage_base(m), 1), 1:6)
  expect_equal(get_order(pimage_base(d, "OLO")), get_order(pimage(d, "OLO")))

  for (key in c(TRUE, FALSE)) {
    expect_no_error(pimage_base(m, main = "T", sub = "S", xlab = "x", ylab = "y", key = key, keylab = "k"))
    expect_no_error(pimage_base(d, order = TRUE, upper_tri = FALSE, diag = FALSE, key = key))
    expect_no_error(pimage_base(m > 0, key = key))
    expect_no_error(pimage_base(scale(m), flip_axes = TRUE, reverse_columns = TRUE, key = key))
  }
  expect_error(pimage_base(m, diag = FALSE), "square")
})

test_that("pimage_base() prop = TRUE gives square cells for non-square matrices", {
  m <- matrix(rnorm(40 * 4), 40, 4)
  pdf(NULL, width = 7, height = 7); on.exit(dev.off())
  options(pb_geom = list())
  on.exit(options(pb_geom = NULL), add = TRUE)
  # par() is restored on exit, so capture the plot geometry from image()
  suppressMessages(trace(graphics::image, print = FALSE, where = asNamespace("seriation"),
    exit = quote(options(pb_geom = c(getOption("pb_geom"), list(c(par("pin"), par("usr"))))))))
  on.exit(suppressMessages(untrace(graphics::image, where = asNamespace("seriation"))), add = TRUE)
  for (key in c(TRUE, FALSE)) pimage_base(m, prop = TRUE, key = key)
  res <- getOption("pb_geom")
  # image() is called for the plot and (key = TRUE only) for the color key
  expect_length(res, 3)
  for (g in res[c(1, 3)])
    expect_equal(g[1] / diff(g[3:4]), g[2] / diff(g[5:6]), tolerance = 1e-3)
})
