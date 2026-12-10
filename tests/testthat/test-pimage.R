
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
