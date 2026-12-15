test_that("hmap() with distance margins works with par(mfrow)", {
  data("Wood")
  op <- par(mfrow = c(1, 2), mar = c(5, 4, 4, 2) + .1, xpd = FALSE)
  on.exit(par(op))
  mar <- par("mar")

  expect_no_error(r <- hmap(Wood, plot_margins = "distances", main = "A"))
  expect_equal(par("mfg")[1:2], c(1L, 1L))
  expect_no_error(hmap(Wood, plot_margins = "distances", prop = TRUE,
    showdist = "row", method = "MDS_angle"))
  expect_equal(par("mfg")[1:2], c(1L, 2L))

  # graphics parameters are restored
  expect_equal(par("mar"), mar)
  expect_false(par("xpd"))
  expect_s3_class(r$o, "ser_permutation")
})

test_that("hmap() options for distance margins", {
  data("Wood")
  for (sd in c("none", "row", "column", "both"))
    expect_no_error(hmap(Wood, plot_margins = "distances", showdist = sd))
  expect_error(hmap(Wood, plot_margins = "distances", showdist = "x"), "showdist")
  expect_no_error(hmap(Wood, plot_margins = "distances", margins = c(3, 4),
    keylab = "z", key = FALSE))
  expect_no_error(hmap(Wood, plot_margins = "none"))
  d <- dist(Wood[1:30, ])
  expect_no_error(hmap(d, plot_margins = "distances", prop = TRUE))

  # grid options are not used anymore
  expect_warning(hmap(Wood, plot_margins = "distances", newpage = FALSE),
    "not used anymore")
})

test_that("hmap() key options", {
  data("Wood")
  for (k in list(FALSE, TRUE, "none", "matrix", "both"))
    expect_no_error(hmap(Wood, plot_margins = "distances", key = k))
  expect_no_error(hmap(Wood, plot_margins = "distances", showdist = "none",
    key = "matrix"))
  expect_error(hmap(Wood, plot_margins = "distances", key = "x"), "key")

  # which keys are drawn: each key bar and each panel is drawn with rect()
  n_rect <- function(k) {
    options(seriation_test_rect = 0)
    suppressMessages(trace("rect",
      quote(options(seriation_test_rect = getOption("seriation_test_rect") + 1)),
      where = asNamespace("graphics"), print = FALSE))
    on.exit({
      suppressMessages(untrace("rect", where = asNamespace("graphics")))
      options(seriation_test_rect = NULL)
    })
    hmap(Wood, plot_margins = "distances", key = k)
    getOption("seriation_test_rect")
  }
  expect_lt(n_rect("none"), n_rect("matrix"))
  expect_lt(n_rect("matrix"), n_rect("both"))
})
