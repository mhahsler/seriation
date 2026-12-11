test_that("path_dist() is the cophenetic distance of single linkage", {
  set.seed(1234)
  d <- dist(matrix(rnorm(200), ncol = 2))
  expect_equal(as.matrix(path_dist(d)),
    as.matrix(cophenetic(hclust(d, method = "single"))),
    ignore_attr = TRUE)

  # the minimax distance is never larger than the direct distance
  expect_true(all(path_dist(d) <= d + 1e-12))
})

test_that("cophenetic_dist() works", {
  set.seed(1234)
  x <- matrix(rnorm(200), ncol = 2)
  d <- dist(x)

  # default is single linkage, which is the path distance
  expect_s3_class(cophenetic_dist(d), "dist")
  expect_equal(c(cophenetic_dist(d)), c(path_dist(d)))
  # data are converted with dist_measure
  expect_equal(cophenetic_dist(x), cophenetic_dist(d))
  expect_equal(c(cophenetic_dist(x, dist_measure = "manhattan")),
    c(path_dist(dist(x, method = "manhattan"))))

  # other linkage methods
  expect_equal(c(cophenetic_dist(d, hclust_method = "complete")),
    c(cophenetic(hclust(d, method = "complete"))))
  expect_error(cophenetic_dist(d, hclust_method = "nope"))

  d_na <- d
  d_na[1] <- NA
  expect_error(cophenetic_dist(d_na))
})

test_that("VAT() and iVAT() return the order, sample, and distances", {
  set.seed(1234)
  x <- rbind(matrix(rnorm(40, 0, .3), ncol = 2), matrix(rnorm(40, 5, .3), ncol = 2))
  d <- dist(x)
  pdf(NULL)
  on.exit(dev.off())

  r <- VAT(d, sample = NULL)
  expect_named(r, c("order", "sample", "dist"))
  expect_s3_class(r$order, "ser_permutation_vector")
  expect_identical(get_method(r$order), "MST_VAT")
  expect_equal(as.integer(r$order), as.integer(get_order(seriate(d, "MST_VAT"))))
  expect_equal(r$sample, 1:40)
  expect_equal(as.matrix(r$dist), as.matrix(d), ignore_attr = TRUE)

  set.seed(1)
  ri <- iVAT(x, sample = NULL)
  expect_named(ri, c("order", "sample", "path_dist"))
  expect_equal(as.matrix(ri$path_dist), as.matrix(path_dist(d)), ignore_attr = TRUE)
  expect_equal(sort(as.integer(ri$order)), 1:40)
  expect_s3_class(ri$order, "ser_permutation_vector")
  expect_identical(get_method(ri$order), "MST_VAT")
  set.seed(1)
  expect_equal(as.integer(ri$order), as.integer(get_order(seriate(path_dist(d), "MST_VAT"))))

  # sampling
  set.seed(1)
  r <- suppressMessages(VAT(x, sample = 20))
  expect_length(r$order, 20)
  expect_length(r$sample, 20)
})

test_that("MST ties = \"closest_to_last\" breaks ties by the most recently added object", {
  # Bezdek and Hathaway (2002): among tied candidates, prefer the object
  # whose minimal distance is to the most recently added object.
  m <- matrix(9, 5, 5)
  diag(m) <- 0
  m[1, 5] <- m[5, 1] <- 10 # longest edge: start at object 5
  m[5, 2] <- m[2, 5] <- 1
  m[5, 3] <- m[3, 5] <- 5
  m[5, 4] <- m[4, 5] <- 5
  m[2, 4] <- m[4, 2] <- 5 # 4 is tied with 3 but close to the last added (2)
  d <- as.dist(m)
  expect_equal(as.integer(get_order(seriate(d, "MST_VAT", control = list(start = 5)))), c(5L, 2L, 4L, 3L, 1L))
  # smallest index (as OPTICS)
  expect_equal(as.integer(get_order(seriate(d, "MST_VAT",
    control = list(start = 5, ties = "lower_id")))), c(5L, 2L, 3L, 4L, 1L))
  expect_error(seriate(d, "MST_VAT", control = list(ties = "x")))
})

test_that("gaussian_kernel_dist() works", {
  set.seed(1234)
  x <- matrix(rnorm(100), ncol = 2)
  d <- dist(x)

  g <- gaussian_kernel_dist(x, sigma = 1)
  expect_s3_class(g, "dist")
  expect_equal(c(g), 1 - exp(-c(d)^2 / 2))
  expect_equal(c(gaussian_kernel_dist(d, sigma = 1)), c(g))
  expect_true(all(g >= 0 & g < 1))

  # default bandwidth is the median distance
  expect_equal(c(gaussian_kernel_dist(d)), c(gaussian_kernel_dist(d, sigma = median(d))))

  # monotone transform: same MST order
  expect_equal(
    as.integer(get_order(seriate(g, "MST_VAT", control = list(start = 1)))),
    as.integer(get_order(seriate(d, "MST_VAT", control = list(start = 1)))))

  # use as dist_measure
  r <- iVAT(x, sample = NULL, dist_measure = function(x) gaussian_kernel_dist(x, sigma = .5))
  expect_equal(sort(as.integer(r$order)), 1:50)

  expect_error(gaussian_kernel_dist(d, sigma = -1))
  expect_error(gaussian_kernel_dist(d, sigma = c(1, 2)))
})

test_that("isolation_kernel_dist() works", {
  set.seed(1234)
  x <- rbind(matrix(rnorm(60, 0, .2), ncol = 2), matrix(rnorm(60, 5, .2), ncol = 2))
  d <- dist(x)

  set.seed(1)
  g <- isolation_kernel_dist(x, psi = 8, t = 50)
  expect_s3_class(g, "dist")
  expect_equal(attr(g, "Size"), 60)
  expect_true(all(g >= 0 & g <= 1))

  # reproducible and the same for data and dist input
  set.seed(1)
  expect_equal(c(isolation_kernel_dist(d, psi = 8, t = 50)), c(g))

  # compare with a direct implementation
  set.seed(2)
  g <- isolation_kernel_dist(d, psi = 5, t = 20)
  set.seed(2)
  m <- as.matrix(d)
  K <- Reduce(`+`, lapply(1:20, function(i) {
    cl <- max.col(-m[, sample.int(60, 5)], ties.method = "first")
    outer(cl, cl, "==") * 1
  })) / 20
  expect_equal(as.matrix(g), 1 - K, ignore_attr = TRUE)

  # separated clusters are never in the same cell
  set.seed(3)
  g <- as.matrix(isolation_kernel_dist(d, psi = 16, t = 100))
  expect_true(all(g[1:30, 31:60] > .9))

  # works with iVAT
  set.seed(1)
  r <- iVAT(x, sample = NULL, dist_measure = function(x) isolation_kernel_dist(x, psi = 8))
  expect_equal(sort(as.integer(r$order)), 1:60)

  expect_error(isolation_kernel_dist(d, psi = 1))
  expect_error(isolation_kernel_dist(d, psi = 100))
  expect_error(isolation_kernel_dist(d, t = 0))
})

test_that("plot functions return the order as a ser_permutation_vector", {
  set.seed(1234)
  x <- matrix(rnorm(80), ncol = 2, dimnames = list(paste0("o", 1:40), NULL))
  d <- dist(x)
  pdf(NULL)
  on.exit(dev.off())

  check <- function(o, method) {
    expect_s3_class(o, "ser_permutation_vector")
    expect_identical(get_method(o), method)
    expect_setequal(as.integer(o), 1:40)
    # names are the labels of the objects in the order
    expect_identical(names(get_order(o)), rownames(x)[as.integer(o)])
  }

  check(VAT(x, sample = NULL)$order, "MST_VAT")
  check(iVAT(x, sample = NULL)$order, "MST_VAT")
  check(copheneticVAT(x)$order, "OLO")
  check(copheneticVAT(x, order = "GW")$order, "GW")
  check(profile_plot(x)$order, "GW_single")
  check(profile_plot(x, order = "OLO")$order, "OLO")
  check(profile_plot(d, order = seriate(d, "TSP"))$order, "TSP")
  check(order_plot(x, order = "MST_OPTICS")$order, "MST_OPTICS")
  check(dissplot(d)$order, "GW_single")

  # the capitalization of the method name in the registry is used
  check(profile_plot(x, order = "gw")$order, "GW")
  check(order_plot(x, order = "mst_vat")$order, "MST_VAT")
  expect_identical(get_method(seriate(d, "olo")[[1]]), "OLO")

  # unknown method for a user-supplied integer vector
  o <- profile_plot(x, order = 40:1)$order
  expect_s3_class(o, "ser_permutation_vector")
  expect_null(get_method(o))
  expect_identical(as.integer(o), 40:1)

  # sampled objects: names are the labels of the sampled objects
  set.seed(1)
  r <- suppressMessages(VAT(x, sample = 20))
  expect_identical(names(get_order(r$order)), rownames(x)[r$sample[as.integer(r$order)]])
})

test_that("the distance transformation functions set the method attribute", {
  set.seed(1234)
  x <- matrix(rnorm(60), ncol = 2, dimnames = list(paste0("o", 1:30), NULL))
  d <- dist(x)

  for (inp in list(x, d)) {
    expect_identical(attr(path_dist(inp), "method"), "path")
    expect_identical(attr(cophenetic_dist(inp), "method"), "cophenetic")
    expect_identical(attr(cophenetic_dist(inp, hclust_method = "average"), "method"), "cophenetic")
    expect_identical(attr(gaussian_kernel_dist(inp), "method"), "Gaussian kernel")
    expect_identical(attr(isolation_kernel_dist(inp, psi = 8, t = 20), "method"), "Isolation kernel")
  }

  # the result is a valid dist object that keeps size and labels
  for (r in list(path_dist(d), cophenetic_dist(d), gaussian_kernel_dist(d),
    isolation_kernel_dist(d, psi = 8, t = 20))) {
    expect_s3_class(r, "dist")
    expect_identical(attr(r, "Size"), 30L)
    expect_identical(labels(r), rownames(x))
  }

  # the method is used by the plot functions as the name of the distance
  expect_identical(seriation:::.dist_label(path_dist(d)), "path")
  expect_identical(seriation:::.dist_label_sub("Gaussian kernel"), "Gaussian kernel distance")
})

test_that("ser_dist() sets the method attribute", {
  set.seed(1234)
  o <- ser_permutation(ser_permutation_vector(sample(8)), ser_permutation_vector(sample(8)),
    ser_permutation_vector(sample(8)))
  for (m in c("spearman", "kendall", "manhattan", "euclidean", "hamming", "ppc", "aprd"))
    for (rev in c(TRUE, FALSE))
      expect_identical(attr(ser_dist(o, method = m, reverse = rev), "method"), m)
})

test_that("plots name the distance created by a function in dist_measure", {
  set.seed(1234)
  x <- matrix(rnorm(60), ncol = 2)
  pdf(NULL)
  on.exit(dev.off())

  expect_identical(profile_plot(x, dist_measure = cophenetic_dist)$dist_measure, "cophenetic")
  expect_identical(order_plot(x, dist_measure = cophenetic_dist)$dist_measure, "cophenetic")
  expect_identical(profile_plot(x, dist_measure = path_dist)$dist_measure, "path")
  expect_identical(order_plot(x, dist_measure = gaussian_kernel_dist)$dist_measure, "Gaussian kernel")
  # a function that returns a dist without a method
  no_method <- function(x) as.dist(as.matrix(dist(x)))
  expect_identical(profile_plot(x, dist_measure = no_method)$dist_measure, "custom")
  expect_identical(order_plot(x, dist_measure = no_method)$dist_measure, "custom")

  # subtitles
  mtext_texts <- function(...) {
    options(seriation_test_mtext = NULL)
    suppressMessages(trace("mtext",
      quote(options(seriation_test_mtext =
          c(getOption("seriation_test_mtext"), text))),
      where = asNamespace("graphics"), print = FALSE))
    on.exit({
      suppressMessages(untrace("mtext", where = asNamespace("graphics")))
      options(seriation_test_mtext = NULL)
    })
    force(...)
    getOption("seriation_test_mtext")
  }
  expect_match(mtext_texts(profile_plot(x, dist_measure = cophenetic_dist)), "^Cophenetic distance")
  expect_match(mtext_texts(order_plot(x, dist_measure = cophenetic_dist)), "^Cophenetic distance")

  get_labels <- function() {
    g <- grid::grid.get(grid::gPath(".*"), grep = TRUE, global = TRUE)
    unlist(lapply(g, function(g) if (inherits(g, "text")) g$label))
  }
  copheneticVAT(x, dist_measure = path_dist, pop = FALSE)
  expect_true(any(grepl("^Path distance", get_labels())))
  copheneticVAT(x, dist_measure = no_method, pop = FALSE)
  expect_true(any(grepl("^Custom distance", get_labels())))
})
