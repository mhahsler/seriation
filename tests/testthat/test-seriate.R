### NOTE: disabled snapshot testing since the direction of the order is not defined and randomized
###       for some methods.

library(seriation)
library(testthat)

extra_integer <- NULL
extra_hclust <- NULL

if(seriation:::check_installed("DendSer", "check")) {
  suppressMessages(register_DendSer())
  extra_hclust <- append(extra_hclust, c("DendSer", "DendSer_ARc",
                                           "DendSer_BAR", "DendSer_LPL",
                                           "DendSer_PL"))
  }

if(seriation:::check_installed("umap", "check")) {
  extra_integer <- append(extra_integer, "umap")
  suppressMessages(register_umap())
}

x <- matrix(
  c(1, 1, 0, 0, 0,
    1, 1, 1, 0, 0,
    0, 0, 1, 1, 1,
    1, 0, 1, 1, 1),
  byrow = TRUE,
  ncol = 5,
  dimnames = list(letters[1:4], LETTERS[1:5])
)

d <- dist(x)

x0 <- matrix(NA, nrow = 0, ncol = 0)
d0 <- dist(x0)

x1 <- rbind(c(1,2,3))
d1 <- dist(x1)


test_that("test if seriate.dist returns expected results", {

  if (interactive())
    cat("\n      seriate dist\n") # for cleaner testthat output

  methods <- list_seriation_methods(kind = "dist")
  ### insufficient data for metaMDS; deprecated aliases are tested separately
  methods <- setdiff(methods, c("metaMDS", "SGD"))

  os <- sapply(methods, function(m) {

    if (interactive())
      cat("   -> testing", format(m, width = 13), "... ")

    # check 0 and 1 objects
    expect_error(o <- seriate(d0, method = m))
    o <- seriate(d1, method = m)
    expect_length(o[[1]], 1L)

    # check example with timing
    tm <- system.time(o <- seriate(d, method = m), gcFirst = FALSE)
    if (interactive())
      cat("took", formatC(tm[3], digits = 4), "s.\n")
    o
  })
  # make sure they are all the right length
  expect_true(all(sapply(os, length) == nrow(x)))

  # check which methods produce hclusts and which integers
  hclusts <- os[sapply(os, function(x)
    inherits(x, "hclust"))]
  expect_setequal(
    object = names(hclusts),
    expected = c(
      "GW",
      "GW_average",
      "GW_complete",
      "GW_single",
      "GW_ward",
      "HC",
      "HC_average",
      "HC_complete",
      "HC_single",
      "HC_ward",
      "OLO",
      "OLO_average",
      "OLO_complete",
      "OLO_single",
      "OLO_ward",
      extra_hclust
    )
  )
  integers <- os[sapply(os, is.integer)]
  expect_setequal(
    object = names(integers),
    expected = c(
      "ARSA",
      "Enumerate",
      "BBURCG",
      "BBWRCG",
      "Identity",
      "MDS",
      "MDS_angle",
      "isoMDS",
      "Sammon_mapping",
      "QAP_2SUM",
      "QAP_BAR",
      "QAP_Inertia",
      "QAP_LS",
      "R2E",
      "Random",
      "Reverse",
      "GSA",
      "SGLS",
      "Spectral",
      "Spectral_norm",
      "SPIN_NH",
      "SPIN_STS",
      "TSP",
      "MST",
      extra_integer
    )
  )
  expect_setequal(c(names(hclusts), names(integers)), expected = names(os))

  # check all orders are integers
  ORDERS <-
    sapply(
      X = os,
      FUN = get_order,
      dim = 1,
      simplify = FALSE
    )

  for (o in ORDERS) {
    expect_type(o, "integer")
    expect_mapequal(o, expected = c(
      a = 1,
      b = 2,
      c = 3,
      d = 4
    ))
    expect_type(names(o), "character")
  }

  # check $labels of hclust seriation vectors remain in original input order
  for (n in names(hclusts)) {
    expect_equal(hclusts[[n]][["labels"]], expected = letters[1:4])
  }

  # check names of get_order(<hclust seriation vector>) equal to ordered labels
  for (n in names(hclusts)) {
    expect_equal(object = names(ORDERS[[n]]),
      expected = hclusts[[n]][["labels"]][hclusts[[n]][["order"]]])
  }

  # check snapshot of some deterministic methods
  deterMethods <- c(
    "BBURCG",
    "BBWRCG",
    "GW",
    "GW_average",
    "GW_complete",
    "GW_single",
    "GW_ward",
    "HC",
    "HC_average",
    "HC_complete",
    "HC_single",
    "HC_ward",
    "Identity",
    "MDS",
    "isoMDS",
    "Sammon_mapping",
    # this use eigen() which gives slightly different results for OpenBLAS and M1 architecture
    "MDS_angle",
    #"R2E",
    "Spectral",
    "Spectral_norm",
    "MST"
  )

  # recreate with dput(lapply(os[deterMethods], get_order))
  correct <-
    list(
      BBURCG = c(
        a = 1L,
        b = 2L,
        d = 4L,
        c = 3L
      ),
      BBWRCG = c(
        a = 1L,
        b = 2L,
        d = 4L,
        c = 3L
      ),
      GW = c(
        a = 1L,
        b = 2L,
        d = 4L,
        c = 3L
      ),
      GW_average = c(
        a = 1L,
        b = 2L,
        d = 4L,
        c = 3L
      ),
      GW_complete = c(
        a = 1L,
        b = 2L,
        d = 4L,
        c = 3L
      ),
      GW_single = c(
        a = 1L,
        b = 2L,
        d = 4L,
        c = 3L
      ),
      GW_ward = c(
        a = 1L,
        b = 2L,
        d = 4L,
        c = 3L
      ),
      HC = structure(1:4, names = c("a",
                                    "b", "c", "d")),
      HC_average = structure(1:4, names = c("a", "b",
                                            "c", "d")),
      HC_complete = structure(1:4, names = c("a", "b",
                                             "c", "d")),
      HC_single = structure(1:4, names = c("a", "b", "c",
                                           "d")),
      HC_ward = structure(1:4, names = c("a", "b", "c", "d")),
      Identity = structure(1:4, names = c("a", "b", "c", "d")),
      MDS = c(
        a = 1L,
        b = 2L,
        d = 4L,
        c = 3L
      ),
      isoMDS = c(
        a = 1L,
        b = 2L,
        d = 4L,
        c = 3L
      ),
      Sammon_mapping = c(
        a = 1L,
        b = 2L,
        d = 4L,
        c = 3L
      ),
       MDS_angle = c(
         a = 1L,
         b = 2L,
         d = 4L,
         c = 3L
       ),
       R2E = c(
         c = 3L,
         d = 4L,
         b = 2L,
         a = 1L
       ),
       Spectral = c(
         c = 3L,
         d = 4L,
         b = 2L,
         a = 1L
       ),
       Spectral_norm = c(c = 3L, d = 4L,
                         b = 2L, a = 1L),
      MST = c(c = 3L, d = 4L, b = 2L, a = 1L))

  # Notes:
  # * some systems may produce the reverse order for some methods!
  # * ARM-based M1 systems produce different results for eigenvalues.
  #   This is not an error, just a numerical difference. We skip that test for now.
  #skip_on_os("mac", arch = "aarch64")

  for (m in deterMethods)
    expect_true(
      identical(correct[[m]], get_order(os[[m]])) ||
        identical(correct[[m]], rev(get_order(os[[m]]))),
      label = paste("Seriation method", m, "does not return the correct order!\n")
    )

  # make sure they are all the right length
  expect_true(all(sapply(os, length) == nrow(x)))
})

# check seriate errors for bad dist objects
test_that("test if negative distances and NAs prompt correct seriate.dist errors", {
  dNeg <- d
  dNeg[1] <- -1
  expect_error(seriate(dNeg), "Negative distances not supported")

  dNA <- d
  dNA[1] <- NA
  expect_error(seriate(dNA), "NAs not allowed in distance matrix x")
})

test_that("test if dist objects without Diag or Upper attributes can be permuted", {
  # eurodist is an object of class dist from built in R package "datasets"
  expect_s3_class(eurodist, "dist")
  expect_identical(attr(eurodist, "Diag"), NULL)
  expect_identical(attr(eurodist, "Upper"), NULL)
  s <- seriate(eurodist, method = "MDS")
  expect_s3_class(p <- permute(eurodist, order = s), "dist")
  expect_false(attr(p, "Diag")) # permutation adds Diag, is this desirable?
  expect_false(attr(p, "Upper"))
  expect_equal(labels(p), names(get_order(s)))
})

### Stress test to find memory access problems with randomized algorithms
# Memory stress test
#replicate(1000, seriate(d, method="bburcg"))
#replicate(1000, seriate(d, method="bbwrcg"))
#replicate(1000, seriate(d, method="arsa"))

test_that("test if seriate.matrix returns expected results", {

  if (interactive())
    cat("\n      seriate matrix\n") # for cleaner testthat output
  methods <- list_seriation_methods(kind = "matrix")

  ### AOE is for symmetric correlation matrices
  methods <- setdiff(methods, "AOE")

  os <- sapply(methods, function(m) {
    if (interactive())
      cat("   -> testing", format(m, width = 13), "... ")

    # check with 0 and 1 objects
    expect_error(o <- seriate(x0, method = m))

    # need at least 2x2 matrix
    if (m %in% c("PCA_angle", "umap"))
      expect_error(o <- seriate(x1, method = m))
    else
      o <- seriate(x1, method = m)

    tm <- system.time(o <- seriate(x, method = m), gcFirst = FALSE)
    if (interactive())
      cat("took", formatC(tm[3], digits = 4), "s.\n")
    o
  }, simplify = FALSE)

  # check number and length of orders
  expect_true(all(sapply(os, length) == 2L))
  expect_true(all(sapply(
    os,
    FUN = function(o2)
      sapply(o2, length)
  ) == c(4L, 5L)))

  x_p <- permute(x, os[[1]]) # BEA method
  expect_equal(x_p, x[get_order(os[[1]], 1), get_order(os[[1]], 2)])

  # check labels
  expect_equal(get_order(os$Identity, 1), c(
    a = 1,
    b = 2,
    c = 3,
    d = 4
  ))
  expect_equal(get_order(os$Identity, 2), c(
    A = 1,
    B = 2,
    C = 3,
    D = 4,
    E = 5
  ))
  expect_equal(get_order(os$Reverse, 1), c(
    d = 4,
    c = 3,
    b = 2,
    a = 1
  ))
  expect_equal(get_order(os$Reverse, 2), c(
    E = 5,
    D = 4,
    C = 3,
    B = 2,
    A = 1
  ))

  # check snapshot of some deterministic methods
  #deterMethods <- c("CA", "Identity", "PCA", "PCA_angle", "Reverse")
  #expect_snapshot(str(os[deterMethods]))
})

test_that("test if seriate.matrix with margin returns expected results", {


  if (interactive())
    cat("\n     seriate matrix with margin\n") # for cleaner testthat output
  methods <- list_seriation_methods(kind = "matrix")

  ### AOE is for symmetric correlation matrices
  methods <- setdiff(methods, "AOE")

  os <- sapply(methods, function(m) {
    if (interactive())
      cat("   -> testing", format(m, width = 13), "... ")

    tm <- system.time(o <- seriate(x, method = m, margin = 2), gcFirst = FALSE)

    if (interactive())
      cat("took", formatC(tm[3], digits = 4), "s.\n")
    o
  }, simplify = FALSE)

  expect_true(all(sapply(os, length) == 2L))
  expect_true(all(sapply(
    os,
    FUN = function(o2)
      o2[[1]]
  ) == 1:4))
  expect_true(all(sapply(
    os,
    FUN = function(o2)
      length(o2[[2]]) == 5L
  )))

  x_p <- permute(x, os[[1]], margin = 2)
  expect_equal(x_p, x[, get_order(os[[1]], 2)])
})

test_that("test if data.frame seriation works as expected", {

  df <- as.data.frame(x)
  o <- seriate(df)
  expect_silent(permute(df, o)) # defaults work with no messages/warnings

  expect_warning(
    permute(df, o[1]),
    # DEPRECATED: results in a message
    "permute for data.frames with a single seriation order is now deprecated"
  )

  o <- seriate(df, margin = 1)
  expect_equal(as.integer(o[[2]]), 1:5) # columns left in original order

  oPCA <- seriate(df, method = "PCA")
  #expect_snapshot(permute(df, oPCA))
})


test_that("test if optimizes in registry is a valid criterion", {
  methods <- list_seriation_methods(names_only = FALSE)
  expect_no_error({
    for (kind in names(methods))
      for (m in methods[[kind]])
        if (!is.na(m$optimizes))
          get_criterion_method(kind, name = m$optimizes)
  })
})

test_that("MST matches the straightforward Prim implementation", {
  # start: largest distance (VAT) or the id of an object (1 for OPTICS).
  # ties: smallest id (OPTICS) or, if closest_to_last = TRUE, prefer the object
  # closest to the most recently added object (Bezdek and Hathaway, 2002)
  prim_ref <- function(x, start = NULL, closest_to_last = FALSE) {
    D <- as.matrix(x)
    N <- nrow(D)
    P <- rep(NA_integer_, N)
    I <- rep(FALSE, N)
    i <- if (is.numeric(start)) as.integer(start) else
      which(D == max(D, na.rm = TRUE), arr.ind = TRUE)[1,
        if (identical(start, "lower")) 2 else 1]
    P[1] <- i
    I[i] <- TRUE
    for (r in seq_len(N)[-1]) {
      cand <- which(!I)
      D2 <- D[P[seq_len(r - 1L)], cand, drop = FALSE]
      key <- apply(D2, 2, min, na.rm = TRUE)
      tied <- which(key == min(key))
      if (closest_to_last) {
        last <- apply(D2 == rep(key, each = r - 1L), 2,
          function(z) max(which(z), 0L, na.rm = TRUE))
        tied <- tied[last[tied] == max(last[tied])]
      }
      j <- cand[tied[1]]
      P[r] <- j
      I[j] <- TRUE
    }
    P
  }

  check <- function(d) {
    n <- attr(d, "Size")
    for (start in list("largest_distance_lower_id", "largest_distance_higher_id",
      1, ceiling(n / 2)))
      for (last in c(FALSE, TRUE)) {
        ctrl <- list(
          start = start,
          ties = if (last) "closest_to_last" else "lower_id")
        expect_identical(get_order(seriate(d, "MST", control = ctrl)),
          prim_ref(d, if (is.character(start))
            if (grepl("higher", start)) "higher" else "lower" else start, last))
      }
    # defaults of VAT: random object of the largest distance, ties closest to last
    set.seed(1)
    o <- get_order(seriate(d, "MST"))
    expect_true(identical(o, prim_ref(d, "lower", TRUE)) ||
        identical(o, prim_ref(d, "higher", TRUE)))
    set.seed(1)
    expect_identical(get_order(seriate(d, "MST")), o)
    # OPTICS order: start with the first object, ties by lower id
    expect_identical(
      get_order(seriate(d, "MST", control = list(start = 1L, ties = "lower_id"))),
      prim_ref(d, 1, FALSE))
  }

  set.seed(1234)
  check(dist(matrix(rnorm(60), ncol = 2)))

  # ties
  check(dist(matrix(sample(1:4, 60, replace = TRUE), ncol = 2)))

  # all distances are zero
  check(dist(matrix(0, nrow = 5, ncol = 2)))

  # two objects
  check(dist(matrix(c(0, 1), ncol = 1)))
})

test_that("MST control parameters accept aliases", {
  set.seed(1234)
  d <- dist(matrix(sample(1:4, 60, replace = TRUE), ncol = 2))
  # fixed start so that only the tested parameter varies
  o <- function(...) get_order(seriate(d, "MST",
    control = modifyList(list(start = "largest_distance_lower_id"), list(...))))

  set.seed(1); a <- o(start = "VAT")
  set.seed(1); expect_identical(o(start = "largest_distance"), a)
  set.seed(1); expect_identical(o(start = "largest distance random id"), a)
  set.seed(1); expect_identical(get_order(seriate(d, "MST")), a)  # default
  expect_identical(o(start = "largest distance lower id"),
    o(start = "largest_distance_lower_id"))
  expect_error(o(start = "largest"), "largest_distance_random_id")
  expect_identical(o(start = 1), o(start = 1L))
  expect_identical(o(ties = "optics"), o(ties = "lower_id"))
  expect_identical(o(ties = "lower id"), o(ties = "lower_id"))
  expect_identical(o(ties = "VAT"), o(ties = "closest_to_last"))
  expect_identical(o(ties = "closest to last"), o(ties = "closest_to_last"))

  expect_error(o(start = "x"), "start")
  expect_error(o(start = "id"), "start")
  expect_error(o(start = 0), "start")
  expect_error(o(start = 31), "start")
  expect_error(o(start = 1.5), "start")
  expect_error(o(start = c(1, 2)), "start")
  expect_error(o(ties = "id"), "ties")
  expect_error(o(ties = "x"), "ties")
})

test_that("MST with start = 1L and ties = \"lower_id\" is the order of dbscan::optics()", {
  skip_if_not_installed("dbscan")
  set.seed(1234)
  x <- matrix(rnorm(200), ncol = 2)
  op <- dbscan::optics(x, minPts = 2)
  expect_equal(as.integer(get_order(seriate(dist(x), "MST",
    control = list(start = 1L, ties = "lower_id")))), as.integer(op$order))
})

test_that("SPIN_NH and SPIN_STS give the same results as the matrix-product implementation", {
  # expected orders were created with the original implementation
  # (full matrix products for energy and permutation matrices) using the same seeds.
  set.seed(1)
  d <- dist(suppressWarnings(create_lines_data(30)))

  set.seed(42)
  expect_identical(
    as.integer(get_order(seriate(d, "SPIN_NH"))),
    c(23L, 12L, 5L, 1L, 2L, 26L, 6L, 13L, 22L, 29L, 30L, 17L, 14L, 19L, 10L,
      21L, 8L, 25L, 20L, 3L, 18L, 4L, 11L, 24L, 15L, 28L, 9L, 27L, 16L, 7L)
  )

  set.seed(42)
  expect_identical(
    as.integer(get_order(seriate(d, "SPIN_STS"))),
    c(18L, 20L, 4L, 8L, 21L, 25L, 11L, 15L, 10L, 3L, 28L, 24L, 16L, 19L, 9L,
      27L, 7L, 29L, 26L, 2L, 17L, 22L, 14L, 6L, 13L, 30L, 1L, 12L, 23L, 5L)
  )
})

test_that("create_W creates a doubly stochastic matrix", {
  W <- seriation:::create_W(40, 5)
  expect_equal(rowSums(W), rep(1, 40), tolerance = 1e-5)
  expect_equal(colSums(W), rep(1, 40), tolerance = 1e-5)
})

test_that("dissplot samples large distance matrices", {
  set.seed(1)
  x <- matrix(rnorm(200), ncol = 2)
  d <- dist(x)
  l <- kmeans(x, centers = 3)$cluster

  # no sampling if not more than sample objects
  a <- dissplot(d, cluster = l, sample = 100, options = list(plot = FALSE))
  expect_equal(attr(a$x_reordered, "Size"), 100L)

  # sampling
  # no warning if all clusters are in the sample
  expect_no_warning(expect_message(
    a <- dissplot(d, cluster = l, sample = 30, options = list(plot = FALSE)),
    "random sample of 30 of 100"
  ))
  expect_equal(attr(a$x_reordered, "Size"), 30L)
  expect_equal(length(a$labels), 30L)
  expect_equal(a$k, 3L)

  # without labels and sampling switched off
  a <- dissplot(d, sample = NULL, options = list(plot = FALSE))
  expect_equal(attr(a$x_reordered, "Size"), 100L)

  # random sampling is stratified by cluster: all clusters are in the sample
  l2 <- c(rep(1:4, each = 24), 5L, 5L, 6L, 6L)
  set.seed(1)
  expect_no_warning(suppressMessages(
    a <- dissplot(d, cluster = l2, sample = 10, options = list(plot = FALSE))))
  expect_equal(a$k, 6L)

  # sample smaller than the number of clusters: some clusters are missing
  l3 <- c(1L, 1L, rep(2L, 60), rep(3:8, each = 6L), 9L, 9L)
  set.seed(1)
  expect_warning(
    suppressMessages(
      a <- dissplot(d, cluster = l3, sample = 6, options = list(plot = FALSE))
    ),
    "missing: 1.*renumbered"
  )
  # remaining clusters are numbered consecutively
  expect_setequal(a$labels, seq_len(a$k))
  expect_lt(a$k, 9L)

  expect_error(dissplot(d, cluster = l[-1], sample = 30), "Number of labels")

  # remove outliers and small clusters
  set.seed(1)
  lo <- c(rep(0L, 5), rep(1L, 55), rep(2L, 38), 3L, 3L)
  expect_message(
    a <- dissplot(d, cluster = lo, outliers = "remove", sample = NULL,
      options = list(plot = FALSE)), "Removed 5 of 100")
  expect_equal(attr(a$x_reordered, "Size"), 95L)
  expect_equal(a$k, 3L)
  expect_message(
    a <- dissplot(x, cluster = lo, outliers = "remove", remove_small_clusters = 3,
      sample = NULL, options = list(plot = FALSE)), "Removed 7 of 100")
  expect_equal(attr(a$x_reordered, "Size"), 93L)
  expect_equal(a$k, 2L)
  expect_setequal(a$labels, 1:2)
  expect_error(dissplot(d, remove_small_clusters = 3), "need a clustering")
  skip_if_not_installed("ggplot2")
  expect_message(g <- ggdissplot(d, cluster = lo, remove_small_clusters = 3, sample = NULL),
    "Removed 2 of 100")

  # deprecated argument 'labels'
  expect_warning(a <- dissplot(d, labels = l, options = list(plot = FALSE)),
    "deprecated")
  expect_equal(a$k, 3L)
  expect_equal(length(a$labels), 100L)
  expect_error(dissplot(d, sample = 1), "'sample'")
})

test_that("ggdissplot samples large distance matrices", {
  skip_if_not_installed("ggplot2")

  set.seed(1)
  x <- matrix(rnorm(200), ncol = 2)
  d <- dist(x)
  l <- kmeans(x, centers = 3)$cluster

  expect_message(g <- ggdissplot(d, cluster = l, sample = 30),
    "random sample of 30 of 100")
  expect_s3_class(g, "ggplot")
  expect_equal(nlevels(g$data$row), 30L)

  # no message if nothing is sampled
  expect_no_message(g <- ggdissplot(d, cluster = l, sample = NULL))
  expect_equal(nlevels(g$data$row), 100L)

  expect_no_message(g <- ggdissplot(d, cluster = l, sample = 500))
  expect_equal(nlevels(g$data$row), 100L)
})

test_that("dissplot and ggdissplot accept data sets", {
  set.seed(1)
  x <- matrix(rnorm(200), ncol = 2)
  rownames(x) <- paste0("o", 1:100)
  d <- dist(x)
  l <- kmeans(x, centers = 3)$cluster

  # data matrix and data.frame give the same result as the dist object
  a_d <- dissplot(d, cluster = l, options = list(plot = FALSE))
  a_m <- dissplot(x, cluster = l, options = list(plot = FALSE))
  a_df <- dissplot(as.data.frame(x), cluster = l, options = list(plot = FALSE))
  expect_identical(a_m$order, a_d$order)
  expect_identical(a_df$order, a_d$order)
  expect_equal(as.vector(a_m$x_reordered), as.vector(a_d$x_reordered))

  # distance measure by name and function
  a_man <- dissplot(x, dist_measure = "manhattan", options = list(plot = FALSE))
  expect_equal(as.vector(a_man$x_reordered),
    as.vector(permute(dist(x, method = "manhattan"), a_man$order)))
  expect_equal(a_man$diss_measure, "manhattan")

  a_f <- dissplot(x, dist_measure = function(x) dist(x, method = "manhattan"),
    options = list(plot = FALSE))
  expect_identical(get_order(a_f$order), get_order(a_man$order))

  # function returning a symmetric matrix
  a_f2 <- dissplot(x, dist_measure = function(x) as.matrix(dist(x, method = "manhattan")),
    options = list(plot = FALSE))
  expect_identical(get_order(a_f2$order), get_order(a_man$order))

  # matrices are always data (even symmetric ones), only dist objects are distances
  dm <- as.matrix(d)
  a_dm <- dissplot(dm, options = list(plot = FALSE))
  a_dm_ref <- dissplot(dist(dm), options = list(plot = FALSE))
  expect_identical(a_dm$order, a_dm_ref$order)
  expect_equal(as.vector(a_dm$x_reordered), as.vector(a_dm_ref$x_reordered))
  expect_false(isTRUE(all.equal(as.vector(a_dm$x_reordered),
    as.vector(permute(d, a_dm$order)))))

  # sampling happens before the distances are calculated
  set.seed(5)
  expect_message(
    a_s <- dissplot(x, cluster = l, sample = 30, options = list(plot = FALSE)),
    "random sample of 30 of 100"
  )
  expect_equal(attr(a_s$x_reordered, "Size"), 30L)
  expect_equal(length(a_s$labels), 30L)
  set.seed(5)
  take <- sample_random(x, 30, cluster = l)
  expect_true(all(attr(a_s$x_reordered, "Labels") %in% rownames(x)[take]))

  # ggdissplot
  skip_if_not_installed("ggplot2")
  g <- ggdissplot(x, cluster = l, dist_measure = "maximum")
  expect_s3_class(g, "ggplot")
  expect_equal(nlevels(g$data$row), 100L)

  # errors
  expect_error(dissplot(x, dist_measure = "foo"), "should be one of")
  expect_error(dissplot(x, dist_measure = 1), "'dist_measure'")
  expect_error(dissplot(x, dist_measure = function(x) 1:3), "needs to return a dist")
  expect_error(dissplot(x, cluster = l[-1]), "Number of labels")
  expect_error(dissplot(letters), "dist object, a data.frame or a matrix")
  expect_error(dissplot(data.frame(a = letters[1:5], b = 1:5)), "needs to be numeric")
})

test_that("the seriation method VAT is an alias for MST", {
  set.seed(1234)
  d <- dist(matrix(rnorm(60), ncol = 2))
  expect_true("MST" %in% list_seriation_methods("dist"))
  expect_false("MST_OPTICS" %in% list_seriation_methods("dist"))
  expect_false("VAT" %in% list_seriation_methods("dist"))

  set.seed(1)
  expect_no_warning(o <- seriate(d, "VAT"))
  set.seed(1)
  expect_identical(get_order(o), get_order(seriate(d, "MST")))
})

test_that("seriate.matrix uses Heatmap for distance methods", {
  set.seed(1234)
  m <- matrix(rnorm(60), 12, 5)
  o1 <- seriate(m, "OLO")
  o2 <- seriate(m, "Heatmap", control = list(seriation_method = "OLO"))
  expect_equal(get_order(o1, 1), get_order(o2, 1))
  expect_equal(get_order(o1, 2), get_order(o2, 2))
  expect_length(get_order(seriate(m, "MDS", margin = 1)), 12)
  # matrix methods are unchanged
  expect_equal(get_order(seriate(m, "PCA"), 1), get_order(seriate(m, "PCA"), 1))
  expect_error(seriate(m, "nonexistent_method"))
})


test_that("MST with start = 1L and ties = \"lower_id\" is the order of OPTICS with minPts = 2", {
  skip_if_not_installed("dbscan")
  set.seed(1234)
  # ties
  d <- dist(matrix(sample(1:4, 60, replace = TRUE), ncol = 2))
  expect_identical(
    get_order(seriate(d, "MST", control = list(start = 1, ties = "optics"))),
    get_order(seriate(d, "MST", control = list(start = 1L, ties = "lower_id"))))

  x <- matrix(rnorm(200), ncol = 2)
  expect_equal(as.integer(get_order(seriate(dist(x), "MST",
    control = list(start = 1L, ties = "lower_id")))),
    as.integer(dbscan::optics(x, minPts = 2)$order))
})

test_that("GSA works for very small problems without warnings", {
  # no uphill moves exist: the starting temperature is 0
  d <- dist(matrix(c(1, 1, 0, 0, 0, 1, 1, 1, 0, 0, 0, 0, 1, 1, 1, 1, 0, 1, 1, 1),
    byrow = TRUE, ncol = 5))
  expect_no_warning(o <- seriate(d, "GSA"))
  expect_setequal(as.integer(get_order(o)), 1:4)
})

test_that("optics returns the complete hierarchy as an hclust object", {
  skip_if_not_installed("dbscan")
  register_optics()
  set.seed(1234)
  x <- matrix(rnorm(100), ncol = 2)
  d <- dist(x)

  o <- seriate(d, "optics", control = list(minPts = 2))
  expect_s3_class(o[[1]], "hclust")
  hc <- as.hclust(o[[1]])
  expect_length(hc$height, nrow(x) - 1L)
  expect_equal(length(cutree(hc, k = 3)), nrow(x))
  # the leaf order of the hierarchy is the OPTICS order
  expect_equal(as.integer(get_order(o)),
    as.integer(dbscan::optics(d, eps = Inf, minPts = 2)$order))

  # finite eps with undefined reachability: only the order is returned
  suppressWarnings(o2 <- seriate(d, "optics", control = list(minPts = 5, eps = 0.5)))
  expect_length(get_order(o2), nrow(x))
})

test_that("Heatmap seriation reports the method actually used", {
  set.seed(1234)
  m <- matrix(rnorm(60), 12, 5)

  o <- seriate(m, "Heatmap", control = list(seriation_method = "OLO"))
  expect_identical(get_method(o[[1]]), "OLO")
  expect_identical(get_method(o[[2]]), "OLO")

  o <- seriate(m, "Heatmap",
    control = list(seriation_method = list(row = "TSP", col = "GW")))
  expect_identical(get_method(o[[1]]), "TSP")
  expect_identical(get_method(o[[2]]), "GW")

  o <- seriate(m, "Heatmap", control = list(seriation_method = "HC_Mean"))
  expect_identical(get_method(o[[1]]), "HC_Mean")

  # non-seriated margins are identity permutations
  o <- seriate(m, "Heatmap", margin = 1)
  expect_identical(get_method(o[[1]]), "OLO_complete")
  expect_identical(get_method(o[[2]]), "Identity")

  # other methods are unchanged
  expect_identical(get_method(seriate(m, "PCA")[[1]]), "PCA")
})

test_that("a vector with two methods creates a Heatmap seriation", {
  set.seed(1234)
  m <- matrix(rnorm(60), 12, 5)

  o <- seriate(m, c("OLO", "GW"))
  expect_identical(get_method(o[[1]]), "OLO")
  expect_identical(get_method(o[[2]]), "GW")
  o2 <- seriate(m, "Heatmap",
    control = list(seriation_method = list(row = "OLO", col = "GW")))
  expect_equal(get_order(o, 1), get_order(o2, 1))
  expect_equal(get_order(o, 2), get_order(o2, 2))

  # data frames
  o3 <- seriate(as.data.frame(m), c("OLO", "GW"))
  expect_equal(as.integer(get_order(o3, 1)), as.integer(get_order(o, 1)))
  expect_equal(as.integer(get_order(o3, 2)), as.integer(get_order(o, 2)))

  # one margin only
  o4 <- seriate(m, c("OLO", "GW"), margin = 2)
  expect_identical(get_method(o4[[1]]), "Identity")
  expect_identical(get_method(o4[[2]]), "GW")

  # control options are passed on to both methods
  o5 <- seriate(m, c("MST", "MST"), control = list(start = 1L))
  expect_identical(get_method(o5[[1]]), "MST")
  expect_equal(get_order(o5, 1)[1], 1L, ignore_attr = TRUE)

  expect_error(seriate(m, c("OLO", "nonexistent_method")))
})

test_that("TSP and Spectral seriation with fixed start and end", {
  set.seed(1234)
  d <- dist(iris[1:30, 1:4])
  n <- 30L

  for (ctl in list(list(start = 5L, end = 12L),
    list(start = 5L), list(end = 12L), list(start = 5L, end = 12L, method = "nn"))) {
    o <- as.integer(get_order(seriate(d, "TSP", control = ctl)))
    expect_setequal(o, 1:n)
    if (!is.null(ctl$start)) expect_identical(o[1L], 5L)
    if (!is.null(ctl$end)) expect_identical(o[n], 12L)
  }

  # labels can be used
  d2 <- d
  attr(d2, "Labels") <- paste0("o", 1:n)
  o <- as.integer(get_order(seriate(d2, "TSP", control = list(start = "o3", end = "o20"))))
  expect_identical(o[c(1L, n)], c(3L, 20L))

  # Spectral needs both start and end
  o <- seriate(d, "Spectral", control = list(start = 5L, end = 12L))
  expect_identical(as.integer(get_order(o))[c(1L, n)], c(5L, 12L))
  expect_error(seriate(d, "Spectral", control = list(start = 5L)), "both")

  # checks
  expect_error(seriate(d, "TSP", control = list(start = 5L, end = 5L)), "different")
  expect_error(seriate(d, "TSP", control = list(start = 100L)), "between")
  expect_error(seriate(d, "TSP", control = list(start = "x")), "label")

  # without start and end, the result is not affected
  expect_setequal(as.integer(get_order(seriate(d, "Spectral"))), 1:n)
  expect_setequal(as.integer(get_order(seriate(d, "TSP"))), 1:n)
})
