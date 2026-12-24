
test_that("extend_order() extends the order of a sample", {
  set.seed(1234)
  x <- create_mixture_data(100, k = 3, size = c(10, 5, 1), outliers = 5)
  pdf(NULL)
  on.exit(dev.off())
  o <- suppressMessages(order_plot(x, order = "GW",
    sample = \(x) sample_mmrs(x, 20)))
  s <- o$sample[get_order(o$order)]  # the sample in the order

  d <- as.matrix(dist(x))
  # the default group method is the method of the order (GW)
  res <- list(distance = extend_order(x, o, method = "distance"),
    seriate = extend_order(x, o, method = "seriate"))

  for (method in names(res)) {
    e <- res[[method]]
    gm <- if (method == "seriate") "GW/" else ""
    expect_s3_class(e, "ser_permutation")
    ev <- get_order(e)
    expect_setequal(ev, 1:100)
    expect_length(ev, 100L)
    expect_identical(names(ev), rownames(x)[ev])
    expect_identical(get_method(e[[1]]), paste0("GW (extended: ", gm, method, ")"))

    # each object is next to the objects of its representative: the groups are
    # in the order of the sample
    rep <- attr(e[[1]], "representative")
    expect_length(rep, 100L)
    expect_true(all(rep[s] == s))
    pos <- match(rep[ev], s)
    expect_false(is.unsorted(pos))
    # the representative is the closest sampled object
    expect_equal(d[cbind(seq_len(100), rep)], apply(d[, s], 1, min), ignore_attr = TRUE)
  }
  # another group method (the default group method TSP is tested below)
  expect_identical(get_method(extend_order(x, o, method = "seriate",
    seriation_method = "OLO")[[1]]), "GW (extended: OLO/seriate)")

  # the representative comes first within its group for method "distance"
  e_dist <- res$distance
  e <- get_order(e_dist)
  rep <- attr(e_dist[[1]], "representative")
  first <- !duplicated(rep[e])
  expect_true(all(e[first] == rep[e][first]))

  # the result can be used in plots and in permute()
  expect_no_error(order_plot(x, order = e_dist, sample = NULL))
  expect_equal(nrow(permute(x, e_dist, margin = 1)), 100L)
})

test_that("extend_order() uses the order and a sample, dist objects and chunks", {
  set.seed(1234)
  x <- create_mixture_data(70, k = 3, size = c(10, 5, 1), outliers = 5)
  d <- dist(x)
  s <- sample_mmrs(x, 15)
  os <- seriate(dist(x[s, ]), "OLO")

  e1 <- extend_order(x, os, sample = s, method = "distance")
  expect_setequal(get_order(e1), 1:70)
  expect_identical(get_method(e1[[1]]), "OLO (extended: distance)")
  # the method of the order is not known for an integer order
  e_int <- extend_order(x, get_order(os), sample = s, method = "distance")
  expect_identical(get_method(e_int[[1]]), "extended: distance")
  # unknown method of the order: warning and TSP is used
  expect_warning(e <- extend_order(x, get_order(os), sample = s,
    method = "seriate"), "not known")
  expect_identical(get_method(e[[1]]), "extended: TSP/seriate")
  # a method that cannot be used for dist objects
  expect_warning(extend_order(x, structure(os, dummy = 1)[[1]] |>
      `attr<-`("method", "Nonexistent") |> ser_permutation(), sample = s,
    method = "seriate"), "cannot be used")
  # integer order of the sample and a ser_permutation_vector give the same result
  expect_identical(get_order(e_int), get_order(e1))
  expect_identical(get_order(extend_order(x, os[[1]], sample = s, method = "distance")), get_order(e1))

  # a dist object and data give the same order
  expect_identical(get_order(extend_order(d, os, sample = s, method = "distance")), get_order(e1))
  expect_identical(get_order(extend_order(x, os, sample = s, dist_measure = d, method = "distance")), get_order(e1))
  expect_identical(get_order(extend_order(d, os, sample = s, method = "seriate", seriation_method = "OLO")),
    get_order(extend_order(x, os, sample = s, method = "seriate", seriation_method = "OLO")))

  # chunks
  expect_identical(get_order(extend_order(x, os, sample = s, chunk_size = 7, method = "distance")), get_order(e1))

  # other distance measures and matrices
  expect_setequal(get_order(extend_order(as.matrix(x), os, sample = s,
    dist_measure = "manhattan", method = "distance")), 1:70)
  expect_setequal(get_order(extend_order(x, os, sample = s, method = "distance",
    dist_measure = function(x) dist(x, "maximum"))), 1:70)

  # the order of the groups is the order of the sample
  rep <- attr(e1[[1]], "representative")
  expect_false(is.unsorted(match(rep[get_order(e1)], s[get_order(os)])))
})

test_that("extend_order() with method seriate gives shorter paths", {
  set.seed(1234)
  x <- create_mixture_data(400, k = 3, size = c(10, 5, 1), outliers = 5)
  m <- as.matrix(x)
  path_length <- function(o) {
    o <- get_order(o)
    sum(sqrt(rowSums((m[o[-1], ] - m[o[-length(o)], ])^2)))
  }
  s <- sample_mmrs(x, 40)
  os <- seriate(dist(x[s, ]), "GW")
  e1 <- extend_order(x, os, sample = s, method = "distance")
  e2 <- extend_order(x, os, sample = s, method = "seriate", seriation_method = "TSP")
  # the method of the order (GW) for the groups
  e4 <- extend_order(x, os, sample = s)
  expect_setequal(get_order(e4), 1:400)
  expect_lt(path_length(e4), path_length(e1))
  r <- path_length(seriate(x, "Random"))
    expect_lt(path_length(e1), r / 10)
  expect_lt(path_length(e2), path_length(e1))
})

test_that("extend_order() checks its arguments", {
  set.seed(1234)
  x <- create_mixture_data(100, k = 2)
  s <- sample_mmrs(x, 20)
  os <- seriate(dist(x[s, ]), "OLO")

  expect_error(extend_order(x, os), "'sample' is needed")
  expect_error(extend_order(x, "OLO", sample = s), "existing order")
  expect_error(extend_order(x, os, sample = s[1:10]), "sample has")
  expect_error(extend_order(x, os, sample = c(s[-1], s[2])), "unique")
  expect_error(extend_order(x, os, sample = c(s[-1], 1000)), "unique rows")
  expect_error(extend_order(x, sample(20)[1:10], sample = s))
  expect_error(extend_order(x, seriate(dist(x), "OLO"), sample = 1:100), "nothing to extend")
  expect_error(extend_order(1:10, os, sample = s), "dist object")
  expect_error(extend_order(x, os, sample = s, method = "x"))
  expect_error(extend_order(x, os, sample = s, chunk_size = 0), "chunk_size")
  expect_error(extend_order(x, os, sample = s, dist_measure = 1), "dist_measure")
})

test_that("extend_order() seriate method with TSP uses end points", {
  set.seed(1234)
  x <- create_mixture_data(200, k = 3)
  s <- sample_mmrs(x, 25)
  os <- seriate(dist(x[s, ]), "GW")

  set.seed(1)
  e <- extend_order(x, os, sample = s, seriation_method = "TSP")
  expect_s3_class(e, "ser_permutation")
  expect_identical(sort(as.integer(get_order(e))), seq_len(200L))
  expect_identical(length(attr(e[[1]], "representative")), 200L)
  expect_match(.order_method(e), "GW (extended: TSP/seriate)", fixed = TRUE)
  # groups are in the order of the sample
  rep <- attr(e[[1]], "representative")
  expect_false(is.unsorted(match(rep[get_order(e)], s[get_order(os)])))

  # single group (one sampled object) and small groups
  e4 <- extend_order(x, 1L, sample = 1L, seriation_method = "TSP")
  expect_identical(sort(as.integer(get_order(e4))), seq_len(200L))
  s2 <- sample(200, 40)
  e5 <- extend_order(x, seriate(dist(x[s2, ]), "OLO"), sample = s2,
    seriation_method = "TSP")
  expect_identical(sort(as.integer(get_order(e5))), seq_len(200L))

  # other methods work without end points; "anchored" no longer exists
  e6 <- extend_order(x, os, sample = s)
  expect_identical(sort(as.integer(get_order(e6))), seq_len(200L))
  expect_error(extend_order(x, os, sample = s, method = "anchored"))
})
