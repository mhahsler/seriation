#######################################################################
# seriation - Infrastructure for seriation
# Copyright (C) 2011-2026 Michael Hahsler, Christian Buchta and Kurt Hornik
#
# This program is free software; you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation; either version 2 of the License, or
# any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License along
# with this program; if not, write to the Free Software Foundation, Inc.,
# 51 Franklin Street, Fifth Floor, Boston, MA 02110-1301 USA.

#' Sampling Methods to Reduce the Number of Objects
#'
#' Functions to draw a sample of objects from a large data set or a distance
#' matrix. The sample is used by the plotting functions (e.g., [VAT()],
#' [dissplot()], [order_plot()]) with the argument `sample_method` to reduce
#' the number of objects. All functions return the indices of the sampled
#' objects and share the interface `sample_*(x, size, ...)`.
#'
#' @section Methods:
#' * `sample_random()` (`sample_method = "random"`) draws objects uniformly at
#'   random without replacement. It is fast and reflects the density of the
#'   data, but small clusters and outliers are likely to be missed. It works
#'   for `dist` objects and data and does not need any distance calculation
#'   (`dist_measure` is accepted only for a consistent interface and ignored).
#'
#' * `sample_mmrs()` (`sample_method = "mmrs"`) implements maximin random
#'   sampling (MMRS) that was introduced for scalable VAT
#'   (Hathaway et al., 2006). It works in three steps:
#'   1. `k` *distinguished objects* are selected by maximin (farthest-point)
#'      sampling: the first object is drawn at random and each further object
#'      is the one that is farthest away from all objects selected so far.
#'   2. Each object is assigned to its nearest distinguished object (a
#'      partition of the data).
#'   3. The remaining `size - k` objects are drawn at random from the
#'      partitions. The number of objects drawn from a partition is
#'      proportional to the number of its objects (rounded using the largest
#'      remainder method).
#'
#'   Since the distinguished objects are spread over the data, small clusters
#'   and outliers are very likely represented in the sample, while random
#'   sampling alone may miss them. As a consequence, the sample
#'   over-represents sparse regions: the density of objects and the size of
#'   clusters in the sample do not reflect the data. The proportional
#'   allocation in step 3 and the default value for `k` are choices of this
#'   implementation. The exact rules in the original paper were not consulted.
#'
#' * `sample_kmeans()` (`sample_method = "kmeans"`) clusters the data into
#'   `size` clusters using k-means ([stats::kmeans()]) and uses the object
#'   closest to each cluster center as the representative of the cluster.
#'   The sample consists of real objects, so the indices can be used to
#'   subset the data. Since k-means centers follow the density of the data,
#'   the sample is an evenly spread, thinned-out version of the data. Compared
#'   with MMRS, small clusters and outliers are less likely to be represented
#'   unless `size` is large. k-means is only available for data with Euclidean
#'   distance. It does not work with `dist` objects or other distance
#'   measures. If the data contains not more than `size` distinct objects,
#'   then the first object of each distinct row is returned.
#'
#' * `sample_d2()` (`sample_method = "d2"`) chooses each new object with a
#'   probability proportional to the squared distance (D\eqn{^2}) to the
#'   nearest object that is already in the sample. This is the seeding
#'   strategy of the k-means++ algorithm (Arthur and Vassilvitskii, 2007).
#'   The first object is chosen uniformly at random. D\eqn{^2} sampling is a
#'   randomized version of the maximin sampling used in MMRS: Objects far away
#'   from the sample (outliers and small clusters) are likely to be selected,
#'   but the choice is not deterministic, so a single extreme object does not
#'   always dominate the sample. Objects already in the sample, and objects
#'   identical to them, are never selected again. Dense regions are
#'   under-represented compared with the data.
#'
#' @section Choosing a method:
#' The plotting functions use `sample_method = "random"` by default. It is fast
#' and keeps the density of the data, but small clusters and outliers are
#' likely to be missing from the sample, which can hide cluster structure.
#' When small clusters or outliers matter (e.g., for cluster tendency
#' assessment with [VAT()] or [dissplot()]), we recommend `"mmrs"`. It works
#' for `dist` objects and data, and is fast. Note that MMRS over-represents
#' sparse regions, so the sizes of clusters in the plot do not reflect the
#' data. `"kmeans"` gives an evenly thinned-out sample for Euclidean data, and
#' `"d2"` is a randomized alternative to MMRS that can be slow for large data.
#'
#' @section Time complexity:
#' MMRS needs the distances of all objects to `k` objects, i.e., it runs in
#' \eqn{O(n k)} time (plus \eqn{O(n p k)} to calculate the distances for data
#' with \eqn{p} columns). D\eqn{^2} sampling needs the distances of all objects
#' to every sampled object, i.e., it runs in \eqn{O(n s)} time for a `dist`
#' object and in \eqn{O(n p s)} time for data, where \eqn{s} is the sample
#' size. Neither needs to calculate the full distance matrix. k-means uses
#' [stats::kmeans()] which needs \eqn{O(n s p)} time per iteration and can be
#' slow for a large `size`. Random sampling runs in \eqn{O(n)} time or less.
#'
#' @section Distance measures:
#' For data matrices, MMRS and D\eqn{^2} sampling support the distance measures
#' `"euclidean"`, `"manhattan"`, `"maximum"` and `"minkowski"` (with `p = 2`).
#' All methods except random sampling do not support data with missing values.
#' Use [set.seed()] for reproducible samples.
#'
#' @family plots
#' @name sample_methods
#' @aliases sample_random sample_mmrs sample_kmeans sample_d2
#'
#' @param x a `dist` object or a data matrix or data.frame with objects as
#'   rows. `sample_kmeans()` needs a data matrix.
#' @param size the number of objects in the sample. If `x` has not more than
#'   `size` objects, then all objects are returned.
#' @param dist_measure used only if `x` is a data matrix or a data.frame: the
#'   name of a distance measure (see Details). Ignored by `sample_random()`.
#' @param k the number of distinguished objects used by `sample_mmrs()` (an
#'   overestimate of the number of clusters). It is limited to `size`.
#' @param iter.max,nstart passed on to [stats::kmeans()] by `sample_kmeans()`.
#'   Clustering does not need to converge, so a warning about convergence is
#'   suppressed.
#'
#' @returns A sorted integer vector with the indices of the sampled objects
#'   (rows of `x` or objects in the `dist` object).
#'
#' @references
#' Hathaway, R.J., Bezdek, J.C., and Huband, J.M. (2006): Scalable visual
#' assessment of cluster tendency for large data sets. *Pattern Recognition,*
#' 2006. <https://doi.org/10.1016/j.patcog.2006.02.011>
#'
#' Arthur, D. and Vassilvitskii, S. (2007): k-means++: The advantages of careful
#' seeding. *Proceedings of the Eighteenth Annual ACM-SIAM Symposium on Discrete
#' Algorithms (SODA '07),* 1027--1035.
#' @author Michael Hahsler
#' @examples
#' set.seed(1234)
#' # two large clusters, a small cluster and 10 outliers
#' x <- create_mixture_data(2000, k = 3, size = c(50, 20, 1), outliers = 10)
#'
#' # compare the samples (red) with the data (gray)
#' op <- par(mfrow = c(2, 2))
#' for (m in c("random", "mmrs", "kmeans", "d2")) {
#'   take <- get(paste0("sample_", m))(x, 50)
#'   plot(x, pch = 19, col = "gray", main = m)
#'   points(x[take, ], col = "red", pch = 19)
#' }
#' par(op)
#'
#' # all but sample_kmeans() also work for dist objects
#' sample_random(dist(x), 50)
#' sample_mmrs(dist(x), 50)
#' sample_d2(dist(x), 50)
#'
#' # use the sampling methods in the plots
#' o <- VAT(x, sample = 50, sample_method = "kmeans")
#' order_plot(x[o$sample, ], o$order)
#'
#' # use MMRS to create sVAT and siVAT
#' o <- VAT(x, sample = 50, sample_method = "mmrs", main = "sVAT plot")
#' order_plot(x[o$sample, ], o$order)
#'
#' iVAT(x, sample = 50, sample_method = "mmrs", main = "siVAT plot")
#' @export
sample_random <- function(x, size, dist_measure = "euclidean") {
  n <- if (inherits(x, "dist")) attr(x, "Size") else nrow(as.matrix(x))

  if (length(size) != 1L || !is.numeric(size) || is.na(size) || size < 2)
    stop("'size' needs to be a single number >= 2.")

  size <- as.integer(size)
  if (n <= size)
    return(seq_len(n))

  sort(sample.int(n, size))
}

#' @rdname sample_methods
#' @export
sample_mmrs <- function(x, size, k = 10L, dist_measure = "euclidean") {
  is_dist <- inherits(x, "dist")
  if (is_dist) {
    n <- attr(x, "Size")
    xv <- unclass(x)
    row_fun <- function(i) .dist_row(xv, n, i)
  } else {
    x <- as.matrix(x)
    n <- nrow(x)
    row_fun <- .data_row_fun(x, dist_measure)
  }

  if (length(size) != 1L || !is.numeric(size) || is.na(size) || size < 2)
    stop("'size' needs to be a single number >= 2.")
  if (length(k) != 1L || !is.numeric(k) || is.na(k) || k < 1)
    stop("'k' needs to be a single number >= 1.")

  size <- as.integer(size)
  if (n <= size)
    return(seq_len(n))
  k <- min(as.integer(k), size, n)

  ## 1. maximin sampling of k distinguished objects
  seeds <- integer(k)
  seeds[1L] <- sample.int(n, 1L)
  dmin <- row_fun(seeds[1L])
  nearest <- rep(1L, n)
  for (j in seq_len(k)[-1L]) {
    cand <- seq_len(n)[-seeds[seq_len(j - 1L)]]
    dc <- dmin[cand]
    seeds[j] <- if (anyNA(dc) || max(dc) <= 0)
      cand[sample.int(length(cand), 1L)] # all remaining objects are identical
    else
      cand[which.max(dc)]
    d <- row_fun(seeds[j])
    closer <- which(d < dmin)
    dmin[closer] <- d[closer]
    nearest[closer] <- j
  }
  nearest[seeds] <- seq_len(k)

  ## 2./3. random sample of the remaining objects from the partitions
  rest <- size - k
  if (rest < 1L)
    return(sort(seeds))

  pools <- split(seq_len(n)[-seeds], factor(nearest[-seeds], levels = seq_len(k)))
  sizes <- lengths(pools)
  exact <- rest * sizes / sum(sizes)
  alloc <- floor(exact)
  more <- rest - sum(alloc)
  if (more > 0L) {
    add <- order(exact - alloc, decreasing = TRUE)[seq_len(more)]
    alloc[add] <- alloc[add] + 1L
  }

  drawn <- unlist(Map(function(pool, a)
    if (a > 0L) pool[sample.int(length(pool), a)] else integer(), pools, alloc),
    use.names = FALSE)

  sort(c(seeds, drawn))
}

#' @rdname sample_methods
#' @export
sample_kmeans <- function(x, size, iter.max = 10L, nstart = 1L) {
  if (inherits(x, "dist"))
    stop("k-means sampling needs a data matrix and does not work for dist objects.",
      call. = FALSE)

  x <- as.matrix(x)
  if (!is.numeric(x))
    stop("The data needs to be numeric.")
  if (anyNA(x))
    stop("k-means sampling does not support data with missing values.", call. = FALSE)
  if (length(size) != 1L || !is.numeric(size) || is.na(size) || size < 2)
    stop("'size' needs to be a single number >= 2.")

  n <- nrow(x)
  size <- as.integer(size)
  if (n <= size)
    return(seq_len(n))

  # kmeans needs at least as many distinct objects as centers
  distinct <- which(!duplicated(x))
  if (length(distinct) <= size)
    return(distinct)

  xd <- x[distinct, , drop = FALSE]
  km <- withCallingHandlers(
    stats::kmeans(xd, centers = size, iter.max = iter.max, nstart = nstart),
    warning = function(w) {
      if (grepl("did not converge|Quick-TRANSfer", conditionMessage(w)))
        invokeRestart("muffleWarning")
    })

  # object closest to the center of its cluster
  d2 <- rowSums((xd - km$centers[km$cluster, , drop = FALSE])^2)
  rep <- vapply(split(seq_along(d2), km$cluster),
    function(i) i[which.min(d2[i])], integer(1))

  sort(distinct[rep])
}

#' @rdname sample_methods
#' @export
sample_d2 <- function(x, size, dist_measure = "euclidean") {
  if (inherits(x, "dist")) {
    n <- attr(x, "Size")
    xv <- unclass(x)
    row_fun <- function(i) .dist_row(xv, n, i)
  } else {
    x <- as.matrix(x)
    n <- nrow(x)
    row_fun <- .data_row_fun(x, dist_measure)
  }

  if (length(size) != 1L || !is.numeric(size) || is.na(size) || size < 2)
    stop("'size' needs to be a single number >= 2.")

  size <- as.integer(size)
  if (n <= size)
    return(seq_len(n))

  take <- integer(size)
  chosen <- logical(n)
  take[1L] <- sample.int(n, 1L)
  chosen[take[1L]] <- TRUE
  dmin <- row_fun(take[1L])
  dmin[is.na(dmin)] <- 0

  for (j in seq_len(size)[-1L]) {
    w <- dmin
    w[chosen] <- 0
    mx <- max(w)
    take[j] <- if (mx > 0) {
      # scale to avoid overflow or underflow of the squared distances
      sample.int(n, 1L, prob = (w / mx)^2)
    } else {
      # all remaining objects are identical to chosen objects
      cand <- which(!chosen)
      cand[sample.int(length(cand), 1L)]
    }
    chosen[take[j]] <- TRUE
    d <- row_fun(take[j])
    closer <- which(d < dmin)
    dmin[closer] <- d[closer]
  }

  sort(take)
}

## distances of object i to all objects in a dist object (given as unclassed
## vector xv for n objects; dist objects store the lower triangle by column).
.dist_row <- function(xv, n, i) {
  j <- seq_len(n)
  d <- numeric(n)
  lo <- j[j < i]
  hi <- j[j > i]
  d[lo] <- xv[n * (lo - 1L) - lo * (lo - 1L) / 2L + i - lo]
  d[hi] <- xv[n * (i - 1L) - i * (i - 1L) / 2L + hi - i]
  d
}

## function that calculates the distance of row i of the data matrix x to all rows
.data_row_fun <- function(x, dist_measure) {
  supported <- c("euclidean", "manhattan", "maximum", "minkowski")
  if (!is.character(dist_measure) || length(dist_measure) != 1L ||
      !(dist_measure %in% supported))
    stop("MMRS for data supports the distance measures ",
      paste(dQuote(supported, FALSE), collapse = ", "),
      ". For other measures, calculate a dist object first.", call. = FALSE)
  if (!is.numeric(x))
    stop("The data needs to be numeric.")
  if (anyNA(x))
    stop("MMRS does not support data with missing values.", call. = FALSE)

  n <- nrow(x)
  p <- ncol(x)
  switch(dist_measure,
    euclidean = ,
    minkowski = function(i)
      sqrt(rowSums((x - matrix(x[i, ], n, p, byrow = TRUE))^2)),
    manhattan = function(i)
      rowSums(abs(x - matrix(x[i, ], n, p, byrow = TRUE))),
    maximum = function(i)
      do.call(pmax, as.data.frame(abs(x - matrix(x[i, ], n, p, byrow = TRUE))))
  )
}
