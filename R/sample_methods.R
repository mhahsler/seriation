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
#' [dissplot()], [order_plot()]) via their argument `sample` to reduce
#' the number of objects. All functions return the indices of the sampled
#' objects and share the interface `sample_*(x, size, ...)`.
#'
#' @section Methods:
#' * `sample_random()` draws objects uniformly at
#'   random without replacement. It is fast and reflects the density of the
#'   data, but small clusters and outliers are likely to be missed. It works
#'   for `dist` objects and data and does not need any distance calculation
#'   (`dist_measure` is not used and ignored; it only exists for a consistent
#'   interface).
#'   If a clustering is given in `cluster`, then a *stratified* random sample
#'   is drawn: the clusters are the strata and the number of objects drawn from
#'   a cluster is proportional to its size (largest remainder method), but at
#'   least one object per cluster if `size` is not smaller than the number of
#'   clusters. Noise points (cluster 0, e.g., from [dbscan::dbscan()]) are
#'   handled by `outliers`: `"sample"` (default) treats them as their own
#'   stratum, `"keep"` always includes all outliers in the sample (if there are
#'   at least `size` outliers, then a random sample of the outliers is
#'   returned with a warning) and `"remove"` removes them before sampling.
#'   Clusters with fewer than `remove_small_clusters` objects can also be
#'   removed before sampling. Removed objects are never sampled. If the remaining
#'   objects are not more than `size`, all of them are returned.
#'
#' * `sample_mmrs()` implements maximin random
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
#'   allocation and the default value for `k` are choices of this
#'   implementation that differ in some details from the algorithm in the
#'   original paper (Hathaway et al., 2006): the paper starts with the first
#'   object and this implementation with a random object; the paper draws
#'   \eqn{\lceil n |S_t| / N \rceil} objects at random from each partition \eqn{S_t}
#'   (the distinguished object is not necessarily included), so the sample
#'   size is only approximately `size`, while this implementation always
#'   includes the distinguished objects and distributes the remaining objects
#'   with the largest remainder method, so the sample has exactly `size`
#'   objects; and `k` is chosen by the user in the paper (the examples use 5).
#'   MMRS is also used by clusiVAT (Kumar et al., 2013) to find clusters in
#'   big data: it shows a VAT image of the sample to estimate the number of
#'   clusters and then extends the labels to all objects using the nearest
#'   prototype (not implemented here).
#'
#' * `sample_kmeans()` clusters the data into
#'   `size` clusters using k-means ([stats::kmeans()]) and uses the object
#'   closest to each cluster center as the representative of the cluster.
#'   The sample consists of real objects, so the indices can be used to
#'   subset the data. Since k-means centers follow the density of the data,
#'   the sample is an evenly spread, thinned-out version of the data. Compared
#'   with MMRS, small clusters and outliers are less likely to be represented
#'   unless `size` is large. k-means is only available for data with Euclidean
#'   distance. It does not work with `dist` objects or other distance
#'   measures. If the data contains not more than `size` distinct objects,
#'   then the first object of each distinct row is returned. With
#'   `remove_small_clusters`, the representatives of k-means clusters with
#'   fewer members are dropped.
#'
#' * `sample_d2()` chooses each new object with a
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
#' * `sample_leader()` (`sample_method = "leader"`) uses the leader algorithm
#'   (Hartigan, 1975). The objects are processed in random order. An object
#'   that is not within distance `radius` of an existing leader becomes a new
#'   leader. All objects within `radius` of it that are not yet represented by
#'   another leader are assigned to it. The leaders are the sample, so every
#'   object in the data is within `radius` of a sampled object. Isolated
#'   objects and small clusters always become leaders, and dense regions are
#'   thinned out to a spacing of about `radius`, so the sample is similar to
#'   MMRS. In contrast to the other methods, the sample size is controlled by
#'   `radius` and the number of leaders is not known in advance. If `radius`
#'   is not given, it is found by bisection so that there are at most `size`
#'   leaders (usually a little fewer). If `radius` is given, then `size` is
#'   not used and the number of leaders can be large for a small `radius`.
#'   The leaders depend on the order of the objects, which is random, so use
#'   [set.seed()] for reproducible samples. The implementation does not use a
#'   spatial index (e.g., a k-d tree), so it works for `dist` objects and all
#'   supported distance measures.
#'
#' @section Using the sampling methods in plots:
#' The plotting functions (e.g., [VAT()], [dissplot()]) have the argument
#' `sample`. A single number (default 1000)
#' draws a random sample with `sample_random()`. Other sampling methods are used
#' by passing a function that creates the sample (or the result of a sampling
#' function, a take vector):
#'
#' ```
#' VAT(x, sample = \(x) sample_mmrs(x, size = 500))
#' VAT(x, sample = function(x) sample_mmrs(x, size = 500))
#' VAT(x, sample = sample_mmrs(x, 500))
#' ```
#'
#' If `sample` is a function, then the plotting function calls it with the data.
#' Since the sample is created inside the plotting function, the sampling
#' happens before the dissimilarities are calculated.
#'
#' The attribute `"sample_method"` of the result is used in the message that is
#' shown when a sample is used. The attribute `"weight"` is used by [VAT()] and
#' [dissplot()] to draw the sampled objects with a size proportional to the
#' number of objects they represent. [sVAT()] and [siVAT()] use MMRS.
#'
#' @section Choosing a method:
#' Random sampling is fast and keeps the density of the data, but small
#' clusters and outliers are likely to be missing from the sample, which can
#' hide cluster structure. It is the default of the plotting functions.
#' When small clusters or outliers matter (e.g., for cluster tendency
#' assessment with [VAT()] or [dissplot()]), we recommend MMRS. It works
#' for `dist` objects and data, and is fast. Note that MMRS over-represents
#' sparse regions, so the sizes of clusters in a sample do not reflect the
#' data. [VAT()], [dissplot()] and [pimage()] use the weights of the sample to
#' draw objects with a size proportional to the number of objects they
#' represent. k-means sampling gives an evenly thinned-out sample for Euclidean data
#' and D\eqn{^2} sampling is a randomized alternative to MMRS that can be slow
#' for large data. Leader sampling guarantees that every object is within
#' `radius` of a sampled object, which is useful if the sample needs a fixed
#' resolution.
#'
#' @section Time complexity:
#' MMRS needs the distances of all objects to `k` objects, i.e., it runs in
#' \eqn{O(n k)} time (plus \eqn{O(n p k)} to calculate the distances for data
#' with \eqn{p} columns). D\eqn{^2} sampling needs the distances of all objects
#' to every sampled object, i.e., it runs in \eqn{O(n s)} time for a `dist`
#' object and in \eqn{O(n p s)} time for data, where \eqn{s} is the sample
#' size. Neither needs to calculate the full distance matrix. Leader sampling
#' needs the distances of all objects to each leader, i.e., \eqn{O(n L)} time
#' for \eqn{L} leaders. If `radius` is not given, this is repeated about 30
#' times for the bisection (a pass stops as soon as there are more than
#' `size` leaders). k-means uses
#' [stats::kmeans()] which needs \eqn{O(n s p)} time per iteration and can be
#' slow for a large `size`. Random sampling runs in \eqn{O(n)} time or less.
#'
#' @section Distance measures:
#' For data matrices, MMRS and D\eqn{^2} sampling support the distance measures
#' `"euclidean"`, `"manhattan"`, `"maximum"` and `"minkowski"` (with `p = 2`).
#' All methods except random sampling do not support data with missing values.
#' Use [set.seed()] for reproducible samples.
#'
#' @family sampling
#' @name sample_methods
#' @aliases sample_random sample_mmrs sample_kmeans sample_d2 sample_leader
#'
#' @param x a `dist` object or a data matrix or data.frame with objects as
#'   rows. `sample_kmeans()` needs a data matrix.
#' @param size the number of objects in the sample. If `x` has not more than
#'   `size` objects, then all objects are returned
#'   (with a warning if `size` is larger than the number of objects).
#' @param dist_measure used only if `x` is a data matrix or a data.frame: the
#'   name of a distance measure (see Details). `sample_random()` does not use
#'   a distance measure and ignores `dist_measure`. `sample_kmeans()` only
#'   works for Euclidean distance and stops with an error if `dist_measure` is
#'   not `"euclidean"`.
#' @param cluster a clustering vector with one entry per object for stratified
#'   sampling in `sample_random()`. A list with a `cluster` or `clustering`
#'   element (e.g., the result of [stats::kmeans()]) is also accepted. `0`
#'   indicates noise (outliers). `NULL` means no stratification.
#' @param outliers how to handle outliers (objects with cluster 0) in
#'   `sample_random()` with `cluster`: `"sample"` (default) samples them like
#'   any other cluster, `"keep"` includes all outliers in the sample and
#'   `"remove"` removes them before sampling.
#' @param remove_small_clusters `NULL` or a number; remove objects in clusters
#'   with fewer than this number of members before sampling
#'   (`sample_random()` with `cluster`). Counts are taken after outliers are
#'   removed. For `sample_kmeans()`, the representatives of k-means clusters
#'   with fewer members are removed from the sample. This can be used to
#'   drop outliers that form their own tiny clusters, but the sample then
#'   contains fewer than `size` objects. It is not used if all objects are
#'   returned.
#' @param k the number of distinguished objects used by `sample_mmrs()` (an
#'   overestimate of the number of clusters). It is limited to `size`.
#' @param radius the distance within which objects are represented by a
#'   leader in `sample_leader()`. `NULL` (default) means that the radius is
#'   chosen so that there are at most `size` leaders.
#' @param iter.max,nstart passed on to [stats::kmeans()] by `sample_kmeans()`.
#'   Clustering does not need to converge, so a warning about convergence is
#'   suppressed.
#'
#' @returns A sorted integer vector (a take vector) with the indices of the
#'   sampled objects (rows of `x` or objects in the `dist` object). The
#'   attribute `"sample_method"` contains the name of the sampling method
#'   (`"random"`, `"mmrs"`, `"kmeans"`, `"d2"` or `"leader"`). It is used in the message
#'   when a take vector is used as `sample` in plotting functions.
#'   The attribute `"weight"` contains for each sampled object the number of
#'   objects it represents (they add up to the number of objects, unless
#'   objects were removed or all objects are returned with weight 1). For
#'   `sample_random()` it is the size of the stratum divided by the number of
#'   sampled objects in the stratum, for `sample_mmrs()` the same for the
#'   partitions, for `sample_kmeans()` the size of the k-means cluster and for
#'   `sample_d2()` the number of objects closest to the sampled object and for
#'   `sample_leader()` the number of objects assigned to the leader (the
#'   attribute `"radius"` contains the radius used). The
#'   weights can be used with the argument `weight` of [pimage()] to
#'   show the sample in proportion to the data.
#'
#' @references
#' Hathaway, R.J., Bezdek, J.C., and Huband, J.M. (2006): Scalable visual
#' assessment of cluster tendency for large data sets. *Pattern Recognition,*
#' **39**(7), 1315--1324. <https://doi.org/10.1016/j.patcog.2006.02.011>
#'
#' Kumar, D., M. Palaniswami, S. Rajasegarar, C. Leckie, J.C. Bezdek and
#' T.C. Havens (2013): clusiVAT: A Mixed Visual/Numerical Clustering Algorithm
#' for Big Data. _Proceedings of the 2013 IEEE International Conference on Big
#' Data,_ 112--117.
#'
#' Hartigan, J.A. (1975): *Clustering Algorithms.* John Wiley & Sons.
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
#' # helper to show a sample (red) in a scatter plot of the data (gray). The
#' # symbol area is proportional to the weights if they differ.
#' plot_sample <- function(x, take, main = NULL, ...) {
#'   w <- attr(take, "weight")
#'   cex <- if (length(unique(w)) > 1L) 0.5 + 2 * sqrt(w / max(w)) else 1
#'   plot(x[, 1:2], pch = 19, col = "gray", main = main, ...)
#'   points(x[take, 1:2], col = "red", pch = 19, cex = cex)
#' }
#'
#' # compare the samples (red) with the data (gray)
#' op <- par(mfrow = c(3, 2))
#' for (m in c("random", "mmrs", "kmeans", "d2", "leader")) {
#'   take <- get(paste0("sample_", m))(x, 50)
#'   plot_sample(x, take, main = m)
#' }
#' par(op)
#'
#' # stratified random sampling using a clustering (cluster 0 = noise)
#' cl <- attr(x, "id")
#' take <- sample_random(x, 50, cluster = cl)
#' table(cl[take])
#' plot_sample(x, take, main = "Stratified Sampling")
#'
#' # keep all outliers in the sample
#' take <- sample_random(x, 50, cluster = cl, outliers = "keep")
#' table(cl[take])
#' plot_sample(x, take, main = "Stratified Sampling (keep outliers)")
#'
#' # remove outliers and clusters with less than 100 members before sampling
#' take <- sample_random(x, 50, cluster = cl, outliers = "remove")
#' table(cl[take])
#' plot_sample(x, take, main = "Stratified Sampling (remove outliers)")
#' 
#' take <- sample_random(x, 50, cluster = cl, remove_small_clusters = 100)
#' table(cl[take])
#' plot_sample(x, take, main = "Stratified Sampling (remove small clusters)")
#'
#' # all but sample_kmeans() also work for dist objects
#' sample_random(dist(x), 50)
#'
#' # use the sampling methods in the plots with a function that creates the
#' # sample (the sampling is done by the plotting function)
#' VAT(x, sample = \(x) sample_mmrs(x, size = 50))
#' profile_plot(x, sample = \(x) sample_random(x, size = 50))
#' order_plot(x, sample = \(x) sample_kmeans(x, size = 50))
#' order_plot(x, sample = \(x) sample_kmeans(x, size = 50, remove_small_clusters = 5))
#'
#' # the take vector can also be calculated first
#' VAT(x, sample = sample_mmrs(x, 50))
#'
#' # a number is a stratified random sample if dissplot() has a clustering
#' dissplot(x, cluster = cl, sample = 50)
#'
#' # siVAT is sVAT with MMRS sampling
#' set.seed(1)
#' siVAT(x, sample = 50)
#' set.seed(1)
#' iVAT(x, sample = \(x) sample_mmrs(x, size = 50))
#' @export
sample_random <- function(x, size, dist_measure = NULL,
  cluster = NULL, outliers = c("sample", "keep", "remove"),
  remove_small_clusters = NULL) {
  n <- if (inherits(x, "dist")) attr(x, "Size") else nrow(as.matrix(x))

  if (length(size) != 1L || !is.numeric(size) || is.na(size) || size < 2)
    stop("'size' needs to be a single number >= 2.")
  size <- as.integer(size)
  outliers <- match.arg(outliers)

  if (is.null(cluster)) {
    if (outliers != "sample" || !is.null(remove_small_clusters))
      stop("'outliers' and 'remove_small_clusters' need a clustering in 'cluster'.")
    if (n <= size) {
      .warn_size(size, n)
      return(.sample_result(seq_len(n), "random"))
    }
    return(.sample_result(sample.int(n, size), "random", rep(n / size, size)))
  }

  cluster <- .unpack_labels(cluster)
  keep <- .cluster_keep(cluster, n, outliers == "remove", remove_small_clusters)

  if (length(keep) <= size) {
    .warn_size(size, length(keep))
    return(.sample_result(keep, "random"))
  }

  # all outliers are in the sample
  noise <- integer()
  if (outliers == "keep") {
    noise <- keep[cluster[keep] == 0]
    if (length(noise) >= size) {
      warning("There are ", length(noise), " outliers which is not less than ",
        "'size'. A random sample of the outliers is returned.", call. = FALSE)
      return(.sample_result(noise[sample.int(length(noise), size)], "random",
        rep(length(noise) / size, size)))
    }
    keep <- setdiff(keep, noise)
    size <- size - length(noise)
  }

  st <- .sample_stratified(keep, cluster, size)
  .sample_result(c(noise, st$take), "random", c(rep(1, length(noise)), st$weight))
}

## stratified sample of size objects from the objects idx: proportional
## allocation (largest remainder method) with at least one object per cluster
## if the sample is large enough
.sample_stratified <- function(idx, cluster, size) {
  strata <- split(idx, factor(cluster[idx]))
  strata <- strata[lengths(strata) > 0L]
  sizes <- lengths(strata)
  m <- length(strata)
  exact <- size * sizes / sum(sizes)
  alloc <- floor(exact)
  more <- size - sum(alloc)
  if (more > 0L) {
    add <- order(exact - alloc, decreasing = TRUE)[seq_len(more)]
    alloc[add] <- alloc[add] + 1L
  }
  if (size >= m) {
    # give empty allocations one object taken from the largest allocations
    for (i in which(alloc < 1L)) {
      donor <- which.max(alloc)
      alloc[donor] <- alloc[donor] - 1L
      alloc[i] <- 1L
    }
  }

  take <- unlist(Map(function(pool, a)
    if (a > 0L) pool[sample.int(length(pool), a)] else integer(),
    strata, alloc), use.names = FALSE)
  # each object represents the objects in its stratum
  weight <- rep(sizes / pmax(alloc, 1L), alloc)
  list(take = take, weight = weight)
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
  if (n <= size) {
    .warn_size(size, n)
    return(.sample_result(seq_len(n), "mmrs"))
  }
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
    return(.sample_result(seeds, "mmrs", tabulate(nearest, k)))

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

  # each sampled object represents the objects in its partition
  part <- tabulate(nearest, k)
  weight <- c(part / (alloc + 1L), rep(part / (alloc + 1L), alloc))
  .sample_result(c(seeds, drawn), "mmrs", weight)
}

#' @rdname sample_methods
#' @export
sample_kmeans <- function(x, size, dist_measure = "euclidean",
  remove_small_clusters = NULL, iter.max = 10L, nstart = 1L) {
  if (!identical(dist_measure, "euclidean"))
    stop("k-means sampling is only available for Euclidean distance.",
      call. = FALSE)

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
  if (!is.null(remove_small_clusters) &&
      (length(remove_small_clusters) != 1L || !is.numeric(remove_small_clusters) ||
          is.na(remove_small_clusters) || remove_small_clusters < 1))
    stop("'remove_small_clusters' needs to be NULL or a single number >= 1.")

  n <- nrow(x)
  size <- as.integer(size)
  if (n <= size) {
    .warn_size(size, n)
    return(.sample_result(seq_len(n), "kmeans"))
  }

  # kmeans needs at least as many distinct objects as centers
  distinct <- which(!duplicated(x))
  if (length(distinct) <= size) {
    .warn_size(size, length(distinct), "distinct ")
    return(.sample_result(distinct, "kmeans"))
  }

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

  # number of objects in each cluster. Duplicated objects count as members of
  # the cluster of the object they are identical to.
  w <- rep(1L, length(distinct))
  if (length(distinct) < n) {
    ord <- do.call(order, unname(as.data.frame(x)))
    xs <- x[ord, , drop = FALSE]
    newrun <- c(TRUE, rowSums(xs[-1L, , drop = FALSE] != xs[-n, , drop = FALSE]) > 0)
    gid <- cumsum(newrun)[order(ord)]
    w <- tabulate(gid)[gid[distinct]]
  }
  members <- as.vector(rowsum(w, km$cluster))

  # remove the representatives of small k-means clusters
  if (!is.null(remove_small_clusters)) {
    big <- members >= remove_small_clusters
    rep <- rep[big]
    members <- members[big]
    if (length(rep) < 1L)
      warning("All k-means clusters have fewer than ", remove_small_clusters,
        " members. No objects are returned.", call. = FALSE)
  }

  .sample_result(distinct[rep], "kmeans", members)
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
  if (n <= size) {
    .warn_size(size, n)
    return(.sample_result(seq_len(n), "d2"))
  }

  take <- integer(size)
  chosen <- logical(n)
  take[1L] <- sample.int(n, 1L)
  chosen[take[1L]] <- TRUE
  dmin <- row_fun(take[1L])
  dmin[is.na(dmin)] <- 0
  nearest <- rep(1L, n)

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
    nearest[closer] <- j
  }
  nearest[take] <- seq_len(size)

  # each sampled object represents the objects that are closest to it
  .sample_result(take, "d2", tabulate(nearest, size))
}

#' @rdname sample_methods
#' @export
sample_leader <- function(x, size = NULL, dist_measure = "euclidean",
  radius = NULL) {
  if (inherits(x, "dist")) {
    n <- attr(x, "Size")
    xv <- unclass(x)
    row_fun <- function(i) .dist_row(xv, n, i)
  } else {
    x <- as.matrix(x)
    n <- nrow(x)
    row_fun <- .data_row_fun(x, dist_measure)
  }

  if (is.null(radius)) {
    if (length(size) != 1L || !is.numeric(size) || is.na(size) || size < 2)
      stop("'size' needs to be a single number >= 2 (or specify 'radius').")
    size <- as.integer(size)
    if (n <= size) {
      .warn_size(size, n)
      return(.sample_result(seq_len(n), "leader"))
    }
  } else if (length(radius) != 1L || !is.numeric(radius) || is.na(radius) ||
      radius < 0) {
    stop("'radius' needs to be NULL or a single number >= 0.")
  }

  # the leaders depend on the order of the objects
  ord <- sample.int(n)

  if (!is.null(radius)) {
    res <- .leader_pass(row_fun, ord, radius)
  } else {
    # bisection: smallest radius found with at most size leaders. The largest
    # distance from the first object gives a single leader.
    hi <- max(row_fun(ord[1L]), 0, na.rm = TRUE)
    lo <- 0
    radius <- hi
    res <- .leader_pass(row_fun, ord, hi, size)
    for (it in seq_len(30L)) {
      if (length(res$leader) == size || hi <= 0)
        break
      mid <- (lo + hi) / 2
      r <- .leader_pass(row_fun, ord, mid, size)
      if (is.null(r)) {
        lo <- mid # too many leaders
      } else {
        res <- r
        hi <- radius <- mid
      }
    }
  }

  take <- .sample_result(res$leader, "leader", res$weight)
  attr(take, "radius") <- radius
  take
}

## One pass of the leader algorithm over the objects in the order ord. Each
## object that is not yet assigned becomes a leader and the unassigned objects
## within distance r of it are assigned to it. Returns NULL as soon as more
## than max_leaders leaders are needed.
.leader_pass <- function(row_fun, ord, r, max_leaders = Inf) {
  n <- length(ord)
  owner <- integer(n)
  leader <- integer(n)
  k <- 0L
  for (i in ord) {
    if (owner[i] != 0L)
      next
    if (k >= max_leaders)
      return(NULL)
    k <- k + 1L
    leader[k] <- i
    hit <- which(owner == 0L & row_fun(i) <= r)
    owner[hit] <- k
    owner[i] <- k
  }
  list(leader = leader[seq_len(k)], weight = tabulate(owner, k))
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

## Objects that are kept after removing outliers (cluster 0) and clusters with
## fewer than remove_small_clusters members. Also checks the cluster vector.
.cluster_keep <- function(cluster, n, remove_outliers = FALSE,
  remove_small_clusters = NULL) {
  if (length(cluster) != n)
    stop("'cluster' needs to have one entry for each object.")
  if (anyNA(cluster))
    stop("'cluster' cannot contain missing values.")
  if (!is.null(remove_small_clusters) &&
      (length(remove_small_clusters) != 1L || !is.numeric(remove_small_clusters) ||
          is.na(remove_small_clusters) || remove_small_clusters < 1))
    stop("'remove_small_clusters' needs to be NULL or a single number >= 1.")

  keep <- seq_len(n)
  if (remove_outliers)
    keep <- keep[cluster[keep] != 0]
  if (!is.null(remove_small_clusters)) {
    cnt <- table(cluster[keep])
    small <- names(cnt)[cnt < remove_small_clusters]
    keep <- keep[!(as.character(cluster[keep]) %in% small)]
  }
  keep
}

## Warn if the requested sample size is larger than the number of available
## objects (all objects are returned). A sample of exactly all objects is fine.
.warn_size <- function(size, n, what = "") {
  if (size > n)
    warning("'size' (", size, ") is larger than the number of ", what,
      "objects (", n, "). Returning all ", n, " ", what, "objects.",
      call. = FALSE)
  invisible(NULL)
}

## Sort a take vector (and its weights) and attach the sampling method as
## attribute "sample_method" and the number of objects each sampled object
## represents as attribute "weight".
.sample_result <- function(take, method, weight = NULL) {
  if (is.null(weight))
    weight <- rep(1, length(take))
  o <- order(take)
  take <- take[o]
  attr(take, "sample_method") <- method
  attr(take, "weight") <- as.numeric(weight[o])
  take
}

## Description of a sampling method for messages.
.sample_method_label <- function(method) {
  if (is.null(method))
    return("user-defined")
  switch(method, random = "random", mmrs = "maximin random (MMRS)",
    kmeans = "k-means representative", d2 = "D2", leader = "leader",
    method)
}
