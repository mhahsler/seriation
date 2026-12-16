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

#' Distance Transformations for Cluster Tendency Assessment
#'
#' Calculate dissimilarities between objects that make the cluster structure
#' easier to see in visualizations of clustering tendency like [VAT()], [iVAT()]
#' and [copheneticVAT()]. All functions accept a [dist] object or a data set and
#' return a [dist] object. They can be used with the argument `dist_measure` of
#' [VAT()], [iVAT()], [profile_plot()], [order_plot()], [dissplot()] and others.
#'
#' ## Minimax path distance
#' `dist_path()` calculates the minimax path distance used by
#' [iVAT()] (Fischer and Buhmann, 2003; Havens and Bezdek, 2012). It is the minimum,
#' over all possible paths between two objects, of the maximum edge weight
#' along the path:
#' \deqn{d'_{ij} = \min_{p \in P_{ij}} \max_{1 \le h < |p|} d_{p[h]p[h+1]},}{d'_ij = min_{p in P_ij} max_{1 <= h < |p|} d_{p[h] p[h+1]},}
#' where \eqn{P_{ij}} is the set of all paths between objects \eqn{i} and \eqn{j}.
#' Two points in the same chain-like cluster get a small distance, because
#' every hop along the chain is small. The same distance equals the largest
#' edge on the path between them in the minimum spanning tree. The transformation
#' chains points in a cluster of any shape together and makes the separation of
#' clusters more pronounced. An issue is that overlapping clusters and noise
#' points can be adversely affected by chaining. The calculation needs time
#' that grows with the cube of the number of objects.
#'
#' The minimax path distance is the min-max counterpart of the maximum
#' capacity route problem (Hu, 1961), whose solutions also lie on a spanning
#' tree. It is used in machine learning as the minimax distance
#' (Kim and Choi, 2007).
#'
#' ## Cophenetic distance
#' `dist_cophenetic()` calculates the cophenetic distance of a hierarchical
#' clustering: the height at which two objects are first merged in the
#' dendrogram created by [stats::hclust()] with the linkage method
#' `hclust_method`. It is used by [copheneticVAT()].
#'
#' __Relationship between path and cophenetic distance:__ With the default
#' `hclust_method = "single"`, the cophenetic distance is the minimax path
#' distance, so `dist_path(d)` is equal to
#' `cophenetic(hclust(d, method = "single"))`. This follows from the fact that
#' the single-linkage dendrogram can be obtained from the minimum spanning tree
#' (Gower and Ross, 1969). The iVAT image is therefore the VAT-ordered
#' single-linkage cophenetic distance matrix, and the clusters shown are
#' single-linkage clusters. Other linkage methods give a tradeoff between
#' detecting elongated clusters and suppressing noise, and detecting spherical
#' clusters that may overlap.
#'
#' ## Kernel dissimilarities
#' `dist_gaussian_kernel()` calculates the dissimilarity \eqn{1 - K(x, y)} for the
#' Gaussian kernel (Zhang et al, 2024)
#' \deqn{K(x, y) = \exp\left(-\frac{d(x, y)^2}{2\sigma^2}\right),}{K(x, y) = exp(-d(x, y)^2 / (2 sigma^2)),}
#' where \eqn{d(x, y)} is the distance between the objects \eqn{x} and \eqn{y}
#' and \eqn{\sigma} is the bandwidth of the kernel (argument `sigma`).
#' Objects farther apart than about \eqn{\sigma} have a dissimilarity close to 1,
#' which makes the separation between clusters more pronounced. Since the
#' transformation is monotone in the distance, the MST order of the kernel
#' dissimilarities is the same as for the original distances, except for
#' ties that are created when the dissimilarities of distant objects
#' reach 1 (see the discussion of ties in [iVAT()]). The overall visible
#' structure stays the same and mostly the contrast of the image changes.
#'
#' `dist_isolation_kernel()` calculates the dissimilarity \eqn{1 - K_\psi(x, y)}
#' for the Isolation kernel (Ting et al, 2018; Zhang et al, 2024)
#' \deqn{K_\psi(x, y) = \frac{1}{t} \sum_{k=1}^{t} \mathbb{1}\left(x, y \text{ are in the same cell of partition } H_k\right),}{K(x, y) = (1/t) sum_k 1(x and y are in the same cell of partition H_k),}
#' where each of the \eqn{t} partitions \eqn{H_k} is a Voronoi diagram
#' created from a random sample of \eqn{\psi} objects (arguments `psi` and `t`).
#' Cells are small in dense regions and large in sparse regions. Therefore,
#' objects in dense clusters get a larger dissimilarity and objects in sparse
#' clusters a smaller dissimilarity than with the Euclidean distance. This helps
#' with clusters of different density. In contrast to the Gaussian kernel,
#' it is not a monotone transformation of the distances and can change the MST order
#' and the structure shown. Since the partitions are random, use
#' [set.seed()] for reproducible results. The calculation needs time in
#' \eqn{O(n^2 t)} and works with any [dist] object, since only the
#' distances to the sampled objects are used.
#'
#' `dist_snn()` calculates a shared nearest neighbor (SNN) dissimilarity
#' (Jarvis and Patrick, 1973; Ertoez et al, 2003). The SNN similarity of two
#' objects is the number \eqn{s} of objects that are among the `k` nearest
#' neighbors of both objects (an object is not its own neighbor). The
#' dissimilarity is \eqn{1 - s/k}, so it is 0 if both objects have the same
#' neighbors and 1 if they share none. It depends on neighborhoods and not on
#' the size of the distances. Therefore, clusters with different densities
#' look alike, and it helps in high-dimensional data. The dissimilarity can
#' take only `k + 1` different values and all pairs of objects that do not
#' share neighbors, including objects in different clusters, get
#' the maximum dissimilarity 1. This leads to many ties (see [iVAT()]), and
#' `k` needs to be large enough to connect the objects within each cluster
#' (about the size of the smallest cluster to be found). Nearest neighbors are
#' found using the given distances. Ties are broken by object id. The
#' calculation needs time in \eqn{O(n^2 \log n)} and works with any
#' [dist] object.
#'
#' ## Correlation distance
#' `dist_cor()` calculates the dissimilarity \eqn{\sqrt{2(1 - r)}} between objects
#' (rows), where \eqn{r} is the Pearson correlation between the values of two
#' objects. Objects with similar profiles (the same up-and-down pattern across
#' the variables, independent of the mean and the scale) have a small
#' dissimilarity. The dissimilarity is a metric (it is proportional to the
#' Euclidean distance between the standardized objects). It needs a data set (a
#' data matrix or a data.frame with numeric values) since correlations cannot be
#' calculated from distances (`dist_measure` is not used). Objects with
#' constant values have no correlation and are not allowed. It can be used as
#' `dist_measure` (e.g., in [hmap_dist()]), where the correlation of the rows and
#' the columns is used.
#'
#' @param x a \code{dist} object or a data set (a data matrix or a data.frame
#' with objects as rows). For a data set, the distances between objects are
#' calculated internally using `dist_measure`.
#' Note that only objects of class [dist] are interpreted as distances.
#' If `x` is missing, the function returns a function of the data with the
#' other arguments fixed, e.g., `dist_snn(k = 5)`. Use it as `dist_measure`
#' in [VAT()] and other plots so the dissimilarities are only calculated for
#' the sampled objects, e.g., `VAT(x, dist_measure = dist_snn(k = 5))`.
#' @param dist_measure used only if `x` is a data matrix or a data.frame. Either
#' the name of a distance measure supported by [stats::dist()] (`"euclidean"`,
#' `"maximum"`, `"manhattan"`, `"canberra"`, `"binary"` or `"minkowski"`; the
#' data needs to be numeric) or a function that takes the data
#' (matrix or data.frame, objects are rows) and returns a [dist] object.
#' Default is `"euclidean"`. See [dissplot()] for examples.
#' @param hclust_method the linkage method for hierarchical clustering used to
#' calculate the cophenetic distances. Any
#' method supported by [stats::hclust()] can be used. Default `"single"`.
#' @param sigma bandwidth of the Gaussian kernel. The default `NULL` uses the
#' median of the non-zero pairwise distances.
#' @param psi number of randomly sampled objects (cells) for each partition.
#' @param t number of random partitions.
#' @param k number of nearest neighbors used to find shared neighbors by
#' `dist_snn()`. Needs to be smaller than the number of objects.
#'
#' @returns A [dist] object with the transformed dissimilarities (the minimax
#' path distances, the cophenetic distances, or the kernel dissimilarities).
#' The attribute `method` is set to the type of distance (`"path"`,
#' `"cophenetic"`, `"Gaussian kernel"`, `"Isolation kernel"`,
#' `"shared nearest neighbor"` or `"correlation distance"`).
#'
#' @seealso [VAT()], [iVAT()], [copheneticVAT()], [dissplot()]
#' @author Michael Hahsler
#' @references
#' Fischer, B. and J.M. Buhmann (2003): Path-Based Clustering for Grouping of
#' Smooth Curves and Texture Segmentation, \emph{IEEE Transactions on Pattern
#' Analysis and Machine Intelligence,} \bold{25}(4), 513--518.
#' \doi{10.1109/TPAMI.2003.1190577}
#'
#' Gower, J.C. and G.J.S. Ross (1969): Minimum Spanning Trees and Single
#' Linkage Cluster Analysis, \emph{Journal of the Royal Statistical Society,
#' Series C (Applied Statistics),} \bold{18}(1), 54--64.
#' \doi{10.2307/2346439}
#'
#' Havens, T.C. and Bezdek, J.C. (2012): An Efficient Formulation of the
#' Improved Visual Assessment of Cluster Tendency (iVAT) Algorithm, \emph{IEEE
#' Transactions on Knowledge and Data Engineering,} \bold{24}(5), 813--822.
#'
#' Hu, T.C. (1961): The Maximum Capacity Route Problem, \emph{Operations
#' Research,} \bold{9}(6), 898--900. \doi{10.1287/opre.9.6.898}
#'
#' Kim, K.-H. and S. Choi (2007): Neighbor Search with Global Geometry: A
#' Minimax Message Passing Algorithm, \emph{Proceedings of the 24th
#' International Conference on Machine Learning (ICML 2007),} 401--408.
#' \doi{10.1145/1273496.1273547}
#'
#' Ertoez, L., M. Steinbach, and V. Kumar (2003): Finding Clusters of Different
#' Sizes, Shapes, and Densities in Noisy, High Dimensional Data,
#' \emph{Proceedings of the 2003 SIAM International Conference on Data Mining
#' (SDM),} 47--58.
#'
#' Jarvis, R.A. and E.A. Patrick (1973): Clustering Using a Similarity Measure
#' Based on Shared Near Neighbors, \emph{IEEE Transactions on Computers,}
#' \bold{C-22}(11), 1025--1034.
#'
#' Ting, K.M., Y. Zhu and Z.-H. Zhou (2018): Isolation Kernel and Its Effect
#' on SVM, \emph{Proceedings of the 24th ACM SIGKDD International Conference on
#' Knowledge Discovery & Data Mining (KDD '18),} 2329--2337.
#' \doi{10.1145/3219819.3219990}
#'
#' Zhang, B., Y. Zhu, Y. Cao, S. Rajasegarar, G. Li and G. Liu (2024):
#' Kernel-based iVAT with adaptive cluster extraction, \emph{Knowledge and
#' Information Systems,} \bold{66}, 7057--7076.
#' \doi{10.1007/s10115-024-02189-1}
#' @keywords cluster manip
#' @examples
#' set.seed(2)
#'
#' ## lines data set from Havens and Bezdek (2011)
#' x <- create_lines_data(250)
#' d <- dist(x)
#'
#' ## minimax path distance: the distances within each line become small
#' pd <- dist_path(d)
#' pimage(pd, order = "MST_VAT", main = "Minimax path distance")
#'
#' ## data can be used directly. This is the same as iVAT().
#' iVAT(x, main = "iVAT for Lines")
#' VAT(x, dist_measure = dist_path)
#'
#' ## the cophenetic distance for single linkage is the path distance
#' all.equal(c(dist_cophenetic(d)), c(pd))
#' pimage(dist_cophenetic(x, hclust_method = "average"), order = "OLO_single",
#'   main = "Cophenetic distance (average linkage)")
#'
#' # this is the upper triangle of the copheneticVAT plot
#' copheneticVAT(x)
#'
#' ## Gaussian kernel dissimilarity (same order, different contrast)
#' iVAT(x, dist_measure = function(x) dist_gaussian_kernel(x, sigma = .3),
#'   main = "iVAT with Gaussian kernel")
#'
#' ## Isolation kernel dissimilarity (data-dependent, changes the order)
#' iVAT(x, dist_measure = function(x) dist_isolation_kernel(x, psi = 32),
#'   main = "iVAT with Isolation kernel")
#'
#' ## Correlation distance: rows with similar profiles are close
#' data("Wood")
#' pimage(dist_cor(Wood), order = "OLO", main = "Correlation distance")
#' hmap_dist(Wood, dist_measure = dist_cor)
#'
#' ## Shared nearest neighbor dissimilarity (k is about the cluster size)
#' iVAT(x, dist_measure = function(x) dist_snn(x, k = 30),
#'   main = "iVAT with shared nearest neighbors")
#' @name dist_transform
#' @aliases dist_transform dist_path
#' @export
dist_path <- function(x, dist_measure = "euclidean") {
  if (missing(x)) {
    force(dist_measure)
    return(function(x) dist_path(x, dist_measure = dist_measure))
  }
  if (!inherits(x, "dist"))
      x <- dist(x, method = dist_measure)
  
  #A <- as.matrix(x)
  #n <- nrow(A)
  #for(k in 1:n)
  # for(i in 1:n)
  #   for(j in 1:n)
  #      if(max(A[i,k], A[k,j]) < A[i,j]) A[i,j] <- max(A[i,k], A[k,j])
  #d <- as.dist(A)

  ## make C call
  m <- as.matrix(x)

  if (any(is.na(m)))
    stop("NAs not allowed in x.")
  if (any(m < 0))
    stop("Negative values not allowed in x.")
  mode(m) <- "double"

  ## replace Inf with large number
  m[is.infinite(m)] <- .Machine$double.xmax

  d <- .Call("pathdist_floyd", m, PACKAGE = "seriation")
  dimnames(d) <- dimnames(m) # keep the object labels
  d <- as.dist(d)
  attr(d, "method") <- "path"
  d
}

## Gaussian kernel dissimilarity: 1 - exp(-d^2 / (2 sigma^2))

#' @rdname dist_transform
#' @param sigma bandwidth of the Gaussian kernel. The default `NULL` uses the
#' median of the non-zero pairwise distances.
#' @export
dist_gaussian_kernel <- function(x, sigma = NULL, dist_measure = "euclidean") {
  if (missing(x)) {
    force(sigma); force(dist_measure)
    return(function(x) dist_gaussian_kernel(x, sigma, dist_measure))
  }
  if (!inherits(x, "dist"))
    x <- .dist_data(x, dist_measure)

  if (anyNA(x))
    stop("NAs not allowed in x.")

  if (is.null(sigma)) {
    nz <- x[x > 0]
    sigma <- if (length(nz)) stats::median(nz) else 1
  }
  if (!is.numeric(sigma) || length(sigma) != 1L || !is.finite(sigma) || sigma <= 0)
    stop("'sigma' needs to be a single positive number.")

  d <- 1 - exp(-x^2 / (2 * sigma^2))
  attributes(d) <- attributes(x)
  attr(d, "method") <- "Gaussian kernel"
  d
}

## Isolation kernel dissimilarity: fraction of t random Voronoi partitions
## (psi sampled centers) that separate two objects

#' @rdname dist_transform
#' @param psi number of randomly sampled objects (cells) for each partition.
#' @param t number of random partitions.
#' @export
dist_isolation_kernel <- function(x, psi = 16, t = 200, dist_measure = "euclidean") {
  if (missing(x)) {
    force(psi); force(t); force(dist_measure)
    return(function(x) dist_isolation_kernel(x, psi, t, dist_measure))
  }
  if (!inherits(x, "dist"))
    x <- .dist_data(x, dist_measure)

  if (anyNA(x))
    stop("NAs not allowed in x.")

  n <- attr(x, "Size")
  if (!is.numeric(psi) || length(psi) != 1L || psi < 2 || psi > n || psi != round(psi))
    stop("'psi' needs to be a single integer between 2 and the number of objects.")
  if (!is.numeric(t) || length(t) != 1L || t < 1 || t != round(t))
    stop("'t' needs to be a single positive integer.")

  m <- as.matrix(x)

  ## cell = nearest sampled object (Voronoi cell)
  cells <- vapply(seq_len(t), function(i)
    max.col(-m[, sample.int(n, psi), drop = FALSE], ties.method = "first"),
    integer(n))
  dim(cells) <- c(n, t)

  d <- .Call("isolation_dist", cells, PACKAGE = "seriation")
  attributes(d) <- attributes(x)[c("Size", "Labels", "Diag", "Upper")]
  class(d) <- "dist"
  attr(d, "method") <- "Isolation kernel"
  d
}

## Shared nearest neighbor dissimilarity: 1 - (number of common members of the
## k-nearest neighbor lists) / k

#' @rdname dist_transform
#' @export
dist_snn <- function(x, k, dist_measure = "euclidean") {
  if (missing(x)) {
    force(k); force(dist_measure)
    return(function(x) dist_snn(x, k, dist_measure))
  }
  if (!inherits(x, "dist"))
    x <- .dist_data(x, dist_measure)

  if (anyNA(x))
    stop("NAs not allowed in x.")

  n <- attr(x, "Size")
  if (missing(k) || !is.numeric(k) || length(k) != 1L || is.na(k) ||
      k < 1 || k != round(k) || k >= n)
    stop("'k' needs to be a single integer between 1 and the number of objects - 1.")

  m <- as.matrix(x)
  diag(m) <- Inf

  ## nn[, i] are the k nearest neighbors of object i
  nn <- vapply(seq_len(n), function(i) order(m[i, ], method = "radix")[seq_len(k)],
    integer(k))
  dim(nn) <- c(k, n)

  ## shared[i, j] = number of objects that are neighbors of both i and j.
  ## Object o adds 1 to all pairs of objects that have o as a neighbor.
  shared <- matrix(0, n, n)
  for (who in split(rep(seq_len(n), each = k), c(nn)))
    if (length(who) > 1L)
      shared[who, who] <- shared[who, who] + 1

  d <- stats::as.dist(1 - shared / k)
  attributes(d) <- attributes(x)[c("Size", "Labels", "Diag", "Upper")]
  class(d) <- "dist"
  attr(d, "method") <- "shared nearest neighbor"
  d
}

## Cophenetic distance of a hierarchical clustering (equal to the path
## distance for single linkage)

#' @rdname dist_transform
#' @export
dist_cophenetic <- function(x,
  dist_measure = "euclidean",
  hclust_method = "single") {
  if (missing(x)) {
    force(dist_measure); force(hclust_method)
    return(function(x) dist_cophenetic(x, dist_measure, hclust_method))
  }
  if (!inherits(x, "dist"))
    x <- dist(x, method = dist_measure)

  if (any(is.na(x)))
    stop("NAs not allowed in x.")

  d <- stats::cophenetic(stats::hclust(x, method = hclust_method))
  attr(d, "method") <- "cophenetic"
  d
}

## Correlation dissimilarity: sqrt(1 - Pearson correlation between objects)

#' @rdname dist_transform
#' @export
dist_cor <- function(x) {
  if (missing(x))
    return(function(x) dist_cor(x))
  if (inherits(x, "dist"))
    stop("dist_cor() needs a data set (objects as rows) and not a dist object.")

  x <- as.matrix(x)
  if (!is.numeric(x))
    stop("The data needs to be numeric.")

  r <- suppressWarnings(stats::cor(t(x)))
  if (anyNA(r))
    stop("Correlations cannot be calculated. Objects need to have non-constant ",
         "values without missing values.")

  r <- 2 * (1 - r)
  r[r < 0] <- 0 # rounding errors
  d <- stats::as.dist(sqrt(r))
  attr(d, "method") <- "correlation distance"
  d
}
