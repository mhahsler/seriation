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

#' Visual Analysis for Cluster Tendency Assessment (VAT/iVAT)
#'
#' Implements Visual Analysis for Cluster Tendency Assessment (VAT; Bezdek and
#' Hathaway, 2002) and Improved Visual Analysis for Cluster Tendency Assessment
#' (iVAT; Wang et al, 2010).
#'
#' ## VAT 
#' VAT sorts a dissimilarity matrix using a Prim’s minimum spanning tree (MST) 
#' algorithm and reorders points (rows and columns) using the 
#' order in which data points are added to the tree. 
#' This order keeps closely clustered points together, since 
#' once the tree enters a tight group of points, the shortest remaining 
#' distances are all to other members of that same group. 
#' Prim’s algorithm exhausts every point inside that cluster before it is 
#' forced to take a large jump across empty space to reach the next cluster.
#' Therefore, VAT groups nearby points 
#' together and clusters appear as dark square blocks along the main diagonal
#' when the reordered distance matrix is plotted.
#' 
#' The order used by VAT is available as the seriation method `"MST_VAT"`
#' (`seriate(d, method = "MST_VAT")`, alias `"VAT"`, see [seriate()]). 
#' The method `"MST_OPTICS"` is the same algorithm with the starting object and 
#' tie-breaking of OPTICS. The methods are named after the
#' minimum spanning tree that creates the order, while `VAT()` is the plot
#' that shows the reordered dissimilarity matrix.
#' 
#' The MST order can also be visualized in 1D with [profile_plot()]. The profile
#' shows the weights of the MST edges in the order they are added by Prim's
#' algorithm, so cluster borders appear as spikes. [order_plot()] shows the order
#' as a path through a 2D projection of the data.
#' 
#' ## iVAT
#' iVAT uses `path_dist()` to redefine the distance between two objects 
#' by the minimax (bottleneck) path distance (Fischer et al, 2001; Havens and
#' Bezdek, 2012). It is the minimum, over all possible paths between the
#' two objects, of the maximum edge weight along the path:
#' \deqn{d'_{ij} = \min_{p \in P_{ij}} \max_{1 \le h < |p|} d_{p[h]p[h+1]},}{d'_ij = min_{p in P_ij} max_{1 <= h < |p|} d_{p[h] p[h+1]},}
#' where \eqn{P_{ij}} is the set of all paths between objects \eqn{i} and \eqn{j}.
#' Two points in the same chain-like cluster get a small distance, because 
#' every hop along the chain is small. The same distance equals the largest 
#' edge on the path between them in the minimum spanning tree.
#' 
#' `iVAT()` orders the objects with the VAT order (see above) of the transformed
#' distances `path_dist(d)`, so the order can differ from the order used by `VAT()` 
#' for the original distances. The reason is ties: all objects 
#' that are connected through the same largest MST edge get exactly the same 
#' path distance, so the transformed distances contain many equal values 
#' (for single-linkage, they form an ultrametric). Prim's algorithm has to 
#' break these ties, by default using the smallest object index, instead of 
#' using the differences between the original distances. 
#' This changes the order of objects within a cluster and may change the sequence in which
#' clusters are shown. 
#' The overall visible structure of the image stays the same: 
#' The clusters (single-linkage clusters at every level) are still shown as
#' contiguous dark blocks along the diagonal with the same 
#' sizes and the same distances between them, because Prim's algorithm 
#' always finishes a group of objects before it leaves it, whatever the tie-breaking. 
#' The transformation just makes the block structure more visible.
#' The transformation chains points in a cluster of any shape together and makes the 
#' separation of clusters more pronounced. An issue is that overlapping clusters
#' and noise points can be adversely affected by chaining.
#' 
#' __Relationship to single-linkage clustering:__ The minimax path distance is
#' the cophenetic distance of single-linkage hierarchical clustering. That is, 
#' the height at which two objects are first merged in the dendrogram created by 
#' `hclust(d, method = "single")` is their minimax path distance, so 
#' `path_dist(d)` is equal to `cophenetic(hclust(d, method = "single"))`, which
#' is also available as [cophenetic_dist()].
#' This follows from the fact that the single-linkage dendrogram can be 
#' obtained from the minimum spanning tree (Gower and Ross, 1969). The
#' iVAT image is therefore the VAT-ordered single-linkage cophenetic 
#' distance matrix, and the clusters shown are single-linkage clusters. 
#' The minimax path distance is also known as the bottleneck distance
#' (Hu, 1961) and is used in machine learning as the minimax distance
#' (Kim and Choi, 2007).
#' 
#' ## Kernel dissimilarities
#' `gaussian_kernel_dist()` calculates the dissimilarity \eqn{1 - K(x, y)} for the
#' Gaussian kernel (Zhang et al, 2024)
#' \deqn{K(x, y) = \exp\left(-\frac{d(x, y)^2}{2\sigma^2}\right),}{K(x, y) = exp(-d(x, y)^2 / (2 sigma^2)),}
#' where \eqn{d(x, y)} is the distance between the objects \eqn{x} and \eqn{y}
#' and \eqn{\sigma} is the bandwidth of the kernel (argument `sigma`).
#' Objects farther apart than about \eqn{\sigma} have a dissimilarity close to 1,
#' which makes the separation between clusters more pronounced. Since the
#' transformation is monotone in the distance, the MST order of the kernel
#' dissimilarities is the same as for the original distances, except for 
#' ties that are created when the dissimilarities of distant objects 
#' reach 1 (see the discussion of ties for iVAT above). The overall visible 
#' structure stays the same and mostly the contrast of the image changes.
#' Use it with the argument `dist_measure`, e.g.,
#' `iVAT(x, dist_measure = function(x) gaussian_kernel_dist(x, sigma = 0.5))`.
#' 
#' `isolation_kernel_dist()` calculates the dissimilarity \eqn{1 - K_\psi(x, y)}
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
#' A related visualization of clustering tendency is available as 
#' [`dissplot()`]. The patterns in VAT images can be interpreted like those in
#' dissimilarity plots (see the vignette
#' [Visual Patterns in Dissimilarity Plots](https://michael.hahsler.net/seriation/articles/visual_patterns.html)).
#' 
#' @family plots
#'
#' @param x a \code{dist} object or a data set (a data matrix or a data.frame
#' with objects as rows). For a data set, the distances between objects are
#' calculated internally using `dist_measure` (after sampling, see `sample`).
#' Note that only objects of class [dist] are interpreted as distances.
#' @param upper_tri,lower_tri a logical indicating whether to show the upper or
#' lower triangle of the VAT matrix.
#' @param sample `NULL` or a single integer. If `x` contains more than `sample`
#' objects (rows for data), then a random sample of `sample` objects is drawn and
#' used instead of all objects. This keeps the runtime and the size of the plot
#' manageable for large data sets. This is especially important for
#' `iVAT()` and `ggiVAT()` since calculating path distances needs
#' time that grows with the cube of the number of objects. A message is shown
#' when a sample is used. Use [set.seed()] for reproducible samples or `NULL` to
#' always use all objects.
#' @param dist_measure used only if `x` is a data matrix or a data.frame. Either
#' the name of a distance measure supported by [stats::dist()] (`"euclidean"`,
#' `"maximum"`, `"manhattan"`, `"canberra"`, `"binary"` or `"minkowski"`; the
#' data needs to be numeric) or a function that takes the data
#' (matrix or data.frame, objects are rows) and returns a [dist] object.
#' Default is `"euclidean"`. See [dissplot()] for examples.
#' @param main title of the plot created by `VAT()` and `iVAT()`. The ggplot2
#' versions have no `main` argument: add a title with [ggplot2::labs()].
#' @param ... further arguments are passed on to \code{\link{pimage}} for the
#' regular plots and \code{\link{ggpimage}} for the ggplot2 plots.
#' @returns `VAT()` and `iVAT()` return invisibly a list with the elements
#' `order` (the order shown as indices of the used objects, a [ser_permutation_vector] (the object labels are its names and `get_method()` gives the seriation method)), `sample` (the
#' row numbers of the objects in `x` that were used, so `sample[order]` is the
#' order in terms of the rows of `x`; all rows if no sample is used), and
#' `dist` (the [dist] object of the used objects in their original order;
#' for `iVAT()` this element is called `path_dist` and contains the minimax path
#' distances). `ggVAT()` and `ggiVAT()` return a [ggplot2::ggplot()] object.
#' `path_dist()` returns a [dist] object with the minimax path distances.
#' `gaussian_kernel_dist()` and `isolation_kernel_dist()` return a [dist] object with
#' the kernel dissimilarities.
#'
#' @author Michael Hahsler
#' @references Bezdek, J.C. and Hathaway, R.J. (2002): VAT: a tool for visual
#' assessment of (cluster) tendency. \emph{Proceedings of the 2002
#' International Joint Conference on Neural Networks (IJCNN '02)}, Volume: 3,
#' 2225--2230.
#'
#' Fischer, B., T. Zöller, and J.M. Buhmann (2001): Path Based Pairwise Data
#' Clustering with Application to Texture Segmentation. In: \emph{Energy
#' Minimization Methods in Computer Vision and Pattern Recognition (EMMCVPR
#' 2001), LNCS 2134,} 235--250.
#'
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
#' Zhang, B., Y. Zhu, Y. Cao, S. Rajasegarar, G. Li and G. Liu (2024):
#' Kernel-based iVAT with adaptive cluster extraction, \emph{Knowledge and
#' Information Systems,} \bold{66}, 7057--7076.
#' \doi{10.1007/s10115-024-02189-1}
#'
#' Ting, K.M., Y. Zhu and Z.-H. Zhou (2018): Isolation Kernel and Its Effect
#' on SVM, \emph{Proceedings of the 24th ACM SIGKDD International Conference on
#' Knowledge Discovery & Data Mining (KDD '18),} 2329--2337.
#' \doi{10.1145/3219819.3219990}
#'
#' Wang L., U.T.V. Nguyen, J.C. Bezdek, C.A. Leckie and K. Ramamohanarao
#' (2010): iVAT and aVAT: Enhanced Visual Analysis for Cluster Tendency
#' Assessment, \emph{Proceedings of the PAKDD 2010, Part I, LNAI 6118,} 16--27.
#' @keywords cluster manip
#' @examples
#' set.seed(2)
#' 
#' ## lines data set from Havens and Bezdek (2011)
#' x <- create_lines_data(250)
#' plot(x, xlim=c(-5,5), ylim=c(-3,3), cex=.2)
#' d <- dist(x)
#'
#' ## create regular VAT
#' VAT(x, main = "VAT for Lines")
#' # same plot
#' pimage(d, seriate(d, "MST_VAT"))
#'
#' ## ggplot2 version
#' if (require("ggplot2")) {
#'   ggVAT(d) + labs(title = "VAT")
#' }
#'
#' ## create iVAT which shows strong blocks for the three lines
#' iVAT(x, main = "iVAT for Lines")
#' 
#' ## same plot is created by
#' VAT(x, dist_measure = path_dist)
#' pimage(path_dist(x), order = "MST_VAT")
#' 
#' ## cophenetic distance for single linkage is equivalent to path_dist
#' pimage(cophenetic_dist(x), order = "MST_VAT")
#'
#' ## Gaussian kernel dissimilarity (same order, different contrast)
#' iVAT(x, dist_measure = function(x) gaussian_kernel_dist(x, sigma = .3),
#'   main = "iVAT with Gaussian kernel")
#'
#' ## Isolation kernel dissimilarity (data-dependent, changes the order)
#' iVAT(x, dist_measure = function(x) isolation_kernel_dist(x, psi = 16),
#'   main = "iVAT with Isolation kernel")
#'
#' ## large data sets can be used directly. Larger data sets are sampled.
#' x <- create_lines_data(10000)
#' VAT(x, main = "VAT for Lines (data)")
#'
#' ## dissplot is another visualization of clustering tendency that uses a 
#' ## different ordering strategy which may show the structure better
#' dissplot(x)
#' @export
VAT <- function(x,
  upper_tri = TRUE,
  lower_tri = TRUE,
  sample = 1000,
  dist_measure = "euclidean",
  main = "VAT plot",
  ...) {
  # make x a (sampled) dist object
  s <- .dissplot_input(x, sample = sample, dist_measure = dist_measure)
  d <- s$x
  o <- seriate(d, "MST_VAT")

  pimage(d,
    o,
    upper_tri = upper_tri,
    lower_tri = lower_tri,
    main = main,
    ...)

  invisible(list(
    order = .order_vector(o, attr(d, "Labels")),
    sample = .sample_index(s$take, attr(d, "Size")),
    dist = d))
}

#' @rdname VAT
#' @export
iVAT <- function(x,
  upper_tri = TRUE,
  lower_tri = TRUE,
  sample = 1000,
  dist_measure = "euclidean",
  main = "iVAT plot",
  ...) {
  # make x a (sampled) dist object
  s <- .dissplot_input(x, sample = sample, dist_measure = dist_measure)
  pd <- path_dist(s$x)
  o <- seriate(pd, "MST_VAT")

  pimage(pd,
    o,
    upper_tri = upper_tri,
    lower_tri = lower_tri,
    main = main,
    ...)

  invisible(list(
    order = .order_vector(o, attr(pd, "Labels")),
    sample = .sample_index(s$take, attr(pd, "Size")),
    path_dist = pd))
}


## Calculate path distance from iVAT using a modified version 
## of Floyd's algorithm
## d_ij = smallest value of the largest values of all possible paths between i and j

#' @rdname VAT
#' @export
path_dist <- function(x, dist_measure = "euclidean") {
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
  as.dist(d)
}

## Gaussian kernel dissimilarity: 1 - exp(-d^2 / (2 sigma^2))

#' @rdname VAT
#' @param sigma bandwidth of the Gaussian kernel. The default `NULL` uses the
#' median of the non-zero pairwise distances.
#' @export
gaussian_kernel_dist <- function(x, sigma = NULL, dist_measure = "euclidean") {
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
  d
}

## Isolation kernel dissimilarity: fraction of t random Voronoi partitions
## (psi sampled centers) that separate two objects

#' @rdname VAT
#' @param psi number of randomly sampled objects (cells) for each partition.
#' @param t number of random partitions.
#' @export
isolation_kernel_dist <- function(x, psi = 16, t = 200, dist_measure = "euclidean") {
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
  d
}
