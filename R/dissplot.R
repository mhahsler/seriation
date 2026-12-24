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

#' Dissimilarity Plot
#'
#' Visualizes a dissimilarity matrix using matrix shading, reordering,
#' grouping and sampling. Dissimilarity plots
#' can be used to uncover hidden structure in the data and visually judge
#' clustering tendency of data as well as cluster quality.
#'
#' `dissplot()` provides a convenient interface to [`pimage()`] for visualizing 
#' pairwise distances between objects. It allows to visualize patterns in 
#' data, assess clustering tendency, and assess cluster quality 
#' (implementing the method from Hahsler and Hornik, 2011).
#' 
#' `dissplot()` can be used along with [`order_plot()`] and [`profile_plot()`]
#' to inspect patterns in data.
#' 
#' ## Interpretation of visual patterns
#' 
#' A reordered dissimilarity matrix makes the structure of the data visible as patterns of dark and light regions. 
#' Compact clusters are dark squares or blocks along the diagonal. 
#' Each block is a group of objects that are similar to one another, 
#' and lighter bands between blocks show that different groups are well 
#' separated. Sharp block edges and a strong contrast between the blocks and 
#' their surroundings point to well-separated, compact clusters. 
#' Blurry or low-contrast blocks mean the clusters overlap or are loosely defined. 
#' The number of blocks gives a rough estimate of the number of clusters, and 
#' their sizes show the relative cluster sizes. Some patterns are less clear-cut:
#' 
#' - Diagonal block: A compact cluster.
#' - Diagonal band: An elongated cluster that forms a chain.
#' - Nested structure: Smaller dark blocks sitting inside larger ones suggest 
#'   a hierarchy of clusters.
#' - Off-diagonal bands or blocks: Dark off-diagonal blocks suggest that two 
#'   groups are related, or that a cluster is split in the ordering.
#' - Isolated outliers: Single light rows and columns that cut across the 
#'   matrix mark objects far from everything else.
#' - Checkerboard pattern: If no pattern emerges, the data may have no cluster 
#'   structure, or the chosen dissimilarity measure or ordering method 
#'   may not suit it. 
#' 
#' The vignette [Visual Inspection of Seriation Patterns](https://michael.hahsler.net/seriation/articles/visual_patterns.html)
#' shows examples of these patterns.
#' 
#' 
#' ## Assessing clustering tendency
#' 
#' If no cluster labels are 
#' provided, the whole distance matrix is reordered using seriation.
#' The default seriation method is `"GW_single"`, a fast
#' method based on single-link hierarchical clustering with a fast leaf-reordering
#' heuristic.
#'  
#' Potential clusters are visible as dark blocks along the main diagonal and
#' other patterns can be interpreted in the way described above.
#' This can be used to visually judge the clustering tendency of the data 
#' similar to visualizations like [`VAT()`] and [`iVAT()`]. 
#' 
#' ## Assessing clustering quality
#' 
#' If clusters are provided as a cluster vector in `cluster`, then 
#' objects belonging to the same cluster are displayed in consecutive order.
#' The placement of clusters (inter cluster order) and the within cluster 
#' (intra cluster) order is obtained by a
#' seriation algorithm which tries to place large similarities/small
#' dissimilarities close to the diagonal. Compact clusters are visible as dark
#' squares (low dissimilarity) on the diagonal of the plot. The plot can 
#' also be used to visualize cluster quality (see Ling 1973). 
#'
#' `cluster` can be an integer vector with cluster assignments for each object
#' or the result of a clustering function can also be
#' used: a list with an element `cluster` (e.g., from [stats::kmeans()] or
#' `dbscan::dbscan()`) or `clustering` (e.g., from `cluster::pam()`) is unpacked.
#' 
#' For intra-cluster reordering, the special method 
#' `"silhouette_width"` is available to order objects in clusters 
#' by their silhouette width (Rousseeuw 1987).
#' 
#' ## Runtime and sampling
#' 
#' Note that many seriation methods are very expensive which restrict the 
#' use to very small datasets. The implementation defaults to 
#' a fast heuristic method and sampling.
#' 
#' Typical displays do not have the resolution to visualize 1000s of points,
#' sw we use sampling for larger data sets.
#' If more than `sample` objects (default is 1000) are supplied,
#' a simple random sample of `sample` objects is drawn
#' (together with the corresponding `cluster` labels) and
#' seriated and plotted. For a data set, the sample is drawn before the
#' distances are calculated, so the full distance matrix is never created. If `cluster`
#' is given, the random sample is stratified by cluster (see [sample_random()]),
#' so every cluster is represented. Other sampling methods (see `sample`) do not
#' use `cluster` unless a function with a `cluster` argument is given, so
#' small clusters may be missing in the plot. Clusters that lose all their
#' objects are removed and the remaining clusters are renumbered consecutively
#' if needed and a warning is issued.
#' A message reports when a sample is used.
#' 
#' Use [set.seed()] to make the plot reproducible or set `sample = NULL`
#' to always plot all objects (this can be very slow and memory intensive
#' for large data sets).
#' 
#' ## ggdissplot()
#'
#' `ggdissplot()`
#' returns a ggplot2 object that can be modified with the usual
#' ggplot2 functions (e.g., `labs()` and `scale_fill_*()`). It uses the arguments
#' for the order, the clustering and the sampling of `dissplot()` and supports
#' the following `options` (a list; same mechanism as for `dissplot()`):
#'
#' - `lower_tri`, `upper_tri` show the lower or the upper triangle
#'   (default: `TRUE` and `"average"`).
#' - `diag` show the diagonal (default `TRUE`).
#' - `cluster_labels` show the cluster labels at the top (default `TRUE`).
#' - `cluster_lines` draw lines between the clusters (default `TRUE`).
#' - `reverse_columns` show the clusters on the diagonal from north-east to
#'   south-west (default `FALSE`).
#'
#' See the options of `dissplot()` below for their description. The other
#' options of `dissplot()` (`plot`, `use_sample_weights`, `threshold`, `col`,
#' `key`, `zlim`, `axes`, `main`, `sub`, `gp_lines` and `gp_labels`) are not
#' available for `ggdissplot()`: use ggplot2 functions to change the colors, the
#' labels and the title. Further arguments in `...` are passed on to
#' [ggpimage()] (e.g., `zlim`). Sample weights are not used.
#'
#' @family plots
#'
#' @inheritParams plot_params
#' @inheritParams pimage
#' @param cluster `NULL` or an integer vector of the same length as
#' the number of objects in `x` indicating the cluster membership for each object.
#' The return values of popular clustering algorithms (e.g., [stats::kmeans())
#' can also be used. 
#' @param outliers how to handle outliers (objects with cluster 0, e.g.,
#' from `dbscan::dbscan()`). `"sample"` (default) samples them like any other
#' cluster, `"keep"` always includes all outliers in a random sample
#' (see [sample_random()]) and `"remove"` removes them before sampling and
#' plotting. Needs `cluster`.
#' @param remove_small_clusters `NULL` or a number; remove all objects in
#' clusters with fewer than this number of members before sampling and plotting
#' (counted after outliers are removed). Needs `cluster`. The remaining clusters
#' are renumbered consecutively.
#' @param order 
#' If no clustering is specified then a single seriation method or an
#'  existing order can used see ([find_order()]). If a list is passed,
#'  then the intra cluster method is used.  
#'  
#' If a clustering is specified, then a list with three named
#'   elements can be used to specify the seriation methods. The elements are:
#'   * `inter_cluster`: seriation method for reordering the clusters when `cluster`
#'      is specified (default: `"QAP_LS"`).
#'   * `intra_cluster`: seriation method for the objects within clusters, or for
#'      all objects if there are no clusters (default: `"GW_single"`).
#'   * `aggregation`: controls how
#'      inter cluster dissimilarities are computed from the given dissimilarity
#'      matrix. The choices are `"avg"` (average pairwise dissimilarities;
#'      average-link), `"min"` (minimal pairwise dissimilarities; single-link),
#'      `"max"` (maximal pairwise dissimilarities; complete-link), and
#'      `"Hausdorff"` (pairs up each point from one cluster with the most
#'      similar point from the other cluster and then uses the largest dissimilarity
#'      of paired up points). (default: `"avg"`).
#'
#'   For convenience, `order` can also be a single seriation method name (used for
#'   clusters and within clusters), `FALSE` or `NA` (no reordering; with `cluster`, only
#'   the clusters are put together), `TRUE` (the default
#'   list), or an existing order returned by `seriate()` or another plot 
#'   function (see [find_order()]).
#' @param control a list of control options passed on to the seriation
#' algorithm.  In case of two different seriation algorithms, `control`
#' can contain a list of two named elements (`inter_cluster` and
#' `intra_cluster`) containing each a list with the control options for
#' the respective algorithm.
#' @param options a list with options for plotting the matrix. For `dissplot()`,
#' options in `...` are added to this list. `ggdissplot()` supports only the
#' options `lower_tri`, `upper_tri`, `diag`, `cluster_labels`, `cluster_lines` and
#' `reverse_columns` (see the section on `ggdissplot()`).
#' - `plot` a logical indicating if a plot should
#'   be produced.  if `FALSE`, the returned object can be plotted later
#'   using the function `plot` which takes as the second argument a list of
#'   plotting options (see `options` below).
#' - `use_sample_weights` `TRUE`, `FALSE` or a number (default 500) indicating whether
#'   to draw the objects with a size proportional to the weights of the sampled
#'   objects (see `sample`). A number is the maximal number of objects for which
#'   weights are used. Above it, the fast image with equal sizes is drawn and a
#'   message is shown. Use `FALSE` for equal sizes.
#' - `lower_tri`, `upper_tri` a logical indicating whether to show the lower
#'   or the upper triangle of the matrix. The default for `lower_tri` is `TRUE`
#'   and for `upper_tri` it is `"average"`, which shows the average
#'   dissimilarity of each cluster pair (if there are no clusters, the
#'   dissimilarities are shown).
#' - `diag` a logical indicating whether to show the diagonal (default `TRUE`).
#' - `cluster_labels` a logical indicating whether to display cluster labels
#'   in the plot (default `TRUE`).
#' - `cluster_lines` a logical indicating whether to draw lines to separate
#'   clusters (default `TRUE`).
#' - `reverse_columns` a logical indicating if the clusters are displayed on
#'   the diagonal from north-west to south-east (`FALSE`; default) or from
#'   north-east to south-west (`TRUE`).
#' - `threshold` a numeric. If used, only plot distances
#'   below the threshold are displayed. `zlim` (default: the range of the whole
#'   matrix before the threshold is applied) and the color key are not changed,
#'   but the part of the key above the threshold is white.
#' - `col` colors used for the image plot.
#' - `key` a logical indicating whether to place a color key right of the plot.
#' - `zlim` range of values to display (defaults to range `x`).
#' - `axes` `"auto"` (default; row labels for less than 25 objects), `"y"` (row
#'   labels), `"x"` (column labels), `"both"` or `"none"`. The row labels are
#'   shown left of the plot.
#' - `main` title for the plot.
#' - `sub` subtitle shown right below the title in a smaller, non-bold font. The default `NULL`
#'   shows the distance measure and the seriation methods
#'   (e.g., "Euclidean distance · QAP_LS/GW_single order": the method for the order of
#'   the clusters and the method within the clusters).
#'   Use `""` to show no subtitle.
#' @param ... further arguments are added to `options`.
#' @return `dissplot()` returns an invisible object of class
#' `reordered_cluster_dissimilarity_matrix` with the following elements
#' (`print()` shows a summary and the names of the available elements):
#' \item{x_reordered}{ the reordered (and sampled) `dist` object that is plotted.}
#' \item{labels}{ `NULL` or the cluster labels in the plotted order.}
#' \item{order}{`NULL` or a [ser_permutation] (the same type as the result of
#'   [seriate()]) giving the order used to plot `x`. Use `get_order()` to get the
#'   order as an integer vector (the object labels are its names). If the whole
#'   matrix is reordered by a hierarchical seriation method (no clusters are
#'   given), then the permutation also contains the dendrogram (an `hclust`
#'   object, see `order[[1]]`). With clusters, the order is a combination of
#'   the order of the clusters and the order within clusters, and no dendrogram
#'   is available.}
#' \item{cluster_order}{ `NULL` or integer vector giving the order of the
#'   clusters as plotted.}
#' \item{seriation_methods}{ list with the seriation methods used between
#'   (`inter_cluster`) and within (`intra_cluster`) clusters.}
#' \item{aggregation_method}{ how the dissimilarities between clusters were aggregated.}
#' \item{cluster_dissimilarities}{ `NULL` or the matrix of aggregated
#'   dissimilarities between the clusters (in plotted order).}
#' \item{sil}{ `NULL` or the silhouette information of the objects.}
#' \item{diss_measure}{ the `method` attribute of the dissimilarity matrix.}
#' \item{weight}{ the weights of the sampled objects in the plotted order (only if
#'   a sample with weights was used).}
#' \item{dist_measure}{ name of the distance measure used (e.g., `"euclidean"`).}
#' \item{k}{ `NULL` or integer scalar giving the number of clusters generated.}
#' \item{description}{ a `data.frame` containing information (label, size, average
#'   intra-cluster dissimilarity and the average silhouette) for the clusters as
#'   displayed in the plot (from top/left to bottom/right).}
#'
#' This object can be used for plotting via `plot(x, options = NULL, ...)`,
#' where `x` is the object and `options` contains a list with
#' plotting options (see above).
#'
#' `ggdissplot()` returns a ggplot2 object representing the plot.
#'
#' @returns The plot description as an object of class `reordered_cluster_dissimilarity_matrix`.
#'
#' @author Michael Hahsler
#' @references
#' Foss, A.H., M. Markatou and B. Ray (2019): Distance Metrics and Clustering
#' Methods for Mixed-type Data. _International Statistical Review,_
#' **87**(1), 80--109. \doi{10.1111/insr.12274}
#'
#' Hahsler, M. and Hornik, K. (2011): Dissimilarity plots: A visual
#' exploration tool for partitional clustering. \emph{Journal of Computational
#' and Graphical Statistics,} \bold{10}(2):335--354.
#' \doi{10.1198/jcgs.2010.09139}
#'
#' Ling, R.F. (1973): A computer generated aid for cluster analysis.
#' \emph{Communications of the ACM,} \bold{16}(6), 355--361.
#' \doi{10.1145/362248.362263}
#'
#' Rousseeuw, P.J. (1987): Silhouettes: A graphical aid to the interpretation
#' and validation of cluster analysis. \emph{Journal of Computational and
#' Applied Mathematics,} \bold{20}(1), 53--65.
#' \doi{10.1016/0377-0427(87)90125-7}
#'
#' Strehl, A. and Ghosh, J. (2003): Relationship-based clustering and
#' visualization for high-dimensional data mining. \emph{INFORMS Journal on
#' Computing,} \bold{15}(2), 208--230.
#' \doi{10.1287/ijoc.15.2.208.14448}
#' @keywords hplot cluster
#' @examples
#' set.seed(1234)
#' data("iris")
#'
#' # shuffle rows
#' x_iris <- iris[sample(seq(nrow(iris))), -5]
#' d <- dist(x_iris)
#'
#' # Plot original matrix
#' dissplot(x_iris, order = "Identity", main = "Original Distance Matrix")
#'
#' # Plot reordered matrix to assess clustering tendency
#' dissplot(x_iris)
#' 
#' # Plot from a distance matrix
#' dissplot(d)
#'
#' # Use a function to calculate other dissimilarities
#' # Correlation distance
#' dissplot(x_iris, 
#'   dist_measure = \(x) structure(as.dist(1 - cor(t(x))), method = "correlation"))
#'
#' # Sample
#' dissplot(x_iris, sample = 10)
#' dissplot(x_iris, sample = \(x) sample_mmrs(x, size = 10))
#'
#' # Assess the a k-means clustering and 3 clusters (which does not work well!)
#' l <- kmeans(x_iris, centers = 3)$cluster
#' dissplot(x_iris, cluster = l, main = "k-means")
#' 
#' # Use par(mfrow) to place several plots on a page
#' op <- par(mfrow = c(2, 2))
#'
#' # Visualize the clustering (using Spectral between clusters and MDS within)
#' res <- dissplot(d, l, order = list(inter_cluster = "Spectral",
#'                                     intra_cluster = "MDS"),
#'     main = "K-Means + Seriation")
#'
#' # More visualization options. Note that we reuse the reordered object res!
#' # color: use 10 shades red-blue, biased towards small distances
#' plot(res, main = "K-Means + Seriation (red-blue + biased)",
#'     col= bluered(10, bias = .5))
#'
#' # Threshold (using zlim) and cubic scale to highlight differences
#' plot(res, main = "K-Means + Seriation (cubic + threshold)",
#'     zlim = c(0, 2), col = grays(100, power = 3))
#'
#' # Use gray scale with logistic transformation
#' plot(res, main = "K-Means + Seriation (logistic scale)",
#'   col = gray(
#'     plogis(seq(max(res$x_reordered), min(res$x_reordered), length.out = 100),
#'       location = 2, scale = 1/2, log.p = FALSE)
#'     ))
#'
#' par(op)
#'
#' # The reordered_cluster_dissimilarity_matrix object
#' res
#'
#' ## --------------------------------------------------------------------
#' ## ggplot-based dissplot
#' if (require("ggplot2")) {
#'
#' library("ggplot2")
#'
#' # Assess the clustering tendency
#' ggdissplot(x_iris) +
#'   labs(title = "Dissimilarity Plot")
#'
#' # Assess cluster quality of k-means clustering and 3 clusters
#' cl <- kmeans(x_iris, centers = 3)
#' ggdissplot(x_iris, cluster = cl) +
#'   labs(title = "Clustering Quality (K-means)", fill = "Distances\n(Euclidean)")
#'
#' # Use manipulate scale using package scales
#' library("scales")
#'
#' # Threshold (using limit and na.value) and cubic scale to highlight differences
#' cubic_dist_trans <- trans_new(
#'   name = "cubic",
#'   # note that we have to do the inverse transformation for distances
#'   transform = function(x) x^(1/3),
#'   inverse = function(x) x^3
#' )
#'
#' ggdissplot(x_iris, cl) +
#'   labs(title = "Clustering Quality (K-means)", subtitle = "cubic + biased color scale") +
#'   scale_fill_gradient(low = "black", high = "white",
#'     limits = c(0,2), na.value = "white",
#'     transform = cubic_dist_trans)
#'
#' # Use gray scale with logistic transformation
#' logis_2_.5_dist_trans <- trans_new(
#'   name = "Logistic transform (location, scale)",
#'   # note that we have to do the inverse transformation for distances
#'   transform = function(x) plogis(x, location = 2, scale = .5, log.p = FALSE),
#'   inverse = function(x) qlogis(x, location = 2, scale = .5, log.p = FALSE),
#' )
#'
#' ggdissplot(x_iris, l) +
#'   labs(title = "Clustering Quality (K-means)", subtitle = "logistic color scale") +
#'   scale_fill_gradient(low = "black", high = "white",
#'     transform = logis_2_.5_dist_trans,
#'     breaks = c(0, 1, 2, 3, 4))
#' }
#' @export
dissplot <- function(x,
  cluster = NULL,
  order = list(inter_cluster = "QAP_LS", intra_cluster = "GW_single"),
  control = NULL,
  sample = 1000,
  dist_measure = "euclidean",
  outliers = c("sample", "keep", "remove"),
  remove_small_clusters = NULL,
  options = NULL,
  ...) {
  outliers <- match.arg(outliers)
  dots <- list(...)
  d <- .deprecated_labels(cluster, dots, "dissplot")
  cluster <- d$cluster
  d <- .deprecated_method(order, missing(order), d$dots, "dissplot")
  order <- d$order
  ## add ... to options
  .deprecated_dissplot_args(names(d$dots))
  options <- c(options, d$dots)

  ## make x a (sampled) dist object
  x_in <- x
  p <- .dissplot_order_arg(order, x, sample)
  s <- .dissplot_input(x, cluster, p$sample, dist_measure,
    outliers, remove_small_clusters)
  x <- s$x
  labels <- s$labels
  if (p$given && is.null(s$weight))
    s$weight <- .order_weight(order, attr(x, "Size"))

  a <- .arrange_dissimilarity_matrix(x,
    labels = labels,
    method = p$method,
    control = control,
    given_order = .dissplot_given_order(p, x))
  a$dist_measure <- .dist_label(x_in, dist_measure, x)
  attr(a, "n") <- s$n
  attr(a, "sample_method") <- s$sample_method
  # weights of the sampled objects in the order of the plot
  a$weight <- if (is.null(s$weight)) NULL else
    if (is.null(a$order)) s$weight else s$weight[as.integer(get_order(a$order))]

  if (is.null(options$plot) || options$plot)
    plot(a, options = options)

  invisible(a)
}


## These arguments of dissplot() were moved to options. They are still accepted
## in ... (and added to the options) with a warning.
.deprecated_dissplot_args <- function(nms, fun = "dissplot",
  moved = c("lower_tri", "upper_tri", "diag", "cluster_labels", "cluster_lines",
    "reverse_columns", "use_sample_weights")) {
  old <- intersect(nms, moved)
  if (length(old))
    warning("The argument", if (length(old) > 1L) "s", " ",
      paste0("'", old, "'", collapse = ", "), " of ", fun, "() ",
      if (length(old) > 1L) "were" else "was",
      " moved to 'options'. Use options = list(",
      paste0(old, " = ...", collapse = ", "), ").", call. = FALSE)
  invisible(NULL)
}

## 'labels' was renamed to 'cluster'. It is still accepted via ... with a
## deprecation warning. Returns the cluster vector and the remaining ... list.
.deprecated_labels <- function(cluster, dots, fun) {
  if (!is.null(dots[["labels"]]) || "labels" %in% names(dots)) {
    warning("The argument 'labels' of ", fun, "() is deprecated. Use 'cluster' instead.",
      call. = FALSE)
    if (is.null(cluster))
      cluster <- dots[["labels"]]
    dots[["labels"]] <- NULL
  }
  list(cluster = cluster, dots = dots)
}

## 'method' was renamed to 'order'. It is still accepted via ... with a
## deprecation message. Returns the order argument and the remaining ... list.
.deprecated_method <- function(order, order_missing, dots, fun) {
  if ("method" %in% names(dots)) {
    warning("The argument 'method' of ", fun, "() is deprecated. Use 'order' instead.",
      call. = FALSE)
    if (order_missing)
      order <- dots[["method"]]
    dots[["method"]] <- NULL
  }
  list(order = order, dots = dots)
}

## message() that is silenced by options(seriation.quiet = TRUE) (used by the
## tests)
.message <- function(...) {
  if (!isTRUE(getOption("seriation.quiet")))
    message(...)
}

## Interprets the argument order of dissplot() and ggdissplot(). It is either
## a list with the components inter_cluster, intra_cluster and aggregation (or a
## single seriation method, NA, TRUE or FALSE) that describes how the order is
## created, or an order that is used as it is (a ser_permutation, a
## ser_permutation_vector, an integer vector, the result of a plot function
## or a function that creates the order from a dist object).
## Returns the method specification (method), if the order is given (given),
## the order (order) and the sample to use (sample).
.dissplot_order_arg <- function(order, x, sample = NULL) {
  default <- eval(formals(dissplot)$order)
  n <- if (inherits(x, "dist")) attr(x, "Size") else nrow(x)
  res <- list(method = order, given = FALSE, order = NULL, sample = sample)

  if (is.null(order))
    stop("'order' cannot be NULL.", call. = FALSE)

  if (is.logical(order) && length(order) == 1L) {
    if (is.na(order))
      return(res)
    res$method <- if (order) default else NA
    return(res)
  }

  is_spec <- is.character(order) ||
    (is.list(order) && !inherits(order, "ser_permutation") &&
        is.null(order[["order"]]))
  if (is_spec)
    return(res)

  res$given <- TRUE
  res$order <- order
  res$method <- "given"
  # the sample of an existing order is used (as in order_plot()); a function
  # creates the order for the sample
  if (!is.function(order)) {
    res$sample <- .order_sample_arg(order, sample, n)
  }
  res
}

## the order as an integer vector with attributes method and ser for the
## (sampled) dist object x (NULL if the order is not given)
.dissplot_given_order <- function(p, x) {
  if (!p$given)
    return(NULL)
  .find_order_vector(p$order, x, attr(x, "Size"))
}

## Cluster labels can be the result of a clustering function: a list with an
## element cluster (e.g., kmeans) or clustering (e.g., pam).
.unpack_labels <- function(labels) {
  if (is.list(labels) && !is.data.frame(labels)) {
    if (!is.null(labels[["cluster"]]))
      labels <- labels[["cluster"]]
    else if (!is.null(labels[["clustering"]]))
      labels <- labels[["clustering"]]
  }
  labels
}

## Prepare the input for dissplot() and ggdissplot().
## x can be a dist object or a data matrix/data.frame (objects are rows).
## Matrices are always treated as data. Large inputs are sampled
## and, for data, the distances are calculated from the sampled objects only.
## Returns a list with the dist object x and the (sampled) labels.
.dissplot_input <- function(x,
  cluster = NULL,
  sample = NULL,
  dist_measure = "euclidean",
  outliers = "sample",
  remove_small_clusters = NULL) {
  labels <- .unpack_labels(cluster)
  given <- .check_given_dist(x, dist_measure)

  if (outliers != "sample" || !is.null(remove_small_clusters)) {
    if (is.null(labels))
      stop("'outliers' and 'remove_small_clusters' need a clustering in 'cluster'.",
        call. = FALSE)
    is_dist <- inherits(x, "dist")
    n <- if (is_dist) attr(x, "Size") else nrow(x)
    keep <- .cluster_keep(labels, n, outliers == "remove", remove_small_clusters)
    if (length(keep) < 2L)
      stop("Fewer than 2 objects are left after removing outliers and small clusters.",
        call. = FALSE)
    if (length(keep) < n) {
      .message("Removed ", n - length(keep), " of ", n,
        " objects (outliers or members of small clusters).")
      x <- if (is_dist) .rearrange_dist(x, keep) else x[keep, , drop = FALSE]
      if (given) dist_measure <- .rearrange_dist(dist_measure, keep)
      labels <- labels[keep]
      # a take vector refers to the objects in x before removal
      if (is.numeric(sample) && length(sample) > 1L) {
        sample <- match(sample, keep)
        sample <- sample[!is.na(sample)]
      }
      # clusters need to be numbered consecutively
      u <- sort(unique(labels))
      if (!identical(as.integer(u), seq_along(u)))
        labels <- match(labels, u)
    }
  }

  if (inherits(x, "dist"))
    return(.sample_dist(x, labels, sample, outliers))

  if (is.data.frame(x) || is.matrix(x)) {
    # x contains data
    s <- .sample_data(x, labels, sample, outliers)
    # a given dist object is subsetted to the sample (sampling happens first)
    d <- if (!given) .dist_data(s$x, dist_measure) else
      if (is.null(s$take)) dist_measure else .rearrange_dist(dist_measure, s$take)
    return(list(x = d, labels = s$labels, take = s$take, weight = s$weight,
      n = s$n, sample_method = s$sample_method))
  }

  stop("Argument 'x' needs to be a dist object, a data.frame or a matrix.")
}

## Name of the distance measure for plot subtitles and return values: the
## method attribute of a dist object, the name of dist_measure for data, the
## method attribute of the dist object d created by a function in dist_measure
## (if it is available), "custom" for a function without a method and "given" for
## a dist object with unknown method.
.dist_label <- function(x, dist_measure = "euclidean", d = NULL) {
  method <- function(d) {
    m <- attr(d, "method")
    if (is.character(m) && length(m) == 1L) m else NULL
  }

  if (inherits(x, "dist"))
    return(if (!is.null(m <- method(x))) m else "given")
  if (is.character(dist_measure) && length(dist_measure) == 1L)
    return(dist_measure)
  if (!is.null(d) && !is.null(m <- method(d)))
    return(m)
  "custom"
}

## distance measure for subtitles: first letter capitalized (e.g., "Euclidean distance")
.dist_label_sub <- function(label) {
  label <- as.character(label)
  label <- paste0(toupper(substr(label, 1L, 1L)), substr(label, 2L, nchar(label)))
  # labels like "correlation distance" already name the distance
  if (grepl("distance$", label)) label else paste(label, "distance")
}

## TRUE if dist_measure is a dist object calculated for all rows of the data x
## (the sample is then taken from the data and the dist object is subsetted)
.check_given_dist <- function(x, dist_measure) {
  if (!inherits(dist_measure, "dist") || inherits(x, "dist"))
    return(FALSE)
  n <- if (is.data.frame(x) || is.matrix(x)) nrow(x) else NA
  if (!identical(as.integer(attr(dist_measure, "Size")), as.integer(n)))
    stop("A dist object in 'dist_measure' needs to contain all rows of the data 'x'.",
      call. = FALSE)
  TRUE
}

## TRUE if the distances between the objects in the data x are not needed
## because the order is given (and not created by seriation). A dist object
## given in dist_measure is used as it is.
.dist_not_needed <- function(x, order, dist_measure)
  (is.data.frame(x) || is.matrix(x)) && !.order_needs_seriation(order) &&
    !inherits(dist_measure, "dist")

## Name of the distance measure for data without calculating all distances. The
## measure is checked and its name is found using the first rows of the data.
.dist_label_data <- function(x, dist_measure = "euclidean") {
  d <- .dist_data(x[seq_len(min(2L, nrow(x))), , drop = FALSE], dist_measure)
  .dist_label(x, dist_measure, d)
}

## calculate a dist object from a data matrix or data.frame
.dist_data <- function(x, dist_measure = "euclidean") {
  if (is.function(dist_measure)) {
    d <- dist_measure(x)
    if (is.matrix(d) && isTRUE(isSymmetric(unname(d))))
      d <- as.dist(d)
    if (!inherits(d, "dist") || attr(d, "Size") != nrow(x))
      stop("The function in 'dist_measure' needs to return a dist object ",
        "for the rows of the data.")
    return(d)
  }

  if (!is.character(dist_measure) || length(dist_measure) != 1L)
    stop("'dist_measure' needs to be the name of a distance measure or a function.")

  dist_measure <- match.arg(dist_measure,
    c("euclidean", "maximum", "manhattan", "canberra", "binary", "minkowski"))

  x <- as.matrix(x)
  if (!is.numeric(x))
    stop("The data needs to be numeric. Use a function in 'dist_measure' ",
      "(e.g., cluster::daisy) for other data types.")

  dist(x, method = dist_measure)
}

## Check the sample size. Returns NULL if no sampling is needed or the
## (sorted) indices of the sample (with the attributes sample_method and
## weight). sample can be NULL (no sampling), the size of a random sample,
## a take vector (indices of the objects to use) or a function that is called
## with x (and cluster and outliers if the function has these arguments).
.sample_take <- function(n, sample, x = NULL, cluster = NULL,
  outliers = "sample") {
  if (is.function(sample) || (is.numeric(sample) && length(sample) > 1L)) {
    take <- if (!is.function(sample)) sample else {
      fa <- names(formals(sample))
      a <- list(x)
      if ("cluster" %in% fa) a$cluster <- cluster
      if ("outliers" %in% fa) a$outliers <- outliers
      do.call(sample, a)
    }
    method <- attr(take, "sample_method")
    weight <- attr(take, "weight")
    take <- .check_take(take, n, weight, method)
    if (is.null(take))
      return(NULL)
    .message("Using a ", .sample_method_label(method), " sample of ",
      length(take), " of ", n,
      " objects. Use 'sample = NULL' to plot all objects.")
    return(take)
  }

  if (is.null(sample) || anyNA(sample))
    return(NULL)

  if (length(sample) != 1L || !is.numeric(sample) || sample < 2)
    stop("'sample' needs to be NULL or a single number >= 2.")

  sample <- as.integer(sample)
  if (n <= sample)
    return(NULL)

  .message("Using a random sample of ", sample, " of ", n,
    " objects. Use 'sample = NULL' to plot all objects.")

  sample_random(x, sample, cluster = cluster, outliers = outliers)
}

## weights of the sampled objects for plotting: NULL if all objects have the
## same weight
.plot_weight <- function(take) {
  w <- attr(take, "weight")
  if (is.null(w) || length(w) != length(take) ||
      diff(range(w)) <= 1e-8 * max(w))
    return(NULL)
  w
}

## Check a take vector (indices of the sampled objects). Returns the sorted
## indices or NULL if all objects are used.
.check_take <- function(take, n, weight = NULL, method = NULL) {
  if (!is.numeric(take) || length(take) < 2L || anyNA(take) ||
      any(take != round(take)) || any(take < 1L) || any(take > n) ||
      anyDuplicated(take) > 0L)
    stop("'sample' needs to give at least 2 different object indices between 1 and ",
      n, ".", call. = FALSE)
  o <- order(take)
  take <- as.integer(take[o])
  if (length(take) == n)
    return(NULL)
  if (!is.null(weight) && length(weight) == length(take))
    attr(take, "weight") <- as.numeric(weight[o])
  attr(take, "sample_method") <- method
  take
}

## Subset the cluster labels. Clusters that are not in the sample are removed
## (with a warning) and the remaining clusters are numbered consecutively.
.sample_labels <- function(labels, take) {
  if (is.null(labels))
    return(NULL)

  labels_all <- labels
  labels <- labels[take]

  # clusters that are not in the sample
  u <- sort(unique(labels))
  missing <- setdiff(unique(labels_all), u)

  # clusters need to be numbered consecutively
  renumber <- !identical(as.integer(u), seq_along(u))
  if (renumber)
    labels <- match(labels, u)

  if (length(missing) > 0)
    warning(
      "The sample does not contain objects from all clusters (missing: ",
      paste(sort(missing), collapse = ", "), ").",
      if (renumber) " The remaining clusters were renumbered consecutively.",
      call. = FALSE
    )

  labels
}

## Row numbers of the used objects: the sampled rows or all rows (take = NULL).
.sample_index <- function(take, n)
  if (is.null(take)) seq_len(n) else as.integer(take)

## Draw a random sample of objects from a dist object and the cluster labels.
## Returns a list with the (sampled) dist object x, the labels and the
## sampled objects (take, NULL if no sampling was used).
.sample_dist <- function(x, labels = NULL, sample = NULL,
  outliers = "sample") {
  n <- attr(x, "Size")

  if (!is.null(labels) && length(labels) != n)
    stop("Number of labels in 'cluster' does not match dimensions of 'x'.")

  take <- .sample_take(n, sample, x, cluster = labels, outliers = outliers)
  if (is.null(take))
    return(list(x = x, labels = labels, take = NULL, n = n))

  weight <- .plot_weight(take)
  method <- attr(take, "sample_method")
  attributes(take) <- NULL
  list(x = .rearrange_dist(x, take), labels = .sample_labels(labels, take),
    take = take, weight = weight, n = n, sample_method = method)
}

## Draw a random sample of objects (rows) from a data matrix or data.frame.
.sample_data <- function(x, labels = NULL, sample = NULL,
  outliers = "sample") {
  n <- nrow(x)

  if (!is.null(labels) && length(labels) != n)
    stop("Number of labels in 'cluster' does not match the number of rows of 'x'.")

  take <- .sample_take(n, sample, x, cluster = labels, outliers = outliers)
  if (is.null(take))
    return(list(x = x, labels = labels, take = NULL, n = n))

  weight <- .plot_weight(take)
  method <- attr(take, "sample_method")
  attributes(take) <- NULL
  list(x = x[take, , drop = FALSE], labels = .sample_labels(labels, take),
    take = take, weight = weight, n = n, sample_method = method)
}


## work horse
.arrange_dissimilarity_matrix <-
  function(x,
    labels = NULL,
    method = NULL,
    control = NULL,
    given_order = NULL) {
    ## x is already of class dist
    dim <- attr(x, "Size")
    diss_measure <- attr(x, "method")

    ## check labels
    if (!is.null(labels) && length(labels) != dim)
      stop("Number of labels in 'cluster' does not match dimensions of 'x'.")

    m <- method

    ## set everything to NULL first
    order                   <- NULL
    k                       <- NULL             # number of clusters
    sil                     <- NULL
    avgSil                  <- NULL
    labels_unique           <- NULL
    cluster_dissimilarities <- NULL
    ## method$a means method$ aggregation (default is avg)
    aggregation	<- "avg"
    if (is.list(method) &&
        !is.null(method$a))
      aggregation <- method$a

    if (!is.list(method))
      method <-
      list(inter_cluster = m, intra_cluster = m)
    m <-
      pmatch(names(method),
        c("inter_cluster", "intra_cluster", "aggregation"))
    if (any(is.na(m)))
      stop("Unknown method component. Use 'inter_cluster', 'intra_cluster' and 'aggregation'.")
    names(method) <-
      c("inter_cluster", "intra_cluster", "aggregation")[m]

    if (!is.list(control[[1]])) {
      control <- list(inter_cluster = control, intra_cluster = control)
    }

    ser_order <- NULL
    if (!is.null(given_order)) {
      ## use the given order as it is
      order <- as.integer(given_order)
      if (!identical(sort(order), seq_len(dim)))
        stop("'order' needs to be a permutation of all objects in 'x'.")
      ser_order <- attr(given_order, "ser")
      m_given <- attr(given_order, "method")
      method$inter_cluster <- method$intra_cluster <-
        if (is.null(m_given)) "given" else m_given

      if (!is.null(labels)) {
        if (anyDuplicated(rle(labels[order])$values))
          stop("With 'cluster', 'order' needs to keep the objects of each cluster together.")
        k <- length(unique(labels))
        cluster_order <- unique(labels[order])
        cluster_dissimilarities <- .cluster_dissimilarity(x, labels,
          aggregation)
        aggregation <- attr(cluster_dissimilarities, "method")
        sil <- cluster::silhouette(labels, x)
        cluster_dissimilarities <-
          cluster_dissimilarities[cluster_order, cluster_order]
      }
    } else if (!is.null(method$inter_cluster)
      && is.na(method$inter_cluster)) {
      ## no seriation
      if (!is.null(labels)) {
        ## do coarse seriation
        order <- order(labels)
        k <- length(unique(labels))
        ## calculate cluster_dissimilarities for later
        cluster_dissimilarities <- .cluster_dissimilarity(x, labels,
          aggregation)
        aggregation <- attr(cluster_dissimilarities, "method")
        ## calculate silhouette values for later use
        sil <- cluster::silhouette(labels, x)

      }
      ## else keep the matrix as is -- do not reorder

    } else if (is.null(labels)) {
      ## reorder whole matrix if no labels are given
      order <- seriate(x,
        method = method$intra_cluster,
        control = control$intra_cluster)[[1]]
      # keep the seriation (it may contain a dendrogram) for the result
      ser_order <- order

      method$intra_cluster <- if (!is.null(attr(order, "method")))
        attr(order, "method")
      else
        method$intra_cluster

      order <- get_order(order)

    } else{
      ## reorder clusters for given labels
      ## get number of clusters k
      k <- length(unique(labels))

      ## reorder with average pairwise dissimilarites between clusters
      cluster_dissimilarities <- .cluster_dissimilarity(x, labels,
        aggregation)
      aggregation <- attr(cluster_dissimilarities, "method")

      if (k > 2) {
        cluster_order <- seriate(
          as.dist(cluster_dissimilarities),
          method = method$inter_cluster,
          control = control$inter_cluster
        )[[1]]

        method$inter_cluster <-
          if (!is.null(attr(cluster_order, "method")))
            attr(cluster_order, "method")
        else
          method$inter_cluster

        cluster_order <- get_order(cluster_order)
      } else{
        cluster_order <- 1:k
      }

      ## calculate silhouette values for later use
      sil <- cluster::silhouette(labels, x)

      ## determine order for matrix from cluster order
      order <- c()

      if (!is.null(method$intra_cluster) &&
          is.na(method$intra_cluster)) {
        ## no intra cluster ordering
        for (i in 1:k) {
          order <- c(order, which(labels == cluster_order[i]))
        }
        ##method$intra_cluster <- NA

      } else{
        ## intra cluster order

        for (i in 1:k) {
          take <- which(labels == cluster_order[i])

          ## only reorder for >1 elements
          if (length(take) > 1) {
            if (is.character(method$intra_cluster) &&
                match(
                  tolower(method$intra_cluster),
                  c("sil", "silhouette", "silhouette width"),
                  nomatch = 0
                ) > 0) {
              intra_order <-  order(sil[take, "sil_width"],
                decreasing = TRUE)

              method$intra_cluster <- "silhouette width"
            } else{
              ## we use .rearrange_dist instead of permute
              ## since we take only a subset!
              block <- .rearrange_dist(x, take)

              intra_order <-
                seriate(block,
                  method = method$intra_cluster,
                  control = control$intra_cluster)[[1]]

              method$intra_cluster <-
                if (!is.null(attr(intra_order, "method")))
                  attr(intra_order, "method")
              else
                method$intra_cluster

              intra_order <- get_order(intra_order)
            }

            order <- c(order, take[intra_order])

          } else{
            order <- c(order, take)
          }

        }
      }


      ## reorder cluster_dissimilarities for later
      cluster_dissimilarities  <-
        cluster_dissimilarities[cluster_order, cluster_order]

    }

    ## reorder matrix
    if (!is.null(order)) {
      x_reordered <- permute(x, order)
      labels <- labels[order]
    }
    else
      x_reordered <- x

    ## prepare for return value
    cluster_description <- NULL

    if (!is.null(labels)) {
      labels_unique   <-  unique(labels)

      ## reorder silhouettes
      sil <- sil[order,]

      ## calculate avg silhouettes
      avgSil <- sapply(labels_unique, function(x)
        mean(sil[sil[, "cluster"] == x, "sil_width"]))

      ## generate description
      cluster_description = data.frame(
        position        = c(1:k),
        label           = labels_unique,
        size            = tabulate(labels)[labels_unique],
        ## FIXME: this is not the average anymore!
        aggregated_dissimilarity =
          diag(cluster_dissimilarities)[labels_unique],
        avg_silhouette_width = avgSil
      )
    }

    ## clean order from names, etc. and return it as a ser_permutation_vector
    ## with the labels of the objects as names
    ## (the same type as the result of seriate(); a dendrogram is only available
    ## if the whole matrix was reordered by a single seriation method)
    attributes(order) <- NULL
    if (!is.null(order))
      order <- .order_result(ser_order, order, attr(x, "Labels"),
        method = if (is.null(labels)) as.character(method$intra_cluster)[1L]
        else "dissplot")

    structure(
      list(
        x_reordered        = x_reordered,
        labels             = labels,
        seriation_methods  = method,
        aggregation_method = aggregation,
        k                  = k,
        cluster_dissimilarities =  cluster_dissimilarities,
        sil                = sil,
        order              = order,
        cluster_order      = labels_unique,
        diss_measure       = diss_measure,
        description        =  cluster_description
      ),
      class = "reordered_cluster_dissimilarity_matrix"
    )
  }


## Default subtitle of dissplot(): the distance measure and the seriation methods
## (separated by a middle dot).
.dissplot_sub <- function(a) {
  name <- function(m) {
    m <- tryCatch(as.character(m), error = function(e) character())
    if (length(m) < 1L || is.na(m[1L]) || !nzchar(m[1L])) NULL else m[1L]
  }

  dist_measure <- if (!is.null(a$dist_measure)) a$dist_measure else a$diss_measure
  parts <- if (!is.null(dist_measure) && !is.na(dist_measure))
    .dist_label_sub(dist_measure)
  else
    NULL

  # one entry: the method for the order of the clusters (only if there are more
  # than two) and the method within the clusters (or for all objects)
  m <- a$seriation_methods
  inter <- if (!is.null(a$labels) && !is.null(a$k) && a$k > 2L)
    name(m$inter_cluster) else NULL
  methods <- c(inter, name(m$intra_cluster))
  if (length(methods))
    parts <- c(parts, paste(paste(methods, collapse = "/"), "order"))

  paste(parts, collapse = " \u00b7 ")
}

## create panels with avg. dissimilarity
## a is an arrangement
.average_tri <- function(a,
  lower_tri = "average",
  upper_tri = TRUE,
  diag = TRUE) {
  if (!inherits(a, "reordered_cluster_dissimilarity_matrix"))
    stop("a needs to be a reordered_cluster_dissimilarity_matrix")

  upper_avg <- !is.na(pmatch(tolower(upper_tri), "average"))
  lower_avg <- !is.na(pmatch(tolower(lower_tri), "average"))

  k <- a$k
  labels <- a$labels
  labels_unique <- a$cluster_order
  cluster_dissimilarities <- a$cluster_dissimilarities
  m <- as.matrix(a$x_reordered)

  ## blank out if FALSE or NA
  if (is.na(upper_tri) || (is.logical(upper_tri) && !upper_tri)) {
    m[upper.tri(m)] <- NA
    upper_tri <- FALSE
  }
  if (is.na(lower_tri) || (is.logical(lower_tri) && !lower_tri)) {
    m[lower.tri(m)] <- NA
    lower_tri <- FALSE
  }

  ## do off-diagonal averages by cluster
  if (!is.null(cluster_dissimilarities) &&
      !is.null(labels) && (upper_avg || lower_avg)) {
    for (i in seq(2, k)) {
      for (j in seq(i - 1)) {
        ## check empty clusters
        if (is.na(labels_unique[i]))
          next
        if (is.na(labels_unique[j]))
          next

        ## lower panels
        if (lower_avg) {
          m[labels == labels_unique[i], labels == labels_unique[j]] <-
            cluster_dissimilarities[i, j]
        }

        ## upper panels
        if (upper_avg) {
          m[labels == labels_unique[j], labels == labels_unique[i]] <-
            cluster_dissimilarities[i, j]
        }
      }
    }


    ## do diagonal
    for (i in seq(1, k)) {
      block <- m[labels == labels_unique[i],
        labels == labels_unique[i]]

      if (upper_avg) {
        block[upper.tri(block, diag = TRUE)] <-
          cluster_dissimilarities[i, i]

        m[labels == labels_unique[i],
          labels == labels_unique[i]] <- block
      }

      if (lower_avg) {
        block[lower.tri(block, diag = TRUE)] <-
          cluster_dissimilarities[i, i]

        m[labels == labels_unique[i],
          labels == labels_unique[i]] <- block
      }
    }
  }

  if (!diag)
    diag(m) <- NA

  m
}


## plot for reordered_cluster_dissimilarity_matrix
#' @rdname dissplot
#' @export
plot.reordered_cluster_dissimilarity_matrix <-
  function(x,
    options = NULL,
    ...) {
    ## add ... to options
    options <- c(options, list(...))

    k       <- x$k
    dim     <- attr(x$x_reordered, "Size")
    labels  <- x$labels
    labels_unique <- x$cluster_order

    ## default plot options
    options <- .get_parameters(
      options,
      list(
        lower_tri      = TRUE,
        upper_tri      = "average",
        diag           = TRUE,
        cluster_labels = TRUE,
        cluster_lines  = TRUE,
        reverse_columns	= FALSE,
        silhouettes    = FALSE,
        use_sample_weights    = 500,
        col            = NULL,
        threshold      = NULL,
        zlim           = NULL,
        key            = TRUE,
        main           = "Dissimilarity Plot",
        sub            = NULL,
        axes           = "auto",
        gp_lines       = NULL,
        gp_labels      = NULL,
        ## grid options that are not used anymore
        gp             = NULL,
        newpage        = NULL,
        pop            = NULL
      )
    )

    m  <- .average_tri(x,
      lower_tri = options$lower_tri,
      upper_tri = options$upper_tri,
      diag = options$diag)

    if (isTRUE(options$silhouettes))
      warning("The silhouette panel was removed from dissplot(). ",
        "The option 'silhouettes' is ignored.", call. = FALSE)
    if (!is.null(options$gp) || !is.null(options$newpage) || !is.null(options$pop))
      warning("The options 'gp', 'newpage' and 'pop' are not used anymore. ",
        "dissplot() uses base graphics now (see par(mfrow) and layout()).",
        call. = FALSE)

    if (is.null(options$col))
      options$col <- rev(.sequential_pal())
    else
      options$col <- rev(options$col)

    i <- pmatch(options$axes, c("auto", "x", "y", "both", "none"))
    if (is.na(i))
      stop("Illegal vaule for axes. Use: 'auto', 'x', 'y', 'both' or 'none'!")
    options$axes <- c("auto", "x", "y", "both", "none")[i]

    ## subtitle: distance measure and seriation methods
    if (is.null(options$sub))
      options$sub <- .dissplot_sub(x)
    has_sub <- any(nzchar(options$sub))

    if (options$reverse_columns)
      m <- m[, ncol(m):1]

    ## weights of the objects (cell size is proportional to the weight)
    wt <- if (.use_sample_weights(options$use_sample_weights, x$weight, nrow(m))) x$weight else NULL
    if (!is.null(wt) && length(wt) != nrow(m))
      wt <- NULL
    wt_x <- if (options$reverse_columns) rev(wt) else wt

    ## labels need space: only for few objects by default
    if (options$axes == "auto" && nrow(m) > 25)
      options$axes <- "none"

    if (is.null(options$zlim))
      options$zlim <- range(m, na.rm = TRUE)
    ## values above the threshold are not displayed (zlim and the color key
    ## still cover the whole range, but the part above the threshold is white)
    if (!is.null(options$threshold))
      m[m > options$threshold] <- NA

    ## number of objects (or total weight) of a cluster
    csize <- function(l)
      if (is.null(wt)) tabulate(labels)[l] else
        vapply(l, function(i) sum(wt[labels == i]), numeric(1))

    ## add cluster labels and borders to the active plot
    add <- function(g) {
      if (is.null(labels))
        return(invisible(NULL))

      labels_unique_y		<- labels_unique
      cluster_width_y		<- csize(labels_unique)
      cluster_cuts_y		<- cumsum(cluster_width_y)
      cluster_center_y	<- cluster_cuts_y - cluster_width_y / 2

      if (options$reverse_columns) {
        labels_unique_x	<- rev(labels_unique)
        cluster_width_x <- csize(labels_unique_x)
        cluster_cuts_x  <- cumsum(cluster_width_x)
        cluster_center_x <- cluster_cuts_x - cluster_width_x / 2
      } else{
        labels_unique_x <- labels_unique_y
        cluster_cuts_x <- cluster_cuts_y
        cluster_center_x <- cluster_center_y
      }

      ## positions along the axes (the weighted image starts at 0). Rows are
      ## plotted from the top, so the y coordinate is flipped.
      off <- if (g$weighted) 0 else .5
      ypos <- function(p) g$yl[1] + g$yl[2] - p

      if (options$cluster_labels) {
        lab_args <- .gpar_args(options$gp_labels)
        ## above the plot
        do.call(graphics::text, c(list(
          x = cluster_center_x + off,
          y = g$yl[2] + .7 * g$lh * g$uy,
          labels = labels_unique_x), lab_args))
        ## left of the plot (outside of the row labels)
        do.call(graphics::text, c(list(
          x = g$xl[1] - (g$mar_labels[["left"]] - .7) * g$lh * g$ux,
          y = ypos(cluster_center_y + off),
          labels = labels_unique_y), lab_args))
      }

      if (options$cluster_lines && k > 1) {
        line_args <- .gpar_args(options$gp_lines)
        for (i in 1:(k - 1)) {
          do.call(graphics::segments, c(list(
            x0 = g$xl[1], x1 = g$xl[2],
            y0 = ypos(cluster_cuts_y[i] + off),
            y1 = ypos(cluster_cuts_y[i] + off)), line_args))
          do.call(graphics::segments, c(list(
            x0 = cluster_cuts_x[i] + off, x1 = cluster_cuts_x[i] + off,
            y0 = g$yl[1], y1 = g$yl[2]), line_args))
        }
      }
    }

    ## extra margins for the cluster labels
    extra <- if (!is.null(labels) && options$cluster_labels) c(0, .8, .8, 0) else
      c(0, 0, 0, 0)

    .pimage_impl(
      m,
      order = NULL,
      col = options$col,
      main = options$main,
      sub = if (has_sub) options$sub else NULL,
      zlim = options$zlim,
      key = options$key,
      row_labels = options$axes != "none",
      col_labels = options$axes %in% c("x", "both"),
      asp = 1,
      weight = if (is.null(wt)) NULL else list(wt, wt_x),
      .key_threshold = options$threshold,
      .add = add,
      .mar_extra = extra
    )

    invisible(x)
  }

## translate (some) grid graphical parameters (gpar) to base graphics arguments
.gpar_args <- function(gp) {
  if (is.null(gp))
    return(list())
  out <- list()
  for (n in c("col", "lwd", "lty", "cex"))
    if (!is.null(gp[[n]]))
      out[[n]] <- gp[[n]]
  if (!is.null(gp[["fontsize"]]))
    out$cex <- gp[["fontsize"]] / 12 * (if (is.null(out$cex)) 1 else out$cex)
  out
}


## print for reordered_cluster_dissimilarity_matrix
#' @rdname dissplot
#' @export
print.reordered_cluster_dissimilarity_matrix <-
  function(x, ...)
  {
    n_used <- attr(x$x_reordered, "Size")
    n <- attr(x, "n")
    k <- x$k
    sm <- x$seriation_methods
    nm <- function(m) paste(unique(as.character(m)), collapse = ", ")

    cat("dissplot(): Reordered dissimilarity matrix\n")
    cat("  objects in the matrix: ", n_used, "\n", sep = "")
    cat("  distance measure:      ", x$dist_measure, "\n", sep = "")
    if (is.null(k)) {
      cat("  seriation method:      ", nm(sm$intra_cluster), "\n", sep = "")
    } else {
      cat("  clusters:              ", k, "\n", sep = "")
      cat("  cluster order method:  ", nm(sm$inter_cluster), "\n", sep = "")
      cat("  within clusters:       ", nm(sm$intra_cluster), "\n", sep = "")
      cat("  cluster aggregation:   ", x$aggregation_method, "\n", sep = "")
    }

    if (!is.null(n) && n > n_used) {
      cat("  sample:                ", n_used, " of ", n, " objects (",
        .sample_method_label(attr(x, "sample_method")), " sample)\n", sep = "")
      w <- x$weight
      if (!is.null(w))
        cat("  weights:               ", format(min(w), digits = 3), " to ",
          format(max(w), digits = 3), " (represented objects per sampled object, total ",
          format(sum(w), digits = 4), ")\n", sep = "")
      else
        cat("  weights:               none\n")
    } else
      cat("  sample:                none (all objects are used)\n")

    cat("  elements:              ", paste(names(x), collapse = ", "), "\n", sep = "")

    if (!is.null(k)) {
      cat("\ncluster description\n")
      print(x$description)
    }

    invisible(x)
  }

## inter and intra cluster dissimilarity matrix from
## a dissimilarity matrix plus labels
.cluster_dissimilarity <-
  function(x,
    labels,
    method = c("avg", "min", "max",
      "Hausdorff")) {
    method <- match.arg(method)

    linkage <- if (method == "avg")
      mean
    else if (method == "min")
      min
    else if (method == "max")
      max
    else if (method == "Hausdorff")
      .hausdorff
    else
      stop("Unknown method.")

    if (!is.matrix(x))
      x <- as.matrix(x)


    ## kill self-dissimilarities (which are always 0)
    diag(x) <- NA

    k           <- length(unique(labels))
    diss_matrix <- matrix(nrow = k, ncol = k)

    ## calculate avg. dissimilarity between clusters
    for (i in 1:k) {
      slice <- x[labels == i, , drop = FALSE]
      for (j in 1:i) {
        block <- slice[, labels == j, drop = FALSE]

        val <- linkage(block, na.rm = TRUE)

        ## fix for clusters of size 1
        if (is.nan(val))
          val <- 0

        diss_matrix[i, j] <- val
        diss_matrix[j, i] <- val
      }
    }

    attr(diss_matrix, "method") <- method
    diss_matrix
  }

## implement Hausdorff distance between two sets from a dissimilarity matrix
##d_H = max{sup_x\inX inf_y\inY d(x,y), sup_y\inY inf_x\inX d(x,y)}
.hausdorff <- function(block, na.rm = TRUE)
  max(apply(block, MARGIN = 1, min, na.rm = na.rm),
    apply(block, MARGIN = 2, min, na.rm = na.rm))

## Should the weights of the sampled objects be used for an image with n
## objects? use_sample_weights is TRUE, FALSE, or the maximal number of objects for
## which weights are used. Weighted images need rectangles for every cell and
## are slow for many objects, so above the number the fast unweighted image is
## used and a message is shown.
.use_sample_weights <- function(use_sample_weights, weight, n) {
  if (length(use_sample_weights) != 1L || is.na(use_sample_weights) ||
      !(is.logical(use_sample_weights) || is.numeric(use_sample_weights)))
    stop("'use_sample_weights' needs to be TRUE, FALSE or a single number.")
  if (is.null(weight))
    return(FALSE)
  if (is.logical(use_sample_weights))
    return(use_sample_weights)
  if (n > use_sample_weights) {
    .message("Sample weights are not used to speed up plotting. ",
      "Use 'use_sample_weights = TRUE' to use proportional cell sizes.")
    return(FALSE)
  }
  TRUE
}
