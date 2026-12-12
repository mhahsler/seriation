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
#' Visualizes a dissimilarity matrix using seriation and matrix shading using
#' the method developed by Hahsler and Hornik (2011). Entries with lower
#' dissimilarities (higher similarity) are plotted darker. Dissimilarity plots
#' can be used to uncover hidden structure in the data and visually judge
#' clustering tendency of data as well as cluster quality.
#'
#' `dissplot()` can be used to visually judge the data's clustering tendency
#' and the quality of a clustering. 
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
#' The vignette [Visual Patterns in Dissimilarity Plots](https://michael.hahsler.net/seriation/articles/visual_patterns.html)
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
#' If clusters are provided as a cluster vector as `labels`, then 
#' Objects belonging to the same cluster are displayed in consecutive order.
#' The placement of clusters and the within cluster order is obtained by a
#' seriation algorithm which tries to place large similarities/small
#' dissimilarities close to the diagonal. Compact clusters are visible as dark
#' squares (low dissimilarity) on the diagonal of the plot. The plot can 
#' also be used to visualize cluster quality (see Ling 1973).
#' 
#' The default method for intra-cluster seriation is `"GW_single"`, a fast
#' method based on single-link hierarchical clustering with a fast leaf-reordering
#' heuristic. For intra-cluster reordering, the special method 
#' `"silhouette_width"` is available to order objects in clusters 
#' by their silhouette width.
#' 
#' Clusters are by default reordered using `"QAP_LS"`, a heuristic that optimizes
#' the linear seriation problem criterion and moves similar clusters closer 
#' together.
#' 
#' A Silhouette plot (Rousseeuw 1987) can be added by using the option 
#' `options = list(silhouette = TRUE)`. This visualization is similar to
#' CLUSION (see Strehl and Ghosh 2002) but allows for using arbitrary
#' seriation algorithms.
#'
#' See [seriate()] for other available seriation methods for distance matrices.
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
#' (together with the corresponding cluster `labels`) and
#' seriated and plotted. For a data set, the sample is drawn before the
#' distances are calculated, so the full distance matrix is never created. The sample is
#' not stratified by cluster, so small clusters may be underrepresented or
#' missing in the plot. Clusters that lose all their objects are removed and the
#' remaining clusters are renumbered consecutively if needed and a warning is issued.
#' A message reports when a sample is used.
#' 
#' Use [set.seed()] to make the plot reproducible or set `sample = NULL`
#' to always plot all objects (this can be very slow and memory intensive
#' for large data sets).
#' 
#' ## More plotting options
#' 
#' The standard `dissplot()` calls [pimage()] which uses the \pkg{grid} drawing 
#' system. It should not be mixed
#' with base R primitive plotting functions.
#'
#' A `ggplot` version is available as `ggdissplot()`.
#'
#' A 1D view of the seriation order is available with [profile_plot()], and
#' [order_plot()] shows the order as a path through a 2D projection of the data.
#'
#' @family plots
#'
#' @param x an object of class [dist] or a data set (a data matrix or a
#' data.frame with objects as rows). For a data set, the distances between
#' objects are calculated internally using `dist_measure` (after sampling, see
#' `sample`). Note that only objects of class [dist] are interpreted as
#' distances.
#' @param labels `NULL` or an integer vector of the same length as
#' rows/columns in `x` indicating the cluster membership for each object
#' in `x` as consecutive integers starting with one. The labels are used
#' to reorder the matrix. The result of a clustering function can also be
#' used: a list with an element `cluster` (e.g., from [stats::kmeans()] or
#' `dbscan::dbscan()`) or `clustering` (e.g., from `cluster::pam()`) is unpacked.
#' @param sample `NULL` or a single integer. If `x` contains more than `sample`
#' objects (rows for data), then a random sample of `sample` objects (and their `labels`) is
#' drawn and plotted instead of all objects. This keeps the runtime and the size
#' of the plot manageable for large data sets. Use [set.seed()] for reproducible
#' samples. If sampling removes all objects of a cluster, the remaining clusters
#' are renumbered consecutively if needed and a warning is issued. Use `NULL` to always use all objects.
#' @param sample_method `"random"` (default) draws a simple random sample.
#' `"mmrs"` uses maximin random sampling (see [sample_mmrs()]), which keeps outliers
#' and objects of small clusters in the sample, but over-represents sparse regions.
#' For data matrices, MMRS supports the distance measures `"euclidean"`, `"manhattan"`,
#' `"maximum"` and `"minkowski"`. `"kmeans"` uses the objects closest to the centers
#' of a k-means clustering (see [sample_kmeans()]). It only works for data
#' matrices with `dist_measure = "euclidean"`. `"d2"` uses D2 sampling
#' (see [sample_d2()]), a randomized version of maximin sampling; it supports the
#' same distance measures as MMRS.
#' @param dist_measure used only if `x` is a data matrix or a data.frame. Either
#' the name of a distance measure supported by [stats::dist()]. Default is `"euclidean"`.
#' @param method a list with three named elements
#'   * `inter_cluster`: seriation method for objects within clusters (default: `"GW_single"`)
#'   * `intra_cluster`: seriation method for reordering clusters when `labels` 
#'      are specified (default: `"spectral"`).
#'   * `aggregation`: controls how
#'      inter cluster dissimilarities are computed from from the given dissimilarity
#'      matrix. The choices are `"avg"` (average pairwise dissimilarities;
#'      average-link), `"min"` (minimal pairwise dissimilarities; single-link),
#'      `"max"` (maximal pairwise dissimilarities; complete-link), and
#'      `"Hausdorff"` (pairs up each point from one cluster with the most
#'      similar point from the other cluster and then uses the largest dissimilarity
#'      of paired up points). (default: `"avg"`).
#'
#' @param control a list of control options passed on to the seriation
#' algorithm.  In case of two different seriation algorithms, `control`
#' can contain a list of two named elements (`inter_cluster` and
#' `intra_cluster`) containing each a list with the control options for
#' the respective algorithm.
#' @param upper_tri,lower_tri,diag a logical indicating whether to show the upper triangle, the
#' lower triangle or the diagonal of the distance matrix. The string "average" can also be used
#' to display within and between cluster averages in the two triangles.
#' @param cluster_labels a logical indicating whether to display cluster labels
#' in the plot.
#' @param cluster_lines a logical indicating whether to draw lines to separate
#' clusters.
#' @param reverse_columns a logical indicating if the clusters are displayed on
#' the diagonal from north-west to south-east (`FALSE`; default) or from
#' north-east to south-west (`TRUE`).
#' @param options a list with options for plotting the matrix (`dissplot`
#' only).
#' - `plot` a logical indicating if a plot should
#'   be produced.  if `FALSE`, the returned object can be plotted later
#'   using the function `plot` which takes as the second argument a list of
#'   plotting options (see `options` below).
#' - `silhouettes` a logical indicating whether to include a silhouette plot
#'   (see Rousseeuw, 1987).
#' - `threshold` a numeric. If used, only plot distances
#'   below the threshold are displayed. Consider also using `zlim` for this
#'   purpose.
#' - `col` colors used for the image plot.
#' - `key` a logical indicating whether to place a color key below the plot.
#' - `zlim` range of values to display (defaults to range `x`).
#' - `axes` `"auto"` (default; enabled for less than 25 objects), `"y"` or `"none"`.
#' - `main` title for the plot.
#' - `sub` subtitle shown right below the title in a smaller, non-bold font. The default `NULL`
#'   shows the distance measure and the seriation methods
#'   (e.g., "Euclidean distance · QAP_LS cluster order · GW_single within clusters").
#'   Use `""` to show no subtitle.
#' - `newpage` a logical indicating whether to start plot on a new page
#'   (see [grid.newpage()].
#' - `pop` a logical indicating whether to pop the created viewports?
#'   (see package \pkg{grid})
#' - `gp`, `gp_lines`, `gp_labels` objects of class `gpar` containing graphical parameters for the plot
#'   lines and labels (see [gpar()].
#' @param ... `dissplot()`: further arguments are added to `options`.
#'   `ggdissplot()` further arguments are passed on to [ggpimage()].
#' @return `dissplot()` returns an invisible object of class
#' `cluster_proximity_matrix` with the following elements:
#' \item{order}{`NULL` or a [ser_permutation_vector] giving the order used to plot `x`.
#'   The object labels are its names and `get_method()` gives the seriation method.}
#' \item{cluster_order}{ `NULL` or integer vector giving the order of the
#'   clusters as plotted.}
#' \item{method}{ vector of character strings indicating
#'   the seriation methods used for plotting `x`.}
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
#' dissplot(x_iris, method = "Identity", main = "Original Distance Matrix")
#'
#' # Plot reordered matrix to assess clustering tendency
#' dissplot(x_iris)
#' 
#' # Plot froma distance matrix
#' dissplot(d)
#'
#' # Use a function to calculate other dissimilarities
#' # Correlation distance
#' dissplot(x_iris, 
#'   dist_measure = function(x) as.dist(1 - cor(t(x))),
#'   main = "Data (correlation distance)")
#'   
#' # Cophenetic distance: the height at which two objects are first merged 
#' # in the dendrogram. This is equivalent to VAT's path_dist() and makes
#' # clusters more visible.
#' dissplot(x_iris, 
#'   dist_measure = cophenetic_dist,
#'   main = "Data (cophenetic distance)")
#'
#' # Assess the a k-means clustering and 3 clusters (which does not work well!)
#' l <- kmeans(x_iris, centers = 3)$cluster
#' dissplot(x_iris, labels = l, main = "k-means")
#' 
#' # Add silhouette width
#' dissplot(x_iris, labels = l, 
#'   method = list(inter_cluster = "QAP_LS", intra_cluster = "silhouette"), 
#'   options = list(silhouette = TRUE))
#' 
#' # Use a grid layout to place several plots on a page
#' library("grid")
#' grid.newpage()
#' pushViewport(viewport(layout=grid.layout(nrow = 2, ncol = 2),
#'     gp = gpar(fontsize = 8)))
#' pushViewport(viewport(layout.pos.row = 1, layout.pos.col = 1))
#'
#' # Visualize the clustering (using Spectral between clusters and MDS within)
#' res <- dissplot(d, l, method = list(inter_cluster = "Spectral", 
#'                                     intra_cluster = "MDS"),
#'     main = "K-Means + Seriation", newpage = FALSE)
#'
#' popViewport()
#' pushViewport(viewport(layout.pos.row = 1, layout.pos.col = 2))
#'
#' # More visualization options. Note that we reuse the reordered object res!
#' # color: use 10 shades red-blue, biased towards small distances
#' plot(res, main = "K-Means + Seriation (red-blue + biased)",
#'     col= bluered(10, bias = .5), newpage = FALSE)
#'
#' popViewport()
#' pushViewport(viewport(layout.pos.row = 2, layout.pos.col = 1))
#'
#' # Threshold (using zlim) and cubic scale to highlight differences
#' plot(res, main = "K-Means + Seriation (cubic + threshold)",
#'     zlim = c(0, 2), col = grays(100, power = 3), newpage = FALSE)
#'
#' popViewport()
#' pushViewport(viewport(layout.pos.row = 2, layout.pos.col = 2))
#'
#' # Use gray scale with logistic transformation
#' plot(res, main = "K-Means + Seriation (logistic scale)",
#'   col = gray(
#'     plogis(seq(max(res$x_reordered), min(res$x_reordered), length.out = 100),
#'       location = 2, scale = 1/2, log.p = FALSE)
#'     ),
#'   newpage = FALSE)
#'
#' popViewport(2)
#'
#' # The reordered_cluster_dissimilarity_matrix object
#' res
#' names(res)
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
#' l <- kmeans(x_iris, centers = 3)$cluster
#' ggdissplot(x_iris, labels = l) +
#'   labs(title = "Clustering Quality (K-means)", fill = "Distances\n(Euclidean)")
#'
#' # show only lower triangle
#' ggdissplot(x_iris, labels = l, lower_tri = TRUE, upper_tri = FALSE) +
#'   labs(title = "Clustering Quality (K-means)")
#'
#' # Diverging color palette with manual set midpoint and different seriation methods
#' ggdissplot(x_iris, l, method = list(inter_cluster = "ARSA", 
#'                                intra_cluster = "Spectral")) +
#'   labs(title = "Clustering Quality (K-means)", subtitle = "biased color scale") +
#'   scale_fill_gradient2(midpoint = 2)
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
#' ggdissplot(x_iris, l) +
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
  labels = NULL,
  method = list(inter_cluster = "QAP_LS", intra_cluster = "GW_single"),
  control = NULL,
  sample = 1000,
  dist_measure = "euclidean",
  sample_method = "random",
  lower_tri = TRUE,
  upper_tri = "average",
  diag = TRUE,
  cluster_labels = TRUE,
  cluster_lines = TRUE,
  reverse_columns = FALSE,
  options = NULL,
  ...) {
  ## add ... to options
  options <- c(options, list(...))
  options$cluster_labels <- cluster_labels
  options$cluster_lines <- cluster_lines
  options$reverse_columns <- reverse_columns

  ## make x a (sampled) dist object
  x_in <- x
  s <- .dissplot_input(x, labels, sample, dist_measure, sample_method)
  x <- s$x
  labels <- s$labels

  a <- .arrange_dissimilarity_matrix(x,
    labels = labels,
    method = method,
    control = control)
  a$dist_measure <- .dist_label(x_in, dist_measure, x)

  if (is.null(options$plot) || options$plot)
    plot(a, lower_tri, upper_tri, diag, options)

  invisible(a)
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
  labels = NULL,
  sample = NULL,
  dist_measure = "euclidean",
  sample_method = "random") {
  labels <- .unpack_labels(labels)

  if (inherits(x, "dist"))
    return(.sample_dist(x, labels, sample, sample_method))

  if (is.data.frame(x) || is.matrix(x)) {
    # x contains data
    s <- .sample_data(x, labels, sample, sample_method, dist_measure)
    return(list(x = .dist_data(s$x, dist_measure), labels = s$labels,
      take = s$take))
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
  paste(paste0(toupper(substr(label, 1L, 1L)), substr(label, 2L, nchar(label))),
    "distance")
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

## Check the sample method ("random" or "mmrs", ignoring case).
.sample_method <- function(sample_method) {
  if (!is.character(sample_method) || length(sample_method) != 1L)
    stop("'sample_method' needs to be \"random\", \"mmrs\", \"kmeans\" or \"d2\".")
  match.arg(tolower(sample_method), c("random", "mmrs", "kmeans", "d2"))
}

## Check the sample size. Returns NULL if no sampling is needed or the
## (sorted) indices of a random sample of the n objects.
.sample_take <- function(n, sample, sample_method = "random", x = NULL,
  dist_measure = "euclidean") {
  sample_method <- .sample_method(sample_method)

  if (is.null(sample) || anyNA(sample))
    return(NULL)

  if (length(sample) != 1L || !is.numeric(sample) || sample < 2)
    stop("'sample' needs to be NULL or a single number >= 2.")

  sample <- as.integer(sample)
  if (n <= sample)
    return(NULL)

  if (sample_method == "kmeans") {
    if (inherits(x, "dist"))
      stop("k-means sampling needs a data matrix and does not work for dist objects.",
        call. = FALSE)
    if (!identical(dist_measure, "euclidean"))
      stop("k-means sampling is only available for Euclidean distance.",
        call. = FALSE)
  }

  message("Using a ",
    switch(sample_method, mmrs = "maximin random (MMRS)",
      kmeans = "k-means representative", d2 = "D2", "random"),
    " sample of ", sample, " of ", n,
    " objects. Use 'sample = NULL' to plot all objects.")

  switch(sample_method,
    mmrs = sample_mmrs(x, sample, dist_measure = dist_measure),
    d2 = sample_d2(x, sample, dist_measure = dist_measure),
    kmeans = sample_kmeans(x, sample),
    sort(sample.int(n, sample)))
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
  sample_method = "random") {
  n <- attr(x, "Size")

  if (!is.null(labels) && length(labels) != n)
    stop("Number of labels in 'labels' does not match dimensions of 'x'.")

  take <- .sample_take(n, sample, sample_method, x)
  if (is.null(take))
    return(list(x = x, labels = labels, take = NULL))

  list(x = .rearrange_dist(x, take), labels = .sample_labels(labels, take),
    take = take)
}

## Draw a random sample of objects (rows) from a data matrix or data.frame.
.sample_data <- function(x, labels = NULL, sample = NULL,
  sample_method = "random", dist_measure = "euclidean") {
  n <- nrow(x)

  if (!is.null(labels) && length(labels) != n)
    stop("Number of labels in 'labels' does not match the number of rows of 'x'.")

  take <- .sample_take(n, sample, sample_method, x, dist_measure)
  if (is.null(take))
    return(list(x = x, labels = labels, take = NULL))

  list(x = x[take, , drop = FALSE], labels = .sample_labels(labels, take),
    take = take)
}


## work horse
.arrange_dissimilarity_matrix <-
  function(x,
    labels = NULL,
    method = NULL,
    control = NULL) {
    ## x is already of class dist
    dim <- attr(x, "Size")
    diss_measure <- attr(x, "method")

    ## check labels
    if (!is.null(labels) && length(labels) != dim)
      stop("Number of labels in 'labels' does not match dimensions of 'x'.")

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

    if (!is.null(method$inter_cluster)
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
    attributes(order) <- NULL
    if (!is.null(order))
      order <- .order_vector(order, attr(x, "Labels"),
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

  m <- a$seriation_methods
  if (is.null(a$labels)) {
    if (!is.null(i <- name(m$intra_cluster)))
      parts <- c(parts, paste(i, "order"))
  } else {
    if (!is.null(a$k) && a$k > 2L && !is.null(i <- name(m$inter_cluster)))
      parts <- c(parts, paste(i, "cluster order"))
    if (!is.null(i <- name(m$intra_cluster)))
      parts <- c(parts, paste(i, "within clusters"))
  }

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
    lower_tri = TRUE,
    upper_tri = "average",
    diag = TRUE,
    options = NULL,
    ...) {
    ## add ... to options
    options <- c(options, list(...))

    k       <- x$k
    dim     <- attr(x$x_reordered, "Size")
    labels  <- x$labels
    #labels_unique <- unique(labels)
    labels_unique <- x$cluster_order

    m  <- .average_tri(x,
      lower_tri = lower_tri,
      upper_tri = upper_tri,
      diag = diag)

    ## default plot options
    options <- .get_parameters(
      options,
      list(
        cluster_labels = TRUE,
        cluster_lines  = TRUE,
        reverse_columns	= FALSE,
        silhouettes    = FALSE,
        col            = NULL,
        threshold      = NULL,
        zlim           = NULL,
        key            = TRUE,
        main           = "Dissimilarity Plot",
        sub            = NULL,
        axes           = "auto",
        gp             = gpar(),
        gp_lines       = gpar(),
        gp_labels      = gpar(),
        newpage        = TRUE,
        pop            = TRUE
      )
    )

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
    ## extra space for the subtitle (in lines)
    extra <- if (has_sub) 1 else 0

    ## clear page
    if (options$newpage)
      grid.newpage()

    ## do we have silhouettes?
    if (is.null(x$sil))
      options$silhouettes <- FALSE

    if (options$reverse_columns)
      m <- m[, ncol(m):1]

    ## decide on axes now since the labels need space on the right
    if (options$axes == "auto" && nrow(m) > 25)
      options$axes <- "none"

    ## space on the right: at least 2 lines or enough for the row labels
    right_space <- unit(2, "lines")
    if (options$axes != "none" && !is.null(rownames(m)))
      right_space <- max(
        right_space,
        unit(1.5, "lines") + grobWidth(textGrob(rownames(m), gp = options$gp_labels))
      )

    if (!options$silhouettes) {
      pushViewport(viewport(
        layout = grid.layout(
          6,
          3,
          widths = unit.c(
            unit(2, "lines"),
            # space
            unit(1, "snpc") - unit(5 + extra, "lines") - right_space,
            # image
            right_space                             # space (labels)
          ),
          heights = unit.c(
            unit(2 + extra, "lines"),
            # title
            unit(1, "lines"),
            # space
            unit(1, "snpc") - unit(7 + extra, "lines"),
            # image
            unit(1, "lines"),
            # space
            unit(1, "lines"),
            # colorkey
            unit(2, "lines")                        # space
          )
        ),
        gp = options$gp
      ))

      main_vp     <- viewport(
        layout.pos.col = 2,
        layout.pos.row = 1,
        name = "main"
      )
      image_vp    <-
        viewport(layout.pos.col = 2, layout.pos.row = 3)
      colorkey_vp <- viewport(
        layout.pos.col = 2,
        layout.pos.row = 5,
        name = "colorkey"
      )

    } else{
      ## with silhouettes
      pushViewport(viewport(
        layout = grid.layout(
          6,
          5,
          widths = unit.c(
            unit(2, "lines"),
            # space
            unit(0.7, "snpc") - unit(2.5, "lines"),
            # image
            unit(1, "lines"),
            # space
            unit(0.3, "snpc") - unit(2.5, "lines"),
            # sil
            unit(2, "lines")                        # space
          ),
          heights = unit.c(
            unit(2 + extra, "lines"),
            # title
            unit(2, "lines"),
            # space
            unit(0.7, "snpc") - unit(2.5 + extra, "lines"),
            # image
            unit(1, "lines"),
            # space
            unit(1, "lines"),
            # colorkey
            unit(2, "lines")                        # space
          )
        ),
        gp = options$gp
      ))

      main_vp     <-
        viewport(
          layout.pos.col = 2:4,
          layout.pos.row = 1,
          name = "main"
        )
      image_vp    <-
        viewport(layout.pos.col = 2,   layout.pos.row = 3)
      sil_vp  <- viewport(
        layout.pos.col = 4,
        layout.pos.row = 3,
        name = "sil"
      )
      colorkey_vp <-
        viewport(
          layout.pos.col = 2,
          layout.pos.row = 5,
          name = "colorkey"
        )

    }

    ## main
    pushViewport(main_vp)
    .grid_title(options$main, options$sub)
    upViewport(1)

    ## silhouette
    if (options$silhouettes) {
      ## get and reorder silhouettes
      s <- x$sil[, "sil_width"]

      pushViewport(sil_vp)
      .grid_barplot_horiz(s,
        xlab = "Silhouette width",
        gp_bars = gpar(fill = "lightgrey", col = 0))
      upViewport(1)

    }

    ## image
    if (is.null(options$zlim))
      options$zlim <- range(m, na.rm = TRUE)
    if (!is.null(options$threshold))
      m[m > options$threshold] <- NA

    pushViewport(image_vp)
    .grid_image(m, col = options$col, zlim = options$zlim)

    ## add labels?
    if (options$axes != "none") {
      downViewport("image")
      #grid.text(colnames(m), y = unit(-1, "lines"),
      #  x=unit(1:ncol(m), "native"), rot=90, just="right")

      grid.text(
        rownames(m),
        x = unit(1, "npc") + unit(1, "lines"),
        y = unit(1:nrow(m), "native"),
        just = "left",
        gp = options$gp_labels
      )
      upViewport(1)
    }

    upViewport(1)

    ## color key?
    if (options$key) {
      pushViewport(colorkey_vp)
      .grid_colorkey(options$zlim,
        col = options$col,
        threshold = options$threshold)
      upViewport(1)
    }

    ## plot cluster borders if we have labels and order
    if (!is.null(labels)) {
      labels_unique_y		<- labels_unique
      cluster_width_y		<- (tabulate(labels)[labels_unique])
      cluster_cuts_y		<- cumsum(cluster_width_y)
      cluster_center_y	<- cluster_cuts_y - cluster_width_y / 2

      if (options$reverse_columns) {
        labels_unique_x	<- rev(labels_unique)
        cluster_width_x <- (tabulate(labels)[labels_unique_x])
        cluster_cuts_x  <- cumsum(cluster_width_x)
        cluster_center_x <- cluster_cuts_x - cluster_width_x / 2
      } else{
        labels_unique_x <- labels_unique_y
        cluster_width_x <- cluster_width_y
        cluster_cuts_x <- cluster_cuts_y
        cluster_center_x <- cluster_center_y
      }

      if (options$cluster_labels) {
        seekViewport("image")

        ## above the plot
        grid.text(
          labels_unique_x,
          x = cluster_center_x,
          y = unit(1, "npc") + unit(1, "lines"),
          default.units = "native",
          gp = options$gp_labels
        )
        ## left of the plot
        grid.text(
          labels_unique_y,
          x = unit(-1, "lines"),
          y = cluster_center_y,
          default.units = "native",
          gp = options$gp_labels
        )
        upViewport(2)
      }

      if (options$cluster_lines) {
        ## draw lines separating the clusters
        #cluster_cuts <- cluster_cuts[-length(cluster_cuts)]
        ## remove last line

        seekViewport("image")
        for (i in 1:(k - 1)) {
          grid.lines(
            #x = c(0, dim),
            x = c(0.5, dim + 0.5),
            y = cluster_cuts_y[i] + .5,
            default.units = "native",
            gp = options$gp_lines
          )

          grid.lines(
            x = cluster_cuts_x[i] + .5,
            #y = c(0, dim),
            y = c(0.5, dim + 0.5),
            default.units = "native",
            gp = options$gp_lines
          )

        }
        upViewport(2)

      }
    }

    if (options$pop)
      popViewport(1)
    else
      upViewport(1)
  }


## print for reordered_cluster_dissimilarity_matrix
#' @rdname dissplot
#' @export
print.reordered_cluster_dissimilarity_matrix <-
  function(x, ...)
  {
    d <- attr(x$x_reordered, "Size")
    k <- if (!is.null(x$k))
      x$k
    else
      NA

    cat(gettextf("object of class '%s'\n", class(x)))
    cat("matrix dimensions:", d, "x", d, "\n")
    cat(gettextf("dissimilarity measure: '%s'\n", x$diss_measure))
    cat("number of clusters k:", k, "\n")
    if (!is.null(x$k)) {
      cat("\ncluster description\n")
      print(x$description)
    }

    cat("\n")
    cat("used seriation methods\n")
    cat(gettextf("inter-cluster: '%s'\n", x$seriation_methods$inter_cluster))
    cat(gettextf("intra-cluster: '%s'\n", x$seriation_methods$intra_cluster))

    cat("\n")
    cat(gettextf(
      "dissimilarity aggregation method: '%s'\n",
      x$aggregation_method
    ))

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
