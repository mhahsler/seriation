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

#' Cophenetic Visual Analysis for Cluster Tendency Assessment (copheneticVAT)
#'
#' Shows the dissimilarities between objects and their cophenetic distances
#' (i.e., the distances represented by a hierarchical clustering) in a
#' single image. The lower triangle shows the original dissimilarities in the
#' order of a hierarchical clustering based seriation method. The upper triangle
#' shows the cophenetic distances of the same hierarchical clustering. Dark
#' cells represent small distances.
#'
#' The upper triangle shows the larger structure of the data by using
#' the cophenetic distance between objects.
#' The cophenetic distance between two objects is the height at which they are
#' merged in the dendrogram (see [cophenetic_dist()]). For `"single"` linkage
#  it equals the minimax path distance calculated with [`path_dist()`] used 
#' by [iVAT()]. The default clustering linkage is `"average"`, which 
#' gives a tradeoff between detecting elongated clusters and suppress noise vs
#' detecting spherical clusters that may overlap.  
#' 
#' The lower triangle is a regular dissimilarity plot (see [dissplot()]), so
#' it shows the same patterns: dark blocks along the diagonal are compact
#' clusters, bands around the diagonal are elongated clusters that form
#' chains, smaller blocks inside larger blocks are nested clusters,
#' dark blocks away from the diagonal are related groups, thin light rows and
#' columns are outliers, and a checkerboard pattern means no cluster structure.
#' How to recognize and interpret each pattern is explained in the vignette
#' [Visual Patterns in Dissimilarity Plots](https://michael.hahsler.net/seriation/articles/visual_patterns.html).
#' The upper triangle removes this detail and only shows the cluster hierarchy
#' found by the linkage method as blocks of constant distance.
#'
#' Comparing both triangles shows how well the hierarchical clustering
#' represents the dissimilarities: Clusters are seen as dark blocks along the
#' diagonal in both triangles, and the upper triangle shows these blocks with
#' sharp edges because cophenetic distances form an ultrametric.
#' Differences between the two triangles show where the clustering distorts
#' the original distances. For single linkage, the cophenetic distances are never
#' larger than the original distances, so the upper triangle is darker than the
#' lower triangle. For complete linkage, they are never smaller, so the upper
#' triangle is lighter.
#'
#' The scale of the original distances and of the cophenetic distances can be
#' quite different (e.g., for data with outliers or very different cluster
#' sizes), which makes the structure hard to see. The argument `transform`
#' changes the values before plotting:
#'
#' * `"stretch"`: the cophenetic distances (upper triangle) are linearly
#'   rescaled so that their range (minimum to maximum) is the same as the range of
#'   the original distances (lower triangle). Both triangles then use the full
#'   color range, which makes the block structure of the cophenetic distances
#'   visible even if they are much smaller (single linkage) or larger (complete
#'   linkage) than the original distances. The values in the two
#'   triangles are then no longer directly comparable.
#' * `"none"`: plot the distances.
#' * `"rank"`: all off-diagonal values of both triangles are replaced by their
#'   rank (ties get the average rank) rescaled to the interval 0 to 1. The
#'   colors are spread evenly over the image. The order of the distances is
#'   preserved, but the differences between distances are not.
#' * `"sqrt"`: the square root of the distances compresses large distances.
#'   `"rank"` and `"sqrt"` are applied to both triangles, so they stay comparable.
#'
#' The color key shows the transformed values and its label names the
#' transformation (for `"stretch"` the key has the scale of the original
#' distances). Use the argument `keylab` to change the label (`copheneticVAT()`)
#' or [ggplot2::labs()] with `fill` (`ggcopheneticVAT()`). Use `zlim` (passed on
#' to [pimage()] or [ggpimage()]) to cut off the color range instead.
#'
#' The order is created by reordering the leaves of the dendrogram with the
#' seriation method `order` (e.g., `"OLO"`), see [seriate()]. It uses
#' the same dendrogram for the cophenetic distances, so the order is
#' consistent with them. Any linkage method of [stats::hclust()] can be used. 
#' The cophenetic distances do not depend on the order.
#'
#' The cophenetic distances alone can be calculated with [cophenetic_dist()].
#'
#' @family plots
#'
#' @param x a \code{dist} object or a data set (a data matrix or a data.frame
#' with objects as rows). For a data set, the distances between objects are
#' calculated internally using `dist_measure` (after sampling, see `sample`).
#' Note that only objects of class [dist] are interpreted as distances.
#' @param hclust_method the linkage method for hierarchical clustering used to 
#' calculate the cophenetic distances. Any
#' method supported by [stats::hclust()] can be used. Default `"single"`.
#' @param order the seriation method used to reorder the leaves of the
#' dendrogram: `"OLO"` (optimal leaf ordering), `"GW"` (Gruvaeus-Wainer
#' heuristic) or `"HC"` (the order of [stats::hclust()]). The name is not
#' case sensitive.
#' @param sample integer; number of objects to sample for larger data sets
#' (`NULL` means no sampling). A message is shown when a sample is used.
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
#' the name of a distance measure supported by [stats::dist()] or a function
#' that takes the data (matrix or data.frame, objects are rows) and returns a
#' [dist] object. Default is `"euclidean"`.
#' @param transform how the distances (original and cophenetic) are transformed
#' before plotting: `"none"`, `"rank"` (rank rescaled to 0 to 1), `"sqrt"`
#' (square root) or `"stretch"` (cophenetic distances rescaled to the range of the
#' original distances). The default is `"stretch"`.
#' @param col colors used for the image. Small distances are dark by default.
#' @param main title of the plot.
#' @param sub subtitle of the plot shown below the title (see [pimage()]).
#' The default `NULL` shows the used distance measure, the linkage method and the
#' leaf reordering method (e.g., "Euclidean distance · single link · OLO order").
#' Use `""` to show no subtitle.
#' @param ... further arguments are passed on to [pimage()] for `copheneticVAT()` and
#' to [ggpimage()] for `ggcopheneticVAT()`.
#'
#' @returns `copheneticVAT()` returns invisibly a list with the elements
#' `order` (the order shown as indices of the used objects, a [ser_permutation_vector] (the object labels are its names and `get_method()` gives the seriation method)), `sample` (the
#' row numbers of the objects in `x` that were used, so `sample[order]` is the
#' order in terms of the rows of `x`; all rows if no sample is used),
#' `hclust` (the [stats::hclust] object) and `cophenetic` (the [dist] object with
#' the cophenetic distances for the used objects in their original order).
#' `ggcopheneticVAT()` returns a [ggplot2::ggplot()] object.
#'
#' @seealso [VAT()], [iVAT()], [cophenetic_dist()], [path_dist()],
#' [dissplot()]
#' @author Michael Hahsler
#' @references Hahsler M, Buchta C, Hornik K (2026). 
#' seriation: Infrastructure for Ordering Objects Using Seriation. 
#' \doi{10.32614/CRAN.package.seriation}. R package version 1.6.1, https://CRAN.R-project.org/package=seriation.
#' @keywords cluster manip
#' @examples
#' ## lines data set
#' set.seed(1234)
#' x <- create_lines_data(250)
#' plot(x)
#'
#' ## The upper triangle shows the three clusters as blocks with sharp edges.
#' ## The lower triangle shows the pattern of three elongated clusters (chains):
#' ## three diagonal bands that fade away from the diagonal. 
#' o <- copheneticVAT(x)
#' order_plot(x, o)
#' 
#' ## do not stretch the scale for the cophenetic distances
#' copheneticVAT(x, transform = "none")
#'
#' ## The iris data set using distances shows two separated groups
#' data(iris)
#' d <- dist(scale(iris[, 1:4]))
#' o <- copheneticVAT(d, hclust_method = "average")
#' order_plot(d, o)
#' @export
copheneticVAT <- function(x,
  hclust_method = "single",
  order = "OLO",
  sample = 1000,
  dist_measure = "euclidean",
  sample_method = "random",
  transform = "stretch",
  col = rev(blues(100)),
  main = "copheneticVAT plot",
  sub = NULL,
  ...) {
  r <- .copheneticVAT_data(x, hclust_method, order, sample, dist_measure,
    transform = transform, sample_method = sample_method)

  if (is.null(sub))
    sub <- .copheneticVAT_sub(r$dist_measure, hclust_method, order)

  args <- list(...)
  if (is.null(args$keylab))
    args$keylab <- .copheneticVAT_keylab(transform)
  do.call(pimage, c(list(r$matrix, col = col, prop = 1, main = main, sub = sub), args))

  invisible(r[c("order", "sample", "hclust", "cophenetic")])
}

#' @rdname copheneticVAT
#' @export
ggcopheneticVAT <- function(x,
  hclust_method = "single",
  order = "OLO",
  sample = 1000,
  dist_measure = "euclidean",
  sample_method = "random",
  transform = "stretch",
  ...) {
  check_installed("ggplot2")
  
  m <- .copheneticVAT_matrix(x, hclust_method, order, sample, dist_measure,
    transform = transform, sample_method = sample_method)
  g <- ggpimage(m, prop = TRUE, ...)

  # small distances are dark
  suppressMessages(g <- g + .gg_sequential_pal(dist = TRUE))
  g <- g + ggplot2::labs(fill = .copheneticVAT_keylab(transform))
  g
}

## lower triangle: distances in the order of the hierarchical clustering
## upper triangle: cophenetic distances
.hclust_methods <- c("single", "complete", "average", "ward.D2", "ward.D",
  "mcquitty", "median", "centroid")

## the plotted matrix only
.copheneticVAT_matrix <- function(...)
  .copheneticVAT_data(...)$matrix

## the plotted matrix and the information returned by copheneticVAT()
.copheneticVAT_data <- function(x,
  hclust_method = "single",
  order = "OLO",
  sample = 1000,
  dist_measure = "euclidean",
  sample_method = "random",
  transform = "none") {
  transform <- match.arg(transform, c("stretch", "none", "rank", "sqrt"))
  hclust_method <- match.arg(hclust_method, .hclust_methods)
  order <- .copheneticVAT_order(order)

  s <- .dissplot_input(x, sample = sample, dist_measure = dist_measure,
    sample_method = sample_method)
  d <- s$x

  # use the same dendrogram for the order and the cophenetic distances
  hc <- hclust(d, method = hclust_method)
  coph <- stats::cophenetic(hc)
  o <- seriate(d, method = order, control = list(hclust = hc))
  d <- permute(d, o)

  m_d <- as.matrix(d)
  m_co <- as.matrix(permute(coph, o))

  if (transform == "stretch") {
    # linearly rescale the cophenetic distances to the range of the distances
    rd <- range(m_d[lower.tri(m_d)])
    rc <- range(m_co[upper.tri(m_co)])
    m_co <- if (diff(rc) > 0)
      rd[1L] + (m_co - rc[1L]) * diff(rd) / diff(rc)
    else
      matrix(mean(rd), nrow(m_co), ncol(m_co))
  }

  m <- m_d
  m[upper.tri(m)] <- m_co[upper.tri(m)]

  if (transform == "rank") {
    # rank of the off-diagonal values (both triangles together) rescaled to 0..1
    off <- row(m) != col(m)
    r <- rank(m[off], ties.method = "average")
    m[off] <- (r - 1) / max(length(r) - 1, 1)
  } else if (transform == "sqrt") {
    m <- sqrt(m)
  }

  list(matrix = m,
    order = .order_vector(o, attr(s$x, "Labels"), method = order),
    sample = .sample_index(s$take, attr(s$x, "Size")),
    hclust = hc,
    cophenetic = coph,
    dist_measure = .dist_label(x, dist_measure, s$x))
}

## match the leaf order method ignoring case (partial matching is allowed)
.copheneticVAT_order <- function(order) {
  choices <- c("OLO", "GW", "HC")
  i <- if (is.character(order) && length(order) == 1L)
    pmatch(tolower(order), tolower(choices))
  else
    NA_integer_
  if (is.na(i))
    stop("'order' needs to be one of ", paste(dQuote(choices, FALSE), collapse = ", "),
      " (ignoring case).", call. = FALSE)
  choices[i]
}

## Subtitle with the distance measure, the linkage and the reordering method
## (separated by a middle dot).
.copheneticVAT_sub <- function(dist_label, hclust_method, order) {
  hclust_method <- match.arg(hclust_method, .hclust_methods)
  order <- .copheneticVAT_order(order)

  link_label <- switch(hclust_method,
    ward.D = "Ward's method (D)",
    ward.D2 = "Ward's method (D2)",
    paste(hclust_method, "link"))

  paste(.dist_label_sub(dist_label), link_label, paste(order, "order"),
    sep = " \u00b7 ")
}

.copheneticVAT_keylab <- function(transform) {
  transform <- match.arg(transform, c("stretch", "none", "rank", "sqrt"))
  switch(transform,
    none = "distance",
    rank = "rank of distance (0 to 1)",
    sqrt = "sqrt(distance)",
    stretch = "distance (cophenetic stretched)")
}
  
