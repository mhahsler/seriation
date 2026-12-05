#######################################################################
# seriation - Infrastructure for seriation
# Copyright (C) 2011 Michael Hahsler, Christian Buchta and Kurt Hornik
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
#' iVAT uses `path_dist()` to redefine the distance between two objects 
#' by the minimax (bottleneck) path distance defined as 
#' the minimum over all all maximum edge weight along all possible paths.
#' Two points in the same chain-like cluster get a small distance, because 
#' every hop along the chain is small. The same distance equals the largest 
#' edge on the path between them in the minimum spanning tree.
#' 
#' This chains points in a cluster of any shape together and makes the 
#' separation of clusters more pronounced. An issue is that overlapping clusters
#' and noise points can be adversely affected by chaining.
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
#' @param ... further arguments are passed on to \code{\link{pimage}} for the
#' regular plots and \code{\link{ggpimage}} for the ggplot2 plots.
#' @returns Nothing.
#'
#' @author Michael Hahsler
#' @references Bezdek, J.C. and Hathaway, R.J. (2002): VAT: a tool for visual
#' assessment of (cluster) tendency. \emph{Proceedings of the 2002
#' International Joint Conference on Neural Networks (IJCNN '02)}, Volume: 3,
#' 2225--2230.
#'
#' Havens, T.C. and Bezdek, J.C. (2012): An Efficient Formulation of the
#' Improved Visual Assessment of Cluster Tendency (iVAT) Algorithm, \emph{IEEE
#' Transactions on Knowledge and Data Engineering,} \bold{24}(5), 813--822.
#'
#' Wang L., U.T.V. Nguyen, J.C. Bezdek, C.A. Leckie and K. Ramamohanarao
#' (2010): iVAT and aVAT: Enhanced Visual Analysis for Cluster Tendency
#' Assessment, \emph{Proceedings of the PAKDD 2010, Part I, LNAI 6118,} 16--27.
#' @keywords cluster manip
#' @examples
#' ## lines data set from Havens and Bezdek (2011)
#' x <- create_lines_data(250)
#' plot(x, xlim=c(-5,5), ylim=c(-3,3), cex=.2)
#' d <- dist(x)
#'
#' ## create regular VAT
#' VAT(d, main = "VAT for Lines")
#' ## same as: pimage(d, seriate(d, "VAT"))
#'
#' ## ggplot2 version
#' if (require("ggplot2")) {
#'   ggVAT(d) + labs(title = "VAT")
#' }
#'
#' ## create iVAT which shows visually the three lines
#' iVAT(d, main = "iVAT for Lines")
#' ## same as:
#' ## d_path <- path_dist(d)
#' ## pimage(d_path, seriate(d_path, "VAT for Lines"))
#'
#' ## ggplot2 version
#' if (require("ggplot2")) {
#'   ggiVAT(d) + labs(title = "iVAT for Lines")
#' }
#'
#' ## large data sets can be used directly. Larger data sets are sampled.
#' x <- create_lines_data(10000)
#' VAT(x, main = "VAT for Lines (data)")
#'
#' ## dissplot is another visualization of clustering tendency that uses a 
#' ## different ordering strategy
#' dissplot(x)
#' @export
VAT <- function(x,
  upper_tri = TRUE,
  lower_tri = TRUE,
  sample = 1000,
  dist_measure = "euclidean",
  ...) {
  # make x a (sampled) dist object
  x <- .dissplot_input(x, sample = sample, dist_measure = dist_measure)$x
  pimage(x,
    seriate(x, "VAT"),
    upper_tri = upper_tri,
    lower_tri = lower_tri,
    ...)
}

#' @rdname VAT
#' @export
iVAT <- function(x,
  upper_tri = TRUE,
  lower_tri = TRUE,
  sample = 1000,
  dist_measure = "euclidean",
  ...) {
  # make x a (sampled) dist object
  x <- .dissplot_input(x, sample = sample, dist_measure = dist_measure)$x
  x <- path_dist(x)
  pimage(x,
    seriate(x, "VAT"),
    upper_tri = upper_tri,
    lower_tri = lower_tri,
    ...)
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

  m <- .Call("pathdist_floyd", m, PACKAGE = "seriation")
  as.dist(m)
}
