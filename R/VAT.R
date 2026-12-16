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

#' Visual Analysis for Cluster Tendency Assessment (VAT/iVAT/sVAT/siVAT)
#'
#' Implements Visual Analysis for Cluster Tendency Assessment (VAT; Bezdek and
#' Hathaway, 2002), Improved Visual Analysis for Cluster Tendency Assessment
#' (iVAT; Wang et al, 2010) and their scalable versions sVAT and siVAT
#' (Hathaway et al, 2006) for large data sets.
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
#' The patterns in VAT images can be interpreted like those in
#' dissimilarity plots (see the vignette
#' [Visual Inspection of Seriation Patterns](https://michael.hahsler.net/seriation/articles/visual_patterns.html)).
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
#' iVAT uses [dist_path()] to redefine the distance between two objects 
#' by the minimax path distance (Havens and Bezdek, 2012).
#' Two points in the same chain-like cluster get a small distance, because 
#' every hop along the chain is small. See [dist_path()] for details and for 
#' the relationship to single-linkage clustering. Other distance transformations
#' (e.g., kernels) can be used with the argument `dist_measure`, see 
#' [dist_gaussian_kernel()] and [dist_isolation_kernel()].
#' 
#' `iVAT()` orders the objects with the VAT order (see above) of the transformed
#' distances `dist_path(d)`, so the order can differ from the order used by `VAT()` 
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
#' ## sVAT and siVAT
#' sVAT (scalable VAT; Hathaway et al, 2006) is VAT for large data sets. Since
#' the full dissimilarity matrix is too large to calculate and to show, VAT is
#' applied to a sample of the objects that is drawn using maximin random
#' sampling (MMRS, see [sample_mmrs()]). In contrast to a simple random sample,
#' MMRS keeps objects from small clusters and outliers in the sample, so
#' that the number of clusters in the plot is not underestimated. 
#'
#' ## Sampling and proportional cell size  
#' Some sampling can over-represents sparse regions (e.g., [sample_mmrs()], 
#' [sample_leader()], etc.). This implementation 
#' implements an additional feature which drawn cells with a size
#' proportional to the number of objects they represent. The
#' sizes of the dark blocks now faithfully reflect the sizes of the clusters (the ggplot2
#' versions do not use weights). Drawing cells of different sizes is slow for
#' many objects, so weights are only used for samples with up to 500 objects
#' (see argument `use_sample_weights`). For larger samples, the fast image with equal
#' sizes is drawn and a message is shown. 
#' 
#' @family plots
#'
#' @inheritParams plot_params
#' @inheritParams pimage
#' @param upper_tri,lower_tri a logical indicating whether to show the upper or
#' lower triangle of the VAT matrix.
#' @param ... further arguments are passed on to \code{\link{pimage}} for the
#' regular plots and \code{\link{ggpimage}} for the ggplot2 plots. The regular
#' plots use base graphics and can be combined with `par(mfrow)` and `layout()`.
#' @returns `VAT()`, `iVAT()`, `sVAT()` and `siVAT()` return invisibly a list with the elements
#' `order` (the order shown as indices of the used objects, a [ser_permutation_vector] (the object labels are its names and `get_method()` gives the seriation method)), `sample` (the
#' row numbers of the objects in `x` that were used, so `sample[order]` is the
#' order in terms of the rows of `x`; all rows if no sample is used), `weight`
#' (the weights of the sampled objects, `NULL` if all objects have the same
#' weight, see below), and
#' `dist` (the [dist] object of the used objects in their original order;
#' for `iVAT()` and `siVAT()` this element is called `dist_path` and contains the minimax path
#' distances). `ggVAT()`, `ggiVAT()`, `ggsVAT()` and `ggsiVAT()` return a [ggplot2::ggplot()] object.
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
#' Hathaway, R.J., Bezdek, J.C., and Huband, J.M. (2006): Scalable visual
#' assessment of cluster tendency for large data sets. *Pattern Recognition,*
#' 39(7), 1315--1324. <https://doi.org/10.1016/j.patcog.2006.02.011>
#'
#' Foss, A.H., M. Markatou and B. Ray (2019): Distance Metrics and Clustering
#' Methods for Mixed-type Data. _International Statistical Review,_
#' **87**(1), 80--109. \doi{10.1111/insr.12274}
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
#' ## VAT returns the order 
#' o <- VAT(x, main = "VAT for Lines")
#' o
#' 
#' order_plot(x, order = o)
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
#' VAT(x, dist_measure = dist_path())
#' pimage(dist_path(x), order = "MST_VAT")
#' 
#' ## other distance transformations (e.g., kernels) are available, see ? dist_path
#' iVAT(x, dist_measure = function(x) dist_isolation_kernel(x, psi = 16),
#'   main = "iVAT with Isolation kernel")
#'
#' ## large data sets can be used directly. Larger data sets are sampled.
#' x <- create_lines_data(10000)
#' VAT(x, main = "VAT for Lines (data)")
#'
#' ## sVAT and siVAT use maximin random sampling which keeps small clusters
#' ## and outliers in the sample
#' x <- create_mixture_data(10000, k = 3, size = c(10, 10, 1), outliers = 10)
#' plot(x)
#' 
#' sVAT(x, sample = 50, use_sample_weights = FALSE)
#' 
#' # this implementation can size the points so the clusters are represented 
#' # proportional.
#' o <- sVAT(x, sample = 50, use_sample_weights = TRUE)
#' 
#' # the resulting order can be visualized
#' order_plot(x, order = o)
#' 
#' siVAT(x)
#' @export
VAT <- function(x,
  upper_tri = TRUE,
  lower_tri = TRUE,
  sample = 1000,
  dist_measure = "euclidean",
  use_sample_weights = 500,
  main = "VAT plot",
  ...) {
  # make x a (sampled) dist object
  s <- .dissplot_input(x, sample = sample, dist_measure = dist_measure)
  d <- s$x
  o <- seriate(d, "MST_VAT")

  use_w <- .use_sample_weights(use_sample_weights, s$weight, attr(d, "Size"))
  dots <- .weight_dots(list(...), s$weight, use_w)
  do.call(pimage, c(list(d,
    o,
    upper_tri = upper_tri,
    lower_tri = lower_tri,
    main = main), dots))

  invisible(.plot_order(list(
    order = .order_vector(o, attr(d, "Labels")),
    sample = .sample_index(s$take, attr(d, "Size")),
    weight = if (use_w) s$weight else NULL,
    dist = d), "VAT", s, .dist_label(x, dist_measure, d)))
}

#' @rdname VAT
#' @export
iVAT <- function(x,
  upper_tri = TRUE,
  lower_tri = TRUE,
  sample = 1000,
  dist_measure = "euclidean",
  use_sample_weights = 500,
  main = "iVAT plot",
  ...) {
  # make x a (sampled) dist object
  s <- .dissplot_input(x, sample = sample, dist_measure = dist_measure)
  pd <- dist_path(s$x)
  o <- seriate(pd, "MST_VAT")

  use_w <- .use_sample_weights(use_sample_weights, s$weight, attr(pd, "Size"))
  dots <- .weight_dots(list(...), s$weight, use_w)
  do.call(pimage, c(list(pd,
    o,
    upper_tri = upper_tri,
    lower_tri = lower_tri,
    main = main), dots))

  invisible(.plot_order(list(
    order = .order_vector(o, attr(pd, "Labels")),
    sample = .sample_index(s$take, attr(pd, "Size")),
    weight = if (use_w) s$weight else NULL,
    dist_path = pd), "iVAT", s, .dist_label(x, dist_measure, s$x)))
}

#' @rdname VAT
#' @export
sVAT <- function(x,
  upper_tri = TRUE,
  lower_tri = TRUE,
  sample = 1000,
  dist_measure = "euclidean",
  use_sample_weights = 500,
  main = "sVAT plot",
  ...) {
  sample <- .mmrs_sample(sample, dist_measure)
  r <- VAT(x,
    upper_tri = upper_tri,
    lower_tri = lower_tri,
    sample = sample,
    dist_measure = dist_measure,
    use_sample_weights = use_sample_weights,
    main = main,
    ...)
  attr(r, "plot") <- "sVAT"
  invisible(r)
}

#' @rdname VAT
#' @export
siVAT <- function(x,
  upper_tri = TRUE,
  lower_tri = TRUE,
  sample = 1000,
  dist_measure = "euclidean",
  use_sample_weights = 500,
  main = "siVAT plot",
  ...) {
  sample <- .mmrs_sample(sample, dist_measure)
  r <- iVAT(x,
    upper_tri = upper_tri,
    lower_tri = lower_tri,
    sample = sample,
    dist_measure = dist_measure,
    use_sample_weights = use_sample_weights,
    main = main,
    ...)
  attr(r, "plot") <- "siVAT"
  invisible(r)
}

## sVAT/siVAT: a single number is the size of an MMRS sample. NULL, a take
## vector or a function are used as is.
.mmrs_sample <- function(sample, dist_measure) {
  if (is.numeric(sample) && length(sample) == 1L && !is.na(sample))
    return(function(x) sample_mmrs(x, sample, dist_measure = dist_measure))
  sample
}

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
    message("Sample weights are not used to speed up plotting. ",
      "Use 'use_sample_weights = TRUE' to use proportional cell sizes.")
    return(FALSE)
  }
  TRUE
}

## Use the weights of the sampled objects for pimage() unless the user
## specified the argument weight. use_sample_weights is a logical (see .use_sample_weights()).
.weight_dots <- function(dots, weight, use_sample_weights = TRUE) {
  if (!use_sample_weights)
    weight <- NULL
  if (!"weight" %in% names(dots))
    dots["weight"] <- list(weight)
  dots
}
