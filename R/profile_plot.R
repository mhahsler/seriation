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

#' Profile Plot: A 1D View of the Cluster Structure in a Seriation Order
#'
#' Plots for each object in a seriation order the distance to the closest
#' object that comes earlier in the order. Objects inside a compact cluster
#' have small values. Moving on to the next cluster requires a large step, so
#' cluster borders show up as spikes. The profile is a 1D alternative to the
#' dissimilarity image shown by [dissplot()] or [VAT()] where clusters are
#' dark blocks along the diagonal.
#' 
#' For a seriation order \eqn{\pi} of \eqn{n} objects, the profile value at
#' position \eqn{i} is the distance to the nearest object that comes earlier
#' in the order:
#'
#' \deqn{p_i = \min_{j < i} d(\pi_i, \pi_j), \; i = 2, \ldots, n,}{p_i = min_{j < i} d(pi_i, pi_j), i = 2, ..., n,}
#'
#' where \eqn{d} is the dissimilarity and \eqn{p_1} is undefined (`NA`).
#' A peak marks a jump of the order to a different cluster. A strong cluster
#' shows as a peak followed by a valley.
#'
#' The profile can be calculated for any order, but it is only
#' informative for orders that place the objects of a cluster next to
#' each other (like the orders created by `"MST"`, `"OLO"`, `"GW"`, or `"TSP"`).
#' For orders that mix clusters, the profile has many spikes. For data with low
#' clustering tendency, no clear peaks will be visible.
#' 
#' __Relationship to other methods:__
#' 
#' * OPTICS (Ankerst et al, 1999) produces similar cluster profiles. 
#'   If the order is created by method `"MST"` (the order used by [VAT()]), the profile contains the
#'   weights of the edges of the minimum spanning tree in the order they
#'   are added by Prim's algorithm. Cutting the largest of these edges results in
#'   single-link clusters. The profile is equivalent to the reachability plot of
#'   OPTICS (Ankerst et al, 1999) with `minPts = 2` (see
#'   [dbscan::optics()]), where valleys are clusters.
#' * VATdt (Hu, 2012) also traces
#'   the diagonal of the ordered dissimilarity matrix as 1D curves, but it
#'   differs in several ways. Its d-curve is computed from averages of
#'   the matrix values in bands around the diagonal and is processed with a
#'   set of fixed parameters, so the curve depends on band widths and
#'   smoothing. The profile here uses no bands and no parameters: it is the
#'   exact distance to the nearest earlier object, so single peaks are not
#'   averaged away. VATdt is tied to the VAT order, while the profile
#'   can be computed for any seriation order. VATdt also includes an
#'   automatic procedure to find the number of clusters from the curve, which
#'   is not part of this function.
#'
#' @family plots
#'
#' @param x a \code{dist} object or a data set (a data matrix or a data.frame
#' with objects as rows). For a data set, the distances between objects are
#' calculated internally using `dist_measure` (after sampling, see `sample`).
#' Note that only objects of class [dist] are interpreted as distances.
#' @param order the order used for the profile. Either the name of a
#' seriation method for distance matrices (see [list_seriation_methods()]),
#' or an existing order as a [ser_permutation_vector],
#' [ser_permutation] or an integer vector with the order of the objects.
#' @param type what type of plot should be drawn: `"h"` draws vertical lines
#' (histogram-like, makes the spikes easy to see) and `"l"` draws a
#' line. See the argument `type` in [graphics::plot()].
#' @param sample integer; number of objects to sample for larger data sets
#' (`NULL` means no sampling). Sampling is only used if `order` is the name of
#' a seriation method.
#' @param dist_measure distance measure used if `x` is a data set. Either the
#' name of a measure supported by [stats::dist()] or a function that returns a
#' [dist] object for the rows of a data matrix.
#' @param main title of the plot created by `profile_plot()`. The ggplot2
#' version has no `main` argument: add a title with [ggplot2::labs()].
#' @param ... further arguments are passed on to [graphics::plot()]. For
#' example, `log = "y"` shows the profile on a logarithmic scale. For
#' `ggprofile_plot()`, they are passed on to [ggplot2::geom_linerange()]
#' (`type = "h"`) or [ggplot2::geom_line()] (`type = "l"`), e.g., `color` or
#' `linewidth`. Use [ggplot2::scale_y_log10()] for a logarithmic scale.
#'
#' @returns `profile_plot()` returns invisibly a list with the elements
#' `profile` (the heights of the bars: one value for each object in the order,
#' where the first value is `NA` since the first object has no earlier objects),
#' `order` (the order used, as indices of the used objects), and `sample` (the
#' row numbers of the objects in `x` that were used, so `sample[order]` is the
#' order in terms of the rows of `x`; all rows if no sample is used).
#' `ggprofile_plot()` returns a [ggplot2::ggplot()] object. `profile_values()`
#' returns only the profile as a numeric vector.
#'
#' @author Michael Hahsler
#' @references
#' Hu, Y. (2012): VATdt: Visual Assessment of Cluster Tendency Using
#' Diagonal Tracing. _American Journal of Computational Mathematics,_
#' **2**(1), 27--41. \doi{10.4236/ajcm.2012.21004}
#'
#' Ankerst, M., Breunig, M. M., Kriegel, H. P., and Sander, J. (1999):
#' OPTICS: Ordering Points To Identify the Clustering Structure.
#' _ACM SIGMOD Record,_ **28**(2), 49--60.
#' \doi{10.1145/304181.304187}
#'
#' @examples
#' set.seed(2)
#' 
#' n <- 400
#'
#' x <- cbind(
#'  x = runif(4, 0, 1) + rnorm(n, sd = 0.1),
#'  y = runif(4, 0, 1) + rnorm(n, sd = 0.1)
#' )
#'
#' plot(x, col=rep(1:4, times = 100), asp = 1)
#'
#' # Spikes in the profile mark the borders between the 4 clusters shown as 
#' # valleys
#' o <- profile_plot(x)
#' order_plot(x, order = o)
#' 
#' # Use a line
#' profile_plot(x, type = "l")
#' 
#' # Use cophenetic distances
#' profile_plot(x, dist_measure = cophenetic_dist)
#' profile_plot(x, dist_measure = 
#'                 function(x) cophenetic_dist(x, hclust_method = "complete"))
#'
#' # Use the MST order
#' # Equivalent to: plot(dbscan::optics(x, minPts = 2))
#' profile_plot(x, order = "MST")
#'
#' # dbscan's mutual-reachability distance + MST = OPTICS
#' if (require("dbscan")) {
#' profile_plot(x, order = "MST", dist_measure = function(x)
#'         dbscan::mrdist(x, minPts = 5))
#' }
#' @export
profile_plot <- function(x,
  order = "GW_single",
  type = c("h", "l"),
  sample = 1000,
  dist_measure = "euclidean",
  main = "Cluster profile plot",
  ...) {
  type <- match.arg(type)

  r <- .profile_data(x, order = order, sample = sample,
    dist_measure = dist_measure)
  p <- r$profile

  args <- list(...)
  defaults <- list(
    xlab = "Position in the order",
    ylab = "Distance to the nearest earlier object",
    main = main
  )
  args <- c(args, defaults[setdiff(names(defaults), names(args))])
  do.call(graphics::plot, c(list(x = seq_along(p), y = p, type = type), args))

  invisible(r)
}

#' @rdname profile_plot
#' @export
ggprofile_plot <- function(x,
  order = "GW_single",
  type = c("h", "l"),
  sample = 1000,
  dist_measure = "euclidean",
  ...) {
  check_installed("ggplot2")
  type <- match.arg(type)

  p <- profile_values(x, order = order, sample = sample,
    dist_measure = dist_measure)
  df <- data.frame(position = seq_along(p), profile = p)
  df <- df[!is.na(df$profile), , drop = FALSE]

  # for CRAN tests
  position <- profile <- NULL
  g <- ggplot2::ggplot(df, ggplot2::aes(x = position, y = profile))
  g <- if (type == "h") {
    g + do.call(ggplot2::geom_linerange,
      c(list(ggplot2::aes(ymin = 0, ymax = profile)), list(...)))
  } else {
    g + do.call(ggplot2::geom_line, list(...))
  }

  g + ggplot2::labs(x = "Position in the order",
      y = "Distance to the nearest earlier object") +
    ggplot2::theme_minimal()
}

#' @rdname profile_plot
#' @export
profile_values <- function(x,
  order = "GW_single",
  sample = 1000,
  dist_measure = "euclidean") {
  .profile_data(x, order = order, sample = sample,
    dist_measure = dist_measure)$profile
}

## order, sampled objects and profile for profile_plot() and profile_values()
.profile_data <- function(x, order, sample, dist_measure) {
  if (is.character(order)) {
    if (length(order) != 1L)
      stop("'order' needs to be a single seriation method name or a permutation.")
    s <- .dissplot_input(x, sample = sample, dist_measure = dist_measure)
    d <- s$x
    o <- as.integer(get_order(seriate(d, method = order)))
  } else {
    s <- .dissplot_input(x, sample = NULL, dist_measure = dist_measure)
    d <- s$x
    o <- as.integer(get_order(order))
    if (length(o) != attr(d, "Size"))
      stop("The length of 'order' does not match the number of objects in 'x'.")
  }

  list(profile = .profile(d, o), order = o,
    sample = .sample_index(s$take, attr(d, "Size")))
}

## Distance of each object to the closest object earlier in the order.
## The first object has no earlier object (NA).
.profile <- function(d, o) {
  m <- as.matrix(d)[o, o, drop = FALSE]
  m[upper.tri(m, diag = TRUE)] <- Inf
  p <- apply(m, 1L, min)
  p[is.infinite(p)] <- NA_real_
  unname(p)
}
