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
#' each other (like the orders created by `"MST_VAT"`, `"OLO"`, `"GW"`, or `"TSP"`).
#' For orders that mix clusters, the profile has many spikes. For data with low
#' clustering tendency, no clear peaks will be visible.
#' 
#' __Relationship to other methods:__
#' 
#' * OPTICS (Ankerst et al, 1999) produces similar cluster profiles. 
#'   If the order is created by method `"MST_VAT"` (the order used by [VAT()]), the profile contains the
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
#' @param order the order used for the profile: the name of a
#' seriation method for distance matrices (see [list_seriation_methods()]),
#' `TRUE` (default method), `FALSE` (identity), a function that
#' creates the order from a `dist` object, or an existing order (e.g., a
#' [ser_permutation_vector] or an integer vector). See [find_order()].
#' @param type what type of plot should be drawn: `"h"` draws vertical lines
#' (histogram-like, makes the spikes easy to see) and `"l"` draws a
#' line. See the argument `type` in [graphics::plot()].
#' @param sample integer; number of objects to sample for larger data sets
#' (`NULL` means no sampling). Sampling is only used if `order` is created
#' by seriation (not for an existing order).
#' @param sample_method `"random"` (default) draws a simple random sample.
#' `"mmrs"` uses maximin random sampling (see [sample_mmrs()]), which keeps outliers
#' and objects of small clusters in the sample, but over-represents sparse regions.
#' For data matrices, MMRS supports the distance measures `"euclidean"`, `"manhattan"`,
#' `"maximum"` and `"minkowski"`. `"kmeans"` uses the objects closest to the centers
#' of a k-means clustering (see [sample_kmeans()]). It only works for data
#' matrices with `dist_measure = "euclidean"`. `"d2"` uses D2 sampling
#' (see [sample_d2()]), a randomized version of maximin sampling; it supports the
#' same distance measures as MMRS.
#' @param dist_measure distance measure used if `x` is a data set. Either the
#' name of a measure supported by [stats::dist()] or a function that returns a
#' [dist] object for the rows of a data matrix.
#' @param main title of the plot created by `profile_plot()`. The ggplot2
#' version has no `main` argument: add a title with [ggplot2::labs()].
#' @param sub subtitle of the plot created by `profile_plot()` shown below the
#' title. The default `NULL` shows the distance measure and the seriation method
#' (e.g., "Euclidean distance · GW_single order"). Use `""` to show no subtitle.
#' @param ... further arguments are passed on to [graphics::plot()]. For
#' example, `log = "y"` shows the profile on a logarithmic scale. For
#' `ggprofile_plot()`, they are passed on to [ggplot2::geom_linerange()]
#' (`type = "h"`) or [ggplot2::geom_line()] (`type = "l"`), e.g., `color` or
#' `linewidth`. Use [ggplot2::scale_y_log10()] for a logarithmic scale.
#'
#' @returns `profile_plot()` returns invisibly a list with the elements
#' `order` (the order used as indices of the used objects; a
#' [ser_permutation_vector] with the object labels as names and the seriation
#' method, see `get_method()`),
#' `profile` (the heights of the bars: one value for each object in the order,
#' where the first value is `NA` since the first object has no earlier objects),
#' `dist_measure` (the name of the distance measure used: the name of the measure
#' for data, the method of a [dist] object, `"custom"` for a function or `"given"`
#' if the method of a [dist] object is not known),
#' and `sample` (the row numbers of the objects in `x` that were used, so
#' `sample[order]` is the order in terms of the rows of `x`; all rows if no
#' sample is used).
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
#' # valleys. The plot returns the used order which can be used in other plots. 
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
#' o <- profile_plot(x, order = "TSP")
#' order_plot(x, order = o)
#'
#' # Use the MST order of OPTICS
#' profile_plot(x, order = "MST_OPTICS")
#' # Equivalent to: plot(dbscan::optics(x, minPts = 2))
#'
#' if (require("dbscan")) {
#' ### Reachability distance is not symmetric and a matrix
#' # rd(o, q) = max(core(o), d(o, q))
#' reachability_dist <- function(x, minPts = 4) {
#'   d  <- as.matrix(dist(x))
#'   cd <- matrix(dbscan::coredist(x, minPts), nrow = nrow(d), ncol = ncol(d))
#'   pmax(d, cd)
#' }
#' 
#' # seriation's MST only works with symmetric distances, so we use only the 
#' # upper triangles.
#' profile_plot(x, order = "MST_OPTICS", dist_measure = function(x)
#'         as.dist(reachability_dist(x, minPts = 5), upper = TRUE))
#' 
#' # the plot is comparable to the reachability plot from OPTICS which uses
#' # the whole matrix
#' plot(dbscan::optics(x, minPts = 5))
#' }
#' 
#' @export
profile_plot <- function(x,
  order = "GW_single",
  type = c("h", "l"),
  sample = 1000,
  dist_measure = "euclidean",
  sample_method = "random",
  main = "Seriation profile plot",
  sub = NULL,
  ...) {
  type <- match.arg(type)

  r <- .profile_data(x, order = order, sample = sample,
    dist_measure = dist_measure,
    sample_method = sample_method)
  p <- r$profile

  args <- list(...)
  defaults <- list(
    xlab = "Position in the order",
    ylab = "Reachability distance",
    main = main
  )
  args <- c(args, defaults[setdiff(names(defaults), names(args))])
  do.call(graphics::plot, c(list(x = seq_along(p), y = p, type = type), args))

  if (is.null(sub))
    sub <- .profile_sub(r$dist_measure, get_method(r$order))
  if (!is.null(sub) && any(nzchar(sub)))
    graphics::mtext(sub, side = 3, line = 0.4, cex = 0.85)

  invisible(r[c("order", "profile", "sample", "dist_measure")])
}

#' @rdname profile_plot
#' @export
ggprofile_plot <- function(x,
  order = "GW_single",
  type = c("h", "l"),
  sample = 1000,
  dist_measure = "euclidean",
  sample_method = "random",
  ...) {
  check_installed("ggplot2")
  type <- match.arg(type)

  p <- profile_values(x, order = order, sample = sample,
    dist_measure = dist_measure, sample_method = sample_method)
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
      y = "Reachability distance") +
    ggplot2::theme_minimal()
}

#' @rdname profile_plot
#' @export
profile_values <- function(x,
  order = "GW_single",
  sample = 1000,
  dist_measure = "euclidean",
  sample_method = "random") {
  .profile_data(x, order = order, sample = sample,
    dist_measure = dist_measure,
    sample_method = sample_method)$profile
}

## order, sampled objects and profile for profile_plot() and profile_values()
.profile_data <- function(x, order, sample, dist_measure,
  sample_method = "random") {
  # sampling is only used if the order is created by seriation
  s <- .dissplot_input(x, sample = if (.order_needs_seriation(order)) sample else NULL,
    dist_measure = dist_measure,
    sample_method = sample_method)
  d <- s$x
  o <- .find_order_vector(order, d)
  method <- attr(o, "method")
  o <- as.integer(o)

  list(profile = .profile(d, o),
    order = .order_vector(o, attr(d, "Labels"), method = method),
    sample = .sample_index(s$take, attr(d, "Size")),
    dist_measure = .dist_label(x, dist_measure, d))
}

## Subtitle with the distance measure and the seriation method (separated by a
## middle dot).
.profile_sub <- function(dist_measure, method = NULL) {
  paste(.dist_label_sub(dist_measure),
    if (is.null(method)) "given order" else paste(method, "order"),
    sep = " \u00b7 ")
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
