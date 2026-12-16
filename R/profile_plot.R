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
#'   is not part of this function. It is available as [VATdt()].
#'
#' @family plots
#'
#' @inheritParams plot_params
#' @param order the order used for the profile: the name of a
#' seriation method for distance matrices (see [list_seriation_methods()]),
#' `TRUE` (default method), `FALSE` (identity), a function that
#' creates the order from a `dist` object, or an existing order (e.g., a
#' [ser_permutation_vector] or an integer vector). See [find_order()].
#' @param type what type of plot should be drawn: `"h"` draws vertical lines
#' (histogram-like, makes the spikes easy to see) and `"l"` draws a
#' line. See the argument `type` in [graphics::plot()].
#' @param ... further arguments are passed on to [graphics::plot()]. For
#' example, `log = "y"` shows the profile on a logarithmic scale. For
#' `ggprofile_plot()`, they are passed on to [ggplot2::geom_linerange()]
#' (`type = "h"`) or [ggplot2::geom_line()] (`type = "l"`), e.g., `color` or
#' `linewidth`. Use [ggplot2::scale_y_log10()] for a logarithmic scale.
#'
#' @details Sampling (argument `sample`) is only used if `order` is created by
#' seriation (not for an existing order).
#'
#' If the sample has weights (e.g., from [sample_kmeans()]) and the
#' weights are not all equal, `profile_plot()` draws the width of each bar (or
#' the spacing of the line points) proportional to the weight of the object, so
#' the x-axis shows the number of represented objects.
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
#' If the sample has weights that are not all equal (see [sample_methods]),
#' `weight` (the weights of the used objects in their original order) is also
#' returned.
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
#' Bezdek, J.C. and Hathaway, R.J. (2002): VAT: a tool for visual
#' assessment of (cluster) tendency. _Proceedings of the 2002
#' International Joint Conference on Neural Networks (IJCNN '02),_ Volume: 3,
#' 2225--2230.
#'
#' Hahsler, M. and Hornik, K. (2011): Dissimilarity plots: A visual
#' exploration tool for partitional clustering. _Journal of Computational
#' and Graphical Statistics,_ **20**(2), 335--354.
#' \doi{10.1198/jcgs.2010.09139}
#'
#' @examples
#' set.seed(2)
#'
#' # four clusters in random order
#' x <- create_mixture_data(400, k = 4, sd = .5)
#' plot(x, col = attr(x, "id"), asp = 1)
#'
#' # Spikes in the profile mark the borders between the 4 clusters shown as 
#' # valleys. The plot returns the used order which can be used in other plots. 
#' o <- profile_plot(x)
#' o
#' 
#' order_plot(x, order = o)
#' 
#' # Use a line
#' profile_plot(x, type = "l")
#' 
#' # Use cophenetic distances
#' profile_plot(x, dist_measure = dist_cophenetic)
#' profile_plot(x, dist_measure = 
#'                 function(x) dist_cophenetic(x, hclust_method = "complete"))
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
#' # With sampling. Bars are resized depending on the sampled points represent
#' profile_plot(x, sample = \(x) sample_mmrs(x, size = 20))
#' 
#' @export
profile_plot <- function(x,
  order = "GW_single",
  type = c("h", "l"),
  sample = 1000,
  dist_measure = "euclidean",
  use_sample_weights = TRUE,
  main = "Seriation profile plot",
  sub = NULL,
  ...) {
  type <- match.arg(type)

  r <- .profile_data(x, order = order, sample = sample,
    dist_measure = dist_measure)
  p <- r$profile

  args <- list(...)
  defaults <- list(
    xlab = "Position in the order",
    ylab = "Reachability distance",
    main = main
  )
  args <- c(args, defaults[setdiff(names(defaults), names(args))])
  # weights are in the original order of the objects
  w <- if (use_sample_weights && !is.null(r$weight)) r$weight[as.integer(r$order)] else NULL
  if (is.null(w)) {
    do.call(graphics::plot, c(list(x = seq_along(p), y = p, type = type), args))
  } else {
    # bar width is proportional to the weight of the object
    if (is.null(args$xlab) || identical(args$xlab, defaults$xlab))
      args$xlab <- "Position in the order (width = number of represented objects)"
    right <- cumsum(w)
    mid <- right - w / 2
    do.call(graphics::plot, c(list(x = mid, y = p, type = "n",
      xlim = c(0, sum(w))), args[setdiff(names(args), "xlim")]))
    if (type == "h") {
      ok <- !is.na(p)
      graphics::rect(right[ok] - w[ok], 0, right[ok], p[ok],
        col = if (is.null(args$col)) "black" else args$col, border = NA)
    } else
      graphics::lines(mid, p, col = if (is.null(args$col)) "black" else args$col)
  }

  if (is.null(sub))
    sub <- .profile_sub(r$dist_measure, get_method(r$order))
  if (!is.null(sub) && any(nzchar(sub)))
    graphics::mtext(sub, side = 3, line = 0.4, cex = 0.85)

  invisible(.plot_order(r[c("order", "profile", "sample", "dist_measure",
    "weight")[c(TRUE, TRUE, TRUE, TRUE, !is.null(w))]],
    "profile_plot", r, r$dist_measure))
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
  dist_measure = "euclidean") {
  .profile_data(x, order = order, sample = sample,
    dist_measure = dist_measure)$profile
}

## order, sampled objects and profile for profile_plot() and profile_values()
.profile_data <- function(x, order, sample, dist_measure) {
  # sampling is only used if the order is created by seriation
  # an order that is the result of a plot of a sample (e.g., sVAT()) also gives
  # the sample (and the weights)
  n <- if (inherits(x, "dist")) attr(x, "Size") else nrow(x)
  order_sample <- if (.order_needs_seriation(order)) NULL else
    .order_sample(order, n)
  s <- .dissplot_input(x, sample = if (.order_needs_seriation(order)) sample else
    order_sample, dist_measure = dist_measure)
  d <- s$x
  weight <- s$weight
  # weights of an existing order that is the result of a plot (e.g., VAT())
  if (!.order_needs_seriation(order) && is.null(order_sample))
    weight <- .order_weight(order, attr(d, "Size"))
  o <- .find_order_vector(order, d)
  method <- attr(o, "method")
  o <- as.integer(o)

  list(profile = .profile(d, o),
    order = .order_vector(o, attr(d, "Labels"), method = method),
    sample = .sample_index(s$take, attr(d, "Size")),
    dist_measure = .dist_label(x, dist_measure, d),
    weight = weight, n = s$n, sample_method = s$sample_method)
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
