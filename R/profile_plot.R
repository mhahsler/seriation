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

#' Profile Plot: Profile of a Seriation Order
#'
#' Plots the seriation profile of an order. 
#' The profile is defined as the distance between an object and the 
#' objects before it in the order. This distances are visualized as a 
#' bar chart.
#' 
#' For a seriation order, similar objects are close to each other in the
#' order. Visualizing the distance between ab object and its predecessors in the
#' order can show patterns (e.g., groups in the data). 
#' 
#' For each object in the
#' order, the distance to the closest of the `bandwidth` objects that come
#' directly before it in the order (by default only the previous object). 
#' 
#' Objects inside a compact cluster have small values (valleys). Moving on to
#' the next cluster requires a large step, so cluster borders show up as
#' spikes. The seriation profile is a 1D alternative to the
#' dissimilarity image shown by [dissplot()]. It scales to a much larger 
#' number of objects.
#' 
#' For a seriation order \eqn{\pi} of \eqn{n} objects, the seriation
#' profile value at position \eqn{i} is the distance to the nearest of the
#' \eqn{b} objects (the `bandwidth`) that come directly before it in the order:
#'
#' \deqn{p_i = \min_{\max(1, i-b) \le j < i} d(\pi_i, \pi_j), \; i = 2, \ldots, n,}{p_i = min_{max(1, i-b) <= j < i} d(pi_i, pi_j), i = 2, ..., n,}
#'
#' where \eqn{d} is the dissimilarity and \eqn{p_1} is undefined (`NA`).
#' With `bandwidth = 1` (default), \eqn{p_i} is the distance between
#' consecutive objects. With `bandwidth = Inf`, all earlier objects are used and
#' \eqn{p_i} is the distance to the closest object that comes earlier in the
#' order. The minimum can be replaced by another aggregation function
#' with `bandwidth_aggregation`: `mean` (average linkage-like, smoother and
#' similar to the band averages in VATdt) or `max` (complete linkage-like, shows
#' the extent of a cluster). Note that a border between clusters is then
#' elevated for the next `bandwidth` objects, and that the values of different
#' aggregations are not comparable.
#'
#' With `bandwidth_pairs = "window"`, the profile value at position \eqn{i}
#' aggregates not only the distances from object \eqn{i} to its predecessors,
#' but all pairwise distances among the `bandwidth + 1` objects in a window
#' centered on object \eqn{i} (the triangle of the distance matrix inside the
#' window): \eqn{\pi_{i - \lceil b/2 \rceil}, \ldots, \pi_{i + \lfloor b/2 \rfloor}}.
#' It measures how compact the window is instead of how far the new object is
#' from the previous objects. The window is centered so that a border between
#' clusters peaks at the border. This is smoother, but the border is blurred
#' over about `bandwidth` positions. At the ends of the order, the window is
#' truncated. With `bandwidth = 1`, both versions are the same (the first value
#' is `NA`).
#' 
#' A peak marks a jump of the order to a different cluster. A strong cluster
#' shows as a peak followed by a valley.
#'
#' The seriation profile can be calculated for any order, but it is only
#' informative for orders that place the objects of a cluster next to
#' each other (like the orders created by `"MST"`, `"OLO"`, `"GW"`, or `"TSP"`).
#' For orders that mix clusters, the seriation profile has many spikes. For data with low
#' clustering tendency, no clear peaks will be visible.
#' 
#' __Relationship to other methods:__
#' 
#' * OPTICS (Ankerst et al, 1999) produces a similar reachability plot.
#'   OPTIICS uses the reachability distance, arranges the objects by
#'   the order in which they are added by Prim's algorithm to the 
#'   minimum spanning tree (seriation method `"MST"`), 
#'   and creates a seriation profile with `bandwidth = Inf`.
#'   The seriation profile on distances with `bandwidth = Inf` 
#'   is equivalent to the
#'   reachability plot of OPTICS with `minPts = 2` (see
#'   [dbscan::optics()]), where valleys are clusters.
#' * VATdt (Hu, 2012) also traces
#'   the diagonal of the ordered dissimilarity matrix as 1D curves, but it
#'   differs in several ways. Its d-curve is computed from averages of
#'   the matrix values in bands around the diagonal and is processed with a
#'   set of fixed parameters, so the curve depends on band widths and
#'   smoothing. The seriation profile here uses by default a minimum over the
#'   `bandwidth` previous objects instead of averages and no smoothing, so single
#'   peaks are not averaged away. VATdt is tied to the VAT order, while the seriation
#'   profile can be computed for any seriation order. VATdt also includes an
#'   automatic procedure to find the number of clusters from the curve, which
#'   is not part of this function.
#'
#' @family plots
#'
#' @inheritParams plot_params
#' @param order the order used for the seriation profile: the name of a
#' seriation method for distance matrices (see [list_seriation_methods()]),
#' `TRUE` (default method), `FALSE` (identity), a function that
#' creates the order from a `dist` object, or an existing order (e.g., a
#' [ser_permutation_vector] or an integer vector). See [find_order()].
#' @param bandwidth the number of previous objects in the order that are
#' used. The profile value of an object is the aggregated 
#' by `bandwidth_aggregation`.
#' The default is 1. `Inf` uses all previous objects (similar to the
#' reachability plot of OPTICS). 
#' @param bandwidth_aggregation the function (or its name) used
#' to combine the distances into the profile
#' value. The default is `min`. Other useful choices are `mean`,
#' `median` and `max`. It is called with a numeric vector of distances and needs to
#' return a single number.
#' @param bandwidth_pairs which distances are aggregated for each object:
#' `"previous"` (default) uses the distances from the object to the
#' `bandwidth` objects before it. `"window"` uses all pairwise distances among
#' the `bandwidth + 1` objects in a window centered on the object (truncated at
#' the ends of the order). The window version needs a finite `bandwidth`, takes
#' \eqn{O(n b^2)} time and makes only sense for aggregations like `mean`,
#' `median` or `max` (a warning is given for `min`, since the smallest of many
#' pairwise distances is not informative).
#' @param type what type of plot should be drawn: `"h"` draws vertical lines
#' (histogram-like, makes the spikes easy to see) and `"l"` draws a
#' line. See the argument `type` in [graphics::plot()].
#' @param mark_jumps `NULL` (default) or a number. Profile values (distances)
#' larger than `mark_jumps` are shown in red. 
#' The same threshold can be used in [order_plot()] to mark
#' the corresponding jumps along the path.
#' @param ... further arguments are passed on to [graphics::plot()]. For
#' example, `log = "y"` shows the seriation profile on a logarithmic scale. For
#' `ggprofile_plot()`, they are passed on to [ggplot2::geom_linerange()].
#'
#' @details Sampling (argument `sample`) is only used if `order` is created by
#' seriation (not for an existing order).
#' An existing order of a sample can be used with `sample` set to the sampled
#' objects (a vector with the rows of `x`, in the same order as the objects in
#' `order` before it is applied, e.g., the result of [sample_mmrs()]; see
#' [extend_order()]).
#'
#' If the sample has weights (e.g., from [sample_kmeans()]) and the
#' weights are not all equal, `profile_plot()` draws the width of each bar (or
#' the spacing of the line points) proportional to the weight of the object, so
#' the x-axis shows the number of represented objects.
#'
#' @returns `profile_plot()` returns invisibly a list with the elements
#' `order` (the order used as indices), `profile` (heights of the bars),
#' `dist_measure`,
#' and `sample` (the row numbers of the objects in `x` that were used)
#' If the sample has weights
#' `weight` is also returned.
#' 
#' `ggprofile_plot()` returns a [ggplot2::ggplot()] object. 
#' 
#' `profile_values()`
#' returns only the seriation profile as a numeric vector.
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
#' x <- create_mixture_data(300, k = 4, 
#'       size = c(2, 2, 1, 1), sd = 2, outliers = 20)
#' plot(x, col = attr(x, "id") + 1, asp = 1)
#'
#' # Spikes in the seriation profile show the borders 
#' # between the 4 clusters shown as valleys. 
#' # The plot returns the used order which can be used in other plots. 
#' o <- profile_plot(x)
#' o
#' 
#' # Mark distances larger than 5 in red 
#' profile_plot(x, order = o, mark_jumps = 5)
#'
#' # Order plot can show the jumps. Note that it shows any jump,
#' # not just distances to any points before in the order.  
#' order_plot(x, order = o, mark_jumps = 5)
#' 
#' # The order also contains the order as a vector and a reordered dendrogram
#' str(get_order(o))
#' plot(get_hclust(o), labels = FALSE)
#' 
#' # Smooth the profile: median distances to the previous 10 objects using lines
#' profile_plot(x, order = o, type = "l", bandwidth = 10)
#'
#' # Use the median instead of the min
#' profile_plot(x, o, type = "l",  bandwidth = 10, 
#'              bandwidth_aggregation = median)
#'
#' # Use the geometric mean
#' profile_plot(x, o, type = "l", bandwidth = 10, 
#'              bandwidth_aggregation = \(x)  exp(mean(log(x))))
#'
#' # Average of all pairwise distances in a window centered on each object
#' # (compactness of the window)
#' profile_plot(x, o, type = "l", bandwidth = 5, 
#'              bandwidth_aggregation = mean, bandwidth_pairs = "window")
#' 
#' # Using cophenetic distances can make the clusters more visible
#' profile_plot(x, o, dist_measure = \(x)
#'   cophenetic(hclust(dist(x), method = "complete")),
#'   mark_jumps = 20)
#'
#' # Visualize TSP order
#' o <- profile_plot(x, order = "TSP")
#' order_plot(x, order = o, mark_jumps = 3)
#'
#' # Use the MST order of OPTICS
#' profile_plot(x, order = \(d) seriate(d, "MST",
#'   control = list(start = 1L, ties = "lower_id")), bandwidth = Inf)
#'
#' if (require("dbscan")) {
#' # Equivalent to: 
#' plot(dbscan::optics(x, minPts = 2))
#' 
#' ### Use reachability distances: seriation's MST only works with symmetric 
#' # distances, so we use only the upper triangle here.
#' profile_plot(x,
#'   order = \(d) seriate(d, "MST",
#'     control = list(start = 1L, ties = "lower_id")),
#'   bandwidth = Inf,
#'   dist_measure = \(x)
#'     as.dist(dbscan::reachdist(x, minPts = 5), upper = TRUE))
#' 
#' # the plot is comparable to the reachability plot from OPTICS which uses
#' # the asymmetric measure which results in a different cluster order.
#' plot(dbscan::optics(x, minPts = 5))
#' }
#'
#' # With sampling. Bars are resized depending on the sampled points represent
#' set.seed(1234)
#' o <- profile_plot(x, sample = \(x) sample_mmrs(x, size = 20),
#'                   mark_jumps = 10)
#' order_plot(x, o, mark_jumps = 10)
#' order_plot(x, o, mark_jumps = 10, 
#'            jump_args = list(col = NULL), 
#'            show_direction = FALSE) 
#' @export
profile_plot <- function(x,
  order = "GW_single",
  bandwidth = 1,
  bandwidth_aggregation = min,
  bandwidth_pairs = c("previous", "window"),
  type = c("h", "l"),
  mark_jumps = NULL,
  sample = 1000,
  dist_measure = "euclidean",
  use_sample_weights = TRUE,
  main = "Seriation profile",
  sub = NULL,
  ...) {
  type <- match.arg(type)
  bandwidth_pairs <- match.arg(bandwidth_pairs)
  ylab <- .profile_ylab(bandwidth, substitute(bandwidth_aggregation),
    bandwidth_aggregation, bandwidth_pairs)

  r <- .profile_data(x, order = order, sample = sample,
    dist_measure = dist_measure, bandwidth = bandwidth,
    bandwidth_aggregation = bandwidth_aggregation,
    bandwidth_pairs = bandwidth_pairs)
  p <- r$profile
  jump <- .profile_jump(p, mark_jumps)

  args <- .check_dots(list(...), .known_plot_args())
  defaults <- list(
    xlab = "Position in the order",
    ylab = ylab,
    main = main
  )
  args <- c(args, defaults[setdiff(names(defaults), names(args))])
  # weights are in the original order of the objects
  w <- if (use_sample_weights && !is.null(r$weight)) r$weight[as.integer(r$order)] else NULL
  if (is.null(w)) {
    do.call(graphics::plot, c(list(x = seq_along(p), y = p, type = type), args))
    if (any(jump)) {
      if (type == "h")
        graphics::segments(which(jump), 0, which(jump), p[jump], col = "red")
      else
        graphics::points(which(jump), p[jump], col = "red", pch = 16)
    }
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
      if (any(jump))
        graphics::rect(right[jump] - w[jump], 0, right[jump], p[jump],
          col = "red", border = NA)
    } else {
      graphics::lines(mid, p, col = if (is.null(args$col)) "black" else args$col)
      if (any(jump))
        graphics::points(mid[jump], p[jump], col = "red", pch = 16)
    }
  }

  if (is.null(sub))
    sub <- .profile_sub(r$dist_measure, get_method(r$order))
  if (!is.null(sub) && any(nzchar(sub)))
    graphics::mtext(sub, side = 3, line = 0.4, cex = 0.85)

  # the order in the form of the result of seriate()
  r$order <- r$order_result
  invisible(.plot_order(r[c("order", "profile", "sample", "dist_measure",
    "weight")[c(TRUE, TRUE, TRUE, TRUE, !is.null(w))]],
    "profile_plot", r, r$dist_measure))
}

#' @rdname profile_plot
#' @export
ggprofile_plot <- function(x,
  order = "GW_single",
  bandwidth = 1,
  bandwidth_aggregation = min,
  bandwidth_pairs = c("previous", "window"),
  type = c("h", "l"),
  mark_jumps = NULL,
  sample = 1000,
  dist_measure = "euclidean",
  ...) {
  check_installed("ggplot2")
  type <- match.arg(type)
  bandwidth_pairs <- match.arg(bandwidth_pairs)
  ylab <- .profile_ylab(bandwidth, substitute(bandwidth_aggregation),
    bandwidth_aggregation, bandwidth_pairs)

  p <- profile_values(x, order = order, bandwidth = bandwidth,
    bandwidth_aggregation = bandwidth_aggregation,
    bandwidth_pairs = bandwidth_pairs, sample = sample,
    dist_measure = dist_measure)
  df <- data.frame(position = seq_along(p), profile = p)
  df <- df[!is.na(df$profile), , drop = FALSE]
  jump <- .profile_jump(df$profile, mark_jumps)

  dots <- .check_dots(list(...), .known_geom_args(
    if (type == "h") ggplot2::GeomLinerange else ggplot2::GeomLine))
  g <- ggplot2::ggplot(df, ggplot2::aes(x = position, y = profile))
  g <- if (type == "h") {
    g + do.call(ggplot2::geom_linerange,
      c(list(ggplot2::aes(ymin = 0, ymax = profile)), dots))
  } else {
    g + do.call(ggplot2::geom_line, dots)
  }
  if (any(jump))
    g <- g + if (type == "h")
      ggplot2::geom_linerange(ggplot2::aes(ymin = 0, ymax = profile),
        data = df[jump, , drop = FALSE], color = "red")
    else
      ggplot2::geom_point(data = df[jump, , drop = FALSE], color = "red")

  g + ggplot2::labs(x = "Position in the order",
      y = ylab) +
    ggplot2::theme_minimal()
}

#' @rdname profile_plot
#' @export
profile_values <- function(x,
  order = "GW_single",
  bandwidth = 1,
  bandwidth_aggregation = min,
  bandwidth_pairs = c("previous", "window"),
  sample = 1000,
  dist_measure = "euclidean") {
  bandwidth_pairs <- match.arg(bandwidth_pairs)
  .profile_data(x, order = order, sample = sample,
    dist_measure = dist_measure, bandwidth = bandwidth,
    bandwidth_aggregation = bandwidth_aggregation,
    bandwidth_pairs = bandwidth_pairs)$profile
}

## order, sampled objects and profile for profile_plot() and profile_values()
.profile_data <- function(x, order, sample, dist_measure, bandwidth = 1,
  bandwidth_aggregation = min, bandwidth_pairs = "previous") {
  .check_bandwidth(bandwidth)
  bandwidth_aggregation <- match.fun(bandwidth_aggregation)
  if (bandwidth_pairs == "window" && is.infinite(bandwidth))
    stop("'bandwidth_pairs = \"window\"' needs a finite 'bandwidth'.")
  if (bandwidth_pairs == "window" && bandwidth > 1 &&
      identical(bandwidth_aggregation, min))
    warning("The minimum of all pairwise distances in the window is not ",
      "informative. Use 'bandwidth_aggregation' = mean, median or max.",
      call. = FALSE)
  # sampling is only used if the order is created by seriation
  # an order that is the result of a plot of a sample (e.g., VAT()) also gives
  # the sample (and the weights)
  n <- if (inherits(x, "dist")) attr(x, "Size") else nrow(x)
  order_sample <- .order_sample_arg(order, sample, n)
  # distances are only calculated if they are needed: for data with a given
  # order, only the distances close to the diagonal (within the bandwidth)
  no_dist <- .dist_not_needed(x, order, dist_measure)
  if (no_dist) {
    s <- .sample_data(x, NULL, order_sample)
    xs <- s$x
    d <- NULL
    n_used <- nrow(xs)
    labels <- rownames(xs)
    dist_label <- .dist_label_data(xs, dist_measure)
  } else {
    s <- .dissplot_input(x, sample = if (.order_needs_seriation(order)) sample else
      order_sample, dist_measure = dist_measure)
    d <- s$x
    n_used <- attr(d, "Size")
    labels <- attr(d, "Labels")
    dist_label <- .dist_label(x, dist_measure, d)
  }
  weight <- s$weight
  # weights of an existing order that is the result of a plot (e.g., VAT())
  if (!.order_needs_seriation(order) && is.null(order_sample))
    weight <- .order_weight(order, n_used)
  o <- .find_order_vector(order, d, n_used)
  method <- attr(o, "method")
  ser <- attr(o, "ser")
  o <- as.integer(o)

  profile <- if (no_dist)
    .profile_blocks(xs, o, dist_measure, bandwidth, bandwidth_aggregation,
      bandwidth_pairs)
  else
    .profile(d, o, bandwidth, bandwidth_aggregation, bandwidth_pairs)

  list(profile = profile,
    order = .order_vector(o, labels, method = method),
    order_result = .order_result(ser, o, labels, method = method),
    sample = .sample_index(s$take, n_used),
    dist_measure = dist_label,
    weight = weight, n = s$n, sample_method = s$sample_method)
}

## Profile of data in the given order without calculating all distances. The
## distances are calculated for overlapping blocks of consecutive objects in the
## order. The blocks overlap by the bandwidth so that all objects in the window
## are in the block. Needs O(n * (block + bandwidth)) distances. All distances
## are needed (and calculated) for a very large or infinite bandwidth.
.profile_blocks <- function(x, o, dist_measure, bandwidth = 1,
  aggregation = min, pairs = "previous", block = 1000L) {
  .check_bandwidth(bandwidth)
  n <- length(o)
  if (n < 2L)
    return(rep(NA_real_, n))
  b <- floor(bandwidth)
  if (is.infinite(b) || b + block >= n)
    return(.profile(.dist_data(x, dist_measure), o, bandwidth, aggregation,
      pairs))

  p <- rep(NA_real_, n)
  # a centered window also needs the objects after the position
  ahead <- if (pairs == "window") floor(b / 2) else 0
  block <- max(block, 2L * b)
  done <- 0L  # positions 1..done are finished
  while (done < n) {
    a <- max(1L, done + 1L - b)
    e <- min(n, a + b + block - 1L)
    d <- .dist_data(x[o[a:e], , drop = FALSE], dist_measure)
    pb <- .profile(d, seq_len(e - a + 1L), b, aggregation, pairs)
    last <- if (e == n) n else e - ahead
    keep <- (done + 1L):last
    p[keep] <- pb[keep - a + 1L]
    done <- last
  }
  p
}

## y axis label: "Distance" and, if more than 1 previous object is used, the
## bandwidth and the aggregation, e.g., "Distance (bandwidth 10, median)".
## expr is the unevaluated argument bandwidth_aggregation and f its value.
.profile_ylab <- function(bandwidth, expr, f, pairs = "previous") {
  if (!is.numeric(bandwidth) || length(bandwidth) != 1L || is.na(bandwidth) ||
      bandwidth <= 1)
    return("Distance")
  name <- if (is.character(f)) f[1L]
    else if (is.name(expr) || (is.call(expr) && identical(expr[[1L]], as.name("::"))))
      paste(deparse(expr), collapse = "")
    else "custom"
  paste0("Distance (bandwidth ", format(bandwidth), ", ", name,
    if (pairs == "window") ", all pairs in centered window", "", ")")
}

.check_bandwidth <- function(bandwidth) {
  if (!is.numeric(bandwidth) || length(bandwidth) != 1L || is.na(bandwidth) ||
      bandwidth < 1)
    stop("'bandwidth' needs to be a single number >= 1 (or Inf).")
  invisible(bandwidth)
}

## Aggregated distance (default: minimum) of each object to the bandwidth
## objects directly before it in the order (Inf: all earlier objects). For
## pairs = "window", all pairwise distances among the bandwidth + 1 objects in
## a window centered on the object are aggregated (truncated at the ends).
## The first object has no earlier object (NA).
.profile <- function(d, o, bandwidth = 1, aggregation = min,
  pairs = "previous") {
  .check_bandwidth(bandwidth)
  aggregation <- match.fun(aggregation)
  n <- length(o)
  m <- as.matrix(d)[o, o, drop = FALSE]
  if (n < 2L)
    return(rep(NA_real_, n))

  if (identical(aggregation, min) && pairs == "previous") {
    p <- rep(Inf, n)
    # distance to the object k positions earlier (the k-th sub-diagonal)
    for (k in seq_len(min(floor(bandwidth), n - 1L))) {
      i <- (k + 1L):n
      p[i] <- pmin(p[i], m[cbind(i, i - k)])
    }
    p[is.infinite(p)] <- NA_real_
    return(unname(p))
  }

  if (pairs == "window") {
    # all pairwise distances among the bandwidth + 1 objects in a window
    # centered on the object (truncated at the ends of the order)
    b <- floor(bandwidth)
    p <- vapply(seq_len(n), function(i) {
      w <- max(1L, i - ceiling(b / 2)):min(n, i + floor(b / 2))
      if (length(w) < 2L)
        return(NA_real_)
      mw <- m[w, w, drop = FALSE]
      v <- aggregation(mw[upper.tri(mw)])
      if (length(v) != 1L || !is.numeric(v))
        stop("'bandwidth_aggregation' needs to return a single number.")
      as.numeric(v)
    }, numeric(1))
    return(unname(p))
  }

  p <- vapply(2:n, function(i) {
    v <- aggregation(m[i, max(1, i - floor(bandwidth)):(i - 1L)])
    if (length(v) != 1L || !is.numeric(v))
      stop("'bandwidth_aggregation' needs to return a single number.")
    as.numeric(v)
  }, numeric(1))
  c(NA_real_, unname(p))
}

## TRUE for the profile values that are larger than mark_jumps (NA is FALSE)
.profile_jump <- function(p, mark_jumps) {
  if (is.null(mark_jumps))
    return(rep(FALSE, length(p)))
  if (!is.numeric(mark_jumps) || length(mark_jumps) != 1L || is.na(mark_jumps))
    stop("'mark_jumps' needs to be NULL or a single number.")
  !is.na(p) & p > mark_jumps
}
