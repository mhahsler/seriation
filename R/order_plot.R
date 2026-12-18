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

#' Order Plot: Show a Seriation Order in a 2D Projection of the Data
#'
#' Projects the objects into two dimensions and draws the seriation order as a
#' path through the projected objects. This shows how the order moves through
#' the data: a good order for clustered data visits all objects of a
#' cluster before it jumps to the next cluster, and a good order for data
#' along a curve follows the curve.
#'
#' The projection depends on the input:
#'
#' * For a data set (matrix or data.frame), the data are projected with
#'   principal component analysis ([stats::prcomp()]). Data with exactly two
#'   columns are plotted as they are.
#' * For a [dist] object, the objects are projected with classical
#'   multidimensional scaling ([stats::cmdscale()]).
#'
#' If the data are projected, the proportion of the variance explained by the
#' two dimensions is shown as the subtitle. For MDS, it is the proportion of the
#' sum of the positive eigenvalues that is covered by the first two
#' (see `GOF` in [stats::cmdscale()]). A low value means that the 2D plot
#' distorts the distances substantially, and the path may look worse than it is.
#' You can replace the subtitle with the argument `sub` (`ggorder_plot()`: add
#' [ggplot2::labs()]). No subtitle is shown for data with two columns.
#'
#' The path connecting the objects in the order is drawn with
#' [graphics::lines()]. 
#'
#' @family plots
#'
#' @inheritParams plot_params
#' @param order the order shown: the name of a seriation method for
#' distance matrices (see [list_seriation_methods()]), `TRUE` (default method),
#' `FALSE` (identity), a function that creates the order from a `dist` object,
#' or an existing order (e.g., a [ser_permutation_vector] or an integer vector).
#' See [find_order()].
#' @param line_args a list with additional arguments for [graphics::lines()]
#' (e.g., `col`, `lwd`, `lty`) used to draw the order. The default is a
#' red line. For `ggorder_plot()`, the list is passed on to
#' [ggplot2::geom_path()] (e.g., `color`, `linewidth`).
#' @param show_direction logical; show the direction of the order by marking the
#' first object with a circle and adding an arrow head to the last
#' step of the path pointing to the last object. Both use the color of the
#' path (red by default, see `line_args`).
#' @param ... further arguments are passed on to [graphics::plot()] which draws
#' the objects (e.g., `pch`, `col`, `main`). For `ggorder_plot()`, they are
#' passed on to [ggplot2::geom_point()] (e.g., `color`, `size`).
#'
#' @details Sampling (argument `sample`) is only used if `order` is created by
#' seriation (not for an existing order). The explained variance of a
#' projection is shown at the bottom of the plot.
#'
#' If the sample has weights (e.g., from [sample_kmeans()], see
#' [sample_methods]) and the weights are not all equal, `order_plot()` draws
#' each object with a symbol area proportional to its weight (`cex`; a `cex`
#' given in `...` is multiplied by this factor).
#'
#' @returns `order_plot()` returns invisibly a list with the elements
#' `order` (the order shown as row indices of `coordinates`; a
#' [ser_permutation_vector] with the object labels as names and the seriation
#' method, see `get_method()`),
#' `coordinates` (the 2D coordinates of the plotted objects, one row per object),
#' `sample` (the row numbers of the objects in `x` that were used, so
#' `sample[order]` is the order in terms of the rows of `x`; all rows if no
#' sample is used), and
#' `weight` (only if weights are used: the weights of the plotted objects),
#' `explained` (the proportion of explained variance, `NA` if the data are not
#' projected), and `dist_measure` (the name of the distance measure used: the
#' name of the measure for data, the method of a [dist] object, `"custom"` for a
#' function or `"given"` if the method of a [dist] object is not known).
#' `ggorder_plot()` returns a [ggplot2::ggplot()] object.
#'
#' @author Michael Hahsler
#'
#' @examples
#' set.seed(1234)
#' # three clusters in random order
#' x <- create_mixture_data(150, k = 3, sd = .5, outliers = 10)
#'
#' # Original randomized order
#' order_plot(x, order = "Identity")
#' 
#' # Data are plotted as they are (2 columns); the path visits one cluster
#' # after the other. The plot invisibly returns the found order.
#' o <- order_plot(x, order = "TSP")
#' str(o)
#'
#' # Distance matrix: the projection uses MDS
#' d <- dist(x)
#' order_plot(d, order = "OLO")
#'
#' # Use an existing order and change the line
#' o <- seriate(d, "GW")
#' order_plot(d, order = o, 
#'            line_args = list(col = "blue", lwd = 2, lty = 2))
#' 
#' # With sampling. Points are resized depending on the sampled points represent
#' order_plot(x, sample = \(x) sample_mmrs(x, size = 15))
#' @export
order_plot <- function(x,
  order = "GW_single",
  sample = 1000,
  dist_measure = "euclidean",
  line_args = NULL,
  show_direction = TRUE,
  use_sample_weights = TRUE,
  main = "Order plot",
  sub = NULL,
  ...) {
  r <- .order_plot_data(x, order, sample, dist_measure)
  if (!use_sample_weights)
    r$weight <- NULL
  coords <- r$coordinates
  o <- r$order

  args <- c(list(main = main), list(...))
  defaults <- list(xlab = r$xlab, ylab = r$ylab, pch = 19, col = "gray40")
  # sampled objects that represent several objects are drawn larger
  if (!is.null(r$weight))
    defaults$cex <- .weight_cex(r$weight)
  if (!is.null(r$weight) && !is.null(args$cex))
    args$cex <- args$cex * .weight_cex(r$weight)
  # the explained variance is shown at the bottom
  if (is.null(args$sub))
    args$sub <- .explained_subtitle(r$explained)
  args <- c(args, defaults[setdiff(names(defaults), names(args))])
  do.call(graphics::plot, c(list(x = coords[, 1L], y = coords[, 2L]), args))

  largs <- c(line_args, list(col = "red")[setdiff("col", names(line_args))])
  do.call(graphics::lines, c(list(x = coords[o, 1L], y = coords[o, 2L]), largs))
  if (show_direction) {
    graphics::points(coords[o[1L], 1L], coords[o[1L], 2L],
      pch = 1, cex = 2.5, lwd = 2, col = largs$col)
    n <- length(o)
    if (n > 1L) {
      # arrow head on the last step of the path
      last <- coords[o[(n - 1L):n], , drop = FALSE]
      if (any(last[1L, ] != last[2L, ]))
        graphics::arrows(last[1L, 1L], last[1L, 2L], last[2L, 1L], last[2L, 2L],
          length = 0.15, col = largs$col, lwd = if (is.null(largs$lwd)) 1 else largs$lwd)
    }
  }

  if (is.null(sub))
    sub <- .profile_sub(r$dist_measure, r$method)
  if (!is.null(sub) && any(nzchar(sub)))
    graphics::mtext(sub, side = 3, line = 0.4, cex = 0.85)

  r$order <- .order_vector(r$order, r$labels, method = r$method)
  invisible(.plot_order(r[c("order", "coordinates", "sample", "explained",
    "dist_measure", "weight")[c(TRUE, TRUE, TRUE, TRUE, TRUE, !is.null(r$weight))]],
    "order_plot", r, r$dist_measure))
}

#' @rdname order_plot
#' @export
ggorder_plot <- function(x,
  order = "GW_single",
  sample = 1000,
  dist_measure = "euclidean",
  line_args = NULL,
  show_direction = TRUE,
  ...) {
  check_installed("ggplot2")

  r <- .order_plot_data(x, order, sample, dist_measure)
  pts <- data.frame(x = r$coordinates[, 1L], y = r$coordinates[, 2L])
  path <- pts[r$order, , drop = FALSE]

  pargs <- list(...)
  pargs <- c(pargs, list(color = "gray40")[setdiff("color", names(pargs))])
  largs <- c(line_args, list(color = "red")[setdiff("color", names(line_args))])

  ggplot2::ggplot(pts, ggplot2::aes(x = x, y = y)) +
    do.call(ggplot2::geom_path, c(list(data = path), largs)) +
    do.call(ggplot2::geom_point, pargs) +
    (if (show_direction)
      ggplot2::geom_point(data = path[1L, , drop = FALSE], shape = 1,
        size = 5, stroke = 1, color = largs$color)) +
    (if (show_direction && nrow(path) > 1L)
      do.call(ggplot2::geom_segment,
        c(list(data = data.frame(x = path$x[nrow(path) - 1L], y = path$y[nrow(path) - 1L],
          xend = path$x[nrow(path)], yend = path$y[nrow(path)]),
          mapping = ggplot2::aes(x = x, y = y, xend = xend, yend = yend),
          arrow = grid::arrow(length = grid::unit(0.15, "inches"))), largs))) +
    ggplot2::labs(x = r$xlab, y = r$ylab,
      subtitle = .explained_subtitle(r$explained)) +
    ggplot2::theme_minimal()
}

## Projection and order for order_plot() and ggorder_plot()
.order_plot_data <- function(x, order, sample, dist_measure) {
  is_dist <- inherits(x, "dist")
  x_in <- x

  if (!is_dist && !(is.data.frame(x) || is.matrix(x)))
    stop("Argument 'x' needs to be a dist object, a data.frame or a matrix.")

  # sampling is only used if the order is created by seriation
  given <- .check_given_dist(x, dist_measure)
  take <- NULL
  weight <- NULL
  sample_method <- NULL
  # an order that is the result of a plot of a sample (e.g., VAT::sVAT()) also gives
  # the sample (and the weights)
  n <- if (is_dist) attr(x, "Size") else nrow(x)
  order_sample <- if (.order_needs_seriation(order)) NULL else
    .order_sample(order, n)
  if (!is.null(order_sample))
    sample <- order_sample
  if (.order_needs_seriation(order) || !is.null(order_sample)) {
    s <- if (is_dist) .sample_dist(x, NULL, sample) else
      .sample_data(x, NULL, sample)
    take <- s$take
    weight <- s$weight
    sample_method <- s$sample_method
    x <- s$x
  }
  d <- if (is_dist) x else if (given)
    (if (is.null(take)) dist_measure else .rearrange_dist(dist_measure, take)) else
    .dist_data(x, dist_measure)
  # weights of an existing order that is the result of a plot (e.g., VAT::VAT())
  if (!.order_needs_seriation(order) && is.null(order_sample))
    weight <- .order_weight(order, attr(d, "Size"))
  o <- .find_order_vector(order, d)
  method <- attr(o, "method")
  o <- as.integer(o)

  if (is_dist) {
    cm <- stats::cmdscale(d, k = 2, eig = TRUE)
    coords <- cm$points
    # proportion of the positive eigenvalues (variance) explained by 2 dimensions
    explained <- cm$GOF[2L]
    xlab <- "MDS dimension 1"
    ylab <- "MDS dimension 2"
  } else if (ncol(x) == 2L) {
    # no projection is needed
    explained <- NA_real_
    coords <- as.matrix(x)
    xlab <- colnames(coords)[1L]
    ylab <- colnames(coords)[2L]
  } else {
    pca <- stats::prcomp(as.matrix(x))
    coords <- pca$x[, 1:2, drop = FALSE]
    explained <- sum(pca$sdev[1:2]^2) / sum(pca$sdev^2)
    xlab <- "PC 1"
    ylab <- "PC 2"
  }
  if (is.null(xlab)) xlab <- "x"
  if (is.null(ylab)) ylab <- "y"

  list(coordinates = unname(coords), order = o,
    method = method, labels = attr(d, "Labels"), dist_measure = .dist_label(x_in, dist_measure, d),
    sample = .sample_index(take, attr(d, "Size")), explained = explained,
    xlab = xlab, ylab = ylab, weight = weight, n = n, sample_method = sample_method)
}

## symbol size for weighted objects: proportional to the square root of the
## weight (area proportional to the weight) relative to the median weight
.weight_cex <- function(weight) {
  pmin(pmax(sqrt(weight / stats::median(weight)), 0.4), 5)
}

## subtitle with the explained variance (NULL if there is no projection)
.explained_subtitle <- function(explained) {
  if (is.na(explained)) return(NULL)
  sprintf("Explained variance: %.1f%%", 100 * explained)
}
