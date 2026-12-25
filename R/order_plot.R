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
#' first object with a large circle, the last object with a smaller circle,
#' and adding an arrow head to the last step of the path. All use the color of
#' the path (red by default, see `line_args`).
#' @param mark_jumps `NULL` (default) or a number. Steps of the path that are
#' longer than `mark_jumps` (the Euclidean distance between the two objects in
#' the 2D plot) are drawn with the arguments in `jump_args` (a dashed line by
#' default). This makes jumps between clusters visible.
#' @param jump_args a list with arguments for drawing the jumps (see
#' `mark_jumps`) in the same format as `line_args`. They replace the arguments
#' in `line_args` for the jumps (e.g., `list(lty = "dotted", col = "orange")`).
#' The default is `list(lty = "dashed")` (`ggorder_plot()`:
#' `list(linetype = "dashed")`).
#' @param ... further arguments are passed on to [graphics::plot()] which draws
#' the objects (e.g., `pch`, `col`, `main`). The default aspect ratio is
#' `asp = 1` so distances in the 2D plot are not distorted; use `asp = NA` to
#' fill the plot region. For `ggorder_plot()`, add
#' [ggplot2::coord_fixed()] to the plot to get a fixed aspect ratio; its `...`
#' arguments are passed on to [ggplot2::geom_point()] (e.g., `color`, `size`).
#'
#' @details Sampling (argument `sample`) is only used if `order` is created by
#' seriation (not for an existing order).
#' An existing order of a sample can be used with `sample` set to the sampled
#' objects (a vector with the rows of `x`, in the same order as the objects in
#' `order` before it is applied, e.g., the result of [sample_mmrs()]; see
#' [extend_order()]).
#' The explained variance of a
#' projection is shown at the bottom of the plot.
#'
#' If the sample has weights (e.g., from [sample_kmeans()], see
#' [sample_methods]) and the weights are not all equal, `order_plot()` draws
#' each object with a symbol area proportional to its weight (`cex`; a `cex`
#' given in `...` is multiplied by this factor).
#'
#' @returns `order_plot()` returns invisibly a list with the elements
#' `order` (the order shown as row indices of `coordinates`; a
#' [ser_permutation] like the result of [seriate()]. Use `get_order()` to get
#' the order as an integer vector with the object labels as names. The seriation
#' method is available with `get_method(order[[1]])`. If the order was created
#' by a hierarchical method (e.g., `"GW"` or `"OLO"`), then `order[[1]]` also
#' contains the dendrogram (an `hclust` object for the plotted objects),
#' else it is a [ser_permutation_vector]),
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
#' x <- create_mixture_data(50, k = 3, sd = .5, outliers = 10)
#'
#' # Original randomized order
#' order_plot(x, order = "Identity")
#' 
#' # Order plot with default reordering
#' o <- order_plot(x)
#' o
#'
#' str(get_order(o))
#' plot(get_hclust(o))
#'
#' # Mark jumps (distance > 2) with dashed lines
#' order_plot(x, o, mark_jumps = 2)
#'
#' # Distance matrix: the projection uses MDS
#' d <- dist(x)
#' order_plot(d, order = "OLO_complete")
#'
#' # Use an existing order and change the line and do not show the direction
#' o <- seriate(d, "GW_single")
#' order_plot(d, order = o, show_direction = FALSE,
#'            line_args = list(col = "blue", lwd = 2, lty = 2))
#' 
#' # With sampling. Points are resized depending on the sampled points represent
#' set.seed(1234)
#' o <- order_plot(x, sample = \(x) sample_mmrs(x, size = 20), mark_jumps = 5)
#' order_plot(x, o, mark_jumps = 5,  
#'            jump_args = list(col = NULL), show_direction = FALSE)
#' @export
order_plot <- function(x,
  order = "GW_single",
  sample = 1000,
  dist_measure = "euclidean",
  line_args = NULL,
  show_direction = TRUE,
  mark_jumps = NULL,
  jump_args = list(lty = "dashed"),
  use_sample_weights = TRUE,
  main = "Order plot",
  sub = NULL,
  ...) {
  r <- .order_plot_data(x, order, sample, dist_measure)
  if (!use_sample_weights)
    r$weight <- NULL
  coords <- r$coordinates
  o <- r$order

  args <- c(list(main = main),
    .check_dots(list(...), .known_plot_args()))
  defaults <- list(xlab = r$xlab, ylab = r$ylab, pch = 19, col = "gray40", asp = 1)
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
  n <- length(o)
  p <- coords[o, , drop = FALSE]
  jump <- .is_jump(p, mark_jumps)
  # the last step is drawn by the arrow (not twice, since overlapping dashed
  # lines look solid)
  arrow <- show_direction && n > 1L && any(p[n - 1L, ] != p[n, ])
  steps <- seq_len(n - 1L)
  if (arrow) steps <- steps[-length(steps)]
  # arguments of a step: jump_args replace line_args for jumps
  args_of <- function(isjump)
    if (isjump) c(jump_args, largs[setdiff(names(largs), names(jump_args))]) else largs

  if (!any(jump)) {
    # one polyline
    if (length(steps))
      do.call(graphics::lines, c(list(x = p[c(steps, max(steps) + 1L), 1L],
        y = p[c(steps, max(steps) + 1L), 2L]), largs))
  } else {
    # solid (or lty) steps and dashed jumps
    for (isjump in c(FALSE, TRUE)) {
      i <- steps[jump[steps] == isjump]
      if (!length(i)) next
      sargs <- args_of(isjump)
      do.call(graphics::segments, c(list(x0 = p[i, 1L], y0 = p[i, 2L],
        x1 = p[i + 1L, 1L], y1 = p[i + 1L, 2L]), sargs))
    }
  }
  if (show_direction) {
    graphics::points(p[1L, 1L], p[1L, 2L],
      pch = 1, cex = 2.5, lwd = 2, col = largs$col)
    graphics::points(p[n, 1L], p[n, 2L],
      pch = 1, cex = 1.5, lwd = 2, col = largs$col)
    if (arrow) {
      # arrow head on the last step of the path (uses line_args)
      aargs <- args_of(any(jump) && jump[n - 1L])
      do.call(graphics::arrows, c(list(x0 = p[n - 1L, 1L], y0 = p[n - 1L, 2L],
        x1 = p[n, 1L], y1 = p[n, 2L]),
        aargs, list(length = 0.15)[setdiff("length", names(aargs))]))
    }
  }

  if (is.null(sub))
    sub <- .profile_sub(r$dist_measure, r$method)
  if (!is.null(sub) && any(nzchar(sub)))
    graphics::mtext(sub, side = 3, line = 0.4, cex = 0.85)

  r$order <- .order_result(r$ser, r$order, r$labels, method = r$method)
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
  mark_jumps = NULL,
  jump_args = list(linetype = "dashed"),
  ...) {
  check_installed("ggplot2")

  r <- .order_plot_data(x, order, sample, dist_measure)
  pts <- data.frame(x = r$coordinates[, 1L], y = r$coordinates[, 2L])
  path <- pts[r$order, , drop = FALSE]

  pargs <- .check_dots(list(...), .known_geom_args(ggplot2::GeomPoint))
  pargs <- c(pargs, list(color = "gray40")[setdiff("color", names(pargs))])
  largs <- c(line_args, list(color = "red")[setdiff("color", names(line_args))])

  jump <- .is_jump(as.matrix(path), mark_jumps)
  steps <- data.frame(x = path$x[-nrow(path)], y = path$y[-nrow(path)],
    xend = path$x[-1L], yend = path$y[-1L])

  ggplot2::ggplot(pts, ggplot2::aes(x = x, y = y)) +
    (if (!any(jump))
      do.call(ggplot2::geom_path, c(list(data = path), largs))
    else
      list(
        if (any(!jump))
          do.call(ggplot2::geom_segment, c(list(data = steps[!jump, , drop = FALSE],
            mapping = ggplot2::aes(x = x, y = y, xend = xend, yend = yend)), largs)),
        do.call(ggplot2::geom_segment, c(list(data = steps[jump, , drop = FALSE],
          mapping = ggplot2::aes(x = x, y = y, xend = xend, yend = yend)),
          c(jump_args, largs[setdiff(names(largs), names(jump_args))]))))) +
    do.call(ggplot2::geom_point, pargs) +
    (if (show_direction)
      ggplot2::geom_point(data = path[1L, , drop = FALSE], shape = 1,
        size = 5, stroke = 1, color = largs$color)) +
    (if (show_direction && nrow(path) > 1L)
      ggplot2::geom_point(data = path[nrow(path), , drop = FALSE], shape = 1,
        size = 3, stroke = 1, color = largs$color)) +
    (if (show_direction && nrow(path) > 1L)
      do.call(ggplot2::geom_segment,
        c(list(data = data.frame(x = path$x[nrow(path) - 1L], y = path$y[nrow(path) - 1L],
          xend = path$x[nrow(path)], yend = path$y[nrow(path)]),
          mapping = ggplot2::aes(x = x, y = y, xend = xend, yend = yend),
          arrow = grid::arrow(length = grid::unit(0.15, "inches"))),
          if (any(jump) && jump[length(jump)])
            c(jump_args, largs[setdiff(names(largs), names(jump_args))])
          else largs))) +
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
  # an order that is the result of a plot of a sample (e.g., VAT()) also gives
  # the sample (and the weights)
  n <- if (is_dist) attr(x, "Size") else nrow(x)
  order_sample <- .order_sample_arg(order, sample, n)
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
  # distances are only calculated if they are needed: not for data with a given
  # order (the projection uses the data)
  no_dist <- !is_dist && .dist_not_needed(x, order, dist_measure)
  d <- if (no_dist) NULL else if (is_dist) x else if (given)
    (if (is.null(take)) dist_measure else .rearrange_dist(dist_measure, take)) else
    .dist_data(x, dist_measure)
  n_used <- if (no_dist) nrow(x) else attr(d, "Size")
  labels <- if (no_dist) rownames(x) else attr(d, "Labels")
  dist_label <- if (no_dist) .dist_label_data(x, dist_measure) else
    .dist_label(x_in, dist_measure, d)
  # weights of an existing order that is the result of a plot (e.g., VAT())
  if (!.order_needs_seriation(order) && is.null(order_sample))
    weight <- .order_weight(order, n_used)
  o <- .find_order_vector(order, d, n_used)
  method <- attr(o, "method")
  ser <- attr(o, "ser")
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
    method = method, labels = labels, dist_measure = dist_label,
    sample = .sample_index(take, n_used), explained = explained,
    xlab = xlab, ylab = ylab, weight = weight, n = n, sample_method = sample_method,
    ser = ser)
}

## TRUE for each step of the path p (matrix with one row per object in the order)
## that is longer than mark_jumps (length nrow(p) - 1)
.is_jump <- function(p, mark_jumps) {
  n <- nrow(p)
  if (is.null(mark_jumps) || n < 2L) return(rep(FALSE, max(n - 1L, 0L)))
  if (!is.numeric(mark_jumps) || length(mark_jumps) != 1L || is.na(mark_jumps))
    stop("'mark_jumps' needs to be NULL or a single number.")
  sqrt(rowSums((p[-1L, , drop = FALSE] - p[-n, , drop = FALSE])^2)) > mark_jumps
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
