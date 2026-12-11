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

#' @rdname pimage
#' @include pimage.R
#' @details
#' **Base graphics plot:** `pimage_base()` has the same interface as `pimage()`
#' but draws with [graphics::image()] using `useRaster = TRUE`, which is
#' fast for large matrices. It is intended for single plots: it sets up its own
#' [graphics::layout()] (for the color key) and restores the graphics
#' parameters on exit, so it cannot be combined with `par(mfrow)` or `layout()`
#' to put several plots on a page. Use `pimage()` with grid viewports and
#' `newpage = FALSE` for multi-plot pages. The grid-specific arguments `newpage`,
#' `pop` and `gp` are not available. With `prop = TRUE` no box is drawn around
#' the image.
#' @importFrom graphics axis box image layout lcm mtext par strwidth
#' @export
pimage_base <- function(x,
  order = FALSE,
  col = NULL,
  main = "",
  sub = NULL,
  xlab = "",
  ylab = "",
  zlim = NULL,
  key = TRUE,
  keylab = "",
  symkey = TRUE,
  upper_tri = TRUE,
  lower_tri = TRUE,
  diag = TRUE,
  row_labels = NULL,
  col_labels = NULL,
  prop = NULL,
  flip_axes = FALSE,
  reverse_columns = FALSE,
  ...) {
  is_dist <- inherits(x, "dist")

  if (inherits(x, "table"))
    x <- table2matrix(x)
  else if (!is_dist)
    x <- as.matrix(x)

  if (is.null(prop))
    prop <- if (is_dist) TRUE else isSymmetric(x)

  # reorder
  if (is.null(order))
    order <- seriate(x, method = "identity")
  else {
    order <- if (is_dist)
      find_order(x, order, ...)
    else
      find_order(x, order, margin = seq(ndim(x)), ...)
    x <- permute(x, order)
  }

  if (is_dist) {
    if (flip_axes)
      warning("flip_axes has no effect for distance matrices.")
    flip_axes <- FALSE
    x <- as.matrix(x)
  }

  # check data
  if (all(is.na(x)))
    stop("all data missing in x.")
  if (any(is.infinite(x)))
    stop("x contains infinite entries.")

  is_logical <- is.logical(x)
  if (is_logical)
    key <- FALSE

  # colors (same defaults as pimage)
  if (is.null(col)) {
    if (is_logical)
      col <- c("white", "black")
    else if (!is.null(zlim)) {
      col <- if (min(zlim) < 0) .diverge_pal(100) else .sequential_pal(100)
    } else if (any(x < 0, na.rm = TRUE)) {
      col <- .diverge_pal(100)
      zlim <- max(abs(range(x, na.rm = TRUE))) * c(-1, 1)
    } else
      col <- .sequential_pal(100)
    if (is_dist)
      col <- rev(col)
  } else if (is_dist)
    col <- rev(col)

  if (is.null(zlim))
    zlim <- range(x, na.rm = TRUE)
  if (diff(zlim) == 0)
    zlim <- zlim + c(-.5, .5)

  # mask triangles
  if ((!upper_tri || !lower_tri || !diag) && nrow(x) != ncol(x))
    stop("Upper triange, lower triangle or diagonal can only be suppressed for square matrices!")
  if (!upper_tri)
    x[upper.tri(x)] <- NA
  if (!lower_tri)
    x[lower.tri(x)] <- NA
  if (!diag)
    diag(x) <- NA

  if (flip_axes) {
    x <- t(x)
    tmp <- row_labels
    row_labels <- col_labels
    col_labels <- tmp
  }

  if (reverse_columns)
    x <- x[, seq(ncol(x), 1), drop = FALSE]

  # labels
  if (!is.null(row_labels) && !is.logical(row_labels)) {
    if (length(row_labels) != nrow(x))
      stop("Length of row_labels does not match the number of rows of x.")
    rownames(x) <- row_labels
    row_labels <- TRUE
  }
  if (!is.null(col_labels) && !is.logical(col_labels)) {
    if (length(col_labels) != ncol(x))
      stop("Length of col_labels does not match the number of columns of x.")
    colnames(x) <- col_labels
    col_labels <- TRUE
  }
  if (is.null(row_labels))
    row_labels <- !is.null(rownames(x)) && nrow(x) < 25
  if (is.null(col_labels))
    col_labels <- !is.null(colnames(x)) && ncol(x) < 25

  nr <- nrow(x)
  nc <- ncol(x)
  z <- matrix(as.numeric(x), nr, nc)

  has_sub <- !is.null(sub) && nzchar(sub)
  has_keylab <- !is.null(keylab) && nzchar(keylab)

  op <- par(no.readonly = TRUE)
  on.exit({
    if (key)
      try(layout(1), silent = TRUE)
    try(par(op), silent = TRUE)
  })

  # margins in lines
  mar_bottom <- if (col_labels)
    max(strwidth(colnames(x), units = "inches", cex = par("cex")) /
        par("csi")) + 2
  else
    1
  mar_left <- if (row_labels)
    max(strwidth(rownames(x), units = "inches", cex = par("cex")) /
        par("csi")) + 2
  else
    1
  mar_top <- if (has_sub) 4 else if (nzchar(main)) 3 else 1

  if (key) {
    csi <- par("csi")
    key_w <- 0.35 + (if (has_keylab) 5 else 3.5) * csi        # inches
    if (prop) {
      # keep the key next to a square-cell image instead of at the far edge
      h <- par("din")[2] - (mar_bottom + mar_top) * csi
      w <- min(h * nc / nr, par("din")[1] - key_w - (mar_left + 1) * csi)
      widths <- c(w + (mar_left + 1) * csi, key_w)
      layout(matrix(1:2, nrow = 1), widths = lcm(widths * 2.54))
    } else
      layout(matrix(1:2, nrow = 1), widths = c(1, lcm(key_w * 2.54)))
  }

  par(mar = c(mar_bottom, mar_left, mar_top, 1), pty = "m")

  # rows are plotted top to bottom
  image(
    seq_len(nc),
    seq_len(nr),
    t(z)[, nr:1, drop = FALSE],
    col = col,
    zlim = zlim,
    useRaster = TRUE,
    axes = FALSE,
    xlab = "",
    ylab = "",
    xlim = c(.5, nc + .5),
    ylim = c(.5, nr + .5),
    asp = if (prop) 1 else NA
  )
  # no box for prop = TRUE: the plot region is larger than the image
  if (!prop)
    box()

  # mtext() draws all labels (axis() would drop overlapping ones)
  if (col_labels)
    mtext(colnames(x), side = 1, at = seq_len(nc), las = 2, line = .3)
  if (row_labels)
    mtext(rownames(x), side = 2, at = nr:1, las = 1, line = .3)

  if (nzchar(xlab))
    mtext(xlab, side = 1, line = mar_bottom - 1)
  if (nzchar(ylab))
    mtext(ylab, side = 2, line = mar_left - 1)

  if (nzchar(main))
    title(main = main, line = if (has_sub) 1.8 else NA)
  if (has_sub)
    mtext(sub, side = 3, line = .6, cex = .85)

  if (key) {
    par(mar = c(mar_bottom, 0, mar_top, if (has_keylab) 5 else 3.5),
      pty = "m")
    ks <- seq(zlim[1], zlim[2], length.out = length(col) + 1)
    kv <- (ks[-1] + ks[-length(ks)]) / 2
    image(1, kv, matrix(kv, nrow = 1), col = col, zlim = zlim,
      useRaster = TRUE, axes = FALSE, xlab = "", ylab = "")
    axis(4, las = 1)
    box()
    if (has_keylab)
      mtext(keylab, side = 4, line = 3.5)
  }

  invisible(order)
}
