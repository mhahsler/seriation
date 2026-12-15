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

## Helpers for weighted images (cells with a width/height proportional to the
## weight of the object). Weights are only used by pimage() and pimage_grid()
## if the argument weight is not NULL.

## Check the argument weight. It is a vector with a weight for each row. For
## distance matrices, the weights are also used for the columns. A list with the
## two elements row and col (each can be NULL) specifies the weights of rows
## and columns. Returns list(row, col) in the original order of the objects.
.weight_vectors <- function(weight, is_dist, nr, nc) {
  if (is.null(weight))
    return(NULL)

  check <- function(w, n, what) {
    if (is.null(w))
      return(NULL)
    if (!is.numeric(w) || length(w) != n || anyNA(w) || any(!is.finite(w)) ||
        any(w <= 0))
      stop("'weight' (", what, ") needs to be a vector of ", n,
        " positive numbers.", call. = FALSE)
    as.numeric(w)
  }

  if (is.list(weight)) {
    if (length(weight) != 2L)
      stop("'weight' needs to be a vector or a list with the weights for rows and columns.",
        call. = FALSE)
    return(list(row = check(weight[[1L]], nr, "rows"),
      col = check(weight[[2L]], nc, "columns")))
  }

  w <- check(weight, nr, "rows")
  list(row = w, col = if (is_dist) w else NULL)
}

## reorder the weights using the permutation order (a ser_permutation)
.weight_permute <- function(w, order) {
  if (is.null(w))
    return(NULL)
  if (!is.null(w$row))
    w$row <- w$row[as.integer(get_order(order, 1L))]
  if (!is.null(w$col))
    w$col <- w$col[as.integer(get_order(order, length(order)))]
  w
}

## weights after flip_axes and reverse_columns
.weight_transform <- function(w, flip_axes = FALSE, reverse_columns = FALSE) {
  if (is.null(w))
    return(NULL)
  if (flip_axes)
    w <- list(row = w$col, col = w$row)
  if (reverse_columns && !is.null(w$col))
    w$col <- rev(w$col)
  w
}

## cell boundaries and centers for the weights (equal weights if NULL)
.weight_cells <- function(w, n) {
  if (is.null(w))
    w <- rep(1, n)
  right <- cumsum(w)
  list(width = w, left = right - w, right = right, center = right - w / 2,
    total = sum(w))
}

## Grid version of .grid_image() with variable cell widths and heights.
.grid_image_weighted <- function(x,
  zlim,
  w,
  col = grDevices::gray.colors(12),
  prop = FALSE,
  name = "image",
  gp = gpar()) {
  if (missing(zlim))
    zlim <- range(x, na.rm = TRUE)
  else {
    x[x < zlim[1]] <- NA
    x[x > zlim[2]] <- NA
  }

  cx <- .weight_cells(w$col, ncol(x))
  cy <- .weight_cells(w$row, nrow(x))

  if (!prop) {
    vp <- viewport(
      xscale = c(0, cx$total),
      yscale = c(cy$total, 0),
      default.units = "native",
      name = name
    )
  } else {
    # the aspect ratio of the total widths and heights
    if (cy$total > cx$total) {
      wd <- cx$total / cy$total
      ht <- 1
    } else {
      ht <- cy$total / cx$total
      wd <- 1
    }
    vp <- viewport(
      xscale = c(0, cx$total),
      yscale = c(cy$total, 0),
      width = unit(wd, "snpc"),
      height = unit(ht, "snpc"),
      default.units = "native",
      name = name
    )
  }
  pushViewport(vp)

  # the border of the cells has the color of the cells to avoid gaps
  fill <- as.vector(.map_color(x, col, zlim))
  # positions in npc (the native y scale of the viewport is reversed)
  grid.rect(
    x = rep(cx$left / cx$total, each = nrow(x)),
    y = rep(1 - cy$right / cy$total, times = ncol(x)),
    width = rep(cx$width / cx$total, each = nrow(x)),
    height = rep(cy$width / cy$total, times = ncol(x)),
    default.units = "npc",
    just = c("left", "bottom"),
    gp = gpar(fill = fill, col = fill, lwd = 0.5)
  )

  gp_border <- gp
  gp_border$fill <- "transparent"
  grid.rect(gp = gp_border)

  upViewport(1)
}
