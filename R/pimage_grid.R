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

## image method that makes a proper image plot of a matrix.
## the rows and columns are swapped and the order of the
## columns (original rows) is reversed.



#' @rdname pimage
#' @include pimage.R
#' @export
pimage_grid <-
  function(x,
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
    asp = NULL,
    flip_axes = FALSE,
    reverse_columns = FALSE,
    weight = NULL,
    prop = NULL,
    ...,
    newpage = TRUE,
    pop = TRUE,
    gp = NULL) {
    is_dist <- inherits(x, "dist")

    if (inherits(x, "table"))
      x <- table2matrix(x)
    else if (!is_dist)
      x <- as.matrix(x)

    asp <- .check_asp(.deprecated_prop(asp, prop, "pimage_grid"), is_dist, x)

    # weights (reordered with x), also from an order that is a plot result
    if (is.null(weight))
      weight <- .order_weight(order, if (is_dist) attr(x, "Size") else nrow(x))
    w <- if (is_dist)
      .weight_vectors(weight, TRUE, attr(x, "Size"), attr(x, "Size"))
    else
      .weight_vectors(weight, FALSE, nrow(x), ncol(x))

    # reorder
    if (is.null(order))
      order <- seriate(x, method = "identity")
    else {
      order <- if (is_dist)
        find_order(x, order, ...)
      else
        find_order(x, order, margin = seq(ndim(x)), ...)
      x <- permute(x, order)
      w <- .weight_permute(w, order)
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

    # set default values
    # no key for logical data!
    if (is.logical(x))
      key <- FALSE

    if (is_dist) {
      # small values are dark
      col <- rev(if (is.null(col)) .sequential_pal(100) else col)
    } else if (is.null(col)) {
      if (is.logical(x))
        col <- c("white", "black")
      else {
        if (!is.null(zlim)) {
          if (min(zlim) < 0)
            col <- .diverge_pal(100)
          else
            col <- .sequential_pal(100)
        } else {
          if (any(x < 0, na.rm = TRUE))  {
          col <- .diverge_pal(100)
          zlim <- max(abs(range(x, na.rm = TRUE))) * c(-1, 1)
        } else
          col <- .sequential_pal(100)
        }
      }
    }

    if (is.null(gp))
      gp <- gpar()

    if (is.null(zlim))
      zlim <- range(x, na.rm = TRUE)


    # mask triangles
    if (any(!upper_tri ||
        !lower_tri ||
        !diag) &&
        nrow(x) != ncol(x))
      stop("Upper triange, lower triangle or diagonal can only be suppressed for square matrices!")
    if (!upper_tri)
      x[upper.tri(x)] <- NA
    if (!lower_tri)
      x[lower.tri(x)] <- NA
    if (!diag)
      diag(x) <- NA

    # change x and y
    if (flip_axes) {
      x <- t(x)
      tmp <- row_labels
      row_labels <- col_labels
      col_labels <- tmp
    }

    # reverse order of columns
    if (reverse_columns)
      x <- x[, seq(ncol(x), 1)]
    w <- .weight_transform(w, flip_axes, reverse_columns)

    # deal with row/col labels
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
      if (!is.null(rownames(x)) &&
          nrow(x) < 25) {
        row_labels <- TRUE
      } else{
        row_labels <- FALSE
      }
    if (is.null(col_labels))
      if (!is.null(colnames(x)) &&
          ncol(x) < 25) {
        col_labels <- TRUE
      } else{
        col_labels <- FALSE
      }

    if (is.null(rownames(x)))
      rownames(x) <- seq(nrow(x))
    if (is.null(colnames(x)))
      colnames(x) <- seq(ncol(x))

    # create layout for plot
    bottom_mar <- if (col_labels)
      max(stringWidth(colnames(x))) + unit(3, "lines")
    else
      unit(1, "lines")

    left_mar <- if (row_labels)
      max(stringWidth(rownames(x))) + unit(3, "lines")
    else
      unit(1, "lines")

    if (newpage)
      grid.newpage()

    if (key) {
      # unused width right of the key. The layout is centered, so only half of
      # it is available right of the key for the axis labels and the key label.
      key_margin <- unit(6, "lines")
      if (!is.null(keylab) && nzchar(keylab) && diff(zlim) > 0) {
        needed <- .colorkey_label_x(zlim, key_width = unit(1, "lines")) -
          unit(1, "lines") + unit(0.8, "lines")
        key_margin <- max(key_margin, 2 * needed)
      }

      .grid_basic_layout_with_colorkey(
        main = main,
        sub = sub,
        left = left_mar,
        right = unit(0, "lines"),
        bottom = bottom_mar,
        key_margin = key_margin,
        gp = gp
      )
       down <- downViewport("colorkey")
      .grid_colorkey(zlim,
        col = col,
        horizontal = FALSE,
        lab = keylab)
      upViewport(down)

    } else
      .grid_basic_layout(
        main = main,
        sub = sub,
        left = left_mar,
        right = unit(0, "lines"),
        bottom = bottom_mar,
        gp = gp
      )

    down <- downViewport("plot")
    if (is.null(w))
      .grid_image(
        x,
        col = col,
        zlim = zlim,
        asp = asp
      ) #, gp=gp)
    else
      .grid_image_weighted(
        x,
        w = w,
        col = col,
        zlim = zlim,
        asp = asp
      )
    upViewport(down)

    # positions of the labels (centers of the cells)
    col_at <- if (is.null(w)) seq_len(ncol(x)) else
      .weight_cells(w$col, ncol(x))$center
    row_at <- if (is.null(w)) seq_len(nrow(x)) else
      .weight_cells(w$row, nrow(x))$center

    ## axes and labs
    down <- downViewport("image")
    if (col_labels)
      grid.text(
        colnames(x),
        y = unit(-1, "lines"),
        x = unit(col_at, "native"),
        rot = 90,
        just = "right"
      ) #, gp=gp)
    #grid.xaxis(at=1:ncol(x),
    #	    label=colnames(x))
    if (row_labels)
      grid.text(
        rownames(x),
        x = unit(-1, "lines"),
        y = unit(row_at, "native"),
        just = "right"
      ) #, gp=gp)
    #grid.yaxis(at=1:nrow(x),
    #    label=rownames(x))


    if (xlab != "")
      grid.text(xlab, y = -1 * bottom_mar + unit(1, "lines"))
    #, gp=gp)
    if (ylab != "")
      grid.text(ylab,
        x = -1 * left_mar + unit(1, "lines"),
        rot = 90) #, gp=gp)

    # it is always 2 up from main
    seekViewport("main")
    down <- 2

    if (pop)
      popViewport(down)
    else
      upViewport(down)

    invisible(order)
  }

# as.matrix does not work for table!
table2matrix <- function(M)
  matrix(M, ncol = ncol(M), dimnames = dimnames(M))

