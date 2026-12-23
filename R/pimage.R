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

#' Permutation Image Plot
#'
#' Provides methods for matrix shading, i.e., displaying a color image for
#' matrix (including correlation matrices and data frames) and `dist` objects given an
#' optional permutation. The plot arranges colored rectangles to represent the
#' values in the matrix. This visualization is also know as a heatmap.
#' Three implementations are provided: `pimage()` uses base graphics,
#' `pimage_grid()` uses the \pkg{grid} graphics engine and `ggpimage()` uses
#' \pkg{ggplot2}.
#'
#' Plots a matrix in its original row and column orientation ([image] in \pkg{stats}
#' reverses the rows). This means, in a
#' plot the columns become the x-coordinates and the rows the y-coordinates (in
#' reverse order).
#'
#' **Base graphics plot:** `pimage()` draws with [graphics::image()] using
#' `useRaster = TRUE`, which is fast for large matrices. It 
#' can be used with 
#' `par(mfrow)`, `par(mfcol)`,
#' [graphics::layout()] or [graphics::split.screen()] to put several plots on a
#' page. The graphics parameters `mar`, `pty` and `xpd` are restored on exit.
#'
#' **Grid-based plot:** `pimage_grid()` has the same interface as `pimage()`
#' with the additional arguments `newpage`, `pop` and `gp`. The viewports used for
#' plotting are called: `"plot"`, `"image"` and `"colorkey"`. Use \pkg{grid}
#' functions to manipulate the plots (see Examples section).
#'
#' @family plots
#'
#' @param x a matrix, a data.frame, a table (e.g., a contingency table created
#'  with [table()]), or an object of class `dist`.
#' @param order a logical where `FALSE` means no reordering and `TRUE` applies
#'  a permutation using the default seriation method for the type of `x`. Alternatively,
#'  the name of a seriation method, a function that creates the order, or
#'  any object that can be coerced to class `ser_permutation`
#'  can be supplied. See [find_order()].
#' @param col a list of colors used. If `NULL`, a gray scale is used (for
#' matrix larger values are displayed darker and for `dist` smaller
#' distances are darker). For matrices containing logical data, black and white
#' is used. For matrices containing negative values a symmetric diverging color
#' palette is used.
#' @param main plot title.
#' @param sub plot subtitle shown right below the title in a smaller, non-bold font.
#' `NULL` (default) shows no subtitle.
#' @param xlab,ylab labels for the x and y axes.
#' @param zlim vector with two elements giving the range (min, max) for
#' representing the values in the matrix.
#' @param key logical; add a color key? No key is available for logical
#' matrices.
#' @param keylab string plotted next to the color key.
#' @param symkey logical; if `x` contains negative values, should the
#' color palate be symmetric (zero is in the middle)?
#' @param upper_tri,lower_tri,diag a logical indicating whether to show the
#' upper triangle, the lower triangle or the diagonal of the (distance) matrix.
#' @param row_labels,col_labels a logical indicating if row and column labels
#' in `x` should be displayed.  If `NULL` then labels are displayed
#' if the `x` contains the appropriate dimname and the number of labels is
#' 25 or less. A character vector of the appropriate length with labels can
#' also be supplied.
#' @param prop logical; change the aspect ratio so cells in the image have a
#' equal width and height.
#' @param flip_axes logical; exchange rows and columns for plotting.
#' @param reverse_columns logical; revers the order of how the columns are
#' displayed.
#' @param weight `NULL` (default) or a vector with a positive weight for each
#' row of `x`. If a weight vector is given, then the width (and height) of a
#' cell is proportional to the weight of its object, so objects that
#' represent several objects (e.g., from sampling, see [sample_methods]) take
#' up more space. For distance matrices the weights are used for rows and
#' columns. For other matrices, the weights are used for rows and a list with
#' the two elements (weights for rows, weights for columns; `NULL` means equal
#' weights) can be used to also weight the columns. Weights are given in the
#' original order of the objects and are reordered with `order`. If `weight` is
#' `NULL` and `order` is the result of a plot function that returns weights
#' (e.g., [VAT()] on a sample; see [find_order()]), then these weights are used.
#' The default uses cells of equal size. Weighted images draw every cell as a rectangle
#' and are slower for large matrices.
#' @param \dots if `order` is the name of a seriation method then further arguments are passed
#'   on to the seriation method, otherwise they are ignored.
#' @param newpage,pop,gp used only by `pimage_grid()`: start plot on a new page, pop the viewports after
#' plotting, and use the supplied `gpar` object (see \pkg{grid}).
#' @returns Invisibly returns the [ser_permutation] that was used to order the image
#'   (the identity permutation if `order` is `NULL`).
#'
#' @author Christian Buchta and Michael Hahsler
#' @keywords hplot
#' @examples
#' set.seed(1234)
#' data(iris)
#' x <- as.matrix(iris[sample(nrow(iris), 20) , -5])
#'
#' pimage(x, prop = TRUE)
#' 
#' # default ordering is PCA
#' pimage(x, order = TRUE, prop = TRUE)
#' 
#' # use heatmap with OLO for both margins instead
#' pimage(x, order = "OLO", prop = TRUE)
#'
#' # A matrix with positive and negative values
#' x_scaled <- scale(x)
#' pimage(x_scaled, order = TRUE, prop = TRUE)
#'
#' ## Example: Distance Matrix
#' # Show a reordered distance matrix (distances between rows).
#' # Dark means low distance. The aspect ratio is automatically fixed to 1:1
#' # using prop = TRUE
#' d <- dist(x)
#' pimage(d)
#' o <- pimage(d, order = TRUE)
#' o
#' 
#' # Suppress the upper triangle and diagonal
#' pimage(d, order = TRUE, upper_tri = FALSE, diag = FALSE)
#'
#' # Show only distances that are smaller than 2 using limits on z.
#' pimage(d, order = TRUE, zlim = c(0, 3))
#'
#' ## Example: Correlation Matrix
#' # we calculate correlation between rows and seriate the matrix
#' # and seriate by converting the correlations into distances.
#' # pimage reorders then rows and columns with c(o, o).
#' r <- cor(t(x))
#' o <- seriate(as.dist(sqrt(1 - r)))
#' pimage(r, order = c(o, o),
#'   upper_tri = FALSE, diag = FALSE,
#'   zlim = c(-1, 1),
#'   reverse_columns = TRUE,
#'   main = "Correlation matrix")
#'
#' # Add a subtitle below the title
#' pimage(d, order = TRUE, main = "Distances", sub = "seriated with the default method")
#'
#' ## the base graphics version can be used with par(mfrow) or layout()
#' op <- par(mfrow = c(1, 2))
#' pimage(x, main = "Data")
#' pimage(d, order = TRUE, main = "Distances")
#' par(op)
#'
#' ##-------------------------------------------------------------
#' ## grid version: pimage_grid()
#' # Add to the plot using functions in package grid
#' # Note: pop = FALSE allows us to manipulate viewports
#' library("grid")
#' pimage_grid(x, order = TRUE, pop = FALSE)
#'
#' # available viewports are: "main", "colorkey", "plot", "image"
#' current.vpTree()
#'
#' # Highlight cell 2/2 with a red arrow
#' # Note: columns are x and rows are y.
#' downViewport(name = "image")
#' grid.lines(x = c(1, 2), y = c(-1, 2), arrow = arrow(),
#'   default.units = "native", gp = gpar(col = "red", lwd = 3))
#'
#' # add a red box around the first 4 rows of the 2nd column
#' grid.rect(x = 1 + .5 , y = 4 + .5, width = 1, height = 4,
#'   hjust = 0, vjust = 1,
#'   default.units = "native", gp = gpar(col = "red", lwd = 3, fill = NA))
#'
#' ## remove the viewports
#' popViewport(0)
#'
#' ## weighted images: the size of a cell is proportional to the number of
#' ## objects it represents (here, the size of the k-means clusters)
#' x_large <- rbind(matrix(rnorm(1000), ncol = 2), matrix(rnorm(1000, 8), ncol = 2),
#'   matrix(rnorm(20, 4), ncol = 2))
#' take <- sample_kmeans(x_large, 60)
#' d_sample <- dist(x_large[take, ])
#' o <- seriate(d_sample, "MST")
#' pimage(d_sample, o, main = "Equal cell sizes")
#' pimage(d_sample, o, weight = attr(take, "weight"), main = "Weighted by cluster size")
#'
#' ## put several pimage_grid() plots on a page (use grid viewports and newpage = FALSE)
#' # set up grid layout
#' library(grid)
#' grid.newpage()
#' top_vp <- viewport(layout = grid.layout(nrow = 1, ncol = 2,
#'   widths = unit(c(.4, .6), units = "npc")))
#' col1_vp <- viewport(layout.pos.row = 1, layout.pos.col = 1, name = "col1_vp")
#' col2_vp <- viewport(layout.pos.row = 1, layout.pos.col = 2, name = "col2_vp")
#' splot <- vpTree(top_vp, vpList(col1_vp, col2_vp))
#' pushViewport(splot)
#'
#' seekViewport("col1_vp")
#' o <- seriate(d)
#' pimage_grid(x, c(o, NA), col_labels = FALSE, main = "Data",
#'   newpage = FALSE)
#'
#' seekViewport("col2_vp")
#' ## add the reordered dissimilarity matrix for rows
#' pimage_grid(d, o, main = "Distances",
#'   newpage = FALSE)
#'
#' popViewport(0)
#'
#'
#' ##-------------------------------------------------------------
#' ## ggplot2 Examples
#' if (require("ggplot2")) {
#'
#' library("ggplot2")
#'
#' set.seed(1234)
#' data(iris)
#' x <- as.matrix(iris[sample(nrow(iris), 20) , -5])
#'
#' ggpimage(x, prop = TRUE)
#'
#'
#' # A matrix with positive and negative values
#' x_scaled <- scale(x)
#' ggpimage(x_scaled, order = TRUE, prop = TRUE)
#'
#' ## Example: Distance Matrix
#' # Show a reordered distance matrix (distances between rows).
#' # Dark means low distance. The aspect ratio is automatically fixed to 1:1
#' # using prop = TRUE
#' d <- dist(x)
#' ggpimage(d, order = TRUE)
#'
#' # Show only distances that are smaller than 2 using limits on z.
#' ggpimage(d, order = TRUE, zlim = c(0, 2))
#'
#' ## Example: Correlation Matrix
#' # we calculate correlation between rows and seriate the matrix
#' r <- cor(t(x))
#' o <- seriate(as.dist(sqrt(1 - cor(t(x)))))
#' ggpimage(r, order = c(o, o),
#'   upper_tri = FALSE, diag = FALSE,
#'   zlim = c(-1, 1),
#'   reverse_columns = TRUE) + labs(title = "Correlation matrix")
#'
#' ## Example: Custom themes and colors
#' # Reorder matrix, use custom colors, add a title,
#' # and hide colorkey.
#' ggpimage(x) +
#'   theme(legend.position = "none") +
#'   labs(title = "Random Data") + xlab("Variables")
#'
#' # Add lines
#' ggpimage(x) +
#'   geom_hline(yintercept = seq(0, nrow(x)) + .5) +
#'   geom_vline(xintercept = seq(0, ncol(x)) + .5)
#'
#' # Use custom color palettes: Gray scale, Colorbrewer (provided in ggplot2) and colorspace
#' ggpimage(d, order = seriate(d), upper_tri = FALSE) +
#'   scale_fill_gradient(low = "black", high = "white", na.value = "white")
#'
#' ggpimage(d, order = seriate(d), upper_tri = FALSE) +
#'   scale_fill_distiller(palette = "Spectral", direction = +1, na.value = "white")
#' }
#' @importFrom graphics axis box image mtext par plot.new plot.window rect strwidth text title
#' @export
pimage <- function(x,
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
  weight = NULL,
  ...) {
  .pimage_impl(x, order = order, col = col, main = main, sub = sub,
    xlab = xlab, ylab = ylab, zlim = zlim, key = key, keylab = keylab,
    symkey = symkey, upper_tri = upper_tri, lower_tri = lower_tri, diag = diag,
    row_labels = row_labels, col_labels = col_labels, prop = prop,
    flip_axes = flip_axes, reverse_columns = reverse_columns, weight = weight,
    ...)
}

## Implementation of pimage(). The additional arguments are used by
## dissplot() and hmap(): .add is a function that is called with the geometry of
## the plot (while the plot is still active so user coordinates can be used) and
## .mar_extra adds lines to the margins (bottom, left, top, right). It can also
## be a function(fin, lh, mar) that is called after the plot was started with
## the size of the figure in inches (fin), the inches per line (lh) and the
## margins used without the extra lines (mar, in lines: bottom, left, top, right)
## and returns the extra lines (needed if the extra margins depend on the size
## of the figure). .row_labels_side = 4 draws the row labels right of the image
## (instead of left; the key is then right of the labels). .mar_labels overrides
## the lines used for the labels (bottom, and left or right). .key_lines
## reserves lines right of the labels for an additional key drawn by .add (its
## position is returned in the geometry as key_x).
.pimage_impl <- function(x,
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
  weight = NULL,
  .add = NULL,
  .mar_extra = c(0, 0, 0, 0),
  .row_labels_side = 2L,
  .mar_labels = NULL,
  .key_lines = NULL,
  .key_threshold = NULL,
  ...) {
  is_dist <- inherits(x, "dist")

  if (inherits(x, "table"))
    x <- table2matrix(x)
  else if (!is_dist)
    x <- as.matrix(x)

  if (is.null(prop))
    prop <- if (is_dist) TRUE else isSymmetric(x)

  # weights (reordered with x); the weights of an order that is the result of a
  # plot function (e.g., VAT()) are used if weight is NULL
  if (is.null(weight))
    weight <- .order_weight(order, if (is_dist) attr(x, "Size") else nrow(x))
  wt <- if (is_dist)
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
    wt <- .weight_permute(wt, order)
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
  wt <- .weight_transform(wt, flip_axes, reverse_columns)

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

  # rows are plotted top to bottom
  if (is.null(wt)) {
    xs <- seq_len(nc)
    ys <- seq_len(nr)
    xl <- c(.5, nc + .5)
    yl <- c(.5, nr + .5)
    col_at <- seq_len(nc)
    row_at <- nr:1
    raster <- TRUE
  } else {
    # cells with variable width and height: cell boundaries are used and the
    # image is drawn as rectangles (no raster)
    cx <- .weight_cells(wt$col, nc)
    cy <- .weight_cells(wt$row, nr)
    xs <- c(0, cx$right)
    ys <- c(0, cumsum(rev(cy$width)))
    xl <- c(0, cx$total)
    yl <- c(0, cy$total)
    col_at <- cx$center
    row_at <- cy$total - cy$center
    raster <- FALSE
  }
  # only the margins, pty and xpd are changed and restored, so the plot can be
  # used in a figure created by par(mfrow), layout() or split.screen().
  op <- par(c("mar", "pty", "xpd"))
  on.exit(try(par(op), silent = TRUE))

  # margins in lines
  mar_bottom <- if (col_labels)
    max(strwidth(colnames(x), units = "inches", cex = par("cex")) /
        par("csi")) + 2
  else
    1
  row_lab_lines <- if (row_labels)
    max(strwidth(rownames(x), units = "inches", cex = par("cex")) /
        par("csi")) + 2
  else
    1
  labels_right <- .row_labels_side == 4L
  mar_left <- if (labels_right) 1 else row_lab_lines
  mar_right_labels <- if (labels_right) row_lab_lines else 1
  if (!is.null(.mar_labels)) {
    mar_bottom <- .mar_labels[1]
    if (labels_right) mar_right_labels <- .mar_labels[2]
    else mar_left <- .mar_labels[2]
  }
  mar_top <- if (has_sub) 4 else if (nzchar(main)) 3 else 1
  # lines used by the labels (the extra lines are outside)
  mar_labels <- c(bottom = mar_bottom, left = mar_left)
  # margins without the extra lines (bottom, left, top, right)
  mar_base <- c(mar_bottom, mar_left, mar_top, NA)
  extra0 <- if (is.function(.mar_extra)) c(0, 0, 0, 0) else .mar_extra
  mar_bottom <- mar_bottom + extra0[1]
  mar_left <- mar_left + extra0[2]
  mar_top <- mar_top + extra0[3]

  # keys are right of the row labels if they are on the right
  key_shift <- if (labels_right && row_labels) max(mar_right_labels - 1.5, 0) else 0
  # the color key is drawn in the right margin: gap, bar, tick labels, label
  if (key) {
    key_at <- pretty(zlim)
    key_at <- key_at[key_at >= zlim[1] & key_at <= zlim[2]]
    key_label_w <- max(strwidth(format(key_at), units = "inches", cex = par("cex")) /
        par("csi"))
    key_bar <- c(gap = .5 + key_shift, width = 1)
    mar_right <- sum(key_bar) + .5 + key_label_w + .5 + (if (has_keylab) 1.5 else 0)
  } else
    mar_right <- mar_right_labels
  if (!is.null(.key_lines))
    mar_right <- max(mar_right, key_shift + .key_lines)
  mar_base[4] <- mar_right
  mar_right <- mar_right + extra0[4]

  par(mar = c(mar_bottom, mar_left, mar_top, mar_right), pty = "m", xpd = FALSE)

  # start the new plot (moves to the next figure for mfrow/layout)
  plot.new()

  if (is.function(.mar_extra)) {
    # extra margins that depend on the size of the figure
    .mar_extra <- .mar_extra(par("fin"), par("mai")[4] / par("mar")[4], mar_base)
    mar_bottom <- mar_base[1] + .mar_extra[1]
    mar_left <- mar_base[2] + .mar_extra[2]
    mar_top <- mar_base[3] + .mar_extra[3]
    mar_right <- mar_base[4] + .mar_extra[4]
    par(mar = c(mar_bottom, mar_left, mar_top, mar_right))
  }

  if (prop) {
    # cells are square: make the plot region fit the image and center the image
    # and the key in the figure
    mai <- par("mai")
    fin <- par("fin")
    avail_w <- fin[1] - mai[2] - mai[4]
    avail_h <- fin[2] - mai[1] - mai[3]
    ratio <- diff(xl) / diff(yl)
    if (avail_w / avail_h > ratio) {
      extra <- avail_w - avail_h * ratio
      mai[c(2, 4)] <- mai[c(2, 4)] + extra / 2
    } else {
      extra <- avail_h - avail_w / ratio
      mai[c(1, 3)] <- mai[c(1, 3)] + extra / 2
    }
    par(mai = mai)
  }
  plot.window(xl, yl, xaxs = "i", yaxs = "i", asp = if (prop) 1 else NA)

  zt <- t(z)[, nr:1, drop = FALSE]
  if (raster) {
    image(xs, ys, zt, col = col, zlim = zlim, useRaster = TRUE, add = TRUE)
  } else {
    # cells with variable size are drawn as rectangles. The border has the
    # color of the cell to avoid gaps between the cells.
    zt[zt < zlim[1] | zt > zlim[2]] <- NA
    cell_col <- as.vector(.map_color(zt, col, zlim))
    rect(
      rep(xs[-length(xs)], times = nr),
      rep(ys[-length(ys)], each = nc),
      rep(xs[-1L], times = nr),
      rep(ys[-1L], each = nc),
      col = cell_col,
      border = cell_col,
      lwd = 0.5
    )
  }
  # the plot region fits the image (also for prop = TRUE)
  box()

  # mtext() draws all labels (axis() would drop overlapping ones)
  if (col_labels)
    mtext(colnames(x), side = 1, at = col_at, las = 2, line = .3)
  if (row_labels)
    mtext(rownames(x), side = if (labels_right) 4L else 2L, at = row_at,
      las = 1, line = .3)

  if (nzchar(xlab))
    mtext(xlab, side = 1, line = mar_bottom - 1)
  if (nzchar(ylab))
    mtext(ylab, side = 2, line = mar_left - 1)

  extra_top <- .mar_extra[3]
  if (nzchar(main))
    title(main = main, line = if (has_sub) 1.8 + extra_top else
      if (extra_top > 0) 1.15 + extra_top else NA)
  if (has_sub)
    mtext(sub, side = 3, line = .6 + extra_top, cex = .85)

  # geometry of the plot (user coordinates per line of margin)
  par(xpd = NA)
  lh <- par("mai")[4] / par("mar")[4]         # inches per line
  ux <- diff(par("usr")[1:2]) / par("pin")[1] # user units per inch
  uy <- diff(par("usr")[3:4]) / par("pin")[2]
  if (!is.null(.add))
    .add(list(xl = xl, yl = yl, col_at = col_at, row_at = row_at,
      weighted = !is.null(wt), lh = lh, ux = ux, uy = uy,
      mar_labels = mar_labels,
      key_x = xl[2] + (.5 + key_shift) * lh * ux))

  if (key) {
    # the key is drawn in the right margin next to the image
    x0 <- xl[2] + key_bar[["gap"]] * lh * ux
    x1 <- x0 + key_bar[["width"]] * lh * ux
    yb <- seq(yl[1], yl[2], length.out = length(col) + 1)
    key_col <- col
    if (!is.null(.key_threshold)) {
      # white out the part of the key above the threshold
      centers <- zlim[1] + (seq_along(col) - .5) / length(col) * diff(zlim)
      key_col[centers > .key_threshold] <- NA
    }
    rect(x0, yb[-length(yb)], x1, yb[-1], col = key_col, border = NA)
    rect(x0, yl[1], x1, yl[2])

    ypos <- yl[1] + (key_at - zlim[1]) / diff(zlim) * diff(yl)
    axis(4, at = ypos, labels = format(key_at), las = 1, pos = x1,
      lwd = 0, lwd.ticks = 1, line = 0)
    if (has_keylab)
      text(x1 + (.5 + key_label_w + 1.2) * lh * ux, mean(yl), keylab, srt = 90)
  }

  invisible(order)
}
