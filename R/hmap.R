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

#' Plot Heat Map Reordered Using Seriation
#'
#' Provides heatmaps reordered using several different seriation methods. This
#' includes dendrogram based reordering with optimal leaf order and matrix
#' seriation-based heat maps.
#'
#' For dendrogram based heat maps, the arguments are passed on to
#' [stats::heatmap()] in \pkg{stats}. The following arguments for `heatmap()`
#' cannot be used: `margins`, `Rowv`, `Colv`, `hclustfun`, `reorderfun`.
#'
#' For dendrogram based heat maps, [stats::heatmap()] creates its own layout
#' (using [graphics::layout()]), so these plots cannot be combined with
#' `par(mfrow)` or `layout()`.
#'
#' Heat maps that show the seriated distance matrices in the margins
#' (`plot_margins = "distances"`) and heat maps without margins
#' (`plot_margins = "none"`) are drawn with [pimage()] using base graphics in
#' a single plot, so they can be combined with `par(mfrow)`, `layout()` and
#' `split.screen()`. For distance margins, the distances between the rows are
#' shown left of the image and the distances between the columns above the image.
#' Both are drawn as squares (of the size of the image's height and width), each with
#' its own color range and color key: the key for the row distances is above the
#' row distances and the key for the column distances is right of the column
#' distances. The row labels and the color key of the image are shown right of
#' the image (as in [pimage()]). The title is centered over the image and the
#' row distances.
#' Further arguments include:
#' - `prop` a logical indicating whether the height and width of `x` should
#'   be plotted proportional to its dimensions.
#' - `showdist` Display seriated dissimilarity matrices? Values are
#'   `"none"`, `"both"`, `"rows"` or `"columns"`.
#' - `key` which color keys are shown: `"none"` (or `FALSE`), `"matrix"` (the key
#'   for the image) or `"both"` (the default, also `TRUE`; the key for the image and
#'   the keys for the distance matrices shown in the margins).
#' - `key.lab` Label plotted next to the color key.
#' - `margins` the margins for the labels below and right of the image
#'   are calculated automatically or can be specified as a vector of two
#'   numbers (in lines).
#' - `zlim` range of values displayed.
#' - `col`, `col_dist` color palettes used.
#' - `main` plot title and `keylab` label of the color key.
#'
#' @family plots
#'
#' @inheritParams pimage
#' @param x a matrix or a dissimilarity matrix of class dist. If a
#' dissimilarity matrix is used, then the `distfun` is ignored.
#' @param distfun function used to compute the distance (dissimilarity) between
#' both rows and columns. For `gghmap()`, this
#' parameter is passed on in `control`.
#' @param method a character strings indicating the used seriation algorithm
#' (see [seriate.dist()]).
#' If the method results in a dendrogram then
#' [stats::heatmap()] is used to show the dendrograms, otherwise
#' reordered distance matrices are shown instead.
#' @param control a list of control options passed on to the seriation
#' algorithm specified in `method`.
#' @param scale character indicating if the values should be centered and
#' scaled in either the row direction or the column direction, or none. Default
#' is none.
#' @param plot_margins character indicating what to show in the margins. Options are:
#'   `"auto"`, `"dendrogram"`, `"distances"`, or `"none"`.
#' @param col a list of colors used.
#' @param col_dist colors used for displaying distances.
#' @param \dots further arguments passed on to [stats::heatmap()].
#' @return An invisible list with elements:
#' \item{rowInd, colInd}{index permutation vectors.}
#' \item{reorder_method}{name of the method used to reorder the matrix.}
#'
#' The list may contain additional elements (dendrograms, colors, etc).
#'
#' @author Michael Hahsler
#' @keywords hplot
#' @examples
#' data("Wood")
#'
#' # Default heatmap does Euclidean distance, hierarchical clustering with
#' # complete-link and optimal leaf ordering. Note that the rows are
#' # ordered top-down in the seriation order (stats::heatmap orders in reverse)
#' hmap(Wood, main = "Wood (opt. leaf ordering)")
#' hmap(Wood, plot_margins = "distances", main = "Wood (opt. leaf ordering)")
#'
#' # Heatmap with correlation-based distance, green-red color (greenred is
#' # predefined) and optimal leaf ordering and no row label
#' dist_cor <- function(x) as.dist(sqrt(1 - cor(t(x))))
#' hmap(Wood, distfun = dist_cor, col = greenred(100),
#'   main = "Wood (reordered by corr. between obs.)")
#'
#' # Heatmap for distances
#' d <- dist(Wood)
#' hmap(d, main = "Wood (Euclidean distances)")
#'
#' # order-based with dissimilarity matrices
#' hmap(Wood, method = "MDS_angle",
#'   col = greenred(100), col_dist = greens(100, power = 2),
#'   keylab = "norm. Expression", main = "Wood (reordered with distances)")
#'
#' # Manually create a simple heatmap with pimage.
#' o <- seriate(Wood, method = "heatmap",
#'    control = list(dist_fun = dist, seriation_method = "OLO_ward"))
#' o
#'
#' pimage(Wood, o)
#'
#' # Note: method heatmap calculates reordered hclust objects which can be used
#' #       for many heatmap implementations like the standard implementation in
#' #       package stats.
#' heatmap(Wood, Rowv = as.dendrogram(o[[1]]), Colv = as.dendrogram(o[[2]]))
#'
#' # ggplot 2 version does not support dendrograms in the margin (for now)
#' if (require("ggplot2")) {
#'   library("ggplot2")
#'
#'   gghmap(Wood) + labs(title = "Wood", subtitle = "Optimal leaf ordering")
#'
#'   dist_cor <- function(x) as.dist(sqrt(1 - cor(t(x))))
#'   gghmap(Wood, distfun = dist_cor) +
#'     labs(title = "Wood", subtitle = "Reordered by correlation between observations") +
#'     scale_fill_gradient2(low = "darkgreen", high = "red")
#'
#'   gghmap(d, prop = TRUE) +
#'     labs(title = "Wood", subtitle = "Euclidean distances, reordered")
#' }
#' @export
hmap <- function(x,
                 distfun = stats::dist,
                 method = "OLO_complete",
                 control = NULL,
                 scale = c("none", "row", "column"),
                 plot_margins = "auto",
                 col = NULL,
                 col_dist = grays(power = 2),
                 row_labels = NULL,
                 col_labels = NULL,
                 ...) {
  scale <- match.arg(scale)
  plot_margins <-
    match.arg(plot_margins, c("auto", "dendrogram", "distances", "none"))

  if (is.null(col)) {
    if (any(x < 0, na.rm = TRUE))
      col <- .diverge_pal()
    else
      col <- .sequential_pal()
  }

  # dist or matrix?
  if (inherits(x, "dist")) {
    dist_row <- dist_col <- x
    o <- seriate(x,
                 method = method, control = control)[[1]]
    o <- ser_permutation(o, o)
    x <- as.matrix(x)

    # dist uses reversed colors!
    col <- rev(col)
  } else {
    if (!is.matrix(x))
      x <- as.matrix(x)

    o <-
      seriate(
        x,
        "Heatmap",
        seriation_method = method,
        dist_fun = distfun,
        seriation_control = control,
        scale = scale
      )
  }

  if (plot_margins == "auto") {
    if (all(sapply(o, inherits, "hclust")))
      plot_margins <- "dendrogram"
    else
      plot_margins <- "distances"
  }

  if (plot_margins == "dendrogram" &&
      !all(sapply(o, inherits, "hclust"))) {
    warning(
      "Dendrogramms not available for all dimensions! Plotting distance matrices instead."
    )
    plot_margins <- "distances"
  }

  if (plot_margins == "dendrogram") {
    # heatmap by default scales rows: we don't want that!
    # options are ignored for now: we use ...

    stats::heatmap(
      x,
      Rowv = stats::as.dendrogram(rev(o[[1]])),
      Colv = stats::as.dendrogram(o[[2]]),
      scale = scale,
      col = col,
      labRow = row_labels,
      labCol = col_labels,
      ...
    )

  } else if (plot_margins == "distances") {
    ### we plot seriated distance matrices
    #pimage(x, o, col = col, row_labels = row_labels, col_labels = col_labels, ...)
    .hmap_dist(
      x,
      method,
      dist_row = distfun(x),
      dist_col = distfun(t(x)),
      o,
      col = col,
      col_dist = col_dist,
      row_labels = row_labels,
      col_labels = col_labels,
      ...
    )
  } else
    pimage(x,
           o,
           col = col,
           row_labels = row_labels,
           col_labels = col_labels,
           ...)

  ## return permutation indices
  return(invisible(list(
    o = o,
    seriation_method = method
  )))

}

## base graphics dissimilarity plot with seriation. The image of x is drawn by
## pimage() (one plot) and the seriated distance matrices and the color key are
## added in the margins (left: row distances; top: column distances; top-left
## corner: color key), so the plot can be used with par(mfrow) and layout().
.hmap_dist <-
  function(x,
           method,
           dist_row,
           dist_col,
           o,
           ...) {
    o_row <- o[[1]]
    o_col <- o[[2]]

    ## options
    options <- list(...)
    options <- .get_parameters(
      options,
      list(
        col       = if (any(x < 0))
          .diverge_pal()
        else
          .sequential_pal(),
        col_dist  = grays,
        prop      = FALSE,
        main      = NULL,
        key       = "both",
        keylab   = "",
        row_labels    = NULL,
        col_labels    = NULL,
        showdist  = "both",
        symm      = FALSE,
        margins   = NULL,
        zlim      = if (any(x < 0, na.rm = TRUE))
          max(abs(range(x, na.rm = TRUE))) * c(-1, 1)
        else
          range(x, na.rm = TRUE),
        newpage   = NULL,
        gp        = NULL
      )
    )

    if (!is.null(options$newpage) || !is.null(options$gp))
      warning("The grid options 'newpage' and 'gp' are not used anymore (use par(mfrow) or layout() to arrange plots).",
        call. = FALSE)

    options$col_dist <- rev(options$col_dist)
    key <- if (isFALSE(options$key)) "none" else if (isTRUE(options$key)) "both" else
      options$key
    .key_options <- c("none", "matrix", "both")
    key <- .key_options[pmatch(key, .key_options)]
    if (length(key) != 1L || is.na(key))
      stop("Unknown value for key. Use FALSE or one of: ",
           paste(dQuote(.key_options), collapse = ", "))
    .showdist_options <- c("none", "row", "column", "both")
    options$showdist <- .showdist_options[pmatch(options$showdist,
                                                 .showdist_options)]
    if (is.na(options$showdist))
      stop("Unknown value for showdist. Use one of: ",
           paste(dQuote(.showdist_options), collapse = ", "))

    ## if symmetric then we only use o_row and dist_row
    if (length(o_row) == length(o_col) && options$symm == TRUE) {
      o_col <- o_row
      dist_col <- dist_row
    }

    x <- permute(x, ser_permutation(o_row, o_col))
    main <- if (is.null(options$main)) "" else options$main

    if (options$showdist == "none") {
      pimage(
        x,
        order = NULL,
        col = options$col,
        main = main,
        zlim = options$zlim,
        row_labels = options$row_labels,
        col_labels = options$col_labels,
        prop = options$prop,
        key = key != "none"
      )
      return(invisible(NULL))
    }

    m_row <- as.matrix(permute(dist_row, o_row))
    m_col <- as.matrix(permute(dist_col, o_col))
    nr <- nrow(x)
    nc <- ncol(x)
    gap <- .5   # lines between the panels
    prop <- isTRUE(options$prop)
    show_row <- options$showdist %in% c("row", "both")
    show_col <- options$showdist %in% c("column", "both")

    ## each distance panel uses its own color range and has its own key: the key
    ## of the row distances is above the row distances and the key of the column
    ## distances is right of the column distances.
    zlim_row <- range(m_row, na.rm = TRUE)
    zlim_col <- range(m_col, na.rm = TRUE)
    ticks_col <- .hmap_ticks(zlim_col)
    # lines right of the labels: gap, bar, tick labels
    key_lines <- .5 + 1 + .5 + max(strwidth(format(ticks_col), units = "inches",
      cex = par("cex")) / par("csi")) + .5
    has_main <- nzchar(main)

    ## The distance matrices are squares: the row distances are as wide as the
    ## image is high and the column distances are as high as the image is wide.
    ## The size of the image depends on the size of the figure, so the extra
    ## margins (in lines) are calculated by pimage() when the plot is started.
    ## The image and the panels together are a square that is centered in the
    ## figure. With prop = TRUE the cells of the image are squares, otherwise
    ## the image is a square.
    extra <- function(fin, lh, mar) {
      w <- max(fin[1] - (mar[2] + mar[4] + gap) * lh, 0)
      h <- max(fin[2] - (mar[1] + mar[3] + gap) * lh, 0)
      side <- min(w, h)
      if (prop) {
        w_img <- side * nc / (nr + nc)
        h_img <- side * nr / (nr + nc)
      } else
        w_img <- h_img <- side / 2
      # center the plot in the figure
      free_w <- (w - side) / lh / 2
      free_h <- (h - side) / lh / 2
      # the title (2 lines) is above the column distances
      c(free_h, h_img / lh + gap + free_w,
        w_img / lh + gap + free_h + (if (has_main) 2 else 0), free_w)
    }

    add <- function(g) {
      gx <- gap * g$lh * g$ux
      gy <- gap * g$lh * g$uy
      # squares in inches
      w_row <- diff(g$yl) / g$uy * g$ux
      h_col <- diff(g$xl) / g$ux * g$uy

      # rows
      x1 <- g$xl[1] - gx
      x0 <- x1 - w_row
      if (show_row)
        .hmap_panel(m_row, x0, x1, g$yl[1], g$yl[2], options$col_dist, zlim_row)
      # columns
      y0 <- g$yl[2] + gy
      y1 <- y0 + h_col
      if (show_col)
        .hmap_panel(m_col, g$xl[1], g$xl[2], y0, y1, options$col_dist, zlim_col)

      # key of the row distances above the row distances
      if (show_row && key == "both")
        .hmap_key_h(zlim_row, options$col_dist, x0, x1,
          g$yl[2] + .6 * g$lh * g$uy, g$lh * g$uy)
      # key of the column distances right of the column distances
      if (show_col && key == "both")
        .hmap_key_v(zlim_col, options$col_dist, g$key_x,
          g$key_x + g$lh * g$ux, y0, y1)

      # title centered over the image and the row distances
      if (has_main)
        text((x0 + g$xl[2]) / 2, y1 + .8 * g$lh * g$uy, main, font = 2,
          cex = 1.2, adj = c(.5, 0))
    }

    pimage(
      x,
      order = NULL,
      col = options$col,
      main = "",
      zlim = options$zlim,
      key = key != "none",
      keylab = options$keylab,
      row_labels = options$row_labels,
      col_labels = options$col_labels,
      prop = prop,
      .add = add,
      .mar_extra = extra,
      .row_labels_side = 4L,
      .mar_labels = if (is.null(options$margins)) NULL else
        rep_len(options$margins, 2),
      .key_lines = if (show_col && key == "both") key_lines else NULL
    )
    invisible(NULL)
  }

## draw a distance matrix as an image in the user coordinates x0 to x1 and
## y0 to y1 (rows are plotted top to bottom)
.hmap_panel <- function(m, x0, x1, y0, y1, col, zlim) {
  n <- nrow(m)
  if (diff(zlim) == 0)
    zlim <- zlim + c(-.5, .5)
  image(seq(x0, x1, length.out = ncol(m) + 1),
    seq(y0, y1, length.out = n + 1),
    t(m)[, n:1, drop = FALSE],
    col = col, zlim = zlim, useRaster = TRUE, add = TRUE)
  rect(x0, y0, x1, y1)
}

## ticks for a color key
.hmap_ticks <- function(zlim) {
  if (diff(zlim) == 0)
    zlim <- zlim + c(-.5, .5)
  ticks <- pretty(zlim)
  ticks[ticks >= zlim[1] & ticks <= zlim[2]]
}

## horizontal color key from x0 to x1 (user coordinates) with the bottom of the
## bar at y (line_h is the height of a line in user units of y). The tick labels
## are above the bar.
.hmap_key_h <- function(zlim, col, x0, x1, y, line_h) {
  if (diff(zlim) == 0)
    zlim <- zlim + c(-.5, .5)
  bx <- seq(x0, x1, length.out = length(col) + 1)
  rect(bx[-length(bx)], y, bx[-1], y + line_h, col = col, border = NA)
  rect(x0, y, x1, y + line_h)
  ticks <- .hmap_ticks(zlim)
  text(x0 + (ticks - zlim[1]) / diff(zlim) * (x1 - x0), y + line_h * 1.3,
    format(ticks), adj = c(.5, 0), cex = .8)
}

## vertical color key from y0 to y1 with the bar between x0 and x1 (user
## coordinates). The tick labels are right of the bar (as in pimage()).
.hmap_key_v <- function(zlim, col, x0, x1, y0, y1) {
  if (diff(zlim) == 0)
    zlim <- zlim + c(-.5, .5)
  by <- seq(y0, y1, length.out = length(col) + 1)
  rect(x0, by[-length(by)], x1, by[-1], col = col, border = NA)
  rect(x0, y0, x1, y1)
  ticks <- .hmap_ticks(zlim)
  axis(4, at = y0 + (ticks - zlim[1]) / diff(zlim) * (y1 - y0),
    labels = format(ticks), las = 1, pos = x1, lwd = 0, lwd.ticks = 1, line = 0)
}
