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
#' Provides heatmaps reordered using several different seriation methods. 
#' For general seriation orders, distance matrices are shown in the margins.
#' For hierarchical clustering-based, dendrograms can be shown. 
#'
#' ## Heatmaps with distance matrices
#' `hmap_dist()` draws the
#' heat map with [pimage()] and adds the seriated distance matrices of the rows
#' (left) and the columns (top) in the margins. This follows the matrix
#' visualization approach of Legát (2005) and can be used with any seriation method
#' or manually created orders. 
#' Additional arguments in `...` (e.g.,
#' `zlim`, `key`, `keylab`, `sub`) are passed on to [pimage()]. 
#' The distance matrices options are set with
#' `margin_parameter`.
#'
#' ## Heatmaps with dendrograms
#' For dendrogram-based heat maps, the arguments are passed on to
#' [stats::heatmap()] in \pkg{stats}. The following arguments for `heatmap()`
#' cannot be used: `Rowv`, `Colv`, `hclustfun`, `reorderfun`.
#'
#' ## Deprecated: hmap()
#' `hmap()` is deprecated. It is only kept for compatibility and chooses
#' between `hmap_dist()` and `hmap_dendrogram()` with `plot_margins`.
#' Use `hmap_dist()` or `hmap_dendrogram()` instead.
#'
#' @family plots
#'
#' @inheritParams pimage
#' @param asp the aspect ratio of the cells in the image (height divided by
#' width). `1` gives square cells and the default `NA` fills the available space.
#' @param prop deprecated; use `asp = 1` instead of `prop = TRUE` and
#' `asp = NA` instead of `prop = FALSE`.
#' @param x a matrix or a dissimilarity matrix of class dist. If a
#' dissimilarity matrix is used, then `distfun`/`dist_measure` is ignored.
#' @param distfun function used to compute the distance (dissimilarity) between
#' both rows and columns (`hmap()` and `gghmap()` only; for `gghmap()`, this
#' parameter is passed on in `control`). `hmap_dist()` and `hmap_dendrogram()`
#' use `dist_measure`.
#' @param sample `NULL`, a single integer, a vector of object indices or a
#' function (see [order_plot()]). If `x` has more than `sample` rows, a random
#' sample of rows is shown (only used if the order is created by seriation, not
#' for an existing order). The columns are not sampled. Use `NULL` to always show
#' all rows.
#' @param dist_measure used only if `x` is a data matrix or a data.frame. Either
#' the name of a distance measure supported by [stats::dist()] (`"euclidean"`,
#' `"maximum"`, `"manhattan"`, `"canberra"`, `"binary"` or `"minkowski"`) or a
#' function that takes a matrix (objects are rows) and returns a [dist] object.
#' The measure is used for the rows and the columns (the transposed data).
#' @param order a character string with the name of the seriation method used
#' (see [seriate.dist()]), a character vector with two names (the methods used for the rows and for
#' the columns; not for [dist] objects) or an existing order: the result of a seriation
#' function (see [find_order()]) with the permutations for the rows and
#' columns (for a [dist] object, one permutation).
#' If the order contains dendrograms (e.g., for `"OLO_complete"`) then
#' [stats::heatmap()] is used to show them in the margins of `hmap()`, otherwise
#' reordered distance matrices are shown instead.
#' The former argument `method` was renamed to `order`. Using `method` is
#' deprecated and gives a warning.
#' @param control a list of control options passed on to the seriation
#' algorithm specified in `order` (only `hmap()`; for the other functions
#' seriate with [seriate()] and pass the result as `order`).
#' @param scale character indicating if the values should be centered and
#' scaled in either the row direction or the column direction, or none. Default
#' is none.
#' @param plot_margins character indicating what to show in the margins. Options are:
#'   `"auto"`, `"dendrogram"`, `"distances"`, or `"none"`.
#' @param col a list of colors used.
#' @param col_dist colors used for displaying distances. Same as `margin_parameter$col`.
#' @param sub subtitle of the plot (for `hmap()` pass it in `...`). The default `NULL` shows the
#'   distance measure and the seriation method (e.g., "Euclidean distance ·
#'   OLO_complete order"). Use `""` to show no subtitle.
#' @param showdist which seriated distance matrices to show: `"both"`
#'   (default), `"row"`, `"column"` or `"none"`.
#' @param margins number of lines for the labels below and right of the image
#'   (calculated automatically if `NULL`).
#' @param margin_parameter a list with options for the two distance matrices in
#'   the margins: `col` (colors, default `grays(power = 2)`) and
#'   `key` (logical; show a color key for each distance matrix? default `TRUE`).
#' @param \dots further arguments. For `hmap_dist()` they are passed on to
#'   [pimage()]. Otherwise they are passed on to [stats::heatmap()].
#' @return An invisible list with elements:
#' \item{rowInd, colInd}{index permutation vectors.}
#' \item{reorder_method}{name of the method used to reorder the matrix.}
#'
#' The list may contain additional elements (dendrograms, colors, etc).
#'
#' @references
#' Legát, D. (2005): Matrix Visualization. _WDS'05 Proceedings of Contributed
#' Papers, Part I,_ 126--131. Prague: Matfyzpress.
#' @author Michael Hahsler
#' @keywords hplot
#' @examples
#' # we will use a sampe of 50 trees from the Wood dataset
#' data("Wood")
#' set.seed(1234)
#' Wood <- Wood[sample(nrow(Wood), 50), ]
#'
#' # Default heatmap does Euclidean distance, hierarchical clustering with
#' # complete-link and optimal leaf ordering. Note that the rows are
#' # ordered top-down in the seriation order (stats::heatmap orders in reverse)
#' hmap_dendrogram(Wood, main = "Wood")
#' hmap_dist(Wood, main = "Wood")
#'
#' # Heatmap with correlation-based distance, green-red color (greenred is
#' # predefined) and optimal leaf ordering and no row label
#' dist_cor <- function(x) as.dist(sqrt(2 * (1 - cor(t(x)))))
#' hmap_dendrogram(Wood, dist_measure = dist_cor, col = greenred(100),
#'   main = "Wood")
#'
#' # large matrices: a random sample of the rows is shown (default: 1000)
#' hmap_dist(Wood, sample = 10)
#'
#' # a different distance measure for rows and columns
#' hmap_dist(Wood, dist_measure = "manhattan")
#'
#' # Heatmap for distances
#' d <- dist(Wood)
#' hmap_dendrogram(d, main = "Wood")
#'
#' # order-based with dissimilarity matrices
#' hmap_dist(Wood, order = "MDS_angle", col = greenred(100),
#'   keylab = "norm. Expression", main = "Wood", 
#'   margin_parameter = list(col = greens(100, power = 2)))
#'
#' # use different seriation methods for the rows and the columns
#' hmap_dist(Wood, order = c("OLO_complete", "Identity"))
#'
#' # Manually create a simple heatmap with pimage.
#' o <- seriate(Wood, method = "OLO_ward")
#' o
#'
#' pimage(Wood, o)
#'
#' # an existing order (the result of seriate()) can also be used with hmap()
#' hmap_dist(Wood, order = o)
#' hmap_dendrogram(Wood, order = o)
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
#'   gghmap(Wood, distfun = dist_cor) +
#'     labs(title = "Wood", subtitle = "Reordered by correlation between observations") +
#'     scale_fill_gradient2(low = "darkgreen", high = "red")
#' }
#' @order 4
#' @export
hmap <- function(x,
                 distfun = stats::dist,
                 order = "OLO_complete",
                 control = NULL,
                 scale = c("none", "row", "column"),
                 plot_margins = "auto",
                 col = NULL,
                 col_dist = grays(power = 2),
                 row_labels = NULL,
                 col_labels = NULL,
                 margin_parameter = list(),
                 ...) {
  if ("method" %in% ...names())
    return(.hmap_method_deprecated(match.call(), parent.frame()))
  scale <- match.arg(scale)
  plot_margins <-
    match.arg(plot_margins, c("auto", "dendrogram", "distances", "none"))

  p <- .hmap_prepare(x, distfun, order, control, scale, col)

  if (plot_margins == "auto")
    plot_margins <-
      if (.hmap_has_dendrograms(p$o)) "dendrogram" else "distances"

  if (plot_margins == "dendrogram" && !.hmap_has_dendrograms(p$o)) {
    warning(
      "Dendrogramms not available for all dimensions! Plotting distance matrices instead."
    )
    plot_margins <- "distances"
  }

  if (plot_margins == "dendrogram")
    .hmap_dendrogram(p, distfun, scale, row_labels, col_labels, ...)
  else if (plot_margins == "distances") {
    if (is.null(margin_parameter$col))
      margin_parameter$col <- col_dist
    .hmap_dist(p, distfun, row_labels = row_labels, col_labels = col_labels,
               margin_parameter = margin_parameter, ...)
  } else
    pimage(p$x, p$o, col = p$col, row_labels = row_labels,
           col_labels = col_labels, ...)

  invisible(list(o = p$o, seriation_method = p$method))
}

#' @rdname hmap
#' @order 2
#' @export
hmap_dendrogram <- function(x,
                            order = "OLO_complete",
                            sample = 1000,
                            dist_measure = "euclidean",
                            scale = c("none", "row", "column"),
                            col = NULL,
                            row_labels = NULL,
                            col_labels = NULL,
                            sub = NULL,
                            ...) {
  if ("method" %in% ...names())
    return(.hmap_method_deprecated(match.call(), parent.frame()))
  if ("distfun" %in% ...names())
    stop("The argument 'distfun' was replaced by 'dist_measure'.", call. = FALSE)
  scale <- match.arg(scale)
  inp <- .hmap_input(x, order, sample, dist_measure)
  p <- .hmap_prepare(inp$x, inp$distfun, order, NULL, scale, col, inp$dist_label)

  if (!.hmap_has_dendrograms(p$o))
    stop("The order does not contain dendrograms for rows and columns. ",
         "Use hmap_dist() or hmap() instead.")

  .hmap_dendrogram(p, inp$distfun, scale, row_labels, col_labels, sub = sub, ...)
  invisible(list(o = p$o, seriation_method = p$method))
}

#' @rdname hmap
#' @order 1
#' @export
hmap_dist <- function(x,
                      order = "OLO_complete",
                      sample = 1000,
                      dist_measure = "euclidean",
                      scale = c("none", "row", "column"),
                      col = NULL,
                      main = "",
                      sub = NULL,
                      asp = NA,
                      zlim = NULL,
                      showdist = "both",
                      margins = NULL,
                      margin_parameter = list(),
                      prop = NULL,
                      ...) {
  asp <- .deprecated_asp(asp, missing(asp), prop, "hmap_dist")
  if ("method" %in% ...names())
    return(.hmap_method_deprecated(match.call(), parent.frame()))
  if ("distfun" %in% ...names())
    stop("The argument 'distfun' was replaced by 'dist_measure'.", call. = FALSE)
  scale <- match.arg(scale)
  inp <- .hmap_input(x, order, sample, dist_measure)
  p <- .hmap_prepare(inp$x, inp$distfun, order, NULL, scale, col, inp$dist_label)

  .hmap_dist(p, inp$distfun, main = main, sub = sub, asp = asp,
             zlim = zlim, showdist = showdist, margins = margins,
             margin_parameter = margin_parameter, ...)
  invisible(list(o = p$o, seriation_method = p$method))
}

## The argument method was renamed to order: call again with method renamed.
.hmap_method_deprecated <- function(cl, env) {
  warning("The argument 'method' of hmap functions is deprecated. Use 'order' instead.",
          call. = FALSE)
  if ("order" %in% names(cl))
    stop("Use only 'order' (not 'method').", call. = FALSE)
  names(cl)[names(cl) == "method"] <- "order"
  eval(cl, env)
}

## Input of hmap_dist() and hmap_dendrogram() (as in order_plot()): x is sampled
## (rows of data or objects of a dist object) if the order is created by
## seriation. The distances for the rows and the columns of the data are
## calculated with dist_measure (a name or a function), so distfun is a function
## that returns a dist object for the rows of a matrix.
.hmap_input <- function(x, order, sample, dist_measure) {
  if (!(inherits(x, "dist") || is.data.frame(x) || is.matrix(x)))
    stop("Argument 'x' needs to be a dist object, a data.frame or a matrix.")
  if (inherits(dist_measure, "dist"))
    stop("'dist_measure' needs to be the name of a distance measure or a function ",
         "(distances are needed for the rows and the columns).")

  if (.order_needs_seriation(order))
    x <- (if (inherits(x, "dist")) .sample_dist(x, NULL, sample) else
      .sample_data(x, NULL, sample))$x

  list(x = x,
       distfun = function(x) .dist_data(x, dist_measure),
       dist_label = if (is.character(dist_measure)) dist_measure)
}

## Shared first step of hmap(), hmap_dendrogram() and hmap_dist(): choose the
## default colors and get the order. order is the name of a seriation method (x
## is seriated) or a seriation result (see find_order()) with the permutations
## for the rows and columns (one for a dist object).
.hmap_prepare <- function(x, distfun, order, control, scale, col,
                          dist_label = NULL) {
  if (is.null(col))
    col <- if (any(x < 0, na.rm = TRUE)) .diverge_pal() else .sequential_pal()

  is_dist <- inherits(x, "dist")
  if (is_dist)
    dist_label <- .dist_label(x)
  o <- .hmap_order(x, distfun, order, control, scale)

  if (is_dist) {
    if (length(o) == 1L)
      o <- ser_permutation(o[[1]], o[[1]])
    x <- as.matrix(x)
    col <- rev(col) # dist uses reversed colors!
  } else
    x <- as.matrix(x)
  if (length(o) != 2L)
    stop("'order' needs to contain a permutation for the rows and the columns.")

  # seriation method: the name, or the method(s) stored in the order
  method <- if (.is_method_names(order))
    paste(unique(order), collapse = "/") else
    paste(unique(unlist(lapply(o, get_method))), collapse = "/")
  if (!nzchar(method)) method <- NULL

  list(x = x, o = o, col = col, dist_label = dist_label, method = method)
}

## The order (a ser_permutation) for hmap(), gghmap() and friends: seriate x
## with the method given as a name or use an existing order (see find_order()).
.hmap_order <- function(x, distfun, order, control, scale) {
  if (!.is_method_names(order))
    find_order(x, order)
  else if (inherits(x, "dist")) {
    if (length(order) != 1L)
      stop("'order' needs to be a single seriation method for a dist object.")
    seriate(x, method = order, control = control)
  } else {
    # one method name or two names (rows, columns)
    if (length(order) == 2L)
      order <- list(row = order[[1L]], col = order[[2L]])
    seriate(as.matrix(x), "Heatmap", seriation_method = order,
            dist_fun = distfun, seriation_control = control, scale = scale)
  }
}

## TRUE for the name of a seriation method or a vector with two names (rows, columns)
.is_method_names <- function(order)
  is.character(order) && length(order) %in% 1:2 && !anyNA(order)

.hmap_has_dendrograms <- function(o)
  all(sapply(o, inherits, "hclust"))

## Default subtitle: distance measure and seriation method (as in profile_plot()).
## The distance measure of distfun is found with the first rows of the data to
## avoid calculating all distances again.
.hmap_sub <- function(p, distfun) {
  label <- p$dist_label
  if (is.null(label)) {
    d <- tryCatch(distfun(p$x[seq_len(min(2L, nrow(p$x))), , drop = FALSE]),
                  error = function(e) NULL)
    label <- .dist_label(p$x, distfun, d)
  }
  if (is.null(p$method)) .dist_label_sub(label) else
    .profile_sub(label, p$method)
}

## heat map with dendrograms in the margins (stats::heatmap). The subtitle
## (below the title) is drawn in the outer margin since heatmap() only has a title.
.hmap_dendrogram <- function(p, distfun, scale, row_labels, col_labels,
                             sub = NULL, main = NULL, ...) {
  if (is.null(sub))
    sub <- .hmap_sub(p, distfun)
  has_sub <- nzchar(sub)
  has_main <- !is.null(main) && nzchar(main)

  if (has_sub) {
    op <- par(oma = par("oma") + c(0, 0, if (has_main) 3.5 else 2, 0))
    on.exit(par(op))
  }

  dots <- .check_dots(list(...), unique(c(names(formals(stats::heatmap)),
    names(formals(graphics::image.default)), names(graphics::par()))))
  r <- do.call(stats::heatmap, c(list(
    p$x,
    Rowv = stats::as.dendrogram(rev(p$o[[1]])),
    Colv = stats::as.dendrogram(p$o[[2]]),
    scale = scale,
    col = p$col,
    labRow = row_labels,
    labCol = col_labels,
    main = if (has_sub) NULL else main
  ), dots))

  if (has_sub) {
    if (has_main)
      mtext(main, side = 3, outer = TRUE, line = 1.9, font = 2, cex = 1.2)
    mtext(sub, side = 3, outer = TRUE, line = 0.6, cex = 0.85)
  }
  invisible(r)
}

## Heat map drawn by pimage() (one plot) with the seriated distance matrices
## and color keys added in the margins (left: row distances; top: column
## distances; top-left corner: color key), so the plot can be used with
## par(mfrow) and layout(). The distance panels are drawn by .hmap_panel() and
## the .hmap_key_*() functions in the .add callback of pimage(). All other
## arguments (...) are passed on to pimage().
.hmap_dist <- function(p,
                       distfun,
                       main = "",
                       sub = NULL,
                       asp = NA,
                       zlim = NULL,
                       showdist = "both",
                       margins = NULL,
                       margin_parameter = list(),
                       ...) {
  mp <- utils::modifyList(list(col = grays(power = 2), key = TRUE),
                          as.list(margin_parameter))
  col_dist <- rev(mp$col)
  margin_key <- isTRUE(mp$key)

  showdist_options <- c("none", "row", "column", "both")
  showdist <- showdist_options[pmatch(showdist, showdist_options)]
  if (length(showdist) != 1L || is.na(showdist))
    stop("Unknown value for showdist. Use one of: ",
         paste(dQuote(showdist_options), collapse = ", "))

  o <- p$o
  x <- permute(p$x, o)
  # symmetric range for the diverging palette (pimage() does this only without col)
  if (is.null(zlim) && any(x < 0, na.rm = TRUE))
    zlim <- max(abs(range(x, na.rm = TRUE))) * c(-1, 1)
  mar_labels <- if (is.null(margins)) NULL else rep_len(margins, 2)

  if (is.null(sub))
    sub <- .hmap_sub(p, distfun)

  if (showdist == "none")
    return(invisible(pimage(x, order = NULL, col = p$col, main = main, sub = sub,
      asp = asp, zlim = zlim, .mar_labels = mar_labels, ...)))

  dist_row <- distfun(p$x)
  dist_col <- distfun(t(p$x))
  has_main <- nzchar(main)
  has_sub <- nzchar(sub)

  m_row <- as.matrix(permute(dist_row, o[[1]]))
  m_col <- as.matrix(permute(dist_col, o[[2]]))
  nr <- nrow(x)
  nc <- ncol(x)
  gap <- .5   # lines between the panels
  show_row <- showdist %in% c("row", "both")
  show_col <- showdist %in% c("column", "both")

  ## each distance panel uses its own color range and has its own key: the key
  ## of the row distances is above the row distances and the key of the column
  ## distances is right of the column distances.
  zlim_row <- range(m_row, na.rm = TRUE)
  zlim_col <- range(m_col, na.rm = TRUE)
  ticks_col <- .hmap_ticks(zlim_col)
  # lines right of the labels: gap, bar, tick labels
  key_lines <- .5 + 1 + .5 + max(strwidth(format(ticks_col), units = "inches",
    cex = par("cex")) / par("csi")) + .5

  ## The distance matrices are squares: the row distances are as wide as the
  ## image is high and the column distances are as high as the image is wide.
  ## The size of the image depends on the size of the figure, so the extra
  ## margins (in lines) are calculated by pimage() when the plot is started.
  ## The image and the panels together are a square that is centered in the
  ## figure. With a fixed aspect ratio (asp) the cells of the image have this ratio, otherwise
  ## the image is a square.
  extra <- function(fin, lh, mar) {
    w <- max(fin[1] - (mar[2] + mar[4] + gap) * lh, 0)
    h <- max(fin[2] - (mar[1] + mar[3] + gap) * lh, 0)
    side <- min(w, h)
    if (!is.na(asp)) {
      w_img <- side * nc / (nr * asp + nc)
      h_img <- side * nr * asp / (nr * asp + nc)
    } else
      w_img <- h_img <- side / 2
    # center the plot in the figure
    free_w <- (w - side) / lh / 2
    free_h <- (h - side) / lh / 2
    # the title (2 lines) and the subtitle (1 line) are above the column distances
    c(free_h, h_img / lh + gap + free_w,
      w_img / lh + gap + free_h + (if (has_main) 2 else 0) + (if (has_sub) 1 else 0),
      free_w)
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
      .hmap_panel(m_row, x0, x1, g$yl[1], g$yl[2], col_dist, zlim_row)
    # columns
    y0 <- g$yl[2] + gy
    y1 <- y0 + h_col
    if (show_col)
      .hmap_panel(m_col, g$xl[1], g$xl[2], y0, y1, col_dist, zlim_col)

    # key of the row distances above the row distances
    if (show_row && margin_key)
      .hmap_key_h(zlim_row, col_dist, x0, x1,
        g$yl[2] + .6 * g$lh * g$uy, g$lh * g$uy)
    # key of the column distances right of the column distances
    if (show_col && margin_key)
      .hmap_key_v(zlim_col, col_dist, g$key_x,
        g$key_x + g$lh * g$ux, y0, y1)

    # title and subtitle (below the title) centered over the image and the row distances
    if (has_sub)
      text((x0 + g$xl[2]) / 2, y1 + .6 * g$lh * g$uy, sub, cex = .85,
        adj = c(.5, 0))
    if (has_main)
      text((x0 + g$xl[2]) / 2, y1 + (if (has_sub) 1.6 else .8) * g$lh * g$uy,
        main, font = 2, cex = 1.2, adj = c(.5, 0))
  }

  pimage(x, order = NULL, col = p$col, main = "", asp = asp,
         zlim = zlim, .add = add, .mar_extra = extra, .row_labels_side = 4L,
         .mar_labels = mar_labels,
         .key_lines = if (show_col && margin_key) key_lines else NULL,
         ...)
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

## Subtitle with the distance measure and the seriation method (separated by a
## middle dot).
.profile_sub <- function(dist_measure, method = NULL) {
  paste(.dist_label_sub(dist_measure),
    if (is.null(method)) "given order" else paste(method, "order"),
    sep = " \u00b7 ")
}
