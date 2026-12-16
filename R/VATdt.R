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

#' VATdt: Estimating the Number of Clusters by Diagonal Tracing
#'
#' Implements the diagonal tracing algorithm VATdt (Hu, 2012) to estimate the
#' number of clusters from the ordered dissimilarity matrix. The method
#' traces the band along the diagonal of the (VAT-)ordered dissimilarity matrix
#' with moving averages and reports a new cluster whenever the resulting
#' d-curve shows a high-low pattern. Different from [profile_plot()], which
#' shows the distance to the closest earlier object, VATdt averages dissimilarities
#' over a band and several rows and has a built-in rule to find the number of
#' clusters.
#'
#' @details
#' Let \eqn{R} be the dissimilarity matrix ordered by `order` and scaled so
#' that its largest value is 1. The following curves are calculated for
#' positions \eqn{i = 1, \ldots, n} in the order.
#'
#' * The **r-curve** is the average of the dissimilarities of row \eqn{i} to the
#'   (at most) `w` objects directly before it:
#'   \eqn{r_i = \frac{1}{i - \ell_i}\sum_{j=\ell_i}^{i-1} R_{ij}} with
#'   \eqn{\ell_i = \max(1, i - w)} and \eqn{r_1 = 0}.
#' * The **m-curve** is the average of all elements \eqn{R_{kl}} below the
#'   diagonal (\eqn{l < k}) with
#'   \eqn{\max(1, i-m+1) \le k \le i} and \eqn{\max(1, i-w) \le l \le i-1}
#'   (the elements in up to `m` rows above row \eqn{i} that fall in the band of
#'   width `w`). It is a less noisy version of the r-curve.
#' * The **M-curve** is calculated like the m-curve with `M` instead of `m`. It
#'   shows the long-term trend.
#' * The **d-curve** is the difference of the m- and M-curve. A border between
#'   two clusters creates a high-low pattern: a peak when the band moves out of a
#'   block, followed by a valley since the M-curve reacts slower.
#'
#' A new cluster is reported every time the d-curve reaches the `ceiling`
#' and later falls to the `floor`. The estimated number of clusters is
#' therefore the number of high-low patterns plus one. Following Hu (2012),
#' the defaults are \eqn{m = \lceil 0.05 n \rceil}{m = ceiling(0.05 n)},
#' \eqn{M = 5m}, \eqn{w = 3m}, `ceiling = 0.04` and `floor = 0`, where \eqn{n} is
#' the number of (sampled) objects.
#'
#' The VAT order starts with a randomly chosen object (see [seriate()]), so
#' use [set.seed()] for replicable results.
#'
#' The method does not find the cluster members, only the existence of
#' clusters. The reported positions (`borders`) only roughly match the
#' cluster borders in the order. Clusters that are blended or very different in
#' size may be missed; the paper suggests then decreasing `m` and `w`. The
#' method can also report clusters for data without structure (e.g., a small
#' sample from a single normal distribution), as shown in the paper.
#'
#' The dissimilarities are scaled by their maximum, so the result does not
#' change if all dissimilarities are multiplied by a constant. This scaling
#' happens after the sample is drawn and `dist_measure` is applied.
#'
#' @family plots
#'
#' @inheritParams plot_params
#' @param order the order used for the diagonal tracing: the name of a
#' seriation method for distance matrices (see [list_seriation_methods()]),
#' or the result of a plot function like [VAT()] (see [find_order()]).
#' The default is the order used by [VAT()]; other orders can be
#' used, but the method was developed for the VAT order.
#' @param m,M,w number of rows used by the m- and the M-curve and the width of
#' the band. The default values are calculated from the number of objects \eqn{n} as
#' described in Details.
#' @param ceiling,floor thresholds on the d-curve used to find high-low patterns.
#' @param curves logical; also show the r-, m- and M-curves?
#' @param main,sub,... title, subtitle and further arguments passed on to
#' [graphics::plot()].
#'
#' @returns `VATdt()` returns invisibly a list with the elements
#' `k` (the estimated number of clusters),
#' `borders` (the positions in the order where a high-low pattern ended; there
#' are `k - 1` of them),
#' `d` (the d-curve),
#' `r`, `m`, `M` (the other curves),
#' `parameters` (the values used for `m`, `M`, `w`, `ceiling` and `floor`),
#' `order` (the order used as a [ser_permutation_vector]),
#' `sample` and `dist_measure`. `VATdt_k()` returns only `k`.
#'
#' @author Michael Hahsler
#' @references
#' Hu, Y. (2012): VATdt: Visual Assessment of Cluster Tendency Using
#' Diagonal Tracing. _American Journal of Computational Mathematics,_
#' **2**(1), 27--41. \doi{10.4236/ajcm.2012.21004}
#'
#' @examples
#' set.seed(1)
#' x <- create_mixture_data(250, k = 3, sd = 4, outliers = 0)
#' plot(x, col = attr(x, "id")+1L, asp = 1)
#'
#' res <- VATdt(x)
#' res$k
#' res$borders
#'
#' # show also the other curves
#' VATdt(x, curves = TRUE)
#'
#' # the estimated number of clusters only
#' VATdt_k(x)
#'
#' # The ordered dissimilarity matrix for comparison
#' VAT(x)
#' @export
VATdt <- function(x,
  order = "MST_VAT",
  sample = 1000,
  dist_measure = "euclidean",
  m = NULL,
  M = NULL,
  w = NULL,
  ceiling = 0.04,
  floor = 0,
  curves = FALSE,
  main = "VATdt",
  sub = NULL,
  ...) {
  r <- .VATdt_data(x, order = order, sample = sample,
    dist_measure = dist_measure, m = m, M = M, w = w,
    ceiling = ceiling, floor = floor)

  n <- length(r$d)
  args <- list(...)
  defaults <- list(
    xlab = "Position in the order",
    ylab = if (curves) "Average dissimilarity" else "d-curve",
    main = main
  )
  args <- c(args, defaults[setdiff(names(defaults), names(args))])
  if (is.null(sub))
    sub <- paste0(.dist_label_sub(r$dist_measure), " · ",
      paste(attr(r$order, "method"), "order"), " · ",
      r$k, if (r$k == 1) " cluster" else " clusters")

  if (curves) {
    yr <- range(r$r, r$m, r$M, r$d, ceiling, floor, na.rm = TRUE)
    do.call(graphics::plot, c(list(x = seq_len(n), y = r$d, type = "n",
      ylim = yr), args))
    graphics::lines(r$r, col = "gray70")
    graphics::lines(r$m, col = "black")
    graphics::lines(r$M, col = "gray40", lty = 4)
    graphics::lines(r$d, col = "red", lwd = 2)
    graphics::legend("topleft", bty = "n", cex = 0.8,
      legend = c("r-curve", "m-curve", "M-curve", "d-curve"),
      col = c("gray70", "black", "gray40", "red"),
      lty = c(1, 1, 4, 1), lwd = c(1, 1, 1, 2))
  } else {
    do.call(graphics::plot, c(list(x = seq_len(n), y = r$d, type = "l",
      ylim = range(r$d, ceiling, floor, na.rm = TRUE)), args))
  }
  graphics::abline(h = c(floor, ceiling), lty = 2, col = "gray50")
  if (length(r$borders)) graphics::abline(v = r$borders, lty = 3, col = "blue")
  graphics::mtext(sub, side = 3, line = 0.4, cex = 0.85)

  invisible(.plot_order(r[c("k", "borders", "d", "r", "m", "M", "parameters",
    "order", "sample", "dist_measure")], "VATdt", r, r$dist_measure))
}

#' @rdname VATdt
#' @export
VATdt_k <- function(x,
  order = "MST_VAT",
  sample = 1000,
  dist_measure = "euclidean",
  m = NULL,
  M = NULL,
  w = NULL,
  ceiling = 0.04,
  floor = 0) {
  .VATdt_data(x, order = order, sample = sample, dist_measure = dist_measure,
    m = m, M = M, w = w, ceiling = ceiling, floor = floor)$k
}

.VATdt_data <- function(x, order, sample, dist_measure, m, M, w, ceiling,
  floor) {
  if (floor >= ceiling)
    stop("'floor' needs to be smaller than 'ceiling'.")

  n_all <- if (inherits(x, "dist")) attr(x, "Size") else nrow(x)
  order_sample <- if (.order_needs_seriation(order)) NULL else
    .order_sample(order, n_all)
  s <- .dissplot_input(x, sample = if (.order_needs_seriation(order)) sample else
    order_sample, dist_measure = dist_measure)
  d <- s$x
  o <- .find_order_vector(order, d)
  method <- attr(o, "method")
  o <- as.integer(o)

  R <- as.matrix(d)[o, o, drop = FALSE]
  n <- nrow(R)
  if (n < 3) stop("VATdt needs at least 3 objects.")

  # defaults from Hu (2012), equation (3)
  if (is.null(m)) m <- base::ceiling(0.05 * n)
  if (is.null(M)) M <- 5 * m
  if (is.null(w)) w <- 3 * m
  for (p in list(m = m, M = M, w = w))
    if (length(p) != 1L || !is.finite(p) || p < 1)
      stop("'m', 'M' and 'w' need to be single numbers >= 1.")

  # scale so that the largest dissimilarity is 1
  mx <- max(R)
  if (mx > 0) R <- R / mx

  r <- .VATdt_curve(R, 1, w)
  mc <- .VATdt_curve(R, m, w)
  Mc <- .VATdt_curve(R, M, w)
  dc <- mc - Mc

  borders <- .VATdt_borders(dc, ceiling, floor)

  list(k = length(borders) + 1L,
    borders = borders,
    d = dc, r = r, m = mc, M = Mc,
    parameters = list(m = m, M = M, w = w, ceiling = ceiling, floor = floor),
    order = .order_vector(o, attr(d, "Labels"), method = method),
    sample = .sample_index(s$take, attr(d, "Size")),
    dist_measure = .dist_label(x, dist_measure, d),
    n = s$n, sample_method = s$sample_method)
}

## Curve value at position i: average of the elements R[k, l] below the diagonal
## with max(1, i - rows + 1) <= k <= i and max(1, i - w) <= l <= i - 1.
## rows = 1 gives the r-curve. The first value is 0 (no elements).
.VATdt_curve <- function(R, rows, w) {
  n <- nrow(R)
  res <- numeric(n)
  for (i in 2:n) {
    k <- max(1, i - rows + 1):i
    l <- max(1, i - w):(i - 1)
    sub <- R[k, l, drop = FALSE]
    below <- outer(k, l, ">")
    res[i] <- sum(sub[below]) / sum(below)
  }
  res
}

## A new cluster is found when the d-curve reaches the ceiling and later
## falls to the floor. Returns the positions where the floor was reached.
.VATdt_borders <- function(d, ceiling, floor) {
  borders <- integer(0)
  high <- FALSE
  for (i in seq_along(d)) {
    if (!high && d[i] >= ceiling) {
      high <- TRUE
    } else if (high && d[i] <= floor) {
      borders <- c(borders, i)
      high <- FALSE
    }
  }
  borders
}
