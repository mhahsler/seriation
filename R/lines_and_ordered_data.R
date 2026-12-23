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

#' Create Simulated Data for Seriation Evaluation
#'
#' Several functions to create simulated data to evaluate different aspects of
#' seriation algorithms and criterion functions.
#'
#' `create_lines_data()` recreates the lines data set used in for [iVAT()] in
#' Havens and Bezdek (2012).
#'
#' `create_ordered_data()` (Hahsler et al, 2021) is a versatile
#' function which creates "orderable"
#' 2D data using Gaussian components along a linear or circular path. The
#' components are equally spaced (`spacing`) along the path. The default
#' spacing of 6 ensures that 2 adjacent components with a standard deviation of
#' one along the direction of the path will barely touch. The standard
#' deviation along the path is set by `sd1`. The standard deviation
#' perpendicular to the path is set by `sd2`. A value larger than zero
#' will result in the data not being perfectly orderable (i.e., the resulting
#' distance matrix will not be a perfect pre-anti-Robinson matrix and contain
#' anti-Robinson violation events after seriation). Note that a circular path
#' always creates anti-Robinson violation since the circle has to be broken at
#' some point to create a linear order.
#'
#' `create_mixture_data()` creates data from a mixture of `k` spherical Gaussian
#' components with different sizes. The components are arranged on a circle
#' (`spacing` is its radius) in the first two dimensions. Optionally,
#' `outliers` can be added: they are drawn uniformly from the bounding
#' box of the component centers, expanded by `outlier_margin * spacing`,
#' rejecting locations closer than 4 standard deviations to a component center.
#' The data is useful to demonstrate the effect of sampling (e.g.,
#' [sample_mmrs()]) on small clusters and outliers, and for the examples of
#' plots that show an order.
#'
#' @family data
#'
#' @param n number of data points to create (for `create_mixture_data()`
#' including the outliers).
#' @param k number of components.
#' @param size relative size (number of points) of components (length of k).
#' If `NULL` then all components have the same size.
#' @param spacing space between the centers of components. The default of 6
#' means that the components will barely touch at `ds1 = 1` (3 standard
#' deviations for each Gaussian component).
#' @param path Are the components arranged along a `"linear"` or
#' `"circular"` path?
#' @param sd1 variation in the direction along the components.  A value greater
#' than one means the components are mixing.
#' @param sd2 variation perpendicular to the direction along the components.  A
#' value greater than 0 will introduce anti-Robinson violation events.
#' @param sd standard deviation of the Gaussian components of
#' `create_mixture_data()`. A single value or a value for each of the `k`
#' components.
#' @param dim number of dimensions of the data created by
#' `create_mixture_data()`. The components are arranged in the first two
#' dimensions.
#' @param outliers number of outliers (included in `n`).
#' @param outlier_margin how far outside the component centers outliers can
#' occur in units of `spacing`.
#' @returns a data.frame with the created data. The data has the attribute
#' `"id"` with the component each point belongs to (outliers in
#' `create_mixture_data()` have the id 0).
#'
#' @author Michael Hahsler
#' @seealso [seriate()], [criterion()], [iVAT()].
#' @references
#' Havens, T.C. and Bezdek, J.C. (2012): An Efficient Formulation
#' of the Improved Visual Assessment of Cluster Tendency (iVAT) Algorithm,
#' _IEEE Transactions on Knowledge and Data Engineering,_ **24**(5),
#' 813--822.
#'
#' Michael Hahsler, Christian Buchta and Kurt Hornik (2021). seriation: Infrastructure for
#' Ordering Objects Using Seriation. R package version 1.3.2.
#' \url{https://github.com/mhahsler/seriation}
#' @keywords datasets
#' @examples
#' ## lines data set from Havens and Bezdek (2011)
#' x <- create_lines_data(250)
#' plot(x, asp = 1, col = attr(x, "id"))
#' d <- dist(x)
#' pimage(d, order = "GW_single")
#'
#' ## create_ordered_data can produce many types of "orderable" data
#'
#' ## perfect pre-Anti-Robinson matrix (with a single components)
#' x <- create_ordered_data(100, k = 1)
#' plot(x, col = attr(x, "id"))
#' d <- dist(x)
#' pimage(d, order = "Spectral")
#'
#' ## separated components
#' x <- create_ordered_data(100, k = 5)
#' plot(x, col = attr(x, "id"))
#'
#' ## overlapping components
#' x <- create_ordered_data(100, k = 5, sd1 = 2)
#' plot(x, col = attr(x, "id"))
#'
#' ## introduce anti-Robinson violations (a non-zero y value)
#' x <- create_ordered_data(100, k = 5, sd1 = 2, sd2 = 5)
#' plot(x, col = attr(x, "id"))
#' 
#' ## circular path (has always violations)
#' x <- create_ordered_data(100, k = 5, path = "circular", sd1 = 2)
#' plot(x, col = attr(x, "id"))
#'
#' ## circular path (with more violations violations)
#' x <- create_ordered_data(100, k = 5, path = "circular", sd1 = 2, sd2 = 1)
#' plot(x, col = attr(x, "id"))
#'
#' ## Gaussian mixture with 3 clusters of different size
#' x <- create_mixture_data(1000, k = 3, size = c(10, 5, 1))
#' plot(x, asp = 1, col = attr(x, "id") + 1)
#'
#' ## add outliers (id = 0 is shown in black)
#' x <- create_mixture_data(1000, k = 3, size = c(10, 5, 1), outliers = 5)
#' plot(x, asp = 1, col = attr(x, "id") + 1)
#' @export
create_lines_data <- function(n = 250) {
  n1 <- n / 5 * 2
  n2 <- n / 5
  n3 <- n / 5 * 2

  x1 <-
    data.frame(x = runif(n1, -5, 5), y = rnorm(n1, mean = 2, sd = .1))
  x2 <-
    data.frame(x = runif(n2, -3, 3), y = rnorm(n2, mean = 0, sd = .1))
  x3 <-
    data.frame(x = runif(n3, -5, 5), y = rnorm(n3, mean = -2, sd = .1))
  id <-
    c(rep(1, times = n1), rep(2, times = n2), rep(3, times = n3))


  x <- rbind(x1, x2, x3)
  o <- sample(nrow(x))
  x <- x[o,]
  id <- id[o]

  rownames(x) <- 1:nrow(x)
  attr(x, "id") <- id

  x
}

#' @rdname create_lines_data
#' @export
create_ordered_data <- function(n = 250,
  k = 2,
  size = NULL,
  spacing = 6,
  path = "linear",
  sd1 = 1,
  sd2 = 0) {
  if (k > n)
    stop("k needs to be less than n!")
  path <- match.arg(path, c("linear", "circular"))

  ## size
  if (is.null(size))
    size <- rep(1, k)
  else if (length(size) != k)
    stop("length of size vector and k do not agree!")
  size <- round(size / sum(size) * n)
  size[1] <- n - sum(size[-1])

  ## create data
  ids <- rep(1:k, times = size)

  x <- data.frame(x = rnorm(n, mean = ids * spacing, sd = sd1),
    y = rnorm(n, mean = 0, sd = sd2))

  ## transform
  if (path == "circular") {
    p <- k * spacing
    theta <- x[, 1] / p * 2 * pi
    r <-  p / (2 * pi) + x[, 2]
    x <- cbind(x = r * sin(theta), y = r * cos(theta))
  }

  ## randomize order
  o <- sample(nrow(x))
  x <- x[o , , drop = FALSE]
  ids <- ids[o]
  attr(x, "id") <- ids

  x
}

#' @rdname create_lines_data
#' @export
create_mixture_data <- function(n = 1000,
  k = 3,
  size = NULL,
  sd = 1,
  spacing = 10,
  dim = 2,
  outliers = 0,
  outlier_margin = 2) {
  if (length(n) != 1L || n < 1 || length(k) != 1L || k < 1)
    stop("n and k need to be single numbers >= 1.")
  if (length(outliers) != 1L || outliers < 0 || outliers >= n)
    stop("outliers needs to be a single number between 0 and n - 1.")
  if (dim < 2)
    stop("dim needs to be at least 2.")
  if (k > n - outliers)
    stop("k needs to be at most the number of non-outlier points.")

  ## size of the components
  if (is.null(size))
    size <- rep(1, k)
  else if (length(size) != k)
    stop("length of size vector and k do not agree!")
  n_mix <- n - outliers
  size <- pmax(1L, round(size / sum(size) * n_mix))
  size[which.max(size)] <- size[which.max(size)] + (n_mix - sum(size))
  if (any(size < 1L))
    stop("n is too small for the sizes of the components.")

  if (length(sd) == 1L)
    sd <- rep(sd, k)
  if (length(sd) != k)
    stop("sd needs to be a single value or a value for each component.")

  ## component centers on a circle in the first 2 dimensions
  centers <- matrix(0, nrow = k, ncol = dim)
  if (k > 1L) {
    theta <- 2 * pi * (seq_len(k) - 1L) / k
    centers[, 1L] <- spacing * cos(theta)
    centers[, 2L] <- spacing * sin(theta)
  }

  ids <- rep(seq_len(k), times = size)
  x <- centers[ids, , drop = FALSE] +
    matrix(rnorm(n_mix * dim), ncol = dim) * sd[ids]

  ## outliers: uniform in the expanded bounding box, away from the components
  if (outliers > 0L) {
    lo <- apply(centers, 2L, min) - outlier_margin * spacing
    hi <- apply(centers, 2L, max) + outlier_margin * spacing
    min_dist <- 4 * max(sd)
    out <- matrix(NA_real_, nrow = 0L, ncol = dim)
    for (i in seq_len(1000L)) {
      cand <- sapply(seq_len(dim), function(j) runif(outliers, lo[j], hi[j]))
      cand <- matrix(cand, ncol = dim)
      d <- apply(cand, 1L, function(p) min(sqrt(colSums((t(centers) - p)^2))))
      out <- rbind(out, cand[d > min_dist, , drop = FALSE])
      if (nrow(out) >= outliers)
        break
    }
    if (nrow(out) < outliers)
      stop("Could not place the outliers. Increase outlier_margin.")
    x <- rbind(x, out[seq_len(outliers), , drop = FALSE])
    ids <- c(ids, rep(0L, outliers))
  }

  x <- as.data.frame(x)
  colnames(x) <- if (dim == 2L) c("x", "y") else paste0("x", seq_len(dim))

  ## randomize order
  o <- sample(nrow(x))
  x <- x[o, , drop = FALSE]
  rownames(x) <- seq_len(nrow(x))
  attr(x, "id") <- ids[o]

  x
}
