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


#' Find or Create a Seriation Order
#'
#' Converts the `order` argument used by plotting and permutation functions
#' (e.g., [pimage()], [permute()], [profile_plot()], [order_plot()], 
#' and [dissplot()]) into a
#' [ser_permutation] object. The argument can be a ready-made order or a
#' specification of how to create one by seriation.
#'
#' `order` can be:
#'
#' * `FALSE`: no reordering (the identity permutation).
#' * `TRUE`: seriation with the default seriation method for the type of `x`.
#' * A character string with the name of a seriation method appropriate for `x`
#'   (see [list_seriation_methods()]). Additional arguments in `...` are passed
#'   on to [seriate()] (e.g., `control`).
#' * A function that is called with `x` as its only argument and returns an
#'   order, e.g., a [ser_permutation], a [ser_permutation_vector] or an integer
#'   vector. This is a convenient way to use a seriation method with
#'   parameters, e.g., `function(d) seriate(d, "MST", control = list(start = "largest_distance_lower_id"))`
#'   or `\(d) seriate(d, "MST", control = list(start = "largest_distance_lower_id"))`.
#' * An existing order: an object of class [ser_permutation],
#'   [ser_permutation_vector], or any data that can be coerced to these classes
#'   (e.g., an integer vector). A list with an element `order` (e.g., the
#'   value returned by [VAT()], [profile_plot()] or [order_plot()]) is also
#'   accepted and its `order` element is used. If the list also has an element
#'   `weight` (the weights of the sampled objects, see [sample_methods]), then the
#'   plotting functions that support weights ([pimage()], [order_plot()] and
#'   [profile_plot()]) use them to draw the objects with a size proportional to
#'   their weight (for `pimage()` the objects need to be the sampled objects,
#'   e.g., the `dist` object returned by [VAT()] in `dist`). If the list also has
#'   an element `sample` (the objects used, e.g., from [VAT()] with
#'   sampling) and `x` contains all objects, then [order_plot()] and
#'   [profile_plot()] use this sample, so `order_plot(x, order = VAT(x, sample = 50))`
#'   shows the sampled objects. `find_order()` itself only returns the order.
#'
#' @family permutation
#'
#' @param x the object to be ordered (e.g., a `dist` object or a matrix).
#' @param order the order specification described in the Details section.
#' @param ... if `order` is `TRUE` or the name of a seriation method, then
#'   additional arguments are passed on to [seriate()]. Otherwise, they are
#'   ignored.
#' @returns An object of class [ser_permutation].
#' @author Michael Hahsler
#' @examples
#' set.seed(1234)
#' d <- dist(matrix(rnorm(40), ncol = 2))
#'
#' # identity, default method and a named method
#' find_order(d, FALSE)
#' find_order(d, TRUE)
#' find_order(d, "OLO_single")
#'
#' # a method with parameters passed on to seriate()
#' find_order(d, "MST", control = list(start = 1))
#'
#' # a function
#' find_order(d, \(d) seriate(d, "MST", 
#'                      control = list(start = "largest_distance_lower_id")))
#'
#' # an existing order
#' find_order(d, sample(20))
#' @export
find_order <- function(x, order, ...) {
  if (is.null(order))
    stop("'order' cannot be NULL.")

  # unpack the result of a plot function (e.g., profile_plot()): a list with
  # an element order
  if (is.list(order) && !inherits(order, "ser_permutation") &&
      !is.null(order[["order"]]))
    order <- order[["order"]]

  # additional arguments are only used to create an order by seriation
  if (!.order_needs_seriation(order) || is.function(order))
    .check_dots(list(...), "margin")

  if (is.function(order))
    order <- order(x)
  else if (is.logical(order)) {
    if (length(order) != 1L || is.na(order))
      stop("'order' needs to be TRUE, FALSE, a method name, a function, or a permutation.")
    order <- if (order)
      seriate(x, ...)
    else
      seriate(x, method = "identity", ...)
  } else if (is.character(order)) {
    if (length(order) != 1L)
      stop("'order' needs to be a single seriation method name.")
    order <- seriate(x, method = order, ...)
  }

  if (!inherits(order, "ser_permutation"))
    order <- ser_permutation(order)

  order
}

## Weights of the objects (in their original order) in a list that contains an
## order, e.g., the result of VAT() or order_plot(). Returns NULL if the order is
## not a list with weights or if the number of weights is not n.
.order_weight <- function(order, n) {
  if (!is.list(order) || inherits(order, "ser_permutation") ||
      is.null(order[["order"]]) || is.null(order[["weight"]]))
    return(NULL)
  w <- as.numeric(order[["weight"]])
  if (length(w) != n || anyNA(w))
    return(NULL)
  # the weights in the result of dissplot() are in the order of the plot
  if (inherits(order, "reordered_cluster_dissimilarity_matrix")) {
    w_orig <- numeric(n)
    w_orig[as.integer(get_order(order[["order"]]))] <- w
    w <- w_orig
  }
  w
}

## The sample in a list that contains an order, e.g., the result of VAT() or
## VAT() with sampling, as a take vector with the weights (attribute weight). It
## is used if the order is for fewer objects than the n objects in x (i.e.,
## x contains all objects, and the order is for the sample). Returns NULL
## if there is no such sample.
.order_sample <- function(order, n) {
  if (!is.list(order) || inherits(order, "ser_permutation") ||
      is.null(order[["order"]]) || is.null(order[["sample"]]))
    return(NULL)
  take <- order[["sample"]]
  m <- length(get_order(order[["order"]]))
  if (!is.numeric(take) || length(take) != m || m >= n || anyNA(take) ||
      any(take < 1L) || any(take > n))
    return(NULL)
  take <- as.integer(take)
  w <- .order_weight(order, m)
  if (!is.null(w))
    attr(take, "weight") <- w
  attr(take, "sample_method") <- attr(order, "sample_method")
  take
}

## Orders that need to be computed by seriation (and not given as a permutation).
.order_needs_seriation <- function(order)
  is.function(order) || is.character(order) || is.logical(order)

## order of the objects in the dist object d as an integer vector with the
## name of the seriation method (NULL if unknown) as attribute "method" and the
## used ser_permutation_vector (which may contain a dendrogram) as attribute
## "ser" (see .order_result()). If the order is already given (not created by
## seriation), then no distances are needed: d can be NULL and n is the number
## of objects.
.find_order_vector <- function(order, d, n = attr(d, "Size")) {
  o <- find_order(d, order)
  method <- .order_method(o)
  ser <- if (inherits(o, "ser_permutation")) o[[1L]] else o
  o <- as.integer(get_order(o))
  if (length(o) != n)
    stop("The length of 'order' does not match the number of objects in 'x'.")
  structure(o, method = method, ser = ser)
}

## The sample for an existing order (not created by seriation): either the sample
## in the result of a plot function or the sample argument if it is a vector of
## the sampled objects with the same length as the order (an order of a sample).
## NULL otherwise.
.order_sample_arg <- function(order, sample, n) {
  if (.order_needs_seriation(order))
    return(NULL)
  take <- .order_sample(order, n)
  if (!is.null(take))
    return(take)
  if (!is.numeric(sample) || length(sample) < 2L || length(sample) >= n ||
      anyNA(sample) || any(sample < 1L) || any(sample > n) || anyDuplicated(sample))
    return(NULL)
  m <- tryCatch(length(get_order(order)), error = function(e) NA_integer_)
  if (is.na(m) || m != length(sample))
    return(NULL)
  attrs <- attributes(sample)
  sample <- as.integer(sample)
  attr(sample, "weight") <- attrs$weight
  attr(sample, "sample_method") <- attrs$sample_method
  sample
}
