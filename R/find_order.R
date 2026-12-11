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
#' (e.g., [pimage()], [permute()], [profile_plot()] and [order_plot()]) into a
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
#'   parameters, e.g., `function(d) seriate(d, "MST_VAT", control = list(start = "largest_distance_lower_id"))`
#'   or `\(d) seriate(d, "MST_VAT", control = list(start = "largest_distance_lower_id"))`.
#' * An existing order: an object of class [ser_permutation],
#'   [ser_permutation_vector], or any data that can be coerced to these classes
#'   (e.g., an integer vector). A list with an element `order` (e.g., the
#'   value returned by [profile_plot()] or [order_plot()]) is also accepted and
#'   its `order` element is used.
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
#' find_order(d, "OLO")
#'
#' # a method with parameters passed on to seriate()
#' find_order(d, "MST_VAT", control = list(start = 1))
#'
#' # a function
#' find_order(d, \(d) seriate(d, "MST_VAT", 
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

## Orders that need to be computed by seriation (and not given as a permutation).
.order_needs_seriation <- function(order)
  is.function(order) || is.character(order) || is.logical(order)

## order of the objects in the dist object d as an integer vector with the
## name of the seriation method (NULL if unknown) as attribute "method".
.find_order_vector <- function(order, d) {
  o <- find_order(d, order)
  method <- .order_method(o)
  o <- as.integer(get_order(o))
  if (length(o) != attr(d, "Size"))
    stop("The length of 'order' does not match the number of objects in 'x'.")
  structure(o, method = method)
}
