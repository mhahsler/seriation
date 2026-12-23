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

#' Get the Dendrogram of a Seriation Order as an hclust Object
#'
#' Seriation methods that are based on hierarchical clustering (e.g., `"GW"`,
#' `"OLO"` or `"HC"`) also create a dendrogram. It is stored with the
#' permutation in the result of [seriate()]. The plot functions [dissplot()],
#' [order_plot()] and [profile_plot()] return this information as part of the
#' order they used. `as.hclust()` extracts the dendrogram as an [hclust]
#' object.
#'
#' The methods work for objects of class [ser_permutation_vector],
#' [ser_permutation] (the dendrogram of the permutation for dimension `dim`) and
#' for the results of the plot functions (classes `plot_order` and
#' `reordered_cluster_dissimilarity_matrix`; the dendrogram of their `order`).
#' An error is produced if no dendrogram is available, e.g., if the order was
#' created by a method that is not based on hierarchical clustering, if the
#' order was given as a permutation, or if [dissplot()] reordered the objects
#' by clusters. For plots of a sample, the dendrogram contains only
#' the sampled objects.
#'
#' The `call` and `method` of the returned [hclust] object are the call of
#' [seriate()] and the seriation method (e.g., `"GW_single"`), so `print()` and
#' `plot()` show how the dendrogram was created. A dendrogram supplied by the user
#' (argument `hclust` in `control`) is returned unchanged.
#'
#' @family permutation
#'
#' @param x an object of class [ser_permutation_vector], [ser_permutation] or
#' the result of [order_plot()], [profile_plot()] or [dissplot()].
#' @param dim for which dimension should the dendrogram be returned?
#' @param ... further arguments are ignored.
#' @returns An object of class [hclust]. An error is produced if no dendrogram
#' is available.
#'
#' @author Michael Hahsler
#' @examples
#' set.seed(1234)
#' x <- create_mixture_data(100, k = 3)
#' d <- dist(x)
#'
#' # seriation
#' o <- seriate(d, "GW")
#' hc <- as.hclust(o)
#' hc
#' plot(hc, labels = FALSE)
#'
#' # the result of a plot
#' r <- profile_plot(d, order = "OLO")
#' as.hclust(r)
#'
#' # no dendrogram is available for methods that are not based on hierarchical
#' # clustering
#' try(as.hclust(seriate(d, "TSP")))
#' @name as_hclust
#' @aliases as.hclust.ser_permutation_vector as.hclust.ser_permutation as.hclust.plot_order as.hclust.reordered_cluster_dissimilarity_matrix
#' @importFrom stats as.hclust
NULL

## the dendrogram of a ser_permutation_vector or an error
.dendrogram_of <- function(x) {
  if (inherits(x, "hclust")) {
    attr(x, "method") <- NULL
    class(x) <- "hclust"
    return(x)
  }
  if (inherits(x, "dendrogram")) {
    attr(x, "method") <- NULL
    class(x) <- setdiff(class(x), "ser_permutation_vector")
    return(stats::as.hclust(x))
  }
  stop("No dendrogram is available for this order",
    if (!is.null(m <- tryCatch(get_method(x), error = function(e) NULL)) &&
        length(m) == 1L && !is.na(m))
      paste0(" (seriation method ", m, ")"), ". ",
    "Only seriation methods based on hierarchical clustering create a dendrogram.",
    call. = FALSE)
}

## the dendrogram of the order in the result of a plot function
.dendrogram_of_result <- function(x, dim = 1L) {
  o <- x[["order"]]
  if (is.null(o))
    stop("No dendrogram is available: the object does not contain an order.",
      call. = FALSE)
  if (inherits(o, "ser_permutation"))
    o <- o[[dim]]
  .dendrogram_of(o)
}

#' @rdname as_hclust
#' @export
as.hclust.ser_permutation_vector <- function(x, ...)
  .dendrogram_of(x)

#' @rdname as_hclust
#' @export
as.hclust.ser_permutation <- function(x, dim = 1L, ...)
  .dendrogram_of(x[[dim]])

#' @rdname as_hclust
#' @export
as.hclust.plot_order <- function(x, dim = 1L, ...)
  .dendrogram_of_result(x, dim)

#' @rdname as_hclust
#' @export
as.hclust.reordered_cluster_dissimilarity_matrix <- function(x, dim = 1L, ...)
  .dendrogram_of_result(x, dim)
