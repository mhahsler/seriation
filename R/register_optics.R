#######################################################################
# seriation - Infrastructure for seriation
# Copyright (C) 2015-2026 Michael Hahsler, Christian Buchta and Kurt Hornik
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


#' Register Seriation Based on OPTICS
#'
#' Use ordering points to identify the clustering structure (OPTICS) for [seriate()].
#'
#' Registers the method `"optics"` for [seriate()]. This method applies
#' the OPTICS ordering algorithm implemented in [`dbscan::optics()`] to create an ordering.
#'
#' The method returns the complete hierarchy represented by the OPTICS reachability
#' plot as an [hclust] object (the leaf order of the hierarchy is the OPTICS order),
#' not only the order. The [hclust] object is stored in the
#' seriation result like for the hierarchical clustering methods (e.g., `"HC"`)
#' and can be used to plot a dendrogram or to cut the tree. For a result `o`
#' of `seriate()`, the object is available as `o[[1]]` (see [ser_permutation_vector]) and
#' `get_order(o)` returns the order. 
#' 
#' If the OPTICS reachability order cannot be converted to an
#' [hclust] object (e.g., because of infinite reachability distances for a finite `eps`),
#' only the order is returned.
#'
#' The distance of each object to the closest earlier object in the order can be
#' shown with `VAT::profile_plot()`. For the `"MST"` order with `control = list(start = 1L, ties = "lower_id")`
#' it is the same as the OPTICS reachability plot with `minPts = 2`.
#'
#' **Note:** Package \pkg{dbscan} needs to be installed.
#'
#' @aliases register_optics optics OPTICS
#' @seealso [dbscan::optics()].
#' @family seriation
#' @returns Nothing. (The registered method returns an [hclust] object when [seriate()] is used.)
#'
#' @references Mihael Ankerst, Markus M. Breunig, Hans-Peter Kriegel, Joerg
#' Sander (1999). OPTICS: Ordering Points To Identify the Clustering Structure.
#' _ACM SIGMOD international conference on Management of data,_ ACM Press, pp.
#' 49-60. \doi{10.1145/304181.304187}
#' @keywords optimize cluster
#' @examples
#'
#' \dontrun{
#' register_optics()
#' get_seriation_method("dist", "optics")
#'
#' data(Wood)
#' 
#' d <- dist(Wood)
#' o <- seriate(d, method = "optics", minPts = 10)
#' pimage(d, o)
#'
#' # plot the order's dendrogram 
#' plot(o[[1]])
#' 
#' # construct a optics order manually fast without calculating a 
#' # distance matrix and using a k-d tree and use it to reorder rows
#' 
#' o <- dbscan::optics(Wood)
#' o
#' 
#' pimage(permute(Wood, order = o, margin = 1))
#' }
#' @export
register_optics <- function() {
  check_installed("dbscan")

  .contr <- structure(
    list(eps = Inf,
         minPts = 5),
    help = list(eps = "upper limit of the size of the epsilon neighborhood (see ? optics)" ,
                minPts = "minimum density for dense neighborhoods")
  )

  optics_order <- function(x, control) {
    control <- .get_parameters(control, .contr)

    control$minPts <- min(control$minPts, attr(x, "Size"))
    res <- dbscan::optics(x, eps = control$eps, minPts = control$minPts)

    # return the complete hierarchy (reachability dendrogram) as an hclust object
    # so it can be used for dendrograms and cutting. The leaf order of the hierarchy
    # is the OPTICS order. If the conversion is not possible (e.g., infinite
    # reachability distances for a finite eps), only the order is returned.
    hc <- tryCatch(
      stats::as.hclust(dbscan::as.dendrogram(dbscan::as.reachability(res))),
      error = function(e) NULL)
    if (!is.null(hc) && identical(as.integer(hc$order), as.integer(res$order)))
      return(hc)

    res$order
  }

  set_seriation_method(
  complexity = "O(n^2)",
    "dist",
    "optics",
    optics_order,
    "Use ordering points to identify the clustering structure (OPTICS) to create an order",
    .contr,
    verbose = TRUE,
    details = "OPTICS uses the order in which the objects are added to a minimum spanning tree (MST) based on the mutual-reachability distance."
  )
}
