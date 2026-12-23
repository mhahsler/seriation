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



## MST orders (the orders used by VAT and OPTICS)
## VAT: a tool for visual assessment of (cluster) tendency
## Bezdek, J.C., Hathaway, R.J.
## Proceedings of the 2002 International Joint Conference on
## Neural Networks, 2002. IJCNN '02. (Volume:3)
##
## sorts points in a dissimilarity matrix using a modified version 
## of Prim’s minimum spanning tree (MST) algorithm using the order 
## in which data points are added to the tree. 

## defaults for the order of VAT
## (the order of OPTICS is start = 1L, ties = "lower_id")
.mst_control <- list(start = "largest_distance_lower_id", ties = "closest_to_last")

.mst_help <- list(
  start = "start object: an object of the longest edge (\"largest_distance_random_id\", \"largest_distance_lower_id\" or \"largest_distance_higher_id\") or the id (index) of an object (e.g., 1 for the first object)",
  ties = "tie-breaking: \"lower_id\" (smallest id/index) or \"closest_to_last\" (prefer objects closest to the most recently added object")
attr(.mst_control, "help") <- .mst_help

## match a control value (spaces are the same as underscores, ignoring case)
## to the choices. aliases is a named vector alias = choice.
.mst_match <- function(value, aliases, name) {
  v <- tolower(gsub(" ", "_", as.character(value)[1L]))
  if (is.na(v) || !v %in% tolower(names(aliases)))
    stop("MST: control parameter ", sQuote(name), " needs to be one of ",
      paste(dQuote(names(aliases), FALSE), collapse = ", "), call. = FALSE)
  unname(aliases[match(v, tolower(names(aliases)))])
}

.seriate_mst <- function(x, control, defaults) {
  control <- .get_parameters(control, defaults)

  x <- as.dist(x)
  storage.mode(x) <- "double"
  n <- attr(x, "Size")

  # start: -1/0 = lower/higher id of the largest distance pair, otherwise the object id
  start <- control$start
  if (is.numeric(start)) {
    if (length(start) != 1L || is.na(start) || start != round(start) ||
        start < 1 || start > n)
      stop("MST: control parameter ", sQuote("start"),
        " needs to be \"largest_distance_random_id\", \"largest_distance_lower_id\", \"largest_distance_higher_id\" or an object id between 1 and ", n,
        call. = FALSE)
    start <- as.integer(start)
  } else {
    start <- .mst_match(start,
      c(largest_distance_random_id = NA_integer_,
        largest_distance = NA_integer_, VAT = NA_integer_,
        largest_distance_lower_id = -1L,
        largest_distance_higher_id = 0L), "start")
    # random: choose one of the two objects of the pair (uses the R RNG)
    if (is.na(start))
      start <- sample(c(-1L, 0L), 1L)
  }

  ties <- .mst_match(control$ties,
    c(lower_id = "lower_id", optics = "lower_id",
      closest_to_last = "closest_to_last", VAT = "closest_to_last"), "ties")

  # Prim's algorithm in C (O(N^2), works directly on the dist vector)
  .Call("MST_prim", x, n, ties == "closest_to_last", start,
    PACKAGE = "seriation")
}

seriate_dist_MST <- function(x, control = NULL)
  .seriate_mst(x, control, .mst_control)

set_seriation_method(
  "dist",
  "MST",
  seriate_dist_MST,
  "Order in which the objects are added to a minimum spanning tree (MST) by Prim's algorithm (Bezdek and Hathaway, 2002)",
  .mst_control,
  randomized = TRUE,
  complexity = "O(n^2)",
  details = r"-(Computes the order in which the objects are added to a minimum spanning tree (MST) by Prim's algorithm: It starts with an object and repeatedly adds the object that is closest to any object already in the tree. When the tree enters a tight group of objects, the closest remaining objects are the other members of that group. All objects of a compact cluster are therefore added one after the other before the tree needs to make a long jump to the next cluster. This method is identical to single-link hierarchical clustering, but is is faster and creates a specific leaf order.
  
This method is used by visual assessment of (clustering) tendency (VAT) of Bezdek and Hathaway (2002). To prevent zigzagging, it
starts with one of the two objects that have the largest pair-wise distance. Ties are broken by prefering the object clostest to the most resently added object.)-"
)
