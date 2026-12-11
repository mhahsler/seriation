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


## Hierarchical clustering related seriations
.hc_control <- list(hclust = NULL,
                    linkage = "complete")

attr(.hc_control, "help") <-
  list(hclust = "a precomputed hclust object (optional)",
       linkage = "hclust method")

.hclust_helper <- function(d, control = NULL) {
  # Deprecated method control argument
  if (!is.null(control$method)) {
    warning("control parameter method is deprecated. Use linkage instead!")
    control$linkage <- control$method
    control$method <- NULL
  }

  control <- .get_parameters(control, .hc_control)

  if (!is.null(control$hclust))
    return(control$hclust)
  return(hclust(d, method = control$linkage))
}

seriate_dist_hc <- function(x, control = NULL)
  .hclust_helper(x, control)
seriate_dist_hc_single <- function(x, control = NULL)
  .hclust_helper(x, control = list(linkage = "single"))
seriate_dist_hc_average <- function(x, control = NULL)
  .hclust_helper(x, control = list(linkage = "average"))
seriate_dist_hc_complete <- function(x, control = NULL)
  .hclust_helper(x, control = list(linkage = "complete"))
seriate_dist_hc_ward <- function(x, control = NULL)
  .hclust_helper(x, control = list(linkage = "ward.D2"))

seriate_dist_gw <- function(x, control = NULL)
  reorder(seriate_dist_hc(x, control), x, method = "GW")
seriate_dist_gw_single <- function(x, control = NULL)
  reorder(seriate_dist_hc_single(x, control), x, method = "GW")
seriate_dist_gw_average <- function(x, control = NULL)
  reorder(seriate_dist_hc_average(x, control), x, method = "GW")
seriate_dist_gw_complete <- function(x, control = NULL)
  reorder(seriate_dist_hc_complete(x, control), x, method = "GW")
seriate_dist_gw_ward <- function(x, control = NULL)
  reorder(seriate_dist_hc_ward(x, control), x, method = "GW")

seriate_dist_olo <- function(x, control = NULL)
  reorder(seriate_dist_hc(x, control), x, method = "OLO")
seriate_dist_olo_single <- function(x, control = NULL)
  reorder(seriate_dist_hc_single(x, control), x, method = "OLO")
seriate_dist_olo_average <- function(x, control = NULL)
  reorder(seriate_dist_hc_average(x, control), x, method = "OLO")
seriate_dist_olo_complete <- function(x, control = NULL)
  reorder(seriate_dist_hc_complete(x, control), x, method = "OLO")
seriate_dist_olo_ward <- function(x, control = NULL)
  reorder(seriate_dist_hc_ward(x, control), x, method = "OLO")


.hc_desc <-
  "Using the order of the leaf nodes in a dendrogram obtained by hierarchical clustering"

.optHCPL <- .opt("Path_length", "restricted by dendrogram")

.hc_details <-
  r"-(Uses the order of the leaf nodes in a dendrogram obtained by hierarchical clustering as a simple seriation technique. This method applies hierarchical clustering (`stats::hclust()`) to `x`. The clustering method can be given using a `"linkage"` element in the `control` list. If omitted, the default `"complete"` is used. For convenience, the other methods (`"HC_single"`, `"HC_complete"`, `"HC_average"`, `"HC_ward"`) are provided as shortcuts.)-"

set_seriation_method(complexity = "O(n^3)",
  "dist", "HC", seriate_dist_hc,
                     .hc_desc, .hc_control,
  details = .hc_details
)

set_seriation_method(complexity = "O(n^3)",
  "dist",
                     "HC_single",
                     seriate_dist_hc_single,
                     paste(.hc_desc, "(single link)"),
  details = .hc_details
)

set_seriation_method(
  complexity = "O(n^3)",
  "dist",
  "HC_complete",
  seriate_dist_hc_complete,
  paste(.hc_desc, "(complete link)."),
  details = .hc_details
)

set_seriation_method(complexity = "O(n^3)",
  "dist",
                     "HC_average",
                     seriate_dist_hc_average,
                     paste(.hc_desc, "(avg. link)."),
  details = .hc_details
)

set_seriation_method(complexity = "O(n^3)",
  "dist",
                     "HC_ward",
                     seriate_dist_hc_ward,
                     paste(.hc_desc, "(Ward's method)."),
  details = .hc_details
)

.gw_desc <-
  "Using the order of the leaf nodes in a dendrogram obtained by hierarchical clustering and reordered by the Gruvaeus and Wainer (1972) heuristic"

.gw_details <-
  r"-(Method `"GW"` and its shortcuts `"GW_single"`, `"GW_average"`, `"GW_complete"` and `"GW_ward"` use an algorithm developed by Gruvaeus and Wainer (1972) as implemented in `gclus::reorder.hclust()` (Hurley, 2004). The clusters are ordered at each level so that the objects at the edge of each cluster are adjacent to the nearest object outside the cluster. The method produces a unique order.

The methods start with a dendrogram created by `hclust()`. As the `"linkage"` element in the `control` list, a clustering method (default `"average"`) can be specified. Alternatively, an `hclust` object can be supplied using an element named `"hclust"`.

A dendrogram (binary tree) has $2^{n-1}$ internal nodes (subtrees) and the same number of leaf orderings. That is, at each internal node, the left and right subtree (or leaves) can be swapped or, in terms of a dendrogram, be flipped. The leaf-node reordering heuristic tries to minimize the Hamiltonian path length restricted by the dendrogram.)-"

set_seriation_method(complexity = "O(n^3)",
  "dist",
                     "GW",
                     seriate_dist_gw,
                     .gw_desc,
                     .hc_control,
                     optimizes = .optHCPL,
  details = .gw_details
)

set_seriation_method(
  complexity = "O(n^3)",
  "dist",
  "GW_single",
  seriate_dist_gw_single,
  paste(.gw_desc, "(single link)"),
  optimizes = .optHCPL,
  details = .gw_details
)

set_seriation_method(
  complexity = "O(n^3)",
  "dist",
  "GW_average",
  seriate_dist_gw_average,
  paste(.gw_desc, "(avg.link)"),
  optimizes = .optHCPL,
  details = .gw_details
)

set_seriation_method(
  complexity = "O(n^3)",
  "dist",
  "GW_complete",
  seriate_dist_gw_complete,
  paste(.gw_desc, "(complete link)"),
  optimizes = .optHCPL,
  details = .gw_details
)

set_seriation_method(
  complexity = "O(n^3)",
  "dist",
  "GW_ward",
  seriate_dist_gw_ward,
  paste(.gw_desc, "(Ward's method)"),
  optimizes = .optHCPL,
  details = .gw_details
)

.olo_desc <-
  "Using the order of the leaf nodes in a dendrogram obtained by hierarchical clustering and reordered with optimal leaf ordering (Bar-Joseph et al., 2001)"

.olo_details <-
  r"-(The methods `"OLO"`, `"OLO_single"`, `"OLO_average"`, `"OLO_complete"` and `"OLO_ward"` start with a dendrogram and produce an optimal leaf ordering that minimizes the sum of the distances along the (Hamiltonian) path connecting the leaves in the given order (Bar-Joseph et al., 2001). The algorithm's time complexity is $O(n^3)$. Note that non-finite distance values are not allowed.)-"

set_seriation_method(complexity = "O(n^3)",
  "dist",
                     "OLO",
                     seriate_dist_olo,
                     .olo_desc,
                     .hc_control,
                     optimizes = .optHCPL,
  details = .olo_details
)

set_seriation_method(
  complexity = "O(n^3)",
  "dist",
  "OLO_single",
  seriate_dist_olo_single,
  paste(.olo_desc, "(single link)"),
  optimizes = .optHCPL,
  details = .olo_details
)

set_seriation_method(
  complexity = "O(n^3)",
  "dist",
  "OLO_average",
  seriate_dist_olo_average,
  paste(.olo_desc, "(avg. link)"),
  optimizes = .optHCPL,
  details = .olo_details
)

set_seriation_method(
  complexity = "O(n^3)",
  "dist",
  "OLO_complete",
  seriate_dist_olo_complete,
  paste(.olo_desc, "(complete link)"),
  optimizes = .optHCPL,
  details = .olo_details
)

set_seriation_method(
  complexity = "O(n^3)",
  "dist",
  "OLO_ward",
  seriate_dist_olo_ward,
  paste(.olo_desc, "(Ward's method)"),
  optimizes = .optHCPL,
  details = .olo_details
)
