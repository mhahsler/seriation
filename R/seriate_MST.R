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



## MST order (the order used by VAT and OPTICS)
## VAT: a tool for visual assessment of (cluster) tendency
## Bezdek, J.C., Hathaway, R.J.
## Proceedings of the 2002 International Joint Conference on
## Neural Networks, 2002. IJCNN '02. (Volume:3)
##
## sorts points in a dissimilarity matrix using a modified version 
## of Prim’s minimum spanning tree (MST) algorithm using the order 
## in which data points are added to the tree. 

seriate_dist_MST <- function(x, control = NULL) {
  #param <- .get_parameters(control, NULL)
  .get_parameters(control, NULL)

  x <- as.dist(x)
  storage.mode(x) <- "double"

  # Prim's algorithm in C (O(N^2), works directly on the dist vector)
  P <- .Call("vat_prim", x, attr(x, "Size"), PACKAGE = "seriation")

  P
}

.mst_details <- r"-(The method creates a minimum spanning tree (MST) of the complete graph that has the objects as vertices and the distances as edge weights. The MST is the set of edges that connects all objects with the smallest possible total weight. It is grown with Prim's algorithm: It starts with one of the two objects that have the largest distance between them and repeatedly adds the object that is closest to any object already in the tree. The order is the order in which the objects are added to the tree.

Since the tree enters a tight group of objects, the closest remaining objects are the other members of that group. All objects of a compact cluster are therefore added one after the other before the tree needs to make a long jump to the next cluster. The weight of the edge used to add an object (its distance to the closest earlier object in the order) can be plotted with [profile_plot()]. Clusters are valleys separated by spikes. The MST contains all information for single-linkage clustering, so clusters found this way are single-linkage clusters.

This is the order used by the visual assessment of (clustering) tendency (VAT) of Bezdek and Hathaway (2002). Use [VAT()] or [iVAT()] to plot the reordered dissimilarity matrix.)-"

set_seriation_method(
  "dist",
  "MST",
  seriate_dist_MST,
  "Order in which the objects are added to a minimum spanning tree (MST) by Prim's algorithm. This is the order used by VAT (visual assessment of clustering tendency; Bezdek and Hathaway, 2002).",
  details = .mst_details
)
