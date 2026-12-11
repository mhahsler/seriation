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

#' @import "TSP"

.tsp_control <- structure(
  list(
    method = "arbitrary insertion",
    rep = 10,
    two_opt = TRUE
  ),
  help = list(
    method = "used TSP method (see ? solve_TSP)",
    rep = "number of random restarts",
    two_opt = "use the 2-opt improvement heuristic?"
  )
)

seriate_dist_tsp <- function(x, control = NULL) {
  ## add a dummy city for cutting
  tsp <- insert_dummy(TSP(x), n = 1, label = "cut_here")

  if (is.null(control))
    control <- .tsp_control

  tsp_method <- control$method
  tsp_control <- control
  tsp_control$method <- NULL
  
  tour <- solve_TSP(tsp, method = tsp_method,
    control = tsp_control)

  o <- cut_tour(tour, cut = "cut_here", exclude_cut = TRUE)
  o
}

set_seriation_method(
  complexity = "O(rep * n^2)",
  "dist",
  "TSP",
  seriate_dist_tsp,
  "Minimize Hamiltonian path length with a TSP solver.",
  .tsp_control,
  randomized = TRUE,
  optimizes = "Path_length",
  details = r"-(Uses a traveling salesperson problem solver to minimize the Hamiltonian path length. The solvers in `TSP` are used (see `TSP::solve_TSP()`). The time complexity is given for the default solver (arbitrary insertion followed by 2-opt improvement, see the `TSP` documentation). Other solvers have different complexities (exact solvers like Concorde need exponential time in the worst case). The solver method can be passed on via the `control` argument, e.g., `control = list(method = "two_opt")`. The default is the best of 10 runs of the arbitrary insertion heuristic with 2-opt improvement.

Since a tour returned by a TSP solver is a connected circle and we are looking for a path representing a linear order, we need to find the best cutting point. Climer and Zhang (2006) suggest adding a dummy city with equal distance to each other city before generating the tour. The place of this dummy city in an optimal tour with minimal length is the best cutting point (it lies between the most distant cities).)-"
)
