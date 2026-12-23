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

## control with the arguments start and end (NULL)
.tsp_control_start_end <- .tsp_control
.tsp_control_start_end["start"] <- list(NULL)
.tsp_control_start_end["end"] <- list(NULL)
attr(.tsp_control_start_end, "help") <- c(attr(.tsp_control, "help"), list(
  start = "object (index or label) that is the first object in the order",
  end = "object (index or label) that is the last object in the order"))

seriate_dist_tsp <- function(x, control = NULL) {
  control <- as.list(control)
  se <- .start_end_index(x, control$start, control$end)
  control$start <- NULL
  control$end <- NULL

  tsp_method <- control$method
  control$method <- NULL
  if (!is.null(tsp_method))
    tsp_method <- gsub(" ", "_", tsp_method)
  if (isTRUE(control$two_opt)) { # deprecated in TSP
    control$two_opt <- NULL
    control$opt <- "two"
  }

  start <- se$start
  end <- se$end
  n <- attr(x, "Size")

  if (is.null(start) && is.null(end)) {
    ## add a dummy city for cutting
    tsp <- insert_dummy(TSP(x), n = 1, label = "cut_here")
    tour <- solve_TSP(tsp, method = tsp_method, control = control)
    return(cut_tour(tour, cut = "cut_here", exclude_cut = TRUE))
  }

  ## fixed start and/or end: the dummy city has distance 0 to the fixed objects
  ## and a large distance (more than the length of any path) to all others. The
  ## dummy is next to the fixed objects in a short tour and cutting the tour at
  ## the dummy gives a path that starts (and/or ends) with the fixed objects.
  # the solver needs to keep the dummy next to the fixed objects: use a good
  # heuristic (arbitrary insertion with 2-opt improvement) as the default
  if (is.null(tsp_method)) {
    tsp_method <- "arbitrary_insertion"
    if (is.null(control$rep)) control$rep <- 10L
    if (is.null(control$opt)) control$opt <- "two"
  }
  m <- as.matrix(x)
  big <- sum(m) + 1
  a <- rep(big, n)
  a[c(start, end)] <- 0
  tsp <- TSP(as.dist(rbind(cbind(m, a), c(a, 0))))
  tour <- solve_TSP(tsp, method = tsp_method, control = control)
  o <- as.integer(cut_tour(tour, cut = n + 1L, exclude_cut = TRUE))
  if (!is.null(start) && o[1L] != start || is.null(start) && o[n] != end)
    o <- rev(o)
  if (!is.null(start) && o[1L] != start || !is.null(end) && o[n] != end)
    warning("The TSP solver did not find a path with the given start and end.",
      call. = FALSE)
  names(o) <- labels(x)[o]
  o
}

set_seriation_method(
  complexity = "O(rep * n^2)",
  "dist",
  "TSP",
  seriate_dist_tsp,
  "Minimize Hamiltonian path length with a TSP solver.",
  .tsp_control_start_end,
  randomized = TRUE,
  optimizes = "Path_length",
  details = r"-(Uses a traveling salesperson problem solver to minimize the Hamiltonian path length. The solvers in `TSP` are used (see `TSP::solve_TSP()`). The time complexity is given for the default solver (arbitrary insertion followed by 2-opt improvement, see the `TSP` documentation). Other solvers have different complexities (exact solvers like Concorde need exponential time in the worst case). The solver method can be passed on via the `control` argument, e.g., `control = list(method = "two_opt")`. The default is the best of 10 runs of the arbitrary insertion heuristic with 2-opt improvement.

The objects `start` and `end` (index or label) can be given in `control` to fix the first and/or the last object of the order, e.g., `control = list(start = 5, end = 12)`. The fixed objects are connected to the dummy city that is used for cutting the tour with distance 0 and all other objects have a large distance to it.

Since a tour returned by a TSP solver is a connected circle and we are looking for a path representing a linear order, we need to find the best cutting point. Climer and Zhang (2006) suggest adding a dummy city with equal distance to each other city before generating the tour. The place of this dummy city in an optimal tour with minimal length is the best cutting point (it lies between the most distant cities).)-"
)
