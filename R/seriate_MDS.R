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

# MDS: cmdscale
.mds_control <- list(add = FALSE)
attr(.mds_control, "help") <- list(add = "make the distances Euclidean using an additive constant (see ? cmdscale)")

seriate_dist_mds <- function(x, control = NULL) {
  ### accept deprecated method
  if (!is.null(control$method)) {
    control$method <- NULL
    warning("seriation method mds: control parameter method is deprecated and ignored!")
  }

  control <- .get_parameters(control, .mds_control)

  # eig = TRUE makes sure we get a list back
  sc <- stats::cmdscale(x, k = 1,  eig = TRUE, add = control$add)
  sc <- drop(sc$points)
  o <- order(sc)
  attr(o, "configuration") <- sc
  o
}

# isoMDS: MASS::isoMDS
.mds_isoMDS_control <- list(
  add = 1e-9,
  # to avoid 0 distances
  maxit = 50,
  trace = FALSE,
  tol = 1e-3,
  p = 2
)
attr(.mds_isoMDS_control, "help") <- list(
  add = "small constant to avoid 0 distances",
  maxit = "maximum number of iterations",
  trace = "trace optimization",
  tol = "convergence tolerance",
  p = "power for Minkowski distance in the configuration space"
)

seriate_dist_mds_isoMDS <- function(x, control = NULL) {
  control <- .get_parameters(control, .mds_isoMDS_control)

  sc <-
    MASS::isoMDS(
      x + control$add,
      k = 1,
      maxit = control$maxit,
      trace = control$trace,
      tol = control$tol,
      p = control$p
    )
  o <- order(sc$points[, 1])
  attr(o, "configuration") <- sc$points[, 1]
  o
}

# Sammon mapping: MDS::sammon
.mds_sammon_control <- list(
  add = 1e-9,
  # to avoid 0 distances
  niter = 100,
  trace = FALSE,
  magic = 0.2,
  tol = 1e-4
)
attr(.mds_sammon_control, "help") <- list(
  add = "small constant to avoid 0 distances",
  niter = "maximum number of iterations",
  trace = "trace optimization",
  magic = "initial value of the step size constant in diagonal Newton method",
  tol = "tolerance for stopping in units of stress"
)

seriate_dist_mds_sammon <- function(x, control = NULL) {
  control <- .get_parameters(control, .mds_sammon_control)

  sc <- MASS::sammon(
    x + control$add,
    y = jitter(stats::cmdscale(x, k = 1)),
    ### fixes issue with duplicates
    k = 1,
    niter = control$niter,
    trace = control$trace,
    magic = control$magic,
    tol = control$tol
  )

  o <- order(sc$points[, 1])
  attr(o, "configuration") <- sc$points[, 1]
  o
}

## Angle between the first 2 PCS. Friendly (2002)
seriate_dist_angle <- function(x, control = NULL) {
  control <- .get_parameters(control, .mds_control)

  sc <- stats::cmdscale(x, k = 2, eig = TRUE, add = control$add)
  sc <- sc$points
  o <- .order_angle(sc)
  attr(o, "configuration") <- sc
  o
}


set_seriation_method(
  complexity = "O(n^3)",
  "dist",
  "MDS",
  seriate_dist_mds,
  "Order along the 1D classical metric multidimensional scaling",
  control = .mds_control,
  optimizes = .opt("MDS_stress", "Euclidean distances"),
  details = r"-(Orders along the 1D classical metric multidimensional scaling. `control` parameters are passed on to `stats::cmdscale()`.

Note that dimensionality reduction to a single dimension is a very difficult discrete optimization problem. For example, MDS algorithms used for a single dimension tend to end up in local optima (see Maier and De Leeuw, 2015). However, ordering along a single component of MDS generally provides results that are good enough for applications like visualization.)-"
)

set_seriation_method(
  complexity = "O(n^3)",
  "dist",
  "MDS_angle",
  seriate_dist_angle,
  "Order by the angular order in the 2D MDS projection space split by the largest gap",
  control = .mds_control,
  details = r"-(Finds a 2D configuration using MDS (`stats::cmdscale()`) to approximate the eigenvectors of the covariance matrix in the original data matrix. Orders by the angle in this space and splits the order by the largest gap between adjacent angles. A similar method was used by Friendly (2002) to order variables in correlation matrices by angles of the first two eigenvectors.)-"
)

.mds_nonmetric_details <-
  r"-(Orders along the 1D Kruskal's non-metric multidimensional scaling (Kruskal, 1964). Package `vegan` provides optional methods. Call `register_vegan()` to register `"monoMDS"` and `"metaMDS"`. `"monoMDS"` is an alternative implementation, and `"metaMDS"` is a version that uses random restarts for stability. `control` parameters are passed on to `MASS::isoMDS()`, `vegan::monoMDS()` or `vegan::metaMDS()`.)-"

set_seriation_method(
  complexity = "O(n^3 + n^2 * maxit)",
  "dist",
  "isoMDS",
  seriate_dist_mds_isoMDS,
  "Order along the 1D Kruskal's non-metric multidimensional scaling",
  control = .mds_isoMDS_control,
  optimizes = .opt("MDS_stress", "with monotonic transformation"),
  details = .mds_nonmetric_details
)

set_seriation_method(
  complexity = "O(n^3 + n^2 * niter)",
  "dist",
  "Sammon_mapping",
  seriate_dist_mds_sammon,
  "Order along the 1D Sammon's non-linear mapping",
  control = .mds_sammon_control,
  optimizes = .opt("MDS_stress", "scale free, weighted stress called Sammon's error"),
  details = r"-(Orders along the 1D Sammon's non-linear mapping (Sammon, 1969). `control` parameters are passed on to `MASS::sammon()`.)-"
)
