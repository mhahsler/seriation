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


## Spectral Seriation
## Ding, C. and Xiaofeng He (2004): Linearized cluster assignment via
## spectral orderingProceedings of the Twenty-first.
## International Conference on Machine learning (ICML '04)

## Minimizes: sum_{i,j} (i-j)^2 * d_{pi_i,pi_j}

seriate_dist_spectral <- function(x, control = NULL) {
  param <- .get_parameters(control, list(start = NULL, end = NULL))
  se <- .start_end_index(x, param$start, param$end)

  ### calculate Laplacian
  W <- 1 / (1 + as.matrix(x))
  D <- diag(rowSums(W))
  L <- D - W

  ## fixed start and end: the values for the start and the end are fixed to -1
  ## and 1 (boundary values) and the others are found by solving L_II z_I = -L_IB z_B
  ## (Dirichlet problem). The values of the other objects are between -1 and 1.
  if (!is.null(se$start) || !is.null(se$end)) {
    if (is.null(se$start) || is.null(se$end))
      stop("Spectral seriation needs both 'start' and 'end' or none of them.")
    b <- c(se$start, se$end)
    i <- setdiff(seq_len(nrow(W)), b)
    z <- numeric(nrow(W))
    z[b] <- c(-1, 1)
    if (length(i) > 0L)
      z[i] <- solve(L[i, i, drop = FALSE], -L[i, b, drop = FALSE] %*% z[b])
    o <- order(z)
    names(z) <- attr(x, "Labels")
    attr(o, "configuration") <- z
    return(o)
  }

  ## The Fiedler vector is the eigenvector with the smallest eigenvalue
  ## eigen reports eigenvectors/values in decreasing order
  q <- eigen(L)
  fiedler <- q$vectors[, ncol(W) - 1L]
  o <- order(fiedler)

  names(fiedler) <- attr(x, "Labels")
  attr(o, "configuration") <- fiedler
  o
}

seriate_dist_spectral_norm <- function(x, control = NULL) {
  #param <- .get_parameters(control, NULL)
  .get_parameters(control, NULL)

  ### calculate normalized Laplacian
  W <- 1 / (1 + as.matrix(x))
  D_sqrt <- diag(rowSums(1 / W ^ .5))
  L <- D_sqrt %*% W %*% D_sqrt

  z <- eigen(L)$vectors
  q <- D_sqrt %*% z

  ## look for the vector with the largest eigenvalue
  largest_ev <- q[, 2L]
  o <- order(largest_ev)

  names(largest_ev) <- attr(x, "Labels")
  attr(o, "configuration") <- largest_ev
  o
}


.spectral_details <-
  r"-(Spectral seriation (`"Spectral"` and `"Spectral_norm"`, Ding and He, 2004) uses a relaxation to minimize the 2-Sum Problem (Barnard, Pothen, and Simon, 1993). It uses the order of the Fiedler vector of the similarity matrix's (normalized) Laplacian.

Spectral seriation gives a good trade-off between seriation quality and scalability (see Hahsler, 2017).)-"

set_seriation_method(
  complexity = "O(n^3)",
  "dist",
  "Spectral",
  seriate_dist_spectral,
  "Spectral seriation (Ding and He 2004) uses a relaxation to minimize the 2-Sum Problem (Barnard, Pothen, and Simon 1993). It uses the order of the Fiedler vector of the similarity matrix's Laplacian.",
  control = list(start = NULL, end = NULL),
  optimizes = .opt("2SUM", "2-sum criterion"),
  details = paste0(.spectral_details, "\n\nThe first and the last object of the order can be fixed with the control arguments `start` and `end` (objects as index or label; both need to be given). Their values are fixed to -1 and 1 and the values of the other objects are found by solving the resulting system of equations of the Laplacian (a Dirichlet problem), so all other objects are placed between them.")
)

set_seriation_method(
  complexity = "O(n^3)",
  "dist",
  "Spectral_norm",
  seriate_dist_spectral_norm,
  "Spectral seriation (Ding and He 2004) uses a relaxation to minimize the 2-Sum Problem (Barnard, Pothen, and Simon 1993). It uses the order of the Fiedler vector of the similarity matrix's normalized Laplacian.",
  optimizes = .opt("2SUM", "2-sum criterion"),
  details = .spectral_details
)
