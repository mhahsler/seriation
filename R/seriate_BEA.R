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


#' @include seriate_TSP.R
.bea_tsp_contr <- .tsp_control

seriate_matrix_bea_tsp <-
  function(x, control, margin = seq_along(dim(x))) {
    if (any(x < 0))
      stop("Requires a nonnegative matrix.")

    # single objects do not work so we skip them
    if (1L %in% margin) {
      if (nrow(x) > 1L) {
        criterion <- as.dist(tcrossprod(x))
        row <- seriate(max(criterion) - criterion,
                       method = "TSP",
                       control = control)[[1]]
      } else {
        row <- 1L
      }
      attr(row, "method") <- "BEA_TSP"
    } else
      row <- NA

    if (2L %in% margin) {
      if (ncol(x) > 1L) {
        criterion <- as.dist(crossprod(x))
        col <- seriate(max(criterion) - criterion,
                       method = "TSP",
                       control = control)[[1]]
      } else {
        col <- 1L
      }
      attr(col, "method") <- "BEA_TSP"
    } else
      col <- NA

    list(row = row, col = col)
  }


seriate_matrix_bea <- function(x, control = NULL, margin = NULL) {
  control <- .get_parameters(control, list())

  ### BEA is just cheapest insertion (opt = NULL == opt = "none")
  control <- list(method = "cheapest_insertion",
                  opt = NULL, rep = 1,
                  verbose = control$verbose)

  seriate_matrix_bea_tsp(x, control = control, margin = margin)
}

## register methods
set_seriation_method(
  complexity = "O(n^3)",
  "matrix",
  "BEA",
  seriate_matrix_bea,
  "Bond Energy Algorithm (BEA; McCormick 1972) to maximize the Measure of Effectiveness of a non-negative matrix.",
  list(),
  optimizes = .opt("ME", "Measure of effectiveness"),
  randomized = TRUE,
  details = r"-(The bond energy algorithm (McCormick et al., 1972) tries to maximize a non-negative matrix's Measure of Effectiveness (ME). Due to the definition of this measure, the tasks of ordering rows and columns are separable and can be solved independently.

BEA consists of the following three steps:

1. Place one randomly chosen column.
2. Try to place each remaining column at each possible position left, right and between the already placed columns and calculate every time the increase in ME. Choose the column and position which gives the largest increase in ME and place the column. Repeat till all columns are placed.
3. Repeat the procedure with rows.

The overall procedure amounts to two approximate traveling salesperson problems (TSP) where the distance is the -1 times the ME increase. The BEA algorithm is equivalent to a simple suboptimal TSP heuristic called 'cheapest insertion'. Several consecutive runs of the algorithm might improve the energy if a better initial column/row is chosen.

Arabie and Hubert (1990) question its use with non-binary data if the objective is to find a seriation or one-dimensional orderings of rows and columns.)-"
)

set_seriation_method(
  complexity = "O(n^3 + rep * n^2)",
  "matrix",
  "BEA_TSP",
  seriate_matrix_bea_tsp,
  "Use a TSP to optimize the Measure of Effectiveness (Lenstra 1974).",
  .bea_tsp_contr,
  optimizes = .opt("ME", "Measure of effectiveness"),
  randomized = TRUE,
  details = r"-(Since BEA is equivalent to a simple TSP heuristic, we can use better TSP solvers to get better results (Lenstra, 1974). Distances between rows are calculated for a $M \times N$ data matrix as $$d_{jk} = - \sum_{i=1}^{i=M} x_{ij}x_{ik}\ (j,k=0,1,...,N).$$

Distances between columns are calculated the same way from the transposed data matrix.

Solving the two TSPs using these distances optimizes the measure of effectiveness. With an exact TSP solver, the optimal solution can be found.

`control` parameter: `"method"` is a TSP solver method (see `TSP::solve_TSP()`).)-"
)
