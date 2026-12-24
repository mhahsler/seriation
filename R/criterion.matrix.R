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

#' @rdname criterion
#' @export
criterion.matrix <-
  function(x,
    order = NULL,
    method = NULL,
    force_loss = FALSE,
    ...)
  {
    .check_dots(list(...), character())
    .criterion_array_helper(as.matrix(x), order, method, "matrix", force_loss)
  }

#' @rdname criterion
#' @export
criterion.data.frame <- criterion.matrix

#' @rdname criterion
#' @export
criterion.table <- criterion.matrix

## Bond energy (BEA)
criterion_ME <- function(x, order = NULL, ...) {
  # ... unused

  if (!is.matrix(x))
    stop("Argument 'x' must be a matrix.")
  if (!is.double(x))
    mode(x) <- "double"

  if (any(x < 0) || any(is.infinite(x)) || any(is.na(x))) {
    warning("Bond energy (ME) is only defined for nonnegative finite matrices. Returning NA.")
    return(NA_real_)
  }

  if (is.null(order)) {
    rows <- seq(dim(x)[1])
    cols <- seq(dim(x)[2])
  } else{
    rows <- get_order(order, 1)
    cols <- get_order(order, 2)
  }

  .Call(C_measure_of_effectiveness, x, rows, cols)

  ### The R version needs lots of memory
  #if (!is.null(order)) x <- permute(x, order)
  #.5 * sum(x * (rbind(0, x[-nrow(x), , drop = FALSE]) +
  #  rbind(x[-1L, , drop = FALSE], 0) +
  #  cbind(0, x[, -ncol(x), drop = FALSE]) +
  #  cbind(x[, -1L , drop = FALSE], 0)))
}


## the interface to the stress functions allows for
## arbitrary subsetting (see the wrapper in C).
## (C) ceeboo 2005, 2006

.stress <- function(x, order, type = "moore") {
  TYPE <- c(1, 2)
  names(TYPE) <- c("moore", "neumann")
  if (inherits(x, "dist"))
    x <- as.matrix(x)
  if (!is.matrix(x))
    stop("Argument 'x' must be a matrix.")
  if (!is.double(x))
    mode(x) <- "double"

  if (is.null(order)) {
    rows <- seq(dim(x)[1])
    cols <- seq(dim(x)[2])
  } else{
    rows <- get_order(order, 1)
    cols <- get_order(order, 2)
  }

  type <- as.integer(TYPE[type])

  x <- .Call(C_stress, x, rows, cols, type)

  ## does only half of the matrix!
  2 * x
}

criterion_stress_moore <-
  function(x, order, ...)
    .stress(x, order, "moore")

criterion_stress_neumann <-
  function(x, order, ...)
    .stress(x, order, "neumann")

### A MEASURE OF EFFECTIVENESS FOR THE MOMENT ORDERING ALGORITHM
### by Deutsch & Martin (1971)
### Correlation coefficient R for matrices.
criterion_R_matrix <- function(x, order, ...) {
  if (!is.null(order))
    x <- permute(x, order)

  M <- nrow(x)
  N <- ncol(x)

  ## total sum
  T <- sum(x)

  ## X_i = i/M; Y_j = j/N
  X_i <- (1:M) / M
  Y_j <- (1:N) / N

  ## X_bar = 1/T sum_i,j a_ij X_i
  X_bar <- 1 / T * sum(crossprod(x, X_i))
  ## Y_bar = 1/T sum_i,j a_ij Y_j
  Y_bar <- 1 / T * sum(crossprod(t(x), Y_j))

  ## S_X2 = 1/(T-1) sum_i,j a_ij (X_i - X_bar)^2
  S_X2 <- 1 / (T - 1) * sum(crossprod(x, (X_i - X_bar) ^ 2))
  ## S_Y2 = 1/(T-1) sum_i,j a_ij (Y_j - Y_bar)^2
  S_Y2 <- 1 / (T - 1) * sum(crossprod(t(x), (Y_j - Y_bar) ^ 2))

  ## S_XY = 1/(T-1) sum_i,j a_ij  (X_i - X_bar) (Y_j - Y_bar)
  S_XY <- 1 / (T - 1) * sum(x * outer(X_i - X_bar, Y_j - Y_bar))

  ## R = S_XY/(S_X S_Y)
  S_XY / (sqrt(S_X2) * sqrt(S_Y2))
}

## register built-ins
set_criterion_method("matrix", "ME", criterion_ME,
  "Measure of effectiveness (McCormick, 1972).",
  TRUE,
  details = r"-(The measure of effectiveness (ME) for matrix $X$ (McCormick, 1972) is defined as

$$M(X) = 1/2 \sum_{i=1}^{n} \sum_{j=1}^{m} x_{i,j}(x_{i,j-1}+x_{i,j+1}+x_{i-1,j}+x_{i+1,j})$$

with, by convention

$$x_{0,j}=x_{m+1,j}=x_{i,0}=x_{i,n+1}=0.$$

ME is a merit measure, i.e. a higher ME indicates a better arrangement.

**Note:** ME rewards large values that are next to each other, anywhere in the matrix (not only on the diagonal). It does not reward small values being together.

Maximizing ME is the objective of the bond energy algorithm (BEA). ME is not defined for matrices with negative values. `NA` is returned in this case.)-"
)

set_criterion_method("matrix",
  "Cor_R",
  criterion_R_matrix,
  "Weighted correlation coefficient R: A measure of effectiveness normalized between -1 and 1 (Deutsch and Martin, 1971).",
  TRUE,
  details = r"-(Developed as the Measure of Effectiveness for the Moment Ordering Algorithm (Deutsch and Martin, 1971). R is a merit measure normalized so that its value always lies in $[-1,1]$. For the special case of a square matrix $R=1$ corresponds to only the main diagonal being filled, $R=0$ to a random distribution of value throughout the array, and $R=-1$ to the opposite diagonal only being filled.

**Note:** Cor_R rewards large values that lie along the main diagonal. Since the values are used as weights, large entries away from the diagonal lower R. It is therefore more specific than ME, which rewards large values next to each other anywhere in the matrix.)-"
)


set_criterion_method(
  "matrix",
  "Moore_stress",
  criterion_stress_moore,
  "Stress criterion (Moore neighborhood) applied to the reordered matrix (Niermann, 2005).",
  FALSE,
  details = r"-(Stress measures the conciseness of the presentation of a matrix/table and can be seen as a purity function which compares the values in a matrix/table with its neighbors. The stress measure used here is computed as the sum of squared distances of each matrix entry from its adjacent entries (Niermann, 2005).

$$L(X) = \sum_{i=1}^n \sum_{j=1}^m \sigma_{ij}$$

The Moore neighborhood (`"Moore_stress"`) comprises the eight adjacent entries. $$\sigma_{ij} = \sum_{k=\max(1,i-1)}^{\min(n,i+1)} \sum_{l=\max(1,j-1)}^{\min(m,j+1)} (x_{ij} - x_{kl})^2$$

**Note:** `"Moore_stress"` rewards smoothness: entries should have values similar to their eight neighbors, whatever their size. A block of small values has as little stress as a block of large values. This differs from `"ME"` and `"Cor_R"`, which reward large values being concentrated.)-"
)

set_criterion_method(
  "matrix",
  "Neumann_stress",
  criterion_stress_neumann,
  "Stress criterion (Neumann neighborhood) applied to the reordered matrix (Niermann, 2005).",
  FALSE,
  details =   r"-(Stress measures the conciseness of the presentation of a matrix/table and can be seen as a purity function which compares the values in a matrix/table with its neighbors. The stress measure used here is computed as the sum of squared distances of each matrix entry from its adjacent entries (Niermann, 2005).

$$L(X) = \sum_{i=1}^n \sum_{j=1}^m \sigma_{ij}$$

The Neumann neighborhood comprises the four adjacent entries. $$\sigma_{ij} = \sum_{k=\max(1,i-1)}^{\min(n,i+1)} (x_{ij} - x_{kj})^2 + \sum_{l=\max(1,j-1)}^{\min(m,j+1)} (x_{ij} - x_{il})^2$$

Note that for the Neumann neighborhood (in comparison to the Moore Neighborhood) the contribution of row and column permutations to stress are independent and thus can be optimized independently.

**Note:** `"Neumann_stress"` rewards smoothness: entries should have values similar to their four neighbors, whatever their size. A block of small values has as little stress as a block of large values. This differs from `"ME"` and `"Cor_R"`, which reward large values being concentrated.)-"
)
