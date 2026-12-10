#include <R.h>
#include <Rinternals.h>

/* Isolation kernel dissimilarity: for an n x t integer matrix of cell ids
 * (one column per partition), return the fraction of partitions in which two
 * objects are in different cells as a dist vector (lower triangle by column,
 * like stats::dist). */
SEXP isolation_dist(SEXP R_cells) {
  if (!isInteger(R_cells) || !isMatrix(R_cells))
    error("cells needs to be an integer matrix");

  int *dim = INTEGER(getAttrib(R_cells, R_DimSymbol));
  R_xlen_t n = dim[0], t = dim[1], i, j, k, pos = 0;
  int *c = INTEGER(R_cells);
  if (t < 1) error("at least one partition is needed");

  SEXP R_y = PROTECT(allocVector(REALSXP, n * (n - 1) / 2));
  double *y = REAL(R_y);

  for (j = 0; j < n; j++)
    for (i = j + 1; i < n; i++) {
      R_xlen_t diff = 0;
      for (k = 0; k < t; k++)
        if (c[i + n * k] != c[j + n * k]) diff++;
      y[pos++] = (double) diff / (double) t;
    }

  UNPROTECT(1);
  return R_y;
}
