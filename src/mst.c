/*
 * seriation - Infrastructure for seriation
 * Copyright (C) 2011-2026 Michael Hahsler, Christian Buchta and Kurt Hornik
 *
 * This program is free software; you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation; either version 2 of the License, or
 * any later version.
 *
 * This program is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License along
 * with this program; if not, write to the Free Software Foundation, Inc.,
 * 51 Franklin Street, Fifth Floor, Boston, MA 02110-1301 USA.
 */

#include <R.h>
#include <Rinternals.h>
#include <math.h>

#include "lt.h"

/*
 * MST order (used by VAT and OPTICS): Prim's minimum spanning tree algorithm in O(n^2) on a dist
 * object (lower triangle stored by column). Returns the order in which
 * objects are added to the tree (1-based).
 *
 * Start object: if R_start is a positive object id (1-based), that object (e.g.,
 * 1 for the first object as OPTICS). Otherwise, the start is an object of the
 * first pair (in dist order) with the largest distance: R_start = -1 uses the
 * first (lower id) and R_start = 0 the second (higher id) object of the pair.
 * Ties during growth: the object with the smallest index (consistent with
 * OPTICS). If R_recent is TRUE, then objects whose minimal distance to the tree
 * is to the most recently added object are preferred (tie-breaking suggested by
 * Bezdek and Hathaway, 2002) and only remaining ties use the smallest index.
 * NAs are ignored.
 */

SEXP MST_prim(SEXP R_x, SEXP R_n, SEXP R_recent, SEXP R_start) {
  R_xlen_t n = (R_xlen_t) asInteger(R_n);
  int recent = asLogical(R_recent) == TRUE;
  int start = asInteger(R_start);
  R_xlen_t i, j, u, next, k;
  double *x, *key, maxd, d;
  char *done;
  int *p, *last;
  SEXP R_p;

  if (TYPEOF(R_x) != REALSXP)
    error("x needs to be a numeric dist object");
  if (start == NA_INTEGER || start < -1 || start > n)
    error("start needs to be -1, 0 (largest distance) or an object id");
  if (n == NA_INTEGER || n < 0 || xlength(R_x) != n * (n - 1) / 2)
    error("length of x does not match the number of objects");

  x = REAL(R_x);
  PROTECT(R_p = allocVector(INTSXP, n));
  p = INTEGER(R_p);
  if (n == 0) {
    UNPROTECT(1);
    return R_p;
  }

  /* start object: first maximum in dist order, take the first (-1) or second (0) object. */
  /* If no distance is positive, the (zero) diagonal is the maximum.     */
  u = 1;
  maxd = 0.0;
  k = 0;
  if (start != NA_INTEGER && start > 0)
    u = start;
  else {
    for (i = 1; i < n; i++)
      for (j = i + 1; j <= n; j++, k++)
        if (!ISNAN(x[k]) && x[k] > maxd) {
          maxd = x[k];
          u = (start == -1) ? i : j;
        }
  }

  key = (double *) R_alloc(n + 1, sizeof(double));
  done = (char *) R_alloc(n + 1, sizeof(char));
  /* last[j]: step at which key[j] was last reached by a tree object */
  last = (int *) R_alloc(n + 1, sizeof(int));
  for (j = 1; j <= n; j++) {
    key[j] = R_PosInf;
    done[j] = 0;
    last[j] = 0;
  }

  p[0] = (int) u;
  done[u] = 1;

  for (k = 1; k < n; k++) {
    /* add distances of the new tree node u and find the closest object */
    next = 0;
    for (j = 1; j <= n; j++) {
      if (done[j]) continue;
      d = x[LT_POS(n, u, j)];
      if (!ISNAN(d) && (recent ? d <= key[j] : d < key[j])) {
        key[j] = d;
        last[j] = (int) k;
      }
      if (next == 0 || key[j] < key[next] ||
          (recent && key[j] == key[next] && last[j] > last[next]))
        next = j;
    }
    u = next;
    done[u] = 1;
    p[k] = (int) u;

    if (k % 4096 == 0) R_CheckUserInterrupt();
  }

  UNPROTECT(1);
  return R_p;
}
