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
 * VAT order: Prim's minimum spanning tree algorithm in O(n^2) on a dist
 * object (lower triangle stored by column). Returns the order in which
 * objects are added to the tree (1-based).
 *
 * Start object: the object with the largest distance to another object
 * (ties: first pair in dist order, using the second object of the pair).
 * Ties during growth: the object with the smallest index. NAs are ignored.
 */

SEXP vat_prim(SEXP R_x, SEXP R_n) {
  R_xlen_t n = (R_xlen_t) asInteger(R_n);
  R_xlen_t i, j, u, next, k;
  double *x, *key, maxd, d;
  char *done;
  int *p;
  SEXP R_p;

  if (TYPEOF(R_x) != REALSXP)
    error("x needs to be a numeric dist object");
  if (n == NA_INTEGER || n < 0 || xlength(R_x) != n * (n - 1) / 2)
    error("length of x does not match the number of objects");

  x = REAL(R_x);
  PROTECT(R_p = allocVector(INTSXP, n));
  p = INTEGER(R_p);
  if (n == 0) {
    UNPROTECT(1);
    return R_p;
  }

  /* start object: first maximum in dist order, take the second object. */
  /* If no distance is positive, the (zero) diagonal is the maximum.     */
  u = 1;
  maxd = 0.0;
  k = 0;
  for (i = 1; i < n; i++)
    for (j = i + 1; j <= n; j++, k++)
      if (!ISNAN(x[k]) && x[k] > maxd) {
        maxd = x[k];
        u = j;
      }

  key = (double *) R_alloc(n + 1, sizeof(double));
  done = (char *) R_alloc(n + 1, sizeof(char));
  for (j = 1; j <= n; j++) {
    key[j] = R_PosInf;
    done[j] = 0;
  }

  p[0] = (int) u;
  done[u] = 1;

  for (k = 1; k < n; k++) {
    /* add distances of the new tree node u and find the closest object */
    next = 0;
    for (j = 1; j <= n; j++) {
      if (done[j]) continue;
      d = x[LT_POS(n, u, j)];
      if (!ISNAN(d) && d < key[j]) key[j] = d;
      if (next == 0 || key[j] < key[next]) next = j;
    }
    u = next;
    done[u] = 1;
    p[k] = (int) u;

    if (k % 4096 == 0) R_CheckUserInterrupt();
  }

  UNPROTECT(1);
  return R_p;
}
