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

#' @rdname seriate
#' @include seriate.dist.R
#' @export
seriate.matrix <- function(x,
  method = "PCA",
  control = NULL,
  margin = c(1L, 2L),
  rep = 1L,
  ...) {
  cl <- match.call()
  cl[[1L]] <- as.name("seriate")

  if (rep > 1L)
    return(seriate_rep(x, method, control, rep = rep, margin = margin, ...))

  # two methods (rows, columns) or a seriation method for distances:
  # use the Heatmap method
  if (.is_method_pair(method) || .is_dist_only_method(method)) {
    hm <- .dist_to_heatmap(method, control, list(...))
    return(.set_hclust_calls(.seriate_array_helper(x,
      "Heatmap",
      hm,
      margin,
      datatype = "matrix"), cl))
  }

  .set_hclust_calls(.seriate_array_helper(x,
    method,
    control,
    margin,
    datatype = "matrix",
    ...), cl)
  }

# The hclust objects (dendrograms for the rows and columns) created by the
# Heatmap method get the call of seriate() and the seriation method (as
# reported by get_method()).
.set_hclust_calls <- function(o, call) {
  for (i in seq_along(o))
    if (inherits(o[[i]], "hclust") && !is.null(m <- get_method(o[[i]])) &&
        length(m) == 1L && !is.na(m))
      o[[i]] <- ser_permutation_vector(.set_hclust_info(o[[i]], call, m), method = m)
  o
}

# TRUE if method is a character vector with two methods (rows and columns).
.is_method_pair <- function(method)
  is.character(method) && length(method) == 2L && !anyNA(method)

# TRUE if method names a seriation method for distances but not for matrices.
.is_dist_only_method <- function(method) {
  if (!is.character(method) || length(method) != 1L)
    return(FALSE)
  is.null(registry_seriate$get_entry(kind = "matrix", name = method)) &&
    !is.null(registry_seriate$get_entry(kind = "dist", name = method))
}

# Convert a call with a distance method into the control list of the
# Heatmap method. Entries named like Heatmap parameters stay Heatmap
# parameters. All others are control options for the distance method.
.dist_to_heatmap <- function(method, control, dots) {
  control <- c(as.list(control), dots)
  hm_names <- names(get_seriation_method("matrix", "Heatmap")$control)
  is_hm <- names(control) %in% hm_names
  hm <- control[is_hm]
  sc <- control[!is_hm]
  # a vector with two methods: the first is used for rows and the second for columns
  hm$seriation_method <- if (length(method) == 2L)
    list(row = method[[1L]], col = method[[2L]]) else method
  if (length(sc) && is.null(hm$seriation_control))
    hm$seriation_control <- list(row = sc, col = sc)
  hm
}
