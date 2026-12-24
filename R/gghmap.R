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

#' @rdname hmap
#' @include hmap.R
#' @order 3
#' @export
gghmap <- function(x,
  distfun = stats::dist,
  order = "OLO_complete",
  control = NULL,
  scale = c("none", "row", "column"),
  asp = NA,
  prop = NULL,
  ...) {
  if ("method" %in% ...names())
    return(.hmap_method_deprecated(match.call(), parent.frame()))
  scale <- match.arg(scale)

  # for dist objects scale and distfun are ignored
  if (!inherits(x, "dist"))
    x <- as.matrix(x)
  o <- .hmap_order(x, distfun, order, control, scale)

  ggpimage(x, o, asp = .deprecated_asp(asp, missing(asp), prop, "gghmap"), ...)
}
