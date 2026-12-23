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

#' Shared Arguments of the Plotting Functions
#'
#' Arguments that are used by several plotting functions ([dissplot()], 
#' [order_plot()], [profile_plot()]). They
#' are documented here once and are inherited by the help pages of these
#' functions.
#'
#' @name plot_params
#' @keywords internal
#'
#' @param x a \code{dist} object or a data set (a data matrix or a data.frame
#' with objects as rows). For a data set, the distances between objects are
#' calculated using `dist_measure` after sampling).
#' @param sample a single integer for the random sample size (default: 1000), 
#' a vector of object indices, a sampling function or `NULL` (no sampling). 
#' For other sampling methods, use a function that is called with `x`
#' and returns a take vector, e.g., `\(x) sample_mmrs(x, size = 1000)`.
#' See [sample_methods] for the available sampling methods.
#' @param dist_measure used only if `x` is a data matrix or a data.frame. Either
#' the name of a distance measure supported by [stats::dist()] or a distance
#' function that returns a [dist] object.
#' Default is `"euclidean"`.
#' @param use_sample_weights if the sample has weights (see [sample_methods]),
#' draw sampled objects with a size proportional to their weight.
#' Since this is only fast and useful for small plots, a number (default: 500)
#' can be specified for the maximal number of
#' objects for which weights are used for drawing. 
#' The ggplot2 versions do not use weights.
#' @param main title of the plot. The ggplot2 versions have no `main` argument,
#' add a title with [ggplot2::labs()].
#' @param sub subtitle of the plot shown below the title. The default `NULL`
#' shows the distance measure and the seriation method. 
#' Use `""` to show no subtitle.
NULL
