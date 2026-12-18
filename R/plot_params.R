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
#' Arguments that are used by several plotting functions (e.g., `VAT::VAT()`,
#' [dissplot()], [order_plot()], `VAT::profile_plot()` and `VAT::copheneticVAT()`). They
#' are documented here once and are inherited by the help pages of these
#' functions.
#'
#' @name plot_params
#' @keywords internal
#'
#' @param x a \code{dist} object or a data set (a data matrix or a data.frame
#' with objects as rows). For a data set, the distances between objects are
#' calculated internally using `dist_measure` (after sampling, see `sample`).
#' Note that only objects of class [dist] are interpreted as distances.
#' For data with mixed numeric and categorical columns, calculate a [dist]
#' object first (e.g., with `cluster::daisy()`; see Foss et al., 2019, for an
#' overview of distances for mixed-type data).
#' @param sample `NULL`, a single integer, a vector of object indices or a
#' function. If `x` contains more than `sample` objects (rows for data), then a
#' random sample of `sample` objects is drawn using [sample_random()] and used
#' instead of all objects. This keeps the runtime and the size of the plot
#' manageable for large data sets. A message is shown when a sample is used.
#' Use [set.seed()] for reproducible samples or `NULL` to always use all
#' objects. For other sampling methods, use a function that is called with `x`
#' and returns a take vector, e.g., `\(x) sample_kmeans(x, size = 1000)`, or a
#' vector of at least 2 object indices (a take vector, e.g., the result of
#' `sample_mmrs(x, 500)`). See [sample_methods] for the available sampling
#' methods. If the sample has different weights (attribute `weight` of the
#' sample, e.g., the sizes of the k-means clusters or the MMRS partitions), then
#' the sampled objects are drawn with a size proportional to their weight (see
#' `use_sample_weights`), so the sizes of the clusters in the plot reflect the data.
#' @param dist_measure used only if `x` is a data matrix or a data.frame. Either
#' the name of a distance measure supported by [stats::dist()] (`"euclidean"`,
#' `"maximum"`, `"manhattan"`, `"canberra"`, `"binary"` or `"minkowski"`; the
#' data needs to be numeric) or a function that takes the (sampled) data
#' (matrix or data.frame, objects are rows) and returns a [dist] object, or
#' a [dist] object for all rows of `x`. The sample is
#' always taken from the data first (see `sample`) and a given [dist] object is
#' subsetted to the sample. Use a function to calculate the dissimilarities only
#' for the sample. Distance transformations that make clusters easier to see
#' (e.g., `VAT::dist_snn(k = 5)`, `VAT::dist_path()` or the kernel dissimilarities
#' in `VAT::dist_transform`) from package \pkg{VAT} can be used here.
#' Default is `"euclidean"`. See [dissplot()] for examples.
#' @param use_sample_weights if the sample has weights (see [sample_methods]),
#' draw sampled objects with a size proportional to their weight (the size of the
#' cells in `VAT::VAT()`, [dissplot()] and `VAT::copheneticVAT()`, the symbol area in
#' [order_plot()] and the bar width in `VAT::profile_plot()`)? `TRUE`, `FALSE` (equal
#' sizes) or, for the plots with an image (`VAT::VAT()`, [dissplot()] and
#' `VAT::copheneticVAT()`), a number (default 500) that is the maximal number of
#' objects for which weights are used. Drawing cells of different sizes is slow
#' for many objects and the sizes make little visible difference for large
#' samples, so above the number the fast image with equal sizes is drawn and a
#' message is shown. The default for [order_plot()] and `VAT::profile_plot()` is
#' `TRUE`. The ggplot2 versions do not use weights.
#' @param main title of the plot. The ggplot2 versions have no `main` argument:
#' add a title with [ggplot2::labs()].
#' @param sub subtitle of the plot shown below the title. The default `NULL`
#' shows the distance measure and the seriation method (e.g., "Euclidean
#' distance · GW_single order"). Use `""` to show no subtitle.
NULL
