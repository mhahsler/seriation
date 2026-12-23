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

#' Results of Plots that Order Objects
#'
#' The plot functions [order_plot()], [profile_plot()], [VAT()] and [iVAT()]
#' invisibly return a list of class
#' `plot_order`. It contains the `order` of the objects that were plotted (a
#' [ser_permutation] like the result of [seriate()] which includes the
#' dendrogram if the order was created by a hierarchical method), the
#' `sample` (the rows of the data that were used, since large data sets are
#' sampled, see [sample_methods]), the `weight` of the sampled objects (if the
#' weights differ) and further elements that depend on the plot (e.g., the
#' distances or the profile).
#'
#' The list can be used as the argument `order` of other plot functions and of
#' [permute()] (see [find_order()]). `print()` shows a summary: the plot, the
#' number of ordered objects, the seriation method, the distance measure, and,
#' if a sample was used, the sample size, the sampling method and the weights.
#' The additional information is stored in the attributes `plot` (the name of the
#' plot function), `n` (the number of objects in the data before sampling),
#' `sample_method` and `dist_measure`.
#'
#' @name plot_order
#' @family plots
#' @aliases print.plot_order
#'
#' @param x an object of class `plot_order`.
#' @param ... further arguments are ignored.
#' @returns `print()` invisibly returns `x`.
#' @author Michael Hahsler
#' @examples
#' set.seed(1234)
#' x <- create_mixture_data(2000, k = 3, size = c(10, 10, 1), outliers = 10)
#'
#' # no sampling
#' o <- order_plot(x[1:100, ], sample = NULL)
#' o
#'
#' # a sample
#' o <- order_plot(x, sample = 50)
#' o
#'
#' # use the result (the sample and the weights) as the order
#' order_plot(x, order = o)
NULL

#' @rdname plot_order
#' @export
print.plot_order <- function(x, ...) {
  plot <- attr(x, "plot")
  n <- attr(x, "n")
  n_used <- length(get_order(x[["order"]]))
  method <- tryCatch(.order_method(x[["order"]]), error = function(e) NULL)

  cat(if (!is.null(plot)) paste0(plot, "(): "), "Order of the objects used for plotting\n", sep = "")
  cat("  objects in the order: ", n_used, "\n", sep = "")
  if (!is.null(method) && !is.na(method) && nzchar(method))
    cat("  seriation method:     ", method, "\n", sep = "")
  dm <- attr(x, "dist_measure")
  if (!is.null(dm))
    cat("  distance measure:     ", dm, "\n", sep = "")

  if (!is.null(n) && n > n_used) {
    cat("  sample:               ", n_used, " of ", n, " objects (",
      .sample_method_label(attr(x, "sample_method")), " sample)\n", sep = "")
    w <- x[["weight"]]
    if (!is.null(w))
      cat("  weights:              ", format(min(w), digits = 3), " to ",
        format(max(w), digits = 3), " (represented objects per sampled object, total ",
        format(sum(w), digits = 4), ")\n", sep = "")
    else
      cat("  weights:              none\n")
  } else
    cat("  sample:               none (all objects are used)\n")

  cat("  elements:             ", paste(names(x), collapse = ", "), "\n", sep = "")
  invisible(x)
}

## Add the class and the information that is shown by print.plot_order() to
## the list res returned by a plot. s is a list with the elements n and
## sample_method (the result of the sampling functions).
.plot_order <- function(res, plot, s = NULL, dist_measure = NULL) {
  attr(res, "plot") <- plot
  attr(res, "n") <- s$n
  attr(res, "sample_method") <- s$sample_method
  attr(res, "dist_measure") <- dist_measure
  class(res) <- "plot_order"
  res
}
