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

## Unknown arguments in ... (and in lists of options and control parameters)
## are ignored with a warning that names the function called by the user and
## the unknown arguments.

## The name of the function that was called by the user: the outermost call
## to an exported function of this package (e.g., "dissplot" if dissplot()
## calls other functions that find unknown arguments).
.user_fun <- function() {
  exports <- getNamespaceExports(topenv())
  for (cl in sys.calls()) {
    f <- cl[[1L]]
    # seriation::dissplot
    if (is.call(f) && length(f) == 3L && is.symbol(f[[3L]]))
      f <- f[[3L]]
    if (is.symbol(f) && as.character(f) %in% exports)
      return(as.character(f))
  }
  # the function that called the function that needs the name
  f <- sys.call(-2L)[[1L]]
  if (is.symbol(f)) as.character(f) else "the function"
}

## warning that names the function and the unknown arguments
.warn_unknown <- function(unknown, fun = .user_fun()) {
  unknown <- unknown[nzchar(unknown)]
  if (!length(unknown))
    return(invisible(NULL))
  warning(fun, "(): unknown argument", if (length(unknown) > 1L) "s", " ",
    paste0("'", unknown, "'", collapse = ", "), " ",
    if (length(unknown) > 1L) "are" else "is", " ignored.", call. = FALSE)
  invisible(NULL)
}

## Remove the unknown arguments from the list dots (with a warning). known are
## the names of the accepted arguments. NULL means that the arguments cannot be
## checked (nothing is removed).
.check_dots <- function(dots, known, fun = .user_fun()) {
  if (is.null(known) || !length(dots))
    return(dots)
  nms <- names(dots)
  if (is.null(nms))
    nms <- rep("", length(dots))
  # unnamed arguments cannot be matched
  unknown <- nms != "" & !(nms %in% known)
  .warn_unknown(nms[unknown], fun)
  dots[!unknown]
}

## names of the arguments that graphics::plot() accepts (graphical parameters
## and the arguments of plot.default())
.known_plot_args <- function(extra = NULL) {
  unique(c(names(graphics::par()), names(formals(graphics::plot.default)), extra))
}

## names of the arguments (including the aesthetics) that the ggplot2 geoms
## (e.g., ggplot2::GeomPoint) accept or NULL if they cannot be found.
.known_geom_args <- function(...) {
  tryCatch(
    unique(c("mapping", "data", "stat", "position", "na.rm", "show.legend",
      "inherit.aes", "color", "colour",
      unlist(lapply(list(...), function(g) c(g$aesthetics(), g$parameters(TRUE)))))),
    error = function(e) NULL)
}
