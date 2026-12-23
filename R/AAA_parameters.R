#######################################################################
# Code to check parameter/control objects
# Copyright (C) 2011-2026 Michael Hahsler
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


## helper to parse parameter lists with defaults
.nodots <- function(...) {
  l <- list(...)
  if (length(l) > 0L)
    warning("Unknown arguments: ",
      paste(names(l), "=", l, collapse = ", "))
}

.get_parameters <- function(parameter, defaults) {
  defaults <- as.list(defaults)
  parameter <- as.list(parameter)

  ## add verbose
  if (is.null(defaults$verbose))
    defaults$verbose <- FALSE

  o <- integer()
  if (length(parameter) != 0) {
    o <- pmatch(names(parameter), names(defaults))

    ## unknown parameter
    if (any(is.na(o))) {
      warning(sprintf(
        "%s: Unknown control parameter(s) %s are ignored. Rerun with verbose = TRUE.",
        deparse(sys.calls()[[sys.nframe()-3]]),
        paste(sQuote(names(parameter)[is.na(o)]),
              collapse = ", ")
      ),
        call. = FALSE)

    }

    ### defaults are now the actual parameters
    defaults[o[!is.na(o)]] <- parameter[!is.na(o)]
  }

  if (defaults$verbose) {
    cat("control:\n")
    .print_control(defaults, "used values")
  }

  defaults
}

## Check the start and end objects (index or label) for seriation methods with
## fixed end points. Returns a list with the indices (NULL if not used).
.start_end_index <- function(x, start = NULL, end = NULL) {
  n <- attr(x, "Size")
  idx <- function(v, name) {
    if (is.null(v))
      return(NULL)
    if (length(v) != 1L || is.na(v))
      stop("'", name, "' needs to be a single object (index or label).")
    if (is.character(v)) {
      i <- match(v, attr(x, "Labels"))
      if (is.na(i))
        stop("'", name, "' is not a label of an object.")
      return(i)
    }
    i <- as.integer(v)
    if (i < 1L || i > n)
      stop("'", name, "' needs to be an object between 1 and ", n, ".")
    i
  }
  start <- idx(start, "start")
  end <- idx(end, "end")
  if (!is.null(start) && !is.null(end) && start == end)
    stop("'start' and 'end' need to be different objects.")
  list(start = start, end = end)
}
