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

#' Extend the Order of a Sample to All Objects
#'
#' Scale seriation algorithms by extending a seriation order for a small
#' sample to the original data points. 
#' 
#' Seriation algorithms do not scale well with problem size
#' typically needing \eqn{O(n^2)} space for the distance matrix and
#' \eqn{O(n^3)} time. This practically limits the use to 100s to the low 1000s
#' of points.
#'  
#' For large data sets, we can seriate a sample of the objects (see
#' [sample_methods]). `extend_order()` extends the order of the sampled objects
#' to all objects. Each object is assigned to its closest sampled object (the
#' representative) and is placed in the order next to its representative. 
#' The result is a seriation of all objects that avoids needing a complete 
#' distance matrix in memory and reduced time.  
#'
#' ## Assignment to representative
#'
#' - For a `dist` input, the distances are taken from the matrix. 
#'   For a data `matrix`, they come from `dist_measure` (default "euclidean") 
#'   and are computed in chunks of `chunk_size` objects against the sample only.
#' - Each object goes to its closest sampled object. Ties go to the first one 
#'   in the order, and sampled objects represent themselves.
#'
#' ## Order in group
#' There are two implemented methods to order the
#' objects within a group when adding them to the overall order:
#'
#' * `"distance"` sorts the objects by their distance to the representative,
#'   starting with the representative. This is very fast and needs no seriation, but
#'   it ignores the direction of the objects relative to the representative.
#'   The objects of a group form a spike going away from the representative
#'   and the transition to the next group can be a long jump.
#'   
#' * `"seriate"` __(default)__ seriates the objects in each group (including the
#'   representative) individually using the method used for the representatives
#'   in `order` or the method specified as `seriation_method`.
#'   The order of a group is reversed
#'   if this makes the transition from the previous group shorter (the first
#'   group is oriented towards the representative of the second group). The
#'   seriation of a group is expensive for large groups, so the sample should be
#'   large enough to create small groups, and using a faster seriation method
#'   is recommended.
#'
#'   __End points for TSP:__ If the seriation method is `"TSP"`, the first and
#'   last object of each group are fixed as the centers of the
#'   previous and next group representatives.
#'   This usually creates shorter paths than seriating the groups
#'   individually.
#'
#' @family sampling
#'
#' @param x the data (a matrix or data.frame) or a [dist] object with the
#' distances between all `n` objects.
#' @param order the order of the sampled objects. It can be the result of a plot
#' function that used a sample (see [order_plot()], [profile_plot()] and
#' [plot_order]), then the sample is taken from the result and `sample` is
#' not needed. Otherwise, it is an existing order of the sampled objects (e.g.,
#' a [ser_permutation], a [ser_permutation_vector] or an integer vector with
#' the order of the sampled objects, see [find_order()]).
#' @param sample the rows of `x` that are the sampled objects (e.g., the result
#' of a sampling function in [sample_methods]) in the same order as the objects
#' in `order` before it is applied. So `sample[order]` are the sampled objects
#' in the order. Not needed if `order` contains the sample.
#' @param method how the objects assigned to the same representative are
#' ordered: `"seriate"` or `"distance"` (see Details).
#' @param seriation_method the seriation method used for the groups for
#' `method = "seriate"` (see
#' [list_seriation_methods()] for methods for `dist` objects). The default
#' `NULL` uses the seriation method of `order` if it is known and available for
#' `dist` objects. Otherwise, a warning is given and `"TSP"` is used.
#' @param control a list with control parameters for the seriation method used
#' for the groups. For `"TSP"`, it contains the parameters
#' of the TSP solver (see the `control` argument of the `"TSP"` method in
#' [seriate()]; e.g., `list(method = "two_opt")`).
#' @param dist_measure the distance measure for the data in `x`: the name of a
#' measure for [stats::dist()] or a function that takes the data and returns a
#' [dist] object (not used for a `dist` object in `x`). A [dist] object with the
#' distances between all objects of the data can also be supplied.
#' @param chunk_size the distances between the sampled objects and all other
#' objects are calculated for chunks of this many objects to limit the memory
#' needed.
#'
#' @returns a [ser_permutation] (like the result of [seriate()]) with the
#' order of all `n` objects. The seriation method (see `get_method()`) is the
#' method of the order of the sample followed by the extension method and the
#' seriation method used for the groups, e.g., `"GW (extended: distance)"`,
#' `"GW (extended: GW/seriate)"` or `"GW (extended: TSP/seriate)"`. If the
#' method of the order of the sample is not known, it is, e.g.,
#' `"extended: TSP/seriate"`. The permutation vector has the attribute
#' `representative` with the row of `x` of the representative of each object (in
#' the original order of the objects).
#'
#' @author Michael Hahsler
#' @examples
#' set.seed(1234)
#' 
#' # Three clusters of different density
#' x <- create_mixture_data(2000, k = 3, 
#'         size = c(10, 5, 1), sd = 3, outliers = 10)
#' plot(x, col = attr(x, "id") + 1)
#' 
#' # A manually sampled and seriated order can be extended. We specify here the
#' # extension seriation method as TSP. Profile plots scale to a large number of 
#' # objects.
#' s <- sample_mmrs(x, 100)
#' o_s <- seriate(dist(x[s, ]), "OLO_single")
#' profile_plot(x, order = o_s, sample = s)
#' abline(h = 10, col = "red")
#' 
#' # extend and add the extended profile to the plot
#' o_all_sample <- extend_order(x, o_s, sample = s, 
#'                              seriation_method = "GW_single")
#' o_all_sample
#' points(profile_values(x, o_all_sample), col = "gray", type = "h")
#' 
#' # The next examples use the build in sampling and seriation in the 
#' # plot methods.
#' o <- profile_plot(x, order = "GW_single", 
#'                   sample = \(x) sample_mmrs(x, 100))
#' o
#' 
#' # extend the order to all objects
#' o_all_seriate <- extend_order(x, o)
#' o_all_seriate
#' profile_plot(x, order = o_all_seriate)
#'
#' # just assign the objects assigned to each sampled object 
#' # (faster, but distances within groups is larger)
#' o_all_distance <- extend_order(x, o, method = "distance")
#' o_all_distance
#' profile_plot(x, order = o_all_distance)
#'
#' # use TSP for the groups (fixes the end points of each group)
#' o_all_tsp <- extend_order(x, o, seriation_method = "TSP")
#' o_all_tsp
#' profile_plot(x, order = o_all_tsp)
#'
#'
#' # compare the length of the path through all objects (smaller is better)
#' # this is the sum of the profile plot values
#' 
#' c(seriate = sum(profile_values(x, o_all_seriate), na.rm = TRUE),
#'   distance = sum(profile_values(x, o_all_distance), na.rm = TRUE), 
#'   seriate_TSP = sum(profile_values(x, o_all_tsp), na.rm = TRUE),
#'   random = sum(profile_values(x, "Random"), na.rm = TRUE)
#'   )
#'   
#' @export
extend_order <- function(x,
  order,
  sample = NULL,
  method = c("seriate", "distance"),
  seriation_method = NULL,
  control = NULL,
  dist_measure = "euclidean",
  chunk_size = 1000L) {
  method <- match.arg(method)

  is_dist <- inherits(x, "dist")
  if (!is_dist && !(is.data.frame(x) || is.matrix(x)))
    stop("Argument 'x' needs to be a dist object, a data.frame or a matrix.")
  n <- if (is_dist) attr(x, "Size") else nrow(x)

  # distances for all objects given as a dist object in dist_measure
  if (!is_dist && .check_given_dist(x, dist_measure)) {
    x <- dist_measure
    is_dist <- TRUE
  }
  if (!is_dist && !is.function(dist_measure) && !is.character(dist_measure))
    stop("'dist_measure' needs to be the name of a distance measure, a function or a dist object.")
  if (!is.numeric(chunk_size) || length(chunk_size) != 1L || chunk_size < 1)
    stop("'chunk_size' needs to be a positive number.")
  chunk_size <- as.integer(chunk_size)

  # the sample and the order of the sample
  if (.order_needs_seriation(order))
    stop("'order' needs to be an existing order of the sampled objects.")
  if (is.null(sample)) {
    sample <- .order_sample(order, n)
    if (is.null(sample))
      stop("'sample' is needed, or 'order' needs to be the result of a plot ",
        "function that used a sample of the objects.")
  }
  sample <- as.integer(sample)
  order <- find_order(x, order)
  # the method of the order of the sample (NULL if unknown)
  order_method <- .order_method(order)
  ord <- as.integer(get_order(order))

  if (length(ord) != length(sample))
    stop("The order has ", length(ord), " objects but the sample has ",
      length(sample), " objects.")
  if (anyNA(sample) || any(sample < 1L) || any(sample > n) || anyDuplicated(sample))
    stop("'sample' needs to contain unique rows of 'x'.")
  if (!setequal(ord, seq_along(sample)))
    stop("'order' needs to be a permutation of the sampled objects.")
  if (length(sample) >= n)
    stop("The sample contains all objects. There is nothing to extend.")
  if (length(sample) < 1L)
    stop("The sample needs to contain at least one object.")

  # seriation method for the groups
  group_method <- NULL
  if (method != "distance") {
    group_method <- .extend_group_method(seriation_method, order_method)
  }

  s <- sample[ord]  # sampled objects (rows of x) in the order
  k <- length(s)

  # closest sampled object (position in the order) and its distance
  m <- if (is_dist) as.matrix(x) else NULL
  closest <- integer(n)
  dmin <- numeric(n)
  if (is_dist) {
    cross <- m[, s, drop = FALSE]
    closest <- max.col(-cross, ties.method = "first")
    dmin <- cross[cbind(seq_len(n), closest)]
  } else {
    xs <- x[s, , drop = FALSE]
    for (from in seq.int(1L, n, by = chunk_size)) {
      idx <- from:min(n, from + chunk_size - 1L)
      d <- as.matrix(.dist_data(rbind(xs, x[idx, , drop = FALSE]), dist_measure))
      cross <- d[k + seq_along(idx), seq_len(k), drop = FALSE]
      closest[idx] <- max.col(-cross, ties.method = "first")
      dmin[idx] <- cross[cbind(seq_along(idx), closest[idx])]
    }
  }
  # sampled objects are their own representative
  closest[s] <- seq_len(k)
  dmin[s] <- 0
  is_rep <- logical(n)
  is_rep[s] <- TRUE

  if (method == "distance") {
    o <- order(closest, !is_rep, dmin)
  } else if (group_method == "TSP" && k > 1L) {
    o <- .extend_seriate_tsp(x, m, is_dist, s, closest, dist_measure, control)
  } else {
    o <- .extend_seriate(x, m, is_dist, s, closest, dist_measure,
      group_method, control)
  }

  labels <- if (is_dist) attr(x, "Labels") else rownames(x)
  names(o) <- if (!is.null(labels)) labels[o] else NULL
  label <- paste0("extended: ", if (!is.null(group_method))
    paste0(group_method, "/"), method)
  o <- ser_permutation_vector(o, method = if (is.null(order_method) ||
      is.na(order_method) || !nzchar(order_method)) label else
      paste0(order_method, " (", label, ")"))
  attr(o, "representative") <- s[closest]
  ser_permutation(o)
}

## the seriation method for the groups: the one specified or the method of the
## order of the sample if it can be used for dist objects.
.extend_group_method <- function(seriation_method, order_method) {
  if (!is.null(seriation_method)) {
    if (!is.character(seriation_method) || length(seriation_method) != 1L)
      stop("'seriation_method' needs to be the name of a seriation method.")
    return(seriation_method)
  }

  known <- !(is.null(order_method) || is.na(order_method) || !nzchar(order_method))
  if (known && order_method %in% list_seriation_methods("dist"))
    return(order_method)

  warning(if (known) paste0("The seriation method '", order_method, "' of ",
    "'order' ") else "The seriation method of 'order' is not known and ",
    "cannot be used for the groups. Using the default 'TSP' instead.",
    call. = FALSE)
  "TSP"
}

## order the objects assigned to the same representative individually. The
## groups are in the order of the sample s. m is the matrix with all distances
## if x is a dist object.
.extend_seriate <- function(x, m, is_dist, s, closest, dist_measure,
  seriation_method, control) {
  k <- length(s)
  groups <- split(seq_along(closest), factor(closest, levels = seq_len(k)))

  # distance between two objects (rows of x)
  dd <- function(a, b) {
    if (is_dist) return(m[a, b])
    as.matrix(.dist_data(x[c(a, b), , drop = FALSE], dist_measure))[1L, 2L]
  }

  res <- vector("list", k)
  prev_last <- NULL
  for (i in seq_len(k)) {
    g <- groups[[i]]
    if (length(g) > 2L) {
      dg <- if (is_dist) .rearrange_dist(x, g) else
        .dist_data(x[g, , drop = FALSE], dist_measure)
      g <- g[as.integer(get_order(seriate(dg, method = seriation_method,
        control = control)))]
    } else if (length(g) == 2L)
      g <- c(s[i], setdiff(g, s[i]))

    # orientation: the transition from the previous group (or to the next
    # representative for the first group) should be short
    if (length(g) > 1L) {
      first <- g[1L]
      last <- g[length(g)]
      flip <- if (!is.null(prev_last))
        dd(last, prev_last) < dd(first, prev_last)
      else if (k > 1L)
        dd(first, s[2L]) < dd(last, s[2L])
      else FALSE
      if (flip) g <- rev(g)
    }
    res[[i]] <- g
    prev_last <- g[length(g)]
  }
  unlist(res, use.names = FALSE)
}

## Order the objects of each group between the previous and the next
## representative with TSP.
##
## The centers between the previous representative and the representative of
## the group and between the representative and the next one are added to the
## group as objects. They are fixed as the start and the end of the order using
## the control arguments start and end of the TSP method. The distance of an
## object to the center of two objects p and q is calculated from d(o, p),
## d(o, q) and d(p, q) (Apollonius' theorem, exact for Euclidean distances).
.extend_seriate_tsp <- function(x, m, is_dist, s, closest, dist_measure,
  control) {
  k <- length(s)
  groups <- split(seq_along(closest), factor(closest, levels = seq_len(k)))
  control <- as.list(control)

  center_dist <- function(dp, dq, dpq)
    sqrt(pmax(0, (dp^2 + dq^2) / 2 - dpq^2 / 4))

  seriate_order <- function(DD, ctl)
    as.integer(get_order(seriate(as.dist(DD), method = "TSP",
      control = ctl)))

  failed <- 0L
  tested <- 0L
  res <- vector("list", k)
  for (i in seq_len(k)) {
    g <- groups[[i]]
    ng <- length(g)
    prev <- if (i > 1L) s[i - 1L] else NULL
    nxt <- if (i < k) s[i + 1L] else NULL
    nr <- length(prev) + length(nxt)  # number of adjacent representatives

    if (ng + nr < 3L) {  # too small to seriate
      res[[i]] <- g
      next
    }

    idx <- c(g, prev, nxt)
    D <- if (is_dist) m[idx, idx, drop = FALSE] else
      as.matrix(.dist_data(x[idx, , drop = FALSE], dist_measure))
    og <- seq_len(ng)

    ip <- if (!is.null(prev)) ng + 1L
    iq <- if (!is.null(nxt)) ng + nr
    pos_c <- match(s[i], g)

    ## the centers are the start and the end of the order
    dstart <- if (!is.null(ip)) center_dist(D[og, ip], D[og, pos_c], D[ip, pos_c])
    dend <- if (!is.null(iq)) center_dist(D[og, iq], D[og, pos_c], D[iq, pos_c])
    Dg <- D[og, og, drop = FALSE]

    if (ng == 2L) {  # the two possible orders
      cost_pair <- function(a, b)
        (if (!is.null(dstart)) dstart[a] else 0) + Dg[a, b] +
          (if (!is.null(dend)) dend[b] else 0)
      res[[i]] <- g[if (cost_pair(2L, 1L) < cost_pair(1L, 2L)) 2:1 else 1:2]
      next
    }

    DD <- matrix(0, ng + nr, ng + nr)
    DD[og, og] <- Dg
    if (!is.null(dstart)) DD[og, ng + 1L] <- DD[ng + 1L, og] <- dstart
    if (!is.null(dend)) DD[og, ng + nr] <- DD[ng + nr, og] <- dend
    # the distance between the two centers is half of the distance between
    # the two neighboring representatives (exact for Euclidean distances)
    if (nr == 2L) DD[ng + 1L, ng + 2L] <- DD[ng + 2L, ng + 1L] <- D[ip, iq] / 2

    ctl <- control
    if (!is.null(ip)) ctl$start <- ng + 1L
    if (!is.null(iq)) ctl$end <- ng + nr
    o <- seriate_order(DD, ctl)

    n <- length(o)
    ok <- (is.null(ip) || o[1L] == ng + 1L) && (is.null(iq) || o[n] == ng + nr)
    tested <- tested + 1L
    o <- o[o <= ng]
    if (!ok) {
      failed <- failed + 1L
      cost_path <- function(p) (if (!is.null(dstart)) dstart[p[1L]] else 0) +
        (if (!is.null(dend)) dend[p[length(p)]] else 0)
      if (cost_path(rev(o)) < cost_path(o)) o <- rev(o)
    }
    res[[i]] <- g[o]
    next
  }

  if (failed > 0L)
    warning("The end points of the order were not the fixed end points for ",
      failed, " of ", tested, " groups. These groups were oriented by their ",
      "distance to the representatives.", call. = FALSE)
  unlist(res, use.names = FALSE)
}
