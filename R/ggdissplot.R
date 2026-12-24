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

#' @rdname dissplot
#' @export
ggdissplot <- function(x,
                       cluster = NULL,
                       order = list(inter_cluster = "QAP_LS", intra_cluster = "GW_single"),
                       control = NULL,
                       sample = 1000,
                       dist_measure = "euclidean",
                       outliers = c("sample", "keep", "remove"),
                       remove_small_clusters = NULL,
                       options = NULL,
                       ...) {
  check_installed("ggplot2")

  outliers <- match.arg(outliers)
  d <- .deprecated_labels(cluster, list(...), "ggdissplot")
  cluster <- d$cluster
  d <- .deprecated_method(order, missing(order), d$dots, "ggdissplot")
  order <- d$order
  dots <- d$dots

  # the former arguments are options (they are still accepted in ...)
  gg_options <- c("lower_tri", "upper_tri", "diag", "cluster_labels",
                  "cluster_lines", "reverse_columns")
  .deprecated_dissplot_args(names(dots), "ggdissplot", gg_options)
  in_dots <- names(dots) %in% gg_options
  options <- c(options, dots[in_dots])
  dots <- dots[!in_dots]
  options <- .get_parameters(options, list(
    lower_tri = TRUE,
    upper_tri = "average",
    diag = TRUE,
    cluster_labels = TRUE,
    cluster_lines = TRUE,
    reverse_columns = FALSE))
  lower_tri <- options$lower_tri
  upper_tri <- options$upper_tri
  diag <- options$diag
  cluster_labels <- options$cluster_labels
  cluster_lines <- options$cluster_lines
  reverse_columns <- options$reverse_columns

  # make x a (sampled) dist object
  p <- .dissplot_order_arg(order, x, sample)
  s <- .dissplot_input(x, cluster, p$sample, dist_measure,
                       outliers, remove_small_clusters)
  x <- s$x
  labels <- s$labels

  x <- .arrange_dissimilarity_matrix(x,
                                     labels = labels,
                                     method = p$method,
                                     control = control,
                                     given_order = .dissplot_given_order(p, x))

  m  <- .average_tri(x,
                     lower_tri = lower_tri,
                     upper_tri = upper_tri,
                     diag = diag)

  k       <- x$k
  dim     <- attr(x$x_reordered, "Size")
  labels  <- x$labels
  labels_unique <- unique(labels)

  # So we can add cluster labels later
  if (cluster_labels)
    colnames(m) <- seq(ncol(m))

  g <-
    do.call(ggpimage, c(list(m, reverse_columns = reverse_columns, asp = 1), dots))

  # add cluster lines and labels
  if (!is.null(labels)) {
    cluster_width		<- tabulate(labels)[labels_unique]
    cluster_cuts		<- cumsum(cluster_width)
    cluster_center	<- cluster_cuts - cluster_width / 2

    clusters <-
      data.frame(
        center = cluster_center,
        cut = cluster_cuts,
        width = cluster_width,
        label = labels_unique
      )

    if (cluster_labels) {
      # Place cluster labels along diagonal
      # if (!flip) {
      #   g <- g + ggplot2::geom_label(data = clusters,
      #     ggplot2::aes(
      #       x = center,
      #       y = nrow(m) - center,
      #       label = label
      #     ))
      # } else{
      #   g <- g + ggplot2::geom_label(data = clusters,
      #     ggplot2::aes(
      #       x = ncol(m) - center,
      #       y = nrow(m) - center,
      #       label = label
      #     ))
      # }

      # Place cluster labels on top as x-axis (needs the colnames set as a sequence)
      # this uses the row name not the position so no reordering is necessary
#      if (reverse_columns) {
#        breaks <- floor(clusters$center)
#        label_o <- order(breaks)
#        labels <- clusters$label[label_o]
#        breaks <- breaks[label_o]
#      } else {
        labels <- clusters$label
        breaks <- floor(clusters$center)
 #     }

      # suppress redefinition message
      suppressMessages(
        g <-
          g + ggplot2::scale_x_discrete(
            breaks = breaks,
            labels = as.character(labels),
            expand = c(0, 0),
            position = "top"
          ) +
          ggplot2::theme(axis.text.x = ggplot2::element_text(
            angle = 0,
            vjust = 0.5,
            hjust = .5
          )) +
          ggplot2::labs(x = "Cluster")
      )

      if (cluster_lines) {
        ## draw lines separating the clusters

        if (reverse_columns) {
          g <-
            g + ggplot2::geom_hline(data = clusters, ggplot2::aes(yintercept = nrow(m) - cut + .5)) +
            ggplot2::geom_vline(data = clusters, ggplot2::aes(xintercept = ncol(m) - cut + .5))
        } else{
          g <-
            g + ggplot2::geom_hline(data = clusters, ggplot2::aes(yintercept = nrow(m) - cut + .5)) +
            ggplot2::geom_vline(data = clusters, ggplot2::aes(xintercept = cut + .5))
        }
      }
    }
  }

  # reverse color
  suppressMessages(g <-
                     g + .gg_sequential_pal(dist = TRUE))

  g
}
