#' @keywords internal
#'
#' @section Key functions:
#' - Seriation: [seriate()], [criterion()], [get_order()], [permute()]
#' - Visualization: [pimage()], [bertinplot()], [hmap_dist()], [hmap_dendrogram()], [dissplot()], [VAT()], [order_plot()], [profile_plot()].
#' - Large data sets: the plots use a sample of the objects (argument `sample`).
#'   The sampling methods are in [sample_methods] ([sample_random()],
#'   [sample_mmrs()], [sample_kmeans()], [sample_d2()], [sample_leader()]).
#'
#' @section Available seriation methods and criteria:
#' * [A list with the implemented seriation methods for dissimilarity data](https://michael.hahsler.net/seriation/articles/seriation_methods_dist.html)
#' * [A list with the implemented seriation methods for data matrices, tables and data frames](https://michael.hahsler.net/seriation/articles/seriation_methods_array.html)
#' * [A visual comparison between seriation methods for dissimilarity data](https://michael.hahsler.net/seriation/articles/comparison_dist.html)
#' * [A visual comparison between seriation methods for data matrices](https://michael.hahsler.net/seriation/articles/comparison_array.html)
#' * [A list with the implemented seriation criteria for dissimilarity data](https://michael.hahsler.net/seriation/articles/seriation_criteria_dist.html)
#' * [A list with the implemented seriation criteria for data matrices, tables and data frames](https://michael.hahsler.net/seriation/articles/seriation_criteria_array.html)
#'
#' @section Quickstart guides:
#' * [How to reorder heatmaps](https://michael.hahsler.net/seriation/articles/heatmaps.html)
#' * [How to reorder correlation matrices](https://michael.hahsler.net/seriation/articles/correlation_matrix.html)
#'
#' @references Michael Hahsler, Kurt Hornik, and Christian Buchta. 
#' Getting things in order: An introduction to the R package seriation. 
#' Journal of Statistical Software, 25(3):1--34, March 2008. 
#' \doi{10.18637/jss.v025.i03}
#'
#' @importFrom graphics plot text title
#' @importFrom ca ca
#' @importFrom utils head tail
#' @importFrom stats reorder as.dist hclust runif rnorm dist order.dendrogram prcomp
#' @useDynLib seriation, .registration = TRUE, .fixes = "C_"
"_PACKAGE"

# variables used in ggplot2::aes()
utils::globalVariables(c("y", "xend", "yend", "position", "profile", "center", "label", "cut"))


