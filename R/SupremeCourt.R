#' Voting Patterns in the Second Rehnquist U.S. Supreme Court
#'
#' Contains a (a subset of the) decisions for the stable 8-yr
#' period 1995-2002 of the second Rehnquist Supreme Court.
#' Decisions are aggregated to
#' the joint probability for disagreement between judges.
#'
#' @name SupremeCourt
#' @aliases SupremeCourt SupremeCourt_dist
#' @docType data
#' @family data
#' @format
#' `SupremeCourt` is  square, symmetric 9-by-9 matrix with the joint probability for disagreement.
#'   
#' `SupremeCourt_dist` is the same data as a `dist` object.  
#' @references
#' Sirovich, L. (2003). A pattern analysis of the second Rehnquist
#' U.S. Supreme Court. _Proceedings of the National Academy of Sciences of the United
#' States of America,_ **100**, 7432-7437. \doi{10.1073/pnas.1132164100}
#' @author Michael Hahsler
#' @examples
#' data("SupremeCourt")
#'
#' # a matrix with joint probability of disagreement
#' SupremeCourt_dist
#'
#' # show judges in original alphabetical order
#' dissplot(SupremeCourt_dist, order = "Identity")
#'
#' # reorder judges using seriation based on similar decisions
#' o <- seriate(SupremeCourt_dist)
#' o
#'
#' dissplot(SupremeCourt_dist, order = o)
#'
#' # Use optimal leaf ordering (hierarchical clustering with reordering)
#' # which uses a dendrogram
#' o <- seriate(SupremeCourt_dist, method = "OLO_single")
#' o
#'
#' plot(get_hclust(o))
#'
#' # Use multi-dimensional scaling 
#' o <- seriate(SupremeCourt_dist, method = "sammon")
#' o
#' 
#' dissplot(SupremeCourt_dist, order = o)
#' 
#' # scaling also provides a configuration
#' plot_config(o)
#' @keywords datasets
NULL
