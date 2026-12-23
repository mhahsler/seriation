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

#' Seriate Dissimilarity Matrices, Matrices or Arrays
#'
#' Tries to find a linear order for objects using data in the form of a
#' dissimilarity matrix (two-way one-mode data), a data matrix (two-way
#' two-mode data), or a data array (k-way k-mode data). The order can then be
#' used to reorder the dissimilarity matrix/data matrix using
#' [permute()].
#'
#' Finding an optimal order is NP-hard for most seriation criteria. For
#' example, fitting a Robinson structure (the ideal structure for seriation) to
#' a dissimilarity matrix is NP-hard (Chepoi, Fichet and
#' Seston, 2009), and many criteria can be formulated as a traveling salesperson
#' problem (TSP) or a quadratic assignment problem (QAP), which are both NP-hard
#' (Garey and Johnson, 1979; Sahni and Gonzalez, 1976). Therefore, most methods
#' are heuristics that find a good, but not necessarily optimal, order.
#' Hahsler (2017) gives an overview and an experimental comparison of the methods.
#'
#' Seriation methods are managed via a registry. See
#' [list_seriation_methods()] for help. In the following, we focus on
#' discussing the
#' methods provided by the package \pkg{seriation}. Some methods that use
#' optional packages need to be registered first using a `register_*()` function.
#'
#' The available control options, default settings, and
#' a description for each algorithm
#' can be retrieved using `get_seriation_method(name = "<seriation method>")`.
#' Some control parameters are also described in more detail below.
#'
#' Some methods are very slow, and progress can be printed using the control
#' parameter `verbose = TRUE`.
#'
#' Surveys of seriation and matrix reordering methods are given by
#' Liiv (2010) and by Behrisch et al. (2016) with a focus on visualization.
#'
#' Many seriation methods (heuristically) optimize (minimize or maximize) an
#' objective function often called seriation criterion.
#' The value of the seriation criterion for a given order can be
#' calculated using [criterion()]. In this manual page, we
#' list the criterion that is optimized by each method after its description.
#' If no criterion is mentioned, then the method does not directly optimize a criterion.
#' A definition of the different seriation criteria can be found on the [criterion()] manual page.
#'
#' A seriation order can be visualized with [pimage()], [dissplot()], 
#' [profile_plot()], and [order_plot()].
#'
#' The available methods are described in the sections below.
#' Methods for distance matrices are listed first, followed by methods for
#' general matrices. For general **arrays** no built-in methods are
#' currently available. The descriptions are created from the entries in the
#' method registry (see [registry_for_seriation_methods]).
#'
#' @eval .doc_seriation_methods("dist")
#'
#' @eval .doc_seriation_methods("matrix")
#'
#' @family seriation
#'
#' @param x the data.
#' @param method a character string with the name of the seriation method
#' (default: varies by data type).
#' For matrices and data frames, the name of a seriation method for distance
#' matrices (e.g., `"OLO"`) can also be given. A character vector with two
#' methods (e.g., `c("OLO", "GW")`) uses the first method for the rows and the
#' second method for the columns. This is the preferred way to seriate rows and
#' columns with methods for distance matrices. Internally, it uses the
#' `"Heatmap"` method. Use `method = "Heatmap"` directly only for more control,
#' e.g., different control options for rows and columns, the distance
#' calculation, scaling or the special method `"HC_Mean"` (see
#' `get_seriation_method("matrix", "Heatmap")`).
#' Unrecognized `control` options are passed on to the
#' distance seriation methods.
#' @param control a list of control options passed on to the seriation
#' algorithm.
#' @param margin an integer vector giving the margin indices (dimensions) to be
#' seriated. For example, for a matrix, `1` indicates rows, `2`
#' indicates columns, `c(1 ,2)` means rows and columns.
#' Unseriated margins return the identity seriation order for that margin.
#' @param rep number of random restarts for randomized methods.
#'  Uses [seriate_rep()].
#' @param ... further arguments are added to the `control` list.
#'
#' @return Returns an object of class [ser_permutation].
#'
#' @author Michael Hahsler
#'
#' @references Arabie, P. and L.J. Hubert (1990): The bond energy algorithm
#' revisited, _IEEE Transactions on Systems, Man, and Cybernetics,_
#' **20**(1), 268--274.
#' \doi{10.1109/21.47829}
#'
#' Bar-Joseph, Z., E. D. Demaine, D. K. Gifford, and T. Jaakkola. (2001): Fast
#' Optimal Leaf Ordering for Hierarchical Clustering. _Bioinformatics,_
#' **17**(1), 22--29.
#' \doi{10.1093/bioinformatics/17.suppl_1.S22}
#'
#' Barnard, S. T., A. Pothen, and H. D. Simon (1993): A Spectral Algorithm for
#' Envelope Reduction of Sparse Matrices. _In Proceedings of the 1993
#' ACM/IEEE Conference on Supercomputing,_ 493--502. Supercomputing '93. New
#' York, NY, USA: ACM.
#' \doi{10.1145/169627.169790}
#'
#' Ankerst, M., Breunig, M.M., Kriegel, H.-P., and Sander, J. (1999): OPTICS:
#' Ordering Points To Identify the Clustering Structure. _Proceedings of the
#' 1999 ACM SIGMOD International Conference on Management of Data,_ 49--60.
#' \doi{10.1145/304181.304187}
#'
#' Bezdek, J.C. and Hathaway, R.J. (2002): VAT: a tool for visual assessment of
#' (cluster) tendency. _Proceedings of the 2002 International Joint
#' Conference on Neural Networks (IJCNN '02),_ Volume: 3, 2225--2230.
#' \doi{10.1109/IJCNN.2002.1007487}
#'
#' Behrisch, M., B. Bach, N. Henry Riche, T. Schreck and J.-D. Fekete (2016):
#' Matrix Reordering Methods for Table and Network Visualization.
#' _Computer Graphics Forum,_ **35**(3), 693--716.
#' \doi{10.1111/cgf.12935}
#'
#' Brower, J.C. and Kile, K.M. (1988): Seriation of an original data matrix
#' as applied to paleoecology. _Lethaia,_ **21**, 79--93.
#' \doi{10.1111/j.1502-3931.1988.tb01756.x}
#'
#' Brusco, M., Koehn, H.F., and Stahl, S. (2008): Heuristic Implementation of
#' Dynamic Programming for Matrix Permutation Problems in Combinatorial Data
#' Analysis. _Psychometrika,_ **73**(3), 503--522.
#' \doi{10.1007/s11336-007-9049-5}
#'
#' Brusco, M., and Stahl, S. (2005): _Branch-and-Bound Applications in
#' Combinatorial Data Analysis._ New York: Springer.
#' \doi{10.1007/0-387-28810-4}
#'
#' Chen, C. H. (2002): Generalized Association Plots: Information Visualization
#' via Iteratively Generated Correlation Matrices. _Statistica Sinica,_
#' **12**(1), 7--29.
#'
#' Chepoi, V., Fichet, B., and Seston, M. (2009): Seriation in the Presence of
#' Errors: NP-Hardness of \eqn{\ell_\infty}-Fitting Robinson Structures to
#' Dissimilarity Matrices. _Journal of Classification,_ **26**(3), 279--296.
#' \doi{10.1007/s00357-009-9041-0}
#'
#' Ding, C. and Xiaofeng He (2004): Linearized cluster assignment via spectral
#' ordering. _Proceedings of the Twenty-first International Conference on
#' Machine learning (ICML '04)_.
#' \doi{10.1145/1015330.1015407}
#'
#' Climer, S. and Xiongnu Zhang (2006): Rearrangement Clustering: Pitfalls,
#' Remedies, and Applications, _Journal of Machine Learning Research,_
#' **7**(Jun), 919--943.
#'
#' D. Earle, C. B. Hurley (2015): Advances in dendrogram seriation
#' for application to visualization.
#' _Journal of Computational and Graphical Statistics,_ **24**(1), 1--25.
#'
#' Friendly, M. (2002): Corrgrams: Exploratory Displays for Correlation
#' Matrices. _The American Statistician,_ **56**(4), 316--324.
#' \doi{10.1198/000313002533}
#'
#' Friendly, M. (2023). _vcdExtra: 'vcd' Extensions and Additions_. R
#' package version 0.8-5, <https://CRAN.R-project.org/package=vcdExtra>.
#'
#' Garey, M. R. and Johnson, D. S. (1979): _Computers and Intractability: A Guide
#' to the Theory of NP-Completeness._ New York: W. H. Freeman.
#'
#' Gruvaeus, G. and Wainer, H. (1972): Two Additions to Hierarchical Cluster
#' Analysis, _British Journal of Mathematical and Statistical Psychology,_
#' **25**, 200--206.
#' \doi{10.1111/j.2044-8317.1972.tb00491.x}
#'
#' Hahsler, M. (2017): An experimental comparison of seriation methods for
#' one-mode two-way data. _European Journal of Operational Research,_
#' **257**, 133--143.
#' \doi{10.1016/j.ejor.2016.08.066}
#'
#' Hahsler M, Buchta C, Hornik K (2023). _seriation: Infrastructure for Ordering
#' Objects Using Seriation_. R package version 1.5.0/
#' \doi{10.32614/CRAN.package.seriation}
#'
#' Hubert, Lawrence, and James Schultz (1976): Quadratic Assignment as a
#' General Data Analysis Strategy. _British Journal of Mathematical and
#' Statistical Psychology,_ **29**(2). Blackwell Publishing Ltd. 190--241.
#' \doi{10.1111/j.2044-8317.1976.tb00714.x}
#'
#' Hurley, Catherine B. (2004): Clustering Visualizations of Multidimensional
#' Data. _Journal of Computational and Graphical Statistics,_
#' **13**(4), 788--806.
#' \doi{10.1198/106186004X12425}
#'
#' Liiv, I. (2010): Seriation and Matrix Reordering Methods: An Historical
#' Overview. _Statistical Analysis and Data Mining,_ **3**(2), 70--91.
#' \doi{10.1002/sam.10071}
#'
#' Kruskal, J.B. (1964). Nonmetric multidimensional scaling: a numerical method.
#' _Psychometrika,_ **29**, 115--129.
#'
#' Lenstra, J.K (1974): Clustering a Data Array and the Traveling-Salesman
#' Problem, _Operations Research,_ **22**(2) 413--414.
#' \doi{10.1287/opre.22.2.413}
#'
#' Mair P., De Leeuw J. (2015). Unidimensional scaling. In _Wiley
#' StatsRef: Statistics Reference Online,_ Wiley, New York.
#' \doi{10.1002/9781118445112.stat06462.pub2}
#'
#' McCormick, W.T., P.J. Schweitzer and T.W. White (1972): Problem
#' decomposition and data reorganization by a clustering technique,
#' _Operations Research,_ **20**(5), 993--1009.
#' \doi{10.1287/opre.20.5.993}
#'
#' Tenenbaum, J.B., de Silva, V. & Langford, J.C. (2000)
#' A global network framework for nonlinear dimensionality reduction.
#' _Science_ **290**, 2319-2323.
#'
#' Tsafrir, D., Tsafrir, I., Ein-Dor, L., Zuk, O., Notterman, D.A. and Domany,
#' E. (2005): Sorting points into neighborhoods (SPIN): data analysis and
#' visualization by ordering distance matrices, _Bioinformatics,_
#' **21**(10) 2301--8.
#' \doi{10.1093/bioinformatics/bti329}
#'
#' Sahni, S. and Gonzalez, T. (1976): P-Complete Approximation Problems.
#' _Journal of the ACM,_ **23**(3), 555--565.
#' \doi{10.1145/321958.321975}
#'
#' Sammon, J. W. (1969) A non-linear mapping for data structure analysis.
#' _IEEE Trans. Comput._, **C-18** 401--409.
#' @keywords optimize cluster
#' @examples
#' # Show available seriation methods (for dist and matrix)
#' list_seriation_methods()
#'
#' # show the description for ARSA
#' get_seriation_method("dist", name = "ARSA")
#'
#' ### Seriate as distance matrix (for 50 flowers from the iris dataset)
#' data("iris")
#' x <- as.matrix(iris[-5])
#' x <- x[sample(nrow(x), size = 50), ]
#' d <- dist(x)
#'
#' order <- seriate(d)
#' order
#'
#' pimage(d, main = "Distances (Random Order)")
#' pimage(d, order, main = "Distances (Reordered)")
#'
#' # Compare seriation quality
#' rbind(
#'         random = criterion(d),
#'         reordered = criterion(d, order)
#'      )
#'
#' # Reorder the distance matrix
#' d_reordered <-  permute(d, order)
#' pimage(d_reordered, main = "Distances (Reordered)")
#'
#'
#' ### Seriate a matrix (50 flowers from iris)
#'
#' # To make the variables comparable, we scale the data
#' x <- scale(x, center = FALSE)
#'
#' # The iris flowers are ordered by species in the data set
#' pimage(x, main = "original data", prop = FALSE)
#' criterion(x)
#'
#' # Apply some methods
#' order <- seriate(x, method = "BEA_TSP")
#' pimage(x, order, main = "TSP to optimize ME", prop = FALSE)
#' criterion(x, order)
#'
#' order <- seriate(x, method = "PCA")
#' pimage(x, order, main = "First principal component", prop = FALSE)
#' criterion(x, order)
#'
#' # Two methods: OLO for the rows and GW for the columns. This creates a
#' # heatmap seriation (see method "Heatmap").
#' order <- seriate(x, method = c("OLO", "GW"))
#' order
#' pimage(x, order, main = "Heatmap seriation (OLO, GW)", prop = FALSE)
#' criterion(x, order)
#'
#' # One method for rows and columns
#' order <- seriate(x, method = "OLO")
#'
#' # Method "Heatmap" gives more control (e.g., scaling and different control
#' # options for rows and columns)
#' order <- seriate(x, method = "Heatmap",
#'   control = list(seriation_method = list(row = "OLO", col = "GW"),
#'                  scale = "rows"))
#'
#' # reorder the matrix
#' x_reordered <- permute(x, order)
#'
#' # create a heatmap seriation manually by calculating
#' # distances between rows and between columns
#' order <- c(
#'     seriate(dist(x), method = "OLO"),
#'     seriate(dist(t(x)), method = "OLO")
#' )
#' pimage(x, order, main = "Heatmap seriation", prop = FALSE)
#' criterion(x, order)
#'
#' ### Seriate a correlation matrix
#' corr <- cor(x)
#'
#' # plot in original order
#' pimage(corr, main = "Correlation matrix")
#'
#' # reorder the correlation matrix using the angle of eigenvectors
#' pimage(corr, order = "AOE", main = "Correlation matrix (AOE)")
#'
#' # we can also define a distance (we used d = sqrt(1 - r)) and
#' # then reorder the matrix (rows and columns) using any seriation method.
#' d <- as.dist(sqrt(1 - corr))
#' o <- seriate(d, method = "R2E")
#' corr_reordered <- permute(corr, order = c(o, o))
#' pimage(corr_reordered, main = "Correlation matrix (R2E)")
#' @export
seriate <- function(x, ...)
  UseMethod("seriate")

#' @export
seriate.default <- function(x, ...)
  stop(gettextf("seriate not implemented for class '%s'.",
    class(x)))
