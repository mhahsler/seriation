# Seriation Methods for Data Matrices, Tables and Data Frames

This document contains the seriation methods for data matrices, tables
and data.frames (two-way data) currently implemented in the R package
**seriation** ([Hahsler et al.
2008](#ref-seriation:Hahsler+Hornik:2008)). The methods for
dissimilarity data (`dist` objects) are listed in [Seriation Methods for
Dissimilarity
Data](https://michael.hahsler.net/seriation/articles/seriation_methods_dist.md).
Many of them can also be used for the rows and columns of a matrix (see
the group “Seriating rows and columns separately using
dissimilarities”).

This list was created for the following version of seriation:

``` r

library("seriation")
packageVersion('seriation')
```

    ## [1] '1.6.1'

Some additional methods need to be registered.

``` r

register_DendSer()
register_optics()
register_smacof()
register_GA()
register_tsne()
register_umap()
register_vegan()
```

Seriation methods on a data matrix `x` can be used in

``` r

seriate(x, method = "PCA", control = NULL, rep = 1L)
```

A vector with two methods for dissimilarity data, e.g.,
`method = c("OLO", "GW")`, uses the first method for the rows and the
second method for the columns.

The list below shows what seriation criterion (if any) is optimized by
the method.

If the method uses randomization (see randomized below), then `rep` can
be used to run the algorithms several times and return the best
permutation.

Available control parameters can be passed on as a list using the
`control` argument.

The worst-case time complexity of each method is given in big O notation
for the default settings. Here, \\n\\ is the larger of the number of
rows and the number of columns. Other symbols are names of control
parameters or are explained in the method description.

### Seriating rows and columns simultaneously

Row and column order influence each other.

#### BEA

Bond Energy Algorithm (BEA; McCormick 1972) to maximize the Measure of
Effectiveness of a non-negative matrix.

**Details**

The bond energy algorithm (McCormick et al., 1972) tries to maximize a
non-negative matrix’s Measure of Effectiveness (ME). Due to the
definition of this measure, the tasks of ordering rows and columns are
separable and can be solved independently.

BEA consists of the following three steps:

1.  Place one randomly chosen column.
2.  Try to place each remaining column at each possible position left,
    right and between the already placed columns and calculate every
    time the increase in ME. Choose the column and position which gives
    the largest increase in ME and place the column. Repeat till all
    columns are placed.
3.  Repeat the procedure with rows.

The overall procedure amounts to two approximate traveling salesperson
problems (TSP) where the distance is the -1 times the ME increase. The
BEA algorithm is equivalent to a simple suboptimal TSP heuristic called
‘cheapest insertion’. Several consecutive runs of the algorithm might
improve the energy if a better initial column/row is chosen.

Arabie and Hubert (1990) question its use with non-binary data if the
objective is to find a seriation or one-dimensional orderings of rows
and columns.

**Properties**

- optimizes:
  [ME](https://michael.hahsler.net/seriation/articles/seriation_criteria_dist.html#me)
  (Measure of effectiveness)
- randomized: TRUE
- time complexity: `O(n^3)`

**Control parameters**

no parameters

------------------------------------------------------------------------

#### BEA_TSP

Use a TSP to optimize the Measure of Effectiveness (Lenstra 1974).

**Details**

Since BEA is equivalent to a simple TSP heuristic, we can use better TSP
solvers to get better results (Lenstra, 1974). Distances between rows
are calculated for a \\M \times N\\ data matrix as \\d\_{jk} = -
\sum\_{i=1}^{i=M} x\_{ij}x\_{ik}\\ (j,k=0,1,...,N).\\

Distances between columns are calculated the same way from the
transposed data matrix.

Solving the two TSPs using these distances optimizes the measure of
effectiveness. With an exact TSP solver, the optimal solution can be
found.

`control` parameter: `"method"` is a TSP solver method (see
[`TSP::solve_TSP()`](https://michael.hahsler.net/TSP/reference/solve_TSP.html)).

**Properties**

- optimizes:
  [ME](https://michael.hahsler.net/seriation/articles/seriation_criteria_dist.html#me)
  (Measure of effectiveness)
- randomized: TRUE
- time complexity: `O(n^3 + rep * n^2)`

**Control parameters**

|         | default               | help                                 |
|:--------|:----------------------|:-------------------------------------|
| method  | “arbitrary insertion” | used TSP method (see ? solve_TSP)    |
| rep     | 10                    | number of random restarts            |
| two_opt | TRUE                  | use the 2-opt improvement heuristic? |

------------------------------------------------------------------------

#### BK_unconstrained

Implements the method for binary matrices described in Brower and Kile
(1988). Reorders using the mean row and column position of presences
(1s).

**Details**

Unconstrained Brower and Kile seriation (Brower and Kile, 1988) reorders
0-1 matrices to create a block structure along the diagonal. It
iteratively reorders by the mean row indices of 1s and mean column
indices of 1s until the orders become stable. The time complexity is
given in terms of \\T\\, the number of reordering passes needed until
the orders are stable.

`control` parameter: None

**Properties**

- optimizes: N/A
- randomized: FALSE
- time complexity: `O(T * n^2)`

**Control parameters**

no parameters

------------------------------------------------------------------------

#### CA

This method calculates a correspondence analysis of the matrix and
computes an order according to the scores on a correspondence analysis
dimension (Friendly 2023).

**Details**

Correspondence analysis (Friendly, 2023) is designed to help simplify a
mosaic plot or other displays of a matrix of frequencies. It calculates
a correspondence analysis of the matrix and an order for rows and
columns according to the scores on a correspondence analysis dimension.

This is the default method for contingency tables.

`control` parameters:

- `"dim"`: CA dimension used for reordering.
- `"ca_param"`: List with parameters for the call to
  [`ca::ca()`](https://rdrr.io/pkg/ca/man/ca.html).

**Properties**

- optimizes: N/A
- randomized: FALSE
- time complexity: `O(n^3)`

**Control parameters**

|          | default | help                                          |
|:---------|:--------|:----------------------------------------------|
| dim      | 1L      | CA dimension used for reordering              |
| ca_param | NULL    | List with parameters for the call to ca::ca() |

------------------------------------------------------------------------

### Seriating rows and columns separately using dissimilarities

The method `"Heatmap"` calculates distances between rows and between
columns and applies a seriation method for dissimilarities to each. It
is used by
[`seriate()`](https://michael.hahsler.net/seriation/reference/seriate.md)
if the argument `method` is the name of a method for dissimilarities
(same method for rows and columns) or a vector with two such methods
(rows, columns), e.g., `method = c("OLO", "GW")`. Use `"Heatmap"`
directly for more control options (see the control parameters of the
method).

#### Heatmap

Calculates distances for rows and columns and then independently applies
the specified seriation method for distances.

**Details**

Calculates distances between rows and between columns and then applies
seriation to each. This is the default method for data frames.

For the common case, the methods can be specified directly with the
`method` argument of
[`seriate()`](https://michael.hahsler.net/seriation/reference/seriate.md):
a seriation method for distances (e.g., `method = "OLO"`) is used for
rows and columns, and a vector with two methods (e.g.,
`method = c("OLO", "GW")`) uses the first for the rows and the second
for the columns. This uses the `"Heatmap"` method internally. Use
`"Heatmap"` directly if you need the following `control` parameters.

`control` parameters:

- `"seriation_method"`: a list with row and column seriation methods (or
  a single method used for both). The special method `"HC_Mean"` is
  available to use hierarchical clustering with reordering the leaves by
  the row/column means (see
  [`stats::heatmap()`](https://rdrr.io/r/stats/heatmap.html)). Defaults
  to optimal leaf ordering `"OLO_complete"`.
- `"seriation_control"`: a list with control parameters for row and
  column seriation methods.
- `"dist_fun"`: specify the distance calculation as a function (or a
  list with functions for rows and columns).
- `"scale"`: `"none"`, `"rows"`, or `"cols"`.

**Properties**

- optimizes: N/A
- randomized: FALSE
- time complexity: `O(n^3)`

**Control parameters**

|  | default | help |
|:---|:---|:---|
| dist_fun | list(row = function (x, method = “euclidean”, diag = FALSE, upper = FALSE, p = 2) { if (!is.n | A named list with functions to calculate row and column distances |
| seriation_method | list(row = “OLO_complete”, col = “OLO_complete”) | A named list with row and column seriation methods |
| seriation_control | list(row = NULL, col = NULL) | named list with control parameters for the seriation methods |
| scale | “none” | Scale “rows”, “cols”, or “none” |
| verbose | FALSE | N/A |

------------------------------------------------------------------------

### Seriate rows using the data matrix

These methods need access to the data matrix instead of dissimilarities
to reorder objects (rows). The same approach can be applied to columns.

#### LLE

Find an order using 1D locally linear embedding.

**Details**

Performs 1D the non-linear dimensionality reduction method locally
linear embedding (see
[`?lle`](https://michael.hahsler.net/seriation/reference/lle.md)).

**Properties**

- optimizes: N/A
- randomized: FALSE
- time complexity: `O(n^3)`

**Control parameters**

|     | default | help                              |
|:----|:--------|:----------------------------------|
| k   | 30      | used number of neighbors          |
| reg | 2       | regularization method (see ? lle) |

------------------------------------------------------------------------

#### PCA

Uses the projection of the data on its first principal component to
determine the order.

**Details**

Uses the projection of the data on its first principal component (using
[`stats::princomp()`](https://rdrr.io/r/stats/princomp.html)) to
determine the order of rows. Performs the same procedure on the
transposed matrix to obtain the column order.

Note that for a distance matrix calculated from `x` with Euclidean
distance, this method minimizes the least square criterion.

**Properties**

- optimizes: N/A (Least squares for each dimension (for Euclidean
  distances).)
- randomized: FALSE
- time complexity: `O(n^3)`

**Control parameters**

|         | default | help                        |
|:--------|:--------|:----------------------------|
| center  | TRUE    | center the data (mean = 0)? |
| scale   | FALSE   | scale to unit variance?     |
| verbose | FALSE   | FALSE                       |

------------------------------------------------------------------------

#### PCA_angle

Uses the angular order in the 2D PCA projection space split by the
largest gap.

**Details**

For rows, projects the data on the first two principal components and
then orders by the angle in this space. The order is split by the
largest gap between adjacent angles. A similar method was suggested by
Friendly (2002) to order variables in correlation matrices by angles of
the first two eigenvectors. PCA also computes the eigenvectors of the
covariance matrix of the data.

Performs the same process on the transposed matrix for the column order.

**Properties**

- optimizes: N/A
- randomized: FALSE
- time complexity: `O(n^3)`

**Control parameters**

|         | default | help                        |
|:--------|:--------|:----------------------------|
| center  | TRUE    | center the data (mean = 0)? |
| scale   | FALSE   | scale to unit variance?     |
| verbose | FALSE   | FALSE                       |

------------------------------------------------------------------------

#### AOE

Order by the angle of the first two eigenvectors for correlation
matrices (Friendly, 2002)

**Details**

Angular order of the first two eigenvectors (Friendly, 2002). This
method reorders correlation matrices by the angle in the space spanned
by the two largest eigenvectors of the matrix. The order is split by the
largest angle gap. This is the original method proposed by Friendly
(2002).

**Properties**

- optimizes: N/A
- randomized: FALSE
- time complexity: `O(n^3)`

**Control parameters**

no parameters

------------------------------------------------------------------------

#### Mean

Reorders rows and columns by row and column means.

**Details**

Orders by the row/column mean. A transformation can be applied before
calculating the means. The function is specified as control parameter
`"transformation"`. Any function that takes as an input a matrix and
returns the transformed matrix can be used. Examples are `scale` or
`\(x) x^.5`.

**Properties**

- optimizes: N/A
- randomized: FALSE
- time complexity: `O(n^2)`

**Control parameters**

|  | default | help |
|:---|:---|:---|
| transformation | NULL | transformation function applied before calculating means (e.g., scale) |

------------------------------------------------------------------------

#### tsne

Use 1D t-distributed stochastic neighbor embedding (t-SNE) of the rows
of a matrix to create an order (van der Maaten and Hinton, 2008).

**Properties**

- optimizes: N/A
- randomized: TRUE
- time complexity: `O(n^3 + n log n * max_iter)`
- registered by: register_tsne()

**Control parameters**

|            | default | help                                                  |
|:-----------|:--------|:------------------------------------------------------|
| max_iter   | 1000    | number of iterations                                  |
| theta      | 0.5     | speed/accuracy trade-off (increase for less accuracy) |
| perplexity | NULL    | perplexity parameter (calculated as n - 1 / 3)        |
| eta        | 100     | learning rate                                         |
| pca        | TRUE    | start the PCA solution                                |

------------------------------------------------------------------------

#### umap

Use 1D Uniform manifold approximation and projection (UMAP) embedding of
the data to create an order (McInnes and Healy, 2018)

**Properties**

- optimizes: N/A
- randomized: TRUE
- time complexity: `O(n^3 + n * n_neighbors * n_epochs)`
- registered by: register_umap()

**Control parameters**

|                      | default     | help                      |
|:---------------------|:------------|:--------------------------|
| n_neighbors          | NA          | see ? umap::umap for help |
| n_components         | 1           | N/A                       |
| metric               | “euclidean” | N/A                       |
| n_epochs             | 1000        | N/A                       |
| input                | NA          | N/A                       |
| init                 | “spectral”  | N/A                       |
| min_dist             | 0.1         | N/A                       |
| set_op_mix_ratio     | 1           | N/A                       |
| local_connectivity   | 1           | N/A                       |
| bandwidth            | 1           | N/A                       |
| alpha                | 0.001       | N/A                       |
| gamma                | 1           | N/A                       |
| negative_sample_rate | 5           | N/A                       |
| a                    | NA          | N/A                       |
| b                    | NA          | N/A                       |
| spread               | 1           | N/A                       |
| random_state         | NA          | N/A                       |
| transform_state      | NA          | N/A                       |
| knn                  | NA          | N/A                       |
| knn_repeats          | 1           | N/A                       |
| verbose              | FALSE       | N/A                       |
| umap_learn_args      | NA          | N/A                       |

------------------------------------------------------------------------

### Identity, Reverse and Random

#### Identity

Identity permutation

**Properties**

- optimizes: N/A
- randomized: FALSE
- time complexity: `O(n)`

**Control parameters**

no parameters

------------------------------------------------------------------------

#### Reverse

Reversed identity permutation

**Properties**

- optimizes: N/A
- randomized: FALSE
- time complexity: `O(n)`

**Control parameters**

no parameters

------------------------------------------------------------------------

#### Random

Random permutation

**Properties**

- optimizes: N/A
- randomized: TRUE
- time complexity: `O(n)`

**Control parameters**

no parameters

------------------------------------------------------------------------

## References

Arabie, P., and L. J. Hubert. 1990. “The Bond Energy Algorithm
Revisited.” *IEEE Transactions on Systems, Man, and Cybernetics* 20 (1):
268–74. <https://doi.org/10.1109/21.47829>.

Bar-Joseph, Z., E. D. Demaine, D. K. Gifford, and T. Jaakkola. 2001.
“Fast Optimal Leaf Ordering for Hierarchical Clustering.”
*Bioinformatics* 17 (1): 22–29.
<https://doi.org/10.1093/bioinformatics/17.suppl_1.S22>.

Brower, James C., and Kenneth M. Kile. 1988. “Seriation of an Original
Data Matrix as Applied to Paleoecology.” *Lethaia* 21 (1): 79–93.
<https://doi.org/10.1111/j.1502-3931.1988.tb01756.x>.

Friendly, Michael. 2002. “Corrgrams: Exploratory Displays for
Correlation Matrices.” *The American Statistician* 56 (4): 316–24.
<https://doi.org/10.1198/000313002533>.

Friendly, Michael. 2023. *vcdExtra: ’Vcd’ Extensions and Additions*.
<https://doi.org/10.32614/CRAN.package.vcdExtra>.

Hahsler, Michael, Kurt Hornik, and Christian Buchta. 2008. “Getting
Things in Order: An Introduction to the R Package Seriation.” *Journal
of Statistical Software* 25 (3): 1–34.
<https://doi.org/10.18637/jss.v025.i03>.

Lenstra, J. K. 1974. “Clustering a Data Array and the Traveling-Salesman
Problem.” *Operations Research* 22 (2): 413–14.
<https://doi.org/10.1287/opre.22.2.413>.

McCormick, William T., Paul J. Schweitzer, and Thomas W. White. 1972.
“Problem Decomposition and Data Reorganization by a Clustering
Technique.” *Operations Research* 20 (5): 993–1009.
<https://doi.org/10.1287/opre.20.5.993>.

McInnes, Leland, John Healy, and James Melville. 2018. *UMAP: Uniform
Manifold Approximation and Projection for Dimension Reduction*.
<https://doi.org/10.48550/arXiv.1802.03426>.

van der Maaten, Laurens, and Geoffrey Hinton. 2008. “Visualizing Data
Using t-SNE.” *Journal of Machine Learning Research* 9: 2579–605.
