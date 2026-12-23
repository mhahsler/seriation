# Criterion for a Loss/Merit Function for Data Given a Permutation

Compute the value for different loss functions \\L\\ and merit function
\\M\\ for data given a permutation.

## Usage

``` r
criterion(x, order = NULL, method = NULL, force_loss = FALSE, ...)

# S3 method for class 'array'
criterion(x, order = NULL, method = NULL, force_loss = FALSE, ...)

# S3 method for class 'dist'
criterion(x, order = NULL, method = NULL, force_loss = FALSE, ...)

# S3 method for class 'matrix'
criterion(x, order = NULL, method = NULL, force_loss = FALSE, ...)

# S3 method for class 'data.frame'
criterion(x, order = NULL, method = NULL, force_loss = FALSE, ...)

# S3 method for class 'table'
criterion(x, order = NULL, method = NULL, force_loss = FALSE, ...)
```

## Arguments

- x:

  an object of class [dist](https://rdrr.io/r/stats/dist.html) or a
  matrix (currently no functions are implemented for array).

- order:

  an object of class
  [ser_permutation](https://michael.hahsler.net/seriation/reference/ser_permutation.md)
  suitable for `x`. If `NULL`, the identity permutation is used.

- method:

  a character vector with the names of the criteria to be employed (see
  [`list_criterion_methods()`](https://michael.hahsler.net/seriation/reference/registry_for_criterion_methods.md)),
  or `NULL` (default) in which case all available criteria are used.

- force_loss:

  logical; should merit function be converted into loss functions by
  multiplying with -1?

- ...:

  additional parameters passed on to the criterion method.

## Value

A named vector of real values.

## Details

The available criteria are described in the sections below. Criteria for
distance matrices are listed first, followed by criteria for general
matrices. The descriptions are created from the entries in the criterion
registry (see
[registry_for_criterion_methods](https://michael.hahsler.net/seriation/reference/registry_for_criterion_methods.md)).

## Criteria for distance matrices (dist)

For a symmetric dissimilarity matrix \\D\\ with elements \\d(i,j)\\
where \\i, j = 1 \ldots n\\, the aim is generally to place low distance
values close to the diagonal. The following criteria to judge the
quality of a certain permutation of the objects in a dissimilarity
matrix are currently implemented (for a more detailed description and an
experimental comparison see Hahsler (2017)):

### Anti-Robinson Structure

These criteria measure how close the reordered dissimilarity matrix is
to an anti-Robinson form, i.e., values increase when moving away from
the diagonal.

- **`"AR_events"`**: Anti-Robinson events: The number of violations of
  the anti-Robinson form (Chen, 2002).

  `"AR_events"` counts the number of violations of the anti-Robinson
  form called *anti-Robinson events*. \$\$L(D) = \sum\_{i=1}^n
  \sum\_{i\<k\<j} f(d\_{ik}, d\_{ij}) + \sum\_{i\<k\<j} f(d\_{kj},
  d\_{ij})\$\$

  with \$\$f(z, y) = I(z, y) = 1 \\ \text{if}\\ z \< y\\ \text{and}\\ 0
  \\ \text{otherwise,}\$\$

  where \\I(.)\\ is an indicator function returning 1 only for
  violations.

  This is a loss measure (lower is better).

  Control parameters: none

- **`"AR_deviations"`**: Anti-Robinson deviations: The number of
  violations of the anti-Robinson form weighted by the deviation (Chen,
  2002).

  `"AR_deviations"` is a weighted version of AR-events to evaluate the
  number and magnitude of violations of the anti-Robinson form. \$\$L(D)
  = \sum\_{i=1}^n \sum\_{i\<k\<j} f(d\_{ik}, d\_{ij}) + \sum\_{i\<k\<j}
  f(d\_{kj}, d\_{ij})\$\$

  with \$\$f(z, y) = \|y-z\|I(z, y),\$\$

  where \\I(.)\\ is an indicator function returning 1 only for
  violations.

  This is a loss measure (lower is better).

  Control parameters: none

- **`"RGAR"`**: Relative generalized anti-Robinson events: Counts
  Anti-Robinson events in a variable band of size w around the main
  diagonal and normalizes by the maximum of possible events (Tien et al,
  2008).

  Counts Anti-Robinson events in a variable band (window specified by
  `w` defaults to the maximum of \\n-1\\) around the main diagonal and
  normalizes by the maximum of possible events (Tien et al, 2008).

  \$\$L(D) = 1/m \sum\_{i=1}^n \sum\_{(i-w)\le j\<k\<i} I(d\_{ij} \<
  d\_{ik}) + \sum\_{i\<j\<k\le(i+w))} I(d\_{ij} \> d\_{ik})\$\$

  where \\m=(2/3-n)w + nw^2 - 2/3 w^3\\, the maximal number of possible
  anti-Robinson events in the window. The window size \\w\\ represents
  the number of neighboring objects (number of entries from the diagonal
  of the distance matrix) that are considered. The window size is \\2
  \le w \< n\\, where smaller values result in focusing on the local
  structure while larger values look at the global structure.

  This is a loss measure (lower is better).

  Control parameters:

  - `w` (default: `NULL`): window size. Default is to use a pct of 100%
    of n

  - `pct` (default: `100`): specify w as a percentage of n in (0,100\]

  - `relative` (default: `TRUE`): set to FALSE to get the GAR, i.e., the
    absolute number of AR events in the window.

- **`"BAR"`**: Banded Anti-Robinson form criterion: Measure for
  closeness to the anti-Robinson form in a band of size b (Earle and
  Hurley, 2015).

  Simplified measure for closeness to the anti-Robinson form in a band
  of size \\b\\ with \\1 \<= b \< n\\ around the diagonal (Earle and
  Hurley, 2015).

  \$\$L(D) = \sum\_{\|i-j\|\<=b} (b+1-\|i-j\|) d\_{ij}\$\$

  For \\b = 1\\ the measure reduces to the Hamiltonian path length. For
  \\b = n-1\\ the measure is equivalent to ARc (see
  [`register_DendSer()`](https://michael.hahsler.net/seriation/reference/register_DendSer.md)).

  This is a loss measure (lower is better).

  Optimized by seriation method(s): `"DendSer_BAR"`, `"QAP_BAR"`.

  Control parameters:

  - `b` (default: `NULL`): band size defaults to a band of 20% of n

- **`"ARc"`**: Anti-Robinson form cost (Earle and Hurley, 2015).

  This is a loss measure (lower is better).

  Optimized by seriation method(s): `"DendSer_ARc"`.

  Control parameters: none

- **`"Gradient_raw"`**: Gradient measure: Evaluates how well distances
  increase when moving away from the diagonal of the distance matrix
  (Hubert et al, 2001).

  A symmetric dissimilarity matrix where the values in all rows and
  columns only increase when moving away from the main diagonal is
  called a perfect *anti-Robinson matrix* (Robinson 1951). A suitable
  merit measure which quantifies the divergence of a matrix from the
  anti-Robinson form is

  \$\$M(D) = \sum\_{i=1}^n \sum\_{i\<k\<j} f(d\_{ij}, d\_{ik}) +
  \sum\_{i\<k\<j} f(d\_{ij}, d\_{kj})\$\$

  where \\f(.,.)\\ is a function which defines how a violation or
  satisfaction of a gradient condition for an object triple (\\O_i, O_k,
  O_j\\) is counted. Hubert et al (2001). `"Gradient_raw"` uses:

  \$\$f(z,y) = sign(y-z) = +1 \\ \text{if}\\ z \< y;\\ 0\\ \text{if}\\ z
  = y; \\ \text{and}\\ -1 \\ \text{if}\\ z \> y.\$\$

  It results in the raw number of triples satisfying the gradient
  constraints minus triples which violate the constraints.

  This is a merit measure (higher is better).

  Optimized by seriation method(s): `"BBURCG"`.

  Control parameters: none

- **`"Gradient_weighted"`**: Gradient measure (weighted): Evaluates how
  well distances increase when moving away from the diagonal of the
  distance matrix (Hubert et al, 2001).

  A symmetric dissimilarity matrix where the values in all rows and
  columns only increase when moving away from the main diagonal is
  called a perfect *anti-Robinson matrix* (Robinson 1951). A suitable
  merit measure which quantifies the divergence of a matrix from the
  anti-Robinson form is

  \$\$M(D) = \sum\_{i=1}^n \sum\_{i\<k\<j} f(d\_{ij}, d\_{ik}) +
  \sum\_{i\<k\<j} f(d\_{ij}, d\_{kj})\$\$

  where \\f(.,.)\\ is a function which defines how a violation or
  satisfaction of a gradient condition for an object triple (\\O_i, O_k,
  O_j\\) is counted. Hubert et al (2001). `"Gradient_weighted"` uses:

  \$\$f(z,y) = \|y-z\| sign(y-z) = y-z\$\$

  It weights each satisfaction or violation by its magnitude given by
  the absolute difference between the values.

  This is a merit measure (higher is better).

  Optimized by seriation method(s): `"BBWRCG"`.

  Control parameters: none

### Value differences weighted by rank differences

These criteria weight the dissimilarities (or their differences) by the
rank differences of the objects in the order. Similar objects should be
close to each other in the order.

- **`"LS"`**: Linear Seriation Criterion: Weights the distances with the
  absolute rank differences (Hubert and Schultz, 1976).

  Weights the distances with the absolute rank differences (Hubert and
  Schultz, 1976).

  \$\$L(D) = \sum\_{i,j=1}^n d(i,j) \|i-j\|\$\$

  This is a merit measure (higher is better).

  Optimized by seriation method(s): `"ARSA"`, `"QAP_LS"`.

  Control parameters: none

- **`"2SUM"`**: 2-Sum Criterion: The 2-Sum loss criterion multiplies the
  similarity between objects with the squared rank differences (Barnard,
  Pothen and Simon, 1993).

  The 2-Sum loss criterion multiplies the similarity between objects
  with the squared rank differences (Barnard, Pothen and Simon, 1993).

  \$\$L(D) = \sum\_{i,j=1}^n 1/(1+d(i,j)) (i-j)^2,\$\$

  where \\s(i,j) = 1/(1+d(i,j))\\ represents the similarity between
  objects \\i\\ and \\j\\.

  This is a loss measure (lower is better).

  Optimized by seriation method(s): `"QAP_2SUM"`, `"Spectral"`,
  `"Spectral_norm"`.

  Control parameters: none

- **`"Inertia"`**: Inertia criterion: Measures the moment of the inertia
  of dissimilarity values around the diagonal of the distance matrix
  (Caraux and Pinloche, 2005).

  Measures the moment of the inertia of dissimilarity values around the
  diagonal as

  \$\$M(D) = \sum\_{i=1}^n \sum\_{j=1}^n d(i,j)\|i-j\|^2\$\$

  \\\|i-j\|\\ is used as a measure for the distance to the diagonal and
  \\d(i,j)\\ gives the weight (Caraux and Pinloche, 2005). This
  criterion gives higher weight to values farther away from the
  diagonal. It increases with quality.

  This is a merit measure (higher is better).

  Optimized by seriation method(s): `"QAP_Inertia"`.

  Control parameters: none

- **`"Least_squares"`**: Least squares criterion: The sum of squared
  differences between distances and the rank differences (Caraux and
  Pinloche, 2005).

  The sum of squared differences between distances and the rank
  differences (Caraux and Pinloche, 2005): \$\$L(D) = \sum\_{i=1}^n
  \sum\_{j=1}^n (d(i,j) - \|i-j\|)^2,\$\$ where \\d(i,j)\\ is an element
  of the dissimilarity matrix \\D\\ and \\\|i-j\|\\ is the rank
  difference between the objects.

  Note that if Euclidean distance is used to calculate \\D\\ from a data
  matrix \\X\\, the order of the elements in \\X\\ by projecting them on
  the first principal component of \\X\\ minimizes this criterion. The
  least squares criterion is related to *unidimensional scaling.*

  This is a loss measure (lower is better).

  Control parameters: none

- **`"Rho"`**: Absolute value of the Spearman rank correlation between
  original distances and rank differences of the order.

  The absolute value of the Spearman rank correlation between the
  original distances and the rank differences in the order. The absolute
  value is taken because a reverse order is equivalent.

  This is a merit measure (higher is better).

  Control parameters: none

### Graph-based

These criteria evaluate the path through the objects given by the order
or the neighbors of a value in the reordered matrix.

- **`"Path_length"`**: Hamiltonian path length: Sum of distances by
  following the permutation (Caraux and Pinloche, 2005).

  The order of the objects in a dissimilarity matrix corresponds to a
  path through a graph where each node represents an object and is
  visited exactly once, i.e., a Hamilton path. The length of the path is
  defined as the sum of the edge weights, i.e., dissimilarities (Caraux
  and Pinloche, 2005).

  \$\$L(D) = \sum\_{i=1}^{n-1} d\_{i,i+1}\$\$

  The length of the Hamiltonian path is equal to the value of the
  minimal span loss function (as used by Chen 2002). Both notions are
  related to the *traveling salesperson problem (TSP).*

  If `order` is not unique or there are non-finite distance values `NA`
  is returned.

  This is a loss measure (lower is better).

  Optimized by seriation method(s): `"DendSer_PL"`, `"GW"`,
  `"GW_average"`, `"GW_complete"`, `"GW_single"`, `"GW_ward"`, `"OLO"`,
  `"OLO_average"`, `"OLO_complete"`, `"OLO_single"`, `"OLO_ward"`,
  `"TSP"`.

  Control parameters: none

- **`"Lazy_path_length"`**: Lazy path length: A weighted version of the
  Hamiltonian path criterion where later distances are less important
  (Earle and Hurley, 2015).

  A weighted version of the Hamiltonian path criterion. This loss
  function postpones larger distances to later in the order (i.e., a
  lazy traveling salesperson).

  \$\$L(D) = \sum\_{i=1}^{n-1} (n-i) d\_{i,i+1}\$\$

  Earle and Hurley (2015) proposed this criterion for reordering in
  visualizations to concentrate on closer objects first.

  This is a loss measure (lower is better).

  Optimized by seriation method(s): `"DendSer_LPL"`.

  Control parameters: none

- **`"ME"`**: Measure of effectiveness applied to the reordered
  similarity matrix (McCormick, 1972).

  The Measure of effectiveness is defined on matrices and evaluates if
  entries with large values are placed close to each other. The
  dissimilarity matrix is converted into a similarity matrix using

  \$\$S = 1/(1+D).\$\$

  This is a merit measure (higher is better).

  Optimized by seriation method(s): `"BEA"`, `"BEA_TSP"`.

  Control parameters: none

- **`"Moore_stress"`**: Stress criterion (Moore neighborhood) applied to
  the reordered similarity matrix (Niermann, 2005).

  Matrix measures are defined on general matrices. The dissimilarity
  matrix is converted into a similarity matrix using

  \$\$S = 1/(1+D).\$\$

  **Note:** Similarities are not necessary, but the converion reduces
  the dominance if large distances (e.g., outliers) in the raw distances
  and therefore focuses more on local order.

  This is a loss measure (lower is better).

  Control parameters: none

- **`"Neumann_stress"`**: Stress criterion (Neumann neighborhood)
  applied to the reordered similarity matrix (Niermann, 2005).

  This is a loss measure (lower is better).

  Control parameters: none

### Other criteria

- **`"MDS_stress"`**: Normalized stress of a configuration given by a
  seriation order

  This is a loss measure (lower is better).

  Optimized by seriation method(s): `"MDS"`, `"Sammon_mapping"`,
  `"isoMDS"`, `"metaMDS"`, `"monoMDS"`.

  Control parameters:

  - `warn` (default: `FALSE`): produce a warning if the 1D MDS fit does
    not preserve the given order (see ? seriation::uniscale).

- **`"smacof_stress0"`**: Stress0 calculated for different
  transformation types from package smacof.

  This is a loss measure (lower is better).

  Optimized by seriation method(s): `"MDS_smacof"`.

  Control parameters:

  - `type` (default: `"ratio"`): MDS type (see ? smacof::stress0)

  - `warn` (default: `FALSE`): produce a warning if the 1D MDS fit does
    not preserve the given order (see ? seriation::uniscale).

  - `more` (default: `NA`): more arguments are passed on to
    smacof::stress0.

## Criteria for matrices (matrix)

For a general matrix \\X = x\_{ij}\\, \\i = 1 \ldots n\\ and \\j = 1
\ldots m\\, currently the following loss/merit functions are
implemented. The measures reward different patterns: `"ME"` and
`"Cor_R"` are merit measures that reward large values being concentrated
(anywhere for ME, along the diagonal for Cor_R). The stress measures are
loss measures that reward neighboring values being similar, whatever
their size.

### Value differences weighted by rank differences

These criteria weight the values by the positions of the rows and
columns in the order.

- **`"Cor_R"`**: Weighted correlation coefficient R: A measure of
  effectiveness normalized between -1 and 1 (Deutsch and Martin, 1971).

  Developed as the Measure of Effectiveness for the Moment Ordering
  Algorithm (Deutsch and Martin, 1971). R is a merit measure normalized
  so that its value always lies in \\\[-1,1\]\\. For the special case of
  a square matrix \\R=1\\ corresponds to only the main diagonal being
  filled, \\R=0\\ to a random distribution of value throughout the
  array, and \\R=-1\\ to the opposite diagonal only being filled.

  **Note:** Cor_R rewards large values that lie along the main diagonal.
  Since the values are used as weights, large entries away from the
  diagonal lower R. It is therefore more specific than ME, which rewards
  large values next to each other anywhere in the matrix.

  This is a merit measure (higher is better).

  Control parameters: none

### Graph-based

These criteria evaluate the neighbors of each value in the reordered
matrix (a grid graph).

- **`"ME"`**: Measure of effectiveness (McCormick, 1972).

  The measure of effectiveness (ME) for matrix \\X\\ (McCormick, 1972)
  is defined as

  \$\$M(X) = 1/2 \sum\_{i=1}^{n} \sum\_{j=1}^{m}
  x\_{i,j}(x\_{i,j-1}+x\_{i,j+1}+x\_{i-1,j}+x\_{i+1,j})\$\$

  with, by convention

  \$\$x\_{0,j}=x\_{m+1,j}=x\_{i,0}=x\_{i,n+1}=0.\$\$

  ME is a merit measure, i.e. a higher ME indicates a better
  arrangement.

  **Note:** ME rewards large values that are next to each other,
  anywhere in the matrix (not only on the diagonal). It does not reward
  small values being together.

  Maximizing ME is the objective of the bond energy algorithm (BEA). ME
  is not defined for matrices with negative values. `NA` is returned in
  this case.

  This is a merit measure (higher is better).

  Optimized by seriation method(s): `"BEA"`, `"BEA_TSP"`.

  Control parameters: none

- **`"Moore_stress"`**: Stress criterion (Moore neighborhood) applied to
  the reordered matrix (Niermann, 2005).

  Stress measures the conciseness of the presentation of a matrix/table
  and can be seen as a purity function which compares the values in a
  matrix/table with its neighbors. The stress measure used here is
  computed as the sum of squared distances of each matrix entry from its
  adjacent entries (Niermann, 2005).

  \$\$L(X) = \sum\_{i=1}^n \sum\_{j=1}^m \sigma\_{ij}\$\$

  The Moore neighborhood (`"Moore_stress"`) comprises the eight adjacent
  entries. \$\$\sigma\_{ij} = \sum\_{k=\max(1,i-1)}^{\min(n,i+1)}
  \sum\_{l=\max(1,j-1)}^{\min(m,j+1)} (x\_{ij} - x\_{kl})^2\$\$

  **Note:** `"Moore_stress"` rewards smoothness: entries should have
  values similar to their eight neighbors, whatever their size. A block
  of small values has as little stress as a block of large values. This
  differs from `"ME"` and `"Cor_R"`, which reward large values being
  concentrated.

  This is a loss measure (lower is better).

  Control parameters: none

- **`"Neumann_stress"`**: Stress criterion (Neumann neighborhood)
  applied to the reordered matrix (Niermann, 2005).

  Stress measures the conciseness of the presentation of a matrix/table
  and can be seen as a purity function which compares the values in a
  matrix/table with its neighbors. The stress measure used here is
  computed as the sum of squared distances of each matrix entry from its
  adjacent entries (Niermann, 2005).

  \$\$L(X) = \sum\_{i=1}^n \sum\_{j=1}^m \sigma\_{ij}\$\$

  The Neumann neighborhood comprises the four adjacent entries.
  \$\$\sigma\_{ij} = \sum\_{k=\max(1,i-1)}^{\min(n,i+1)} (x\_{ij} -
  x\_{kj})^2 + \sum\_{l=\max(1,j-1)}^{\min(m,j+1)} (x\_{ij} -
  x\_{il})^2\$\$

  Note that for the Neumann neighborhood (in comparison to the Moore
  Neighborhood) the contribution of row and column permutations to
  stress are independent and thus can be optimized independently.

  **Note:** `"Neumann_stress"` rewards smoothness: entries should have
  values similar to their four neighbors, whatever their size. A block
  of small values has as little stress as a block of large values. This
  differs from `"ME"` and `"Cor_R"`, which reward large values being
  concentrated.

  This is a loss measure (lower is better).

  Control parameters: none

## References

Barnard, S.T., A. Pothen, and H. D. Simon (1993): A Spectral Algorithm
for Envelope Reduction of Sparse Matrices. *In Proceedings of the 1993
ACM/IEEE Conference on Supercomputing,* 493–502. Supercomputing '93. New
York, NY, USA: ACM.

Caraux, G. and S. Pinloche (2005): Permutmatrix: A Graphical Environment
to Arrange Gene Expression Profiles in Optimal Linear Order,
*Bioinformatics,* **21**(7), 1280–1281.

Chen, C.-H. (2002): Generalized association plots: Information
visualization via iteratively generated correlation matrices,
*Statistica Sinica,* **12**(1), 7–29.

Deutsch, S.B. and J.J. Martin (1971): An ordering algorithm for analysis
of data arrays. *Operational Research,* **19**(6), 1350–1362.
[doi:10.1287/opre.19.6.1350](https://doi.org/10.1287/opre.19.6.1350)

Earle, D. and C.B. Hurley (2015): Advances in Dendrogram Seriation for
Application to Visualization. *Journal of Computational and Graphical
Statistics,* **24**(1), 1–25.
[doi:10.1080/10618600.2013.874295](https://doi.org/10.1080/10618600.2013.874295)

Hahsler, M. (2017): An experimental comparison of seriation methods for
one-mode two-way data. *European Journal of Operational Research,*
**257**, 133–143.
[doi:10.1016/j.ejor.2016.08.066](https://doi.org/10.1016/j.ejor.2016.08.066)

Hubert, L. and J. Schultz (1976): Quadratic Assignment as a General Data
Analysis Strategy. *British Journal of Mathematical and Statistical
Psychology,* **29**(2). Blackwell Publishing Ltd. 190–241.
[doi:10.1111/j.2044-8317.1976.tb00714.x](https://doi.org/10.1111/j.2044-8317.1976.tb00714.x)

Hubert, L., P. Arabie, and J. Meulman (2001): *Combinatorial Data
Analysis: Optimization by Dynamic Programming.* Society for Industrial
Mathematics.
[doi:10.1137/1.9780898718553](https://doi.org/10.1137/1.9780898718553)

Niermann, S. (2005): Optimizing the Ordering of Tables With Evolutionary
Computation, *The American Statistician,* **59**(1), 41–46.
[doi:10.1198/000313005X22770](https://doi.org/10.1198/000313005X22770)

McCormick, W.T., P.J. Schweitzer and T.W. White (1972): Problem
decomposition and data reorganization by a clustering technique,
*Operations Research,* **20**(5), 993-1009.
[doi:10.1287/opre.20.5.993](https://doi.org/10.1287/opre.20.5.993)

Robinson, W.S. (1951): A method for chronologically ordering
archaeological deposits, *American Antiquity,* **16**, 293–301.
[doi:10.2307/276978](https://doi.org/10.2307/276978)

Tien, Y-J., Yun-Shien Lee, Han-Ming Wu and Chun-Houh Chen (2008):
Methods for simultaneously identifying coherent local clusters with
smooth global patterns in gene expression profiles, *BMC
Bioinformatics,* **9**(155), 1–16.
[doi:10.1186/1471-2105-9-155](https://doi.org/10.1186/1471-2105-9-155)

## See also

Other criterion:
[`registry_for_criterion_methods`](https://michael.hahsler.net/seriation/reference/registry_for_criterion_methods.md)

## Author

Michael Hahsler

## Examples

``` r
## create random data and calculate distances
m <- matrix(runif(20),ncol=2)
d <- dist(m)

## get an order for rows (optimal for the least squares criterion)
o <- seriate(d, method = "MDS")
o
#> object of class ‘ser_permutation’, ‘list’
#> contains permutation vectors for 1-mode data
#> 
#>   vector length seriation method
#> 1            10              MDS

## compare the values for all available criteria
rbind(
    unordered = criterion(d),
    ordered = criterion(d, o)
)
#>                2SUM AR_deviations AR_events       BAR Gradient_raw
#> unordered 1141.0701     38.992612       114 13.745877           12
#> ordered    991.4352      4.795517        41  8.295934          158
#>           Gradient_weighted   Inertia       LS Lazy_path_length Least_squares
#> unordered         -8.022305  782.1064 160.8003         21.29476      1357.457
#> ordered           56.306347 1157.2465 203.6861         12.77536      1271.686
#>           MDS_stress       ME Moore_stress Neumann_stress Path_length      RGAR
#> unordered  0.7197464 92.25124     30.91883      17.904523    4.685669 0.4750000
#> ordered    0.2559353 95.70606     12.34751       7.305671    2.820016 0.1708333
#>                  Rho
#> unordered 0.08978231
#> ordered   0.68928571

## compare RGAR by window size (from local to global)
w <- 2:(nrow(m)-1)
RGAR <- sapply(w, FUN = function (w)
  criterion(d, o, method="RGAR", w = w))
plot(w, RGAR, type = "b", ylim = c(0,1),
  xlab = "Windows size (w)", main = "RGAR by window size")
```
