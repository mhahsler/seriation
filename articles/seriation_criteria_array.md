# Seriation Criteria for Data Matrices, Tables and Data Frames

This document contains the seriation criteria for judging the quality of
permutations of data matrices, tables and data.frames (two-way data)
implemented in the R package **seriation** ([Hahsler et al.
2008](#ref-seriation:Hahsler+Hornik:2008)). The criteria for
dissimilarity data (`dist` objects) are listed in [Seriation Criteria
for Dissimilarity
Data](https://michael.hahsler.net/seriation/articles/seriation_criteria_dist.md).

This list was created for the following version of seriation:

``` r

library("seriation")
packageVersion('seriation')
```

    ## [1] '1.6.1'

Register some additional criteria

``` r

register_DendSer()
register_smacof()
```

Under properties, we specify if the measure is formulated as a merit
function. You can use `force_loss = FALSE` to make sure that all
criteria are converted into loss functions.

If a seriation method directly tries to optimize the criterion, than its
name is specified under “optimized by”. The names can be used as the
`method` argument in
[`seriate()`](https://michael.hahsler.net/seriation/reference/seriate.md).

Additional parameters can be passed on to
`criterion(x, order = NULL, method = NULL, force_loss = FALSE, ...)` as
the further arguments.

The measures reward different patterns: `ME` and `Cor_R` are merit
measures that reward large values being concentrated (anywhere for ME,
along the diagonal for Cor_R). The stress measures (`Moore_stress` and
`Neumann_stress`) are loss measures that reward neighboring values being
similar, whatever their size.

### Value differences weighted by rank differences

These criteria weight the values by the positions of the rows and
columns in the order.

#### Cor_R

Weighted correlation coefficient R: A measure of effectiveness
normalized between -1 and 1 (Deutsch and Martin, 1971).

**Details**

Developed as the Measure of Effectiveness for the Moment Ordering
Algorithm (Deutsch and Martin, 1971). R is a merit measure normalized so
that its value always lies in \\\[-1,1\]\\. For the special case of a
square matrix \\R=1\\ corresponds to only the main diagonal being
filled, \\R=0\\ to a random distribution of value throughout the array,
and \\R=-1\\ to the opposite diagonal only being filled.

**Note:** Cor_R rewards large values that lie along the main diagonal.
Since the values are used as weights, large entries away from the
diagonal lower R. It is therefore more specific than ME, which rewards
large values next to each other anywhere in the matrix.

**Properties**

- merit: TRUE
- optimized by: N/A

**Additional parameters**

no parameters

------------------------------------------------------------------------

### Graph-based

These criteria evaluate the neighbors of each value in the reordered
matrix (a grid graph).

#### ME

Measure of effectiveness (McCormick, 1972).

**Details**

The measure of effectiveness (ME) for matrix \\X\\ (McCormick, 1972) is
defined as

\\M(X) = 1/2 \sum\_{i=1}^{n} \sum\_{j=1}^{m}
x\_{i,j}(x\_{i,j-1}+x\_{i,j+1}+x\_{i-1,j}+x\_{i+1,j})\\

with, by convention

\\x\_{0,j}=x\_{m+1,j}=x\_{i,0}=x\_{i,n+1}=0.\\

ME is a merit measure, i.e. a higher ME indicates a better arrangement.

**Note:** ME rewards large values that are next to each other, anywhere
in the matrix (not only on the diagonal). It does not reward small
values being together.

Maximizing ME is the objective of the bond energy algorithm (BEA). ME is
not defined for matrices with negative values. `NA` is returned in this
case.

**Properties**

- merit: TRUE
- optimized by:
  [BEA](https://michael.hahsler.net/seriation/articles/seriation_methods_array.html#bea),
  [BEA_TSP](https://michael.hahsler.net/seriation/articles/seriation_methods_array.html#bea_tsp)

**Additional parameters**

no parameters

------------------------------------------------------------------------

#### Moore_stress

Stress criterion (Moore neighborhood) applied to the reordered matrix
(Niermann, 2005).

**Details**

Stress measures the conciseness of the presentation of a matrix/table
and can be seen as a purity function which compares the values in a
matrix/table with its neighbors. The stress measure used here is
computed as the sum of squared distances of each matrix entry from its
adjacent entries (Niermann, 2005).

\\L(X) = \sum\_{i=1}^n \sum\_{j=1}^m \sigma\_{ij}\\

The Moore neighborhood (`"Moore_stress"`) comprises the eight adjacent
entries. \\\sigma\_{ij} = \sum\_{k=\max(1,i-1)}^{\min(n,i+1)}
\sum\_{l=\max(1,j-1)}^{\min(m,j+1)} (x\_{ij} - x\_{kl})^2\\

**Note:** `"Moore_stress"` rewards smoothness: entries should have
values similar to their eight neighbors, whatever their size. A block of
small values has as little stress as a block of large values. This
differs from `"ME"` and `"Cor_R"`, which reward large values being
concentrated.

**Properties**

- merit: FALSE
- optimized by: N/A

**Additional parameters**

no parameters

------------------------------------------------------------------------

#### Neumann_stress

Stress criterion (Neumann neighborhood) applied to the reordered matrix
(Niermann, 2005).

**Details**

Stress measures the conciseness of the presentation of a matrix/table
and can be seen as a purity function which compares the values in a
matrix/table with its neighbors. The stress measure used here is
computed as the sum of squared distances of each matrix entry from its
adjacent entries (Niermann, 2005).

\\L(X) = \sum\_{i=1}^n \sum\_{j=1}^m \sigma\_{ij}\\

The Neumann neighborhood comprises the four adjacent entries.
\\\sigma\_{ij} = \sum\_{k=\max(1,i-1)}^{\min(n,i+1)} (x\_{ij} -
x\_{kj})^2 + \sum\_{l=\max(1,j-1)}^{\min(m,j+1)} (x\_{ij} - x\_{il})^2\\

Note that for the Neumann neighborhood (in comparison to the Moore
Neighborhood) the contribution of row and column permutations to stress
are independent and thus can be optimized independently.

**Note:** `"Neumann_stress"` rewards smoothness: entries should have
values similar to their four neighbors, whatever their size. A block of
small values has as little stress as a block of large values. This
differs from `"ME"` and `"Cor_R"`, which reward large values being
concentrated.

**Properties**

- merit: FALSE
- optimized by: N/A

**Additional parameters**

no parameters

------------------------------------------------------------------------

## References

Deutsch, Stephen B., and John J. Martin. 1971. “An Ordering Algorithm
for Analysis of Data Arrays.” *Operations Research* 19 (6): 1350–62.
<https://doi.org/10.1287/opre.19.6.1350>.

Hahsler, Michael, Kurt Hornik, and Christian Buchta. 2008. “Getting
Things in Order: An Introduction to the R Package Seriation.” *Journal
of Statistical Software* 25 (3): 1–34.
<https://doi.org/10.18637/jss.v025.i03>.

McCormick, William T., Paul J. Schweitzer, and Thomas W. White. 1972.
“Problem Decomposition and Data Reorganization by a Clustering
Technique.” *Operations Research* 20 (5): 993–1009.
<https://doi.org/10.1287/opre.20.5.993>.

Niermann, Stefan. 2005. “Optimizing the Ordering of Tables with
Evolutionary Computation.” *The American Statistician* 59 (1): 41–46.
<https://doi.org/10.1198/000313005X22770>.
