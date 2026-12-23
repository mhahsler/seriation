# Seriation Criteria for Dissimilarity Data (dist)

This document contains the seriation criteria for judging the quality of
permutations of dissimilarity data (`dist` objects) implemented in the R
package **seriation** ([Hahsler et al.
2008](#ref-seriation:Hahsler+Hornik:2008)). The criteria for data
matrices, tables and data.frames are listed in [Seriation Criteria for
Data
Matrices](https://michael.hahsler.net/seriation/articles/seriation_criteria_array.md).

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

### Anti-Robinson Structure

These criteria measure how close the reordered dissimilarity matrix is
to an anti-Robinson form, i.e., values increase when moving away from
the diagonal.

#### AR_events

Anti-Robinson events: The number of violations of the anti-Robinson form
(Chen, 2002).

**Details**

`"AR_events"` counts the number of violations of the anti-Robinson form
called *anti-Robinson events*. \\L(D) = \sum\_{i=1}^n \sum\_{i\<k\<j}
f(d\_{ik}, d\_{ij}) + \sum\_{i\<k\<j} f(d\_{kj}, d\_{ij})\\

with \\f(z, y) = I(z, y) = 1 \\ \text{if}\\ z \< y\\ \text{and}\\ 0 \\
\text{otherwise,}\\

where \\I(.)\\ is an indicator function returning 1 only for violations.

**Properties**

- merit: FALSE
- optimized by: N/A

**Additional parameters**

no parameters

------------------------------------------------------------------------

#### AR_deviations

Anti-Robinson deviations: The number of violations of the anti-Robinson
form weighted by the deviation (Chen, 2002).

**Details**

`"AR_deviations"` is a weighted version of AR-events to evaluate the
number and magnitude of violations of the anti-Robinson form. \\L(D) =
\sum\_{i=1}^n \sum\_{i\<k\<j} f(d\_{ik}, d\_{ij}) + \sum\_{i\<k\<j}
f(d\_{kj}, d\_{ij})\\

with \\f(z, y) = \|y-z\|I(z, y),\\

where \\I(.)\\ is an indicator function returning 1 only for violations.

**Properties**

- merit: FALSE
- optimized by: N/A

**Additional parameters**

no parameters

------------------------------------------------------------------------

#### RGAR

Relative generalized anti-Robinson events: Counts Anti-Robinson events
in a variable band of size w around the main diagonal and normalizes by
the maximum of possible events (Tien et al, 2008).

**Details**

Counts Anti-Robinson events in a variable band (window specified by `w`
defaults to the maximum of \\n-1\\) around the main diagonal and
normalizes by the maximum of possible events (Tien et al, 2008).

\\L(D) = 1/m \sum\_{i=1}^n \sum\_{(i-w)\le j\<k\<i} I(d\_{ij} \<
d\_{ik}) + \sum\_{i\<j\<k\le(i+w))} I(d\_{ij} \> d\_{ik})\\

where \\m=(2/3-n)w + nw^2 - 2/3 w^3\\, the maximal number of possible
anti-Robinson events in the window. The window size \\w\\ represents the
number of neighboring objects (number of entries from the diagonal of
the distance matrix) that are considered. The window size is \\2 \le w
\< n\\, where smaller values result in focusing on the local structure
while larger values look at the global structure.

**Properties**

- merit: FALSE
- optimized by: N/A

**Additional parameters**

|  | default | help |
|:---|:---|:---|
| w | NULL | window size. Default is to use a pct of 100% of n |
| pct | 100 | specify w as a percentage of n in (0,100\] |
| relative | TRUE | set to FALSE to get the GAR, i.e., the absolute number of AR events in the window. |

------------------------------------------------------------------------

#### BAR

Banded Anti-Robinson form criterion: Measure for closeness to the
anti-Robinson form in a band of size b (Earle and Hurley, 2015).

**Details**

Simplified measure for closeness to the anti-Robinson form in a band of
size \\b\\ with \\1 \<= b \< n\\ around the diagonal (Earle and Hurley,
2015).

\\L(D) = \sum\_{\|i-j\|\<=b} (b+1-\|i-j\|) d\_{ij}\\

For \\b = 1\\ the measure reduces to the Hamiltonian path length. For
\\b = n-1\\ the measure is equivalent to ARc (see
[`register_DendSer()`](https://michael.hahsler.net/seriation/reference/register_DendSer.md)).

**Properties**

- merit: FALSE
- optimized by:
  [QAP_BAR](https://michael.hahsler.net/seriation/articles/seriation_methods_dist.html#qap_bar),
  [DendSer_BAR](https://michael.hahsler.net/seriation/articles/seriation_methods_dist.html#dendser_bar)

**Additional parameters**

|     | default | help                                     |
|:----|:--------|:-----------------------------------------|
| b   | NULL    | band size defaults to a band of 20% of n |

------------------------------------------------------------------------

#### ARc

Anti-Robinson form cost (Earle and Hurley, 2015).

**Properties**

- merit: FALSE
- optimized by:
  [DendSer_ARc](https://michael.hahsler.net/seriation/articles/seriation_methods_dist.html#dendser_arc)
- registered by: register_DendSer()

**Additional parameters**

no parameters

------------------------------------------------------------------------

#### Gradient_raw

Gradient measure: Evaluates how well distances increase when moving away
from the diagonal of the distance matrix (Hubert et al, 2001).

**Details**

A symmetric dissimilarity matrix where the values in all rows and
columns only increase when moving away from the main diagonal is called
a perfect *anti-Robinson matrix* (Robinson 1951). A suitable merit
measure which quantifies the divergence of a matrix from the
anti-Robinson form is

\\M(D) = \sum\_{i=1}^n \sum\_{i\<k\<j} f(d\_{ij}, d\_{ik}) +
\sum\_{i\<k\<j} f(d\_{ij}, d\_{kj})\\

where \\f(.,.)\\ is a function which defines how a violation or
satisfaction of a gradient condition for an object triple (\\O_i, O_k,
O_j\\) is counted. Hubert et al (2001). `"Gradient_raw"` uses:

\\f(z,y) = sign(y-z) = +1 \\ \text{if}\\ z \< y;\\ 0\\ \text{if}\\ z =
y; \\ \text{and}\\ -1 \\ \text{if}\\ z \> y.\\

It results in the raw number of triples satisfying the gradient
constraints minus triples which violate the constraints.

**Properties**

- merit: TRUE
- optimized by:
  [BBURCG](https://michael.hahsler.net/seriation/articles/seriation_methods_dist.html#bburcg)

**Additional parameters**

no parameters

------------------------------------------------------------------------

#### Gradient_weighted

Gradient measure (weighted): Evaluates how well distances increase when
moving away from the diagonal of the distance matrix (Hubert et al,
2001).

**Details**

A symmetric dissimilarity matrix where the values in all rows and
columns only increase when moving away from the main diagonal is called
a perfect *anti-Robinson matrix* (Robinson 1951). A suitable merit
measure which quantifies the divergence of a matrix from the
anti-Robinson form is

\\M(D) = \sum\_{i=1}^n \sum\_{i\<k\<j} f(d\_{ij}, d\_{ik}) +
\sum\_{i\<k\<j} f(d\_{ij}, d\_{kj})\\

where \\f(.,.)\\ is a function which defines how a violation or
satisfaction of a gradient condition for an object triple (\\O_i, O_k,
O_j\\) is counted. Hubert et al (2001). `"Gradient_weighted"` uses:

\\f(z,y) = \|y-z\| sign(y-z) = y-z\\

It weights each satisfaction or violation by its magnitude given by the
absolute difference between the values.

**Properties**

- merit: TRUE
- optimized by:
  [BBWRCG](https://michael.hahsler.net/seriation/articles/seriation_methods_dist.html#bbwrcg)

**Additional parameters**

no parameters

------------------------------------------------------------------------

### Value differences weighted by rank differences

These criteria weight the dissimilarities (or their differences) by the
rank differences of the objects in the order. Similar objects should be
close to each other in the order.

#### LS

Linear Seriation Criterion: Weights the distances with the absolute rank
differences (Hubert and Schultz, 1976).

**Details**

Weights the distances with the absolute rank differences (Hubert and
Schultz, 1976).

\\L(D) = \sum\_{i,j=1}^n d(i,j) \|i-j\|\\

**Properties**

- merit: TRUE
- optimized by:
  [ARSA](https://michael.hahsler.net/seriation/articles/seriation_methods_dist.html#arsa),
  [QAP_LS](https://michael.hahsler.net/seriation/articles/seriation_methods_dist.html#qap_ls)

**Additional parameters**

no parameters

------------------------------------------------------------------------

#### 2SUM

2-Sum Criterion: The 2-Sum loss criterion multiplies the similarity
between objects with the squared rank differences (Barnard, Pothen and
Simon, 1993).

**Details**

The 2-Sum loss criterion multiplies the similarity between objects with
the squared rank differences (Barnard, Pothen and Simon, 1993).

\\L(D) = \sum\_{i,j=1}^n 1/(1+d(i,j)) (i-j)^2,\\

where \\s(i,j) = 1/(1+d(i,j))\\ represents the similarity between
objects \\i\\ and \\j\\.

**Properties**

- merit: FALSE
- optimized by:
  [QAP_2SUM](https://michael.hahsler.net/seriation/articles/seriation_methods_dist.html#qap_2sum),
  [Spectral](https://michael.hahsler.net/seriation/articles/seriation_methods_dist.html#spectral),
  [Spectral_norm](https://michael.hahsler.net/seriation/articles/seriation_methods_dist.html#spectral_norm)

**Additional parameters**

no parameters

------------------------------------------------------------------------

#### Inertia

Inertia criterion: Measures the moment of the inertia of dissimilarity
values around the diagonal of the distance matrix (Caraux and Pinloche,
2005).

**Details**

Measures the moment of the inertia of dissimilarity values around the
diagonal as

\\M(D) = \sum\_{i=1}^n \sum\_{j=1}^n d(i,j)\|i-j\|^2\\

\\\|i-j\|\\ is used as a measure for the distance to the diagonal and
\\d(i,j)\\ gives the weight (Caraux and Pinloche, 2005). This criterion
gives higher weight to values farther away from the diagonal. It
increases with quality.

**Properties**

- merit: TRUE
- optimized by:
  [QAP_Inertia](https://michael.hahsler.net/seriation/articles/seriation_methods_dist.html#qap_inertia)

**Additional parameters**

no parameters

------------------------------------------------------------------------

#### Least_squares

Least squares criterion: The sum of squared differences between
distances and the rank differences (Caraux and Pinloche, 2005).

**Details**

The sum of squared differences between distances and the rank
differences (Caraux and Pinloche, 2005): \\L(D) = \sum\_{i=1}^n
\sum\_{j=1}^n (d(i,j) - \|i-j\|)^2,\\ where \\d(i,j)\\ is an element of
the dissimilarity matrix \\D\\ and \\\|i-j\|\\ is the rank difference
between the objects.

Note that if Euclidean distance is used to calculate \\D\\ from a data
matrix \\X\\, the order of the elements in \\X\\ by projecting them on
the first principal component of \\X\\ minimizes this criterion. The
least squares criterion is related to *unidimensional scaling.*

**Properties**

- merit: FALSE
- optimized by: N/A

**Additional parameters**

no parameters

------------------------------------------------------------------------

#### Rho

Absolute value of the Spearman rank correlation between original
distances and rank differences of the order.

**Details**

The absolute value of the Spearman rank correlation between the original
distances and the rank differences in the order. The absolute value is
taken because a reverse order is equivalent.

**Properties**

- merit: TRUE
- optimized by: N/A

**Additional parameters**

no parameters

------------------------------------------------------------------------

### Graph-based

These criteria evaluate the path through the objects given by the order
or the neighbors of a value in the reordered matrix.

#### Path_length

Hamiltonian path length: Sum of distances by following the permutation
(Caraux and Pinloche, 2005).

**Details**

The order of the objects in a dissimilarity matrix corresponds to a path
through a graph where each node represents an object and is visited
exactly once, i.e., a Hamilton path. The length of the path is defined
as the sum of the edge weights, i.e., dissimilarities (Caraux and
Pinloche, 2005).

\\L(D) = \sum\_{i=1}^{n-1} d\_{i,i+1}\\

The length of the Hamiltonian path is equal to the value of the minimal
span loss function (as used by Chen 2002). Both notions are related to
the *traveling salesperson problem (TSP).*

If `order` is not unique or there are non-finite distance values `NA` is
returned.

**Properties**

- merit: FALSE
- optimized by:
  [TSP](https://michael.hahsler.net/seriation/articles/seriation_methods_dist.html#tsp),
  [GW](https://michael.hahsler.net/seriation/articles/seriation_methods_dist.html#gw),
  [GW_single](https://michael.hahsler.net/seriation/articles/seriation_methods_dist.html#gw_single),
  [GW_average](https://michael.hahsler.net/seriation/articles/seriation_methods_dist.html#gw_average),
  [GW_complete](https://michael.hahsler.net/seriation/articles/seriation_methods_dist.html#gw_complete),
  [GW_ward](https://michael.hahsler.net/seriation/articles/seriation_methods_dist.html#gw_ward),
  [OLO](https://michael.hahsler.net/seriation/articles/seriation_methods_dist.html#olo),
  [OLO_single](https://michael.hahsler.net/seriation/articles/seriation_methods_dist.html#olo_single),
  [OLO_average](https://michael.hahsler.net/seriation/articles/seriation_methods_dist.html#olo_average),
  [OLO_complete](https://michael.hahsler.net/seriation/articles/seriation_methods_dist.html#olo_complete),
  [OLO_ward](https://michael.hahsler.net/seriation/articles/seriation_methods_dist.html#olo_ward),
  [DendSer_PL](https://michael.hahsler.net/seriation/articles/seriation_methods_dist.html#dendser_pl)

**Additional parameters**

no parameters

------------------------------------------------------------------------

#### Lazy_path_length

Lazy path length: A weighted version of the Hamiltonian path criterion
where later distances are less important (Earle and Hurley, 2015).

**Details**

A weighted version of the Hamiltonian path criterion. This loss function
postpones larger distances to later in the order (i.e., a lazy traveling
salesperson).

\\L(D) = \sum\_{i=1}^{n-1} (n-i) d\_{i,i+1}\\

Earle and Hurley (2015) proposed this criterion for reordering in
visualizations to concentrate on closer objects first.

**Properties**

- merit: FALSE
- optimized by:
  [DendSer_LPL](https://michael.hahsler.net/seriation/articles/seriation_methods_dist.html#dendser_lpl)

**Additional parameters**

no parameters

------------------------------------------------------------------------

#### ME

Measure of effectiveness applied to the reordered similarity matrix
(McCormick, 1972).

**Details**

The Measure of effectiveness is defined on matrices and evaluates if
entries with large values are placed close to each other. The
dissimilarity matrix is converted into a similarity matrix using

\\S = 1/(1+D).\\

**Properties**

- merit: TRUE
- optimized by:
  [BEA](https://michael.hahsler.net/seriation/articles/seriation_methods_array.html#bea),
  [BEA_TSP](https://michael.hahsler.net/seriation/articles/seriation_methods_array.html#bea_tsp)

**Additional parameters**

no parameters

------------------------------------------------------------------------

#### Moore_stress

Stress criterion (Moore neighborhood) applied to the reordered
similarity matrix (Niermann, 2005).

**Details**

Matrix measures are defined on general matrices. The dissimilarity
matrix is converted into a similarity matrix using

\\S = 1/(1+D).\\

**Note:** Similarities are not necessary, but the converion reduces the
dominance if large distances (e.g., outliers) in the raw distances and
therefore focuses more on local order.

**Properties**

- merit: FALSE
- optimized by: N/A

**Additional parameters**

no parameters

------------------------------------------------------------------------

#### Neumann_stress

Stress criterion (Neumann neighborhood) applied to the reordered
similarity matrix (Niermann, 2005).

**Details**

Matrix measures are defined on general matrices. The dissimilarity
matrix is converted into a similarity matrix using

\\S = 1/(1+D).\\

**Note:** Similarities are not necessary, but the converion reduces the
dominance if large distances (e.g., outliers) in the raw distances and
therefore focuses more on local order.

**Properties**

- merit: FALSE
- optimized by: N/A

**Additional parameters**

no parameters

------------------------------------------------------------------------

### Other criteria

#### MDS_stress

Normalized stress of a configuration given by a seriation order

**Properties**

- merit: FALSE
- optimized by:
  [MDS](https://michael.hahsler.net/seriation/articles/seriation_methods_dist.html#mds),
  [isoMDS](https://michael.hahsler.net/seriation/articles/seriation_methods_dist.html#isomds),
  [Sammon_mapping](https://michael.hahsler.net/seriation/articles/seriation_methods_dist.html#sammon_mapping)

**Additional parameters**

|  | default | help |
|:---|:---|:---|
| warn | FALSE | produce a warning if the 1D MDS fit does not preserve the given order (see ? seriation::uniscale). |

------------------------------------------------------------------------

#### smacof_stress0

Stress0 calculated for different transformation types from package
smacof.

**Properties**

- merit: FALSE
- optimized by:
  [MDS_smacof](https://michael.hahsler.net/seriation/articles/seriation_methods_dist.html#mds_smacof)
- registered by: register_smacof()

**Additional parameters**

|  | default | help |
|:---|:---|:---|
| type | “ratio” | MDS type (see ? smacof::stress0) |
| warn | FALSE | produce a warning if the 1D MDS fit does not preserve the given order (see ? seriation::uniscale). |
| more | NA | more arguments are passed on to smacof::stress0. |

------------------------------------------------------------------------

## References

Barnard, S. T., A. Pothen, and H. D. Simon. 1993. “A Spectral Algorithm
for Envelope Reduction of Sparse Matrices.” *Proceedings of the 1993
ACM/IEEE Conference on Supercomputing* (New York, NY, USA),
Supercomputing ’93, 493–502. <https://doi.org/10.1145/169627.169790>.

Caraux, G., and S. Pinloche. 2005. “Permutmatrix: A Graphical
Environment to Arrange Gene Expression Profiles in Optimal Linear
Order.” *Bioinformatics* 21 (7): 1280–81.
<https://doi.org/10.1093/bioinformatics/bti141>.

Chen, Chun-Houh. 2002. “Generalized Association Plots: Information
Visualization via Iteratively Generated Correlation Matrices.”
*Statistica Sinica* 12 (1): 7–29.

Earle, Denise, and Catherine B. Hurley. 2015. “Advances in Dendrogram
Seriation for Application to Visualization.” *Journal of Computational
and Graphical Statistics* 24 (1): 1–25.
<https://doi.org/10.1080/10618600.2013.874295>.

Hahsler, Michael. 2017. “An Experimental Comparison of Seriation Methods
for One-Mode Two-Way Data.” *European Journal of Operational Research*
257: 133–43. <https://doi.org/10.1016/j.ejor.2016.08.066>.

Hahsler, Michael, Kurt Hornik, and Christian Buchta. 2008. “Getting
Things in Order: An Introduction to the R Package Seriation.” *Journal
of Statistical Software* 25 (3): 1–34.
<https://doi.org/10.18637/jss.v025.i03>.

Hubert, Lawrence, Phipps Arabie, and Jacqueline Meulman. 2001.
*Combinatorial Data Analysis: Optimization by Dynamic Programming*.
Society for Industrial Mathematics.
<https://doi.org/10.1137/1.9780898718553>.

Hubert, Lawrence, and James Schultz. 1976. “Quadratic Assignment as a
General Data Analysis Strategy.” *British Journal of Mathematical and
Statistical Psychology* 29 (2): 190–241.
<https://doi.org/10.1111/j.2044-8317.1976.tb00714.x>.

McCormick, William T., Paul J. Schweitzer, and Thomas W. White. 1972.
“Problem Decomposition and Data Reorganization by a Clustering
Technique.” *Operations Research* 20 (5): 993–1009.
<https://doi.org/10.1287/opre.20.5.993>.

Niermann, Stefan. 2005. “Optimizing the Ordering of Tables with
Evolutionary Computation.” *The American Statistician* 59 (1): 41–46.
<https://doi.org/10.1198/000313005X22770>.

Robinson, W. S. 1951. “A Method for Chronologically Ordering
Archaeological Deposits.” *American Antiquity* 16: 293–301.
<https://doi.org/10.2307/276978>.

Tien, Yin-Jing, Yun-Shien Lee, Han-Ming Wu, and Chun-Houh Chen. 2008.
“Methods for Simultaneously Identifying Coherent Local Clusters with
Smooth Global Patterns in Gene Expression Profiles.” *BMC
Bioinformatics* 9: 155. <https://doi.org/10.1186/1471-2105-9-155>.
