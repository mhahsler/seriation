# Distance Transformations for Cluster Tendency Assessment

Calculate dissimilarities between objects that make the cluster
structure easier to see in visualizations of clustering tendency like
[`VAT()`](https://michael.hahsler.net/seriation/reference/VAT.md),
[`iVAT()`](https://michael.hahsler.net/seriation/reference/VAT.md) and
[`copheneticVAT()`](https://michael.hahsler.net/seriation/reference/copheneticVAT.md).
All functions accept a [dist](https://rdrr.io/r/stats/dist.html) object
or a data set and return a [dist](https://rdrr.io/r/stats/dist.html)
object. They can be used with the argument `dist_measure` of
[`VAT()`](https://michael.hahsler.net/seriation/reference/VAT.md),
[`iVAT()`](https://michael.hahsler.net/seriation/reference/VAT.md),
[`profile_plot()`](https://michael.hahsler.net/seriation/reference/profile_plot.md),
[`order_plot()`](https://michael.hahsler.net/seriation/reference/order_plot.md),
[`dissplot()`](https://michael.hahsler.net/seriation/reference/dissplot.md)
and others.

## Usage

``` r
dist_path(x, dist_measure = "euclidean")

dist_gaussian_kernel(x, sigma = NULL, dist_measure = "euclidean")

dist_isolation_kernel(x, psi = 16, t = 200, dist_measure = "euclidean")

dist_snn(x, k, dist_measure = "euclidean")

dist_cophenetic(x, dist_measure = "euclidean", hclust_method = "single")

dist_cor(x)
```

## Arguments

- x:

  a `dist` object or a data set (a data matrix or a data.frame with
  objects as rows). For a data set, the distances between objects are
  calculated internally using `dist_measure`. Note that only objects of
  class [dist](https://rdrr.io/r/stats/dist.html) are interpreted as
  distances. If `x` is missing, the function returns a function of the
  data with the other arguments fixed, e.g., `dist_snn(k = 5)`. Use it
  as `dist_measure` in
  [`VAT()`](https://michael.hahsler.net/seriation/reference/VAT.md) and
  other plots so the dissimilarities are only calculated for the sampled
  objects, e.g., `VAT(x, dist_measure = dist_snn(k = 5))`.

- dist_measure:

  used only if `x` is a data matrix or a data.frame. Either the name of
  a distance measure supported by
  [`stats::dist()`](https://rdrr.io/r/stats/dist.html) (`"euclidean"`,
  `"maximum"`, `"manhattan"`, `"canberra"`, `"binary"` or `"minkowski"`;
  the data needs to be numeric) or a function that takes the data
  (matrix or data.frame, objects are rows) and returns a
  [dist](https://rdrr.io/r/stats/dist.html) object. Default is
  `"euclidean"`. See
  [`dissplot()`](https://michael.hahsler.net/seriation/reference/dissplot.md)
  for examples.

- sigma:

  bandwidth of the Gaussian kernel. The default `NULL` uses the median
  of the non-zero pairwise distances.

- psi:

  number of randomly sampled objects (cells) for each partition.

- t:

  number of random partitions.

- k:

  number of nearest neighbors used to find shared neighbors by
  `dist_snn()`. Needs to be smaller than the number of objects.

- hclust_method:

  the linkage method for hierarchical clustering used to calculate the
  cophenetic distances. Any method supported by
  [`stats::hclust()`](https://rdrr.io/r/stats/hclust.html) can be used.
  Default `"single"`.

## Value

A [dist](https://rdrr.io/r/stats/dist.html) object with the transformed
dissimilarities (the minimax path distances, the cophenetic distances,
or the kernel dissimilarities). The attribute `method` is set to the
type of distance (`"path"`, `"cophenetic"`, `"Gaussian kernel"`,
`"Isolation kernel"`, `"shared nearest neighbor"` or
`"correlation distance"`).

## Details

### Minimax path distance

`dist_path()` calculates the minimax path distance used by
[`iVAT()`](https://michael.hahsler.net/seriation/reference/VAT.md)
(Fischer and Buhmann, 2003; Havens and Bezdek, 2012). It is the minimum,
over all possible paths between two objects, of the maximum edge weight
along the path: \$\$d'\_{ij} = \min\_{p \in P\_{ij}} \max\_{1 \le h \<
\|p\|} d\_{p\[h\]p\[h+1\]},\$\$ where \\P\_{ij}\\ is the set of all
paths between objects \\i\\ and \\j\\. Two points in the same chain-like
cluster get a small distance, because every hop along the chain is
small. The same distance equals the largest edge on the path between
them in the minimum spanning tree. The transformation chains points in a
cluster of any shape together and makes the separation of clusters more
pronounced. An issue is that overlapping clusters and noise points can
be adversely affected by chaining. The calculation needs time that grows
with the cube of the number of objects.

The minimax path distance is the min-max counterpart of the maximum
capacity route problem (Hu, 1961), whose solutions also lie on a
spanning tree. It is used in machine learning as the minimax distance
(Kim and Choi, 2007).

### Cophenetic distance

`dist_cophenetic()` calculates the cophenetic distance of a hierarchical
clustering: the height at which two objects are first merged in the
dendrogram created by
[`stats::hclust()`](https://rdrr.io/r/stats/hclust.html) with the
linkage method `hclust_method`. It is used by
[`copheneticVAT()`](https://michael.hahsler.net/seriation/reference/copheneticVAT.md).

**Relationship between path and cophenetic distance:** With the default
`hclust_method = "single"`, the cophenetic distance is the minimax path
distance, so `dist_path(d)` is equal to
`cophenetic(hclust(d, method = "single"))`. This follows from the fact
that the single-linkage dendrogram can be obtained from the minimum
spanning tree (Gower and Ross, 1969). The iVAT image is therefore the
VAT-ordered single-linkage cophenetic distance matrix, and the clusters
shown are single-linkage clusters. Other linkage methods give a tradeoff
between detecting elongated clusters and suppressing noise, and
detecting spherical clusters that may overlap.

### Kernel dissimilarities

`dist_gaussian_kernel()` calculates the dissimilarity \\1 - K(x, y)\\
for the Gaussian kernel (Zhang et al, 2024) \$\$K(x, y) =
\exp\left(-\frac{d(x, y)^2}{2\sigma^2}\right),\$\$ where \\d(x, y)\\ is
the distance between the objects \\x\\ and \\y\\ and \\\sigma\\ is the
bandwidth of the kernel (argument `sigma`). Objects farther apart than
about \\\sigma\\ have a dissimilarity close to 1, which makes the
separation between clusters more pronounced. Since the transformation is
monotone in the distance, the MST order of the kernel dissimilarities is
the same as for the original distances, except for ties that are created
when the dissimilarities of distant objects reach 1 (see the discussion
of ties in
[`iVAT()`](https://michael.hahsler.net/seriation/reference/VAT.md)). The
overall visible structure stays the same and mostly the contrast of the
image changes.

`dist_isolation_kernel()` calculates the dissimilarity \\1 - K\_\psi(x,
y)\\ for the Isolation kernel (Ting et al, 2018; Zhang et al, 2024)
\$\$K\_\psi(x, y) = \frac{1}{t} \sum\_{k=1}^{t} \mathbb{1}\left(x, y
\text{ are in the same cell of partition } H_k\right),\$\$ where each of
the \\t\\ partitions \\H_k\\ is a Voronoi diagram created from a random
sample of \\\psi\\ objects (arguments `psi` and `t`). Cells are small in
dense regions and large in sparse regions. Therefore, objects in dense
clusters get a larger dissimilarity and objects in sparse clusters a
smaller dissimilarity than with the Euclidean distance. This helps with
clusters of different density. In contrast to the Gaussian kernel, it is
not a monotone transformation of the distances and can change the MST
order and the structure shown. Since the partitions are random, use
[`set.seed()`](https://rdrr.io/r/base/Random.html) for reproducible
results. The calculation needs time in \\O(n^2 t)\\ and works with any
[dist](https://rdrr.io/r/stats/dist.html) object, since only the
distances to the sampled objects are used.

`dist_snn()` calculates a shared nearest neighbor (SNN) dissimilarity
(Jarvis and Patrick, 1973; Ertoez et al, 2003). The SNN similarity of
two objects is the number \\s\\ of objects that are among the `k`
nearest neighbors of both objects (an object is not its own neighbor).
The dissimilarity is \\1 - s/k\\, so it is 0 if both objects have the
same neighbors and 1 if they share none. It depends on neighborhoods and
not on the size of the distances. Therefore, clusters with different
densities look alike, and it helps in high-dimensional data. The
dissimilarity can take only `k + 1` different values and all pairs of
objects that do not share neighbors, including objects in different
clusters, get the maximum dissimilarity 1. This leads to many ties (see
[`iVAT()`](https://michael.hahsler.net/seriation/reference/VAT.md)), and
`k` needs to be large enough to connect the objects within each cluster
(about the size of the smallest cluster to be found). Nearest neighbors
are found using the given distances. Ties are broken by object id. The
calculation needs time in \\O(n^2 \log n)\\ and works with any
[dist](https://rdrr.io/r/stats/dist.html) object.

### Correlation distance

`dist_cor()` calculates the dissimilarity \\\sqrt{2(1 - r)}\\ between
objects (rows), where \\r\\ is the Pearson correlation between the
values of two objects. Objects with similar profiles (the same
up-and-down pattern across the variables, independent of the mean and
the scale) have a small dissimilarity. The dissimilarity is a metric (it
is proportional to the Euclidean distance between the standardized
objects). It needs a data set (a data matrix or a data.frame with
numeric values) since correlations cannot be calculated from distances
(`dist_measure` is not used). Objects with constant values have no
correlation and are not allowed. It can be used as `dist_measure` (e.g.,
in
[`hmap_dist()`](https://michael.hahsler.net/seriation/reference/hmap.md)),
where the correlation of the rows and the columns is used.

## References

Fischer, B. and J.M. Buhmann (2003): Path-Based Clustering for Grouping
of Smooth Curves and Texture Segmentation, *IEEE Transactions on Pattern
Analysis and Machine Intelligence,* **25**(4), 513–518.
[doi:10.1109/TPAMI.2003.1190577](https://doi.org/10.1109/TPAMI.2003.1190577)

Gower, J.C. and G.J.S. Ross (1969): Minimum Spanning Trees and Single
Linkage Cluster Analysis, *Journal of the Royal Statistical Society,
Series C (Applied Statistics),* **18**(1), 54–64.
[doi:10.2307/2346439](https://doi.org/10.2307/2346439)

Havens, T.C. and Bezdek, J.C. (2012): An Efficient Formulation of the
Improved Visual Assessment of Cluster Tendency (iVAT) Algorithm, *IEEE
Transactions on Knowledge and Data Engineering,* **24**(5), 813–822.

Hu, T.C. (1961): The Maximum Capacity Route Problem, *Operations
Research,* **9**(6), 898–900.
[doi:10.1287/opre.9.6.898](https://doi.org/10.1287/opre.9.6.898)

Kim, K.-H. and S. Choi (2007): Neighbor Search with Global Geometry: A
Minimax Message Passing Algorithm, *Proceedings of the 24th
International Conference on Machine Learning (ICML 2007),* 401–408.
[doi:10.1145/1273496.1273547](https://doi.org/10.1145/1273496.1273547)

Ertoez, L., M. Steinbach, and V. Kumar (2003): Finding Clusters of
Different Sizes, Shapes, and Densities in Noisy, High Dimensional Data,
*Proceedings of the 2003 SIAM International Conference on Data Mining
(SDM),* 47–58.

Jarvis, R.A. and E.A. Patrick (1973): Clustering Using a Similarity
Measure Based on Shared Near Neighbors, *IEEE Transactions on
Computers,* **C-22**(11), 1025–1034.

Ting, K.M., Y. Zhu and Z.-H. Zhou (2018): Isolation Kernel and Its
Effect on SVM, *Proceedings of the 24th ACM SIGKDD International
Conference on Knowledge Discovery & Data Mining (KDD '18),* 2329–2337.
[doi:10.1145/3219819.3219990](https://doi.org/10.1145/3219819.3219990)

Zhang, B., Y. Zhu, Y. Cao, S. Rajasegarar, G. Li and G. Liu (2024):
Kernel-based iVAT with adaptive cluster extraction, *Knowledge and
Information Systems,* **66**, 7057–7076.
[doi:10.1007/s10115-024-02189-1](https://doi.org/10.1007/s10115-024-02189-1)

## See also

[`VAT()`](https://michael.hahsler.net/seriation/reference/VAT.md),
[`iVAT()`](https://michael.hahsler.net/seriation/reference/VAT.md),
[`copheneticVAT()`](https://michael.hahsler.net/seriation/reference/copheneticVAT.md),
[`dissplot()`](https://michael.hahsler.net/seriation/reference/dissplot.md)

## Author

Michael Hahsler

## Examples

``` r
set.seed(2)

## lines data set from Havens and Bezdek (2011)
x <- create_lines_data(250)
d <- dist(x)

## minimax path distance: the distances within each line become small
pd <- dist_path(d)
pimage(pd, order = "MST_VAT", main = "Minimax path distance")


## data can be used directly. This is the same as iVAT().
iVAT(x, main = "iVAT for Lines")

VAT(x, dist_measure = dist_path)


## the cophenetic distance for single linkage is the path distance
all.equal(c(dist_cophenetic(d)), c(pd))
#> [1] TRUE
pimage(dist_cophenetic(x, hclust_method = "average"), order = "OLO_single",
  main = "Cophenetic distance (average linkage)")


# this is the upper triangle of the copheneticVAT plot
copheneticVAT(x)


## Gaussian kernel dissimilarity (same order, different contrast)
iVAT(x, dist_measure = function(x) dist_gaussian_kernel(x, sigma = .3),
  main = "iVAT with Gaussian kernel")


## Isolation kernel dissimilarity (data-dependent, changes the order)
iVAT(x, dist_measure = function(x) dist_isolation_kernel(x, psi = 32),
  main = "iVAT with Isolation kernel")


## Correlation distance: rows with similar profiles are close
data("Wood")
pimage(dist_cor(Wood), order = "OLO", main = "Correlation distance")

hmap_dist(Wood, dist_measure = dist_cor)


## Shared nearest neighbor dissimilarity (k is about the cluster size)
iVAT(x, dist_measure = function(x) dist_snn(x, k = 30),
  main = "iVAT with shared nearest neighbors")
```
