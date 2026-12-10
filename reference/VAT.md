# Visual Analysis for Cluster Tendency Assessment (VAT/iVAT)

Implements Visual Analysis for Cluster Tendency Assessment (VAT; Bezdek
and Hathaway, 2002) and Improved Visual Analysis for Cluster Tendency
Assessment (iVAT; Wang et al, 2010).

## Usage

``` r
VAT(
  x,
  upper_tri = TRUE,
  lower_tri = TRUE,
  sample = 1000,
  dist_measure = "euclidean",
  main = "VAT plot",
  ...
)

iVAT(
  x,
  upper_tri = TRUE,
  lower_tri = TRUE,
  sample = 1000,
  dist_measure = "euclidean",
  main = "iVAT plot",
  ...
)

path_dist(x, dist_measure = "euclidean")

gaussian_kernel_dist(x, sigma = NULL, dist_measure = "euclidean")

isolation_kernel_dist(x, psi = 16, t = 200, dist_measure = "euclidean")

ggVAT(
  x,
  upper_tri = TRUE,
  lower_tri = TRUE,
  sample = 1000,
  dist_measure = "euclidean",
  ...
)

ggiVAT(
  x,
  upper_tri = TRUE,
  lower_tri = TRUE,
  sample = 1000,
  dist_measure = "euclidean",
  ...
)
```

## Arguments

- x:

  a `dist` object or a data set (a data matrix or a data.frame with
  objects as rows). For a data set, the distances between objects are
  calculated internally using `dist_measure` (after sampling, see
  `sample`). Note that only objects of class
  [dist](https://rdrr.io/r/stats/dist.html) are interpreted as
  distances.

- upper_tri, lower_tri:

  a logical indicating whether to show the upper or lower triangle of
  the VAT matrix.

- sample:

  `NULL` or a single integer. If `x` contains more than `sample` objects
  (rows for data), then a random sample of `sample` objects is drawn and
  used instead of all objects. This keeps the runtime and the size of
  the plot manageable for large data sets. This is especially important
  for `iVAT()` and `ggiVAT()` since calculating path distances needs
  time that grows with the cube of the number of objects. A message is
  shown when a sample is used. Use
  [`set.seed()`](https://rdrr.io/r/base/Random.html) for reproducible
  samples or `NULL` to always use all objects.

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

- main:

  title of the plot created by `VAT()` and `iVAT()`. The ggplot2
  versions have no `main` argument: add a title with
  [`ggplot2::labs()`](https://ggplot2.tidyverse.org/reference/labs.html).

- ...:

  further arguments are passed on to
  [`pimage`](https://michael.hahsler.net/seriation/reference/pimage.md)
  for the regular plots and
  [`ggpimage`](https://michael.hahsler.net/seriation/reference/pimage.md)
  for the ggplot2 plots.

- sigma:

  bandwidth of the Gaussian kernel. The default `NULL` uses the median
  of the non-zero pairwise distances.

- psi:

  number of randomly sampled objects (cells) for each partition.

- t:

  number of random partitions.

## Value

`VAT()` and `iVAT()` return invisibly a list with the elements `order`
(the order shown as indices of the used objects, a
[ser_permutation_vector](https://michael.hahsler.net/seriation/reference/ser_permutation_vector.md)
(the object labels are its names and
[`get_method()`](https://michael.hahsler.net/seriation/reference/ser_permutation_vector.md)
gives the seriation method)), `sample` (the row numbers of the objects
in `x` that were used, so `sample[order]` is the order in terms of the
rows of `x`; all rows if no sample is used), and `dist` (the
[dist](https://rdrr.io/r/stats/dist.html) object of the used objects in
their original order; for `iVAT()` this element is called `path_dist`
and contains the minimax path distances). `ggVAT()` and `ggiVAT()`
return a
[`ggplot2::ggplot()`](https://ggplot2.tidyverse.org/reference/ggplot.html)
object. `path_dist()` returns a
[dist](https://rdrr.io/r/stats/dist.html) object with the minimax path
distances. `gaussian_kernel_dist()` and `isolation_kernel_dist()` return
a [dist](https://rdrr.io/r/stats/dist.html) object with the kernel
dissimilarities.

## Details

### VAT

VAT sorts a dissimilarity matrix using a Prim’s minimum spanning tree
(MST) algorithm and reorders points (rows and columns) using the order
in which data points are added to the tree. This order keeps closely
clustered points together, since once the tree enters a tight group of
points, the shortest remaining distances are all to other members of
that same group. Prim’s algorithm exhausts every point inside that
cluster before it is forced to take a large jump across empty space to
reach the next cluster. Therefore, VAT groups nearby points together and
clusters appear as dark square blocks along the main diagonal when the
reordered distance matrix is plotted.

The order used by VAT is available as the seriation method `"MST_VAT"`
(`seriate(d, method = "MST_VAT")`, alias `"VAT"`, see
[`seriate()`](https://michael.hahsler.net/seriation/reference/seriate.md)).
The method `"MST_OPTICS"` is the same algorithm with the starting object
and tie-breaking of OPTICS. The methods are named after the minimum
spanning tree that creates the order, while `VAT()` is the plot that
shows the reordered dissimilarity matrix.

The MST order can also be visualized in 1D with
[`profile_plot()`](https://michael.hahsler.net/seriation/reference/profile_plot.md).
The profile shows the weights of the MST edges in the order they are
added by Prim's algorithm, so cluster borders appear as spikes.
[`order_plot()`](https://michael.hahsler.net/seriation/reference/order_plot.md)
shows the order as a path through a 2D projection of the data.

### iVAT

iVAT uses `path_dist()` to redefine the distance between two objects by
the minimax (bottleneck) path distance (Fischer et al, 2001; Havens and
Bezdek, 2012). It is the minimum, over all possible paths between the
two objects, of the maximum edge weight along the path: \$\$d'\_{ij} =
\min\_{p \in P\_{ij}} \max\_{1 \le h \< \|p\|} d\_{p\[h\]p\[h+1\]},\$\$
where \\P\_{ij}\\ is the set of all paths between objects \\i\\ and
\\j\\. Two points in the same chain-like cluster get a small distance,
because every hop along the chain is small. The same distance equals the
largest edge on the path between them in the minimum spanning tree.

`iVAT()` orders the objects with the VAT order (see above) of the
transformed distances `path_dist(d)`, so the order can differ from the
order used by `VAT()` for the original distances. The reason is ties:
all objects that are connected through the same largest MST edge get
exactly the same path distance, so the transformed distances contain
many equal values (for single-linkage, they form an ultrametric). Prim's
algorithm has to break these ties, by default using the smallest object
index, instead of using the differences between the original distances.
This changes the order of objects within a cluster and may change the
sequence in which clusters are shown. The overall visible structure of
the image stays the same: The clusters (single-linkage clusters at every
level) are still shown as contiguous dark blocks along the diagonal with
the same sizes and the same distances between them, because Prim's
algorithm always finishes a group of objects before it leaves it,
whatever the tie-breaking. The transformation just makes the block
structure more visible. The transformation chains points in a cluster of
any shape together and makes the separation of clusters more pronounced.
An issue is that overlapping clusters and noise points can be adversely
affected by chaining.

**Relationship to single-linkage clustering:** The minimax path distance
is the cophenetic distance of single-linkage hierarchical clustering.
That is, the height at which two objects are first merged in the
dendrogram created by `hclust(d, method = "single")` is their minimax
path distance, so `path_dist(d)` is equal to
`cophenetic(hclust(d, method = "single"))`, which is also available as
[`cophenetic_dist()`](https://michael.hahsler.net/seriation/reference/copheneticVAT.md).
This follows from the fact that the single-linkage dendrogram can be
obtained from the minimum spanning tree (Gower and Ross, 1969). The iVAT
image is therefore the VAT-ordered single-linkage cophenetic distance
matrix, and the clusters shown are single-linkage clusters. The minimax
path distance is also known as the bottleneck distance (Hu, 1961) and is
used in machine learning as the minimax distance (Kim and Choi, 2007).

### Kernel dissimilarities

`gaussian_kernel_dist()` calculates the dissimilarity \\1 - K(x, y)\\
for the Gaussian kernel (Zhang et al, 2024) \$\$K(x, y) =
\exp\left(-\frac{d(x, y)^2}{2\sigma^2}\right),\$\$ where \\d(x, y)\\ is
the distance between the objects \\x\\ and \\y\\ and \\\sigma\\ is the
bandwidth of the kernel (argument `sigma`). Objects farther apart than
about \\\sigma\\ have a dissimilarity close to 1, which makes the
separation between clusters more pronounced. Since the transformation is
monotone in the distance, the MST order of the kernel dissimilarities is
the same as for the original distances, except for ties that are created
when the dissimilarities of distant objects reach 1 (see the discussion
of ties for iVAT above). The overall visible structure stays the same
and mostly the contrast of the image changes. Use it with the argument
`dist_measure`, e.g.,
`iVAT(x, dist_measure = function(x) gaussian_kernel_dist(x, sigma = 0.5))`.

`isolation_kernel_dist()` calculates the dissimilarity \\1 - K\_\psi(x,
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

A related visualization of clustering tendency is available as
[`dissplot()`](https://michael.hahsler.net/seriation/reference/dissplot.md).
The patterns in VAT images can be interpreted like those in
dissimilarity plots (see the vignette [Visual Patterns in Dissimilarity
Plots](https://michael.hahsler.net/seriation/articles/visual_patterns.html)).

## References

Bezdek, J.C. and Hathaway, R.J. (2002): VAT: a tool for visual
assessment of (cluster) tendency. *Proceedings of the 2002 International
Joint Conference on Neural Networks (IJCNN '02)*, Volume: 3, 2225–2230.

Fischer, B., T. Zöller, and J.M. Buhmann (2001): Path Based Pairwise
Data Clustering with Application to Texture Segmentation. In: *Energy
Minimization Methods in Computer Vision and Pattern Recognition (EMMCVPR
2001), LNCS 2134,* 235–250.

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

Zhang, B., Y. Zhu, Y. Cao, S. Rajasegarar, G. Li and G. Liu (2024):
Kernel-based iVAT with adaptive cluster extraction, *Knowledge and
Information Systems,* **66**, 7057–7076.
[doi:10.1007/s10115-024-02189-1](https://doi.org/10.1007/s10115-024-02189-1)

Ting, K.M., Y. Zhu and Z.-H. Zhou (2018): Isolation Kernel and Its
Effect on SVM, *Proceedings of the 24th ACM SIGKDD International
Conference on Knowledge Discovery & Data Mining (KDD '18),* 2329–2337.
[doi:10.1145/3219819.3219990](https://doi.org/10.1145/3219819.3219990)

Wang L., U.T.V. Nguyen, J.C. Bezdek, C.A. Leckie and K. Ramamohanarao
(2010): iVAT and aVAT: Enhanced Visual Analysis for Cluster Tendency
Assessment, *Proceedings of the PAKDD 2010, Part I, LNAI 6118,* 16–27.

## See also

Other plots:
[`bertinplot()`](https://michael.hahsler.net/seriation/reference/bertinplot.md),
[`copheneticVAT()`](https://michael.hahsler.net/seriation/reference/copheneticVAT.md),
[`dissplot()`](https://michael.hahsler.net/seriation/reference/dissplot.md),
[`hmap()`](https://michael.hahsler.net/seriation/reference/hmap.md),
[`order_plot()`](https://michael.hahsler.net/seriation/reference/order_plot.md),
[`palette`](https://michael.hahsler.net/seriation/reference/palette.md),
[`pimage()`](https://michael.hahsler.net/seriation/reference/pimage.md),
[`profile_plot()`](https://michael.hahsler.net/seriation/reference/profile_plot.md)

## Author

Michael Hahsler

## Examples

``` r
set.seed(2)

## lines data set from Havens and Bezdek (2011)
x <- create_lines_data(250)
plot(x, xlim=c(-5,5), ylim=c(-3,3), cex=.2)

d <- dist(x)

## create regular VAT
VAT(x, main = "VAT for Lines")

# same plot
pimage(d, seriate(d, "MST_VAT"))


## ggplot2 version
if (require("ggplot2")) {
  ggVAT(d) + labs(title = "VAT")
}
#> Loading required package: ggplot2


## create iVAT which shows strong blocks for the three lines
iVAT(x, main = "iVAT for Lines")


## same plot is created by
VAT(x, dist_measure = path_dist)

pimage(path_dist(x), order = "MST_VAT")


## cophenetic distance for single linkage is equivalent to path_dist
pimage(cophenetic_dist(x), order = "MST_VAT")


## Gaussian kernel dissimilarity (same order, different contrast)
iVAT(x, dist_measure = function(x) gaussian_kernel_dist(x, sigma = .3),
  main = "iVAT with Gaussian kernel")


## Isolation kernel dissimilarity (data-dependent, changes the order)
iVAT(x, dist_measure = function(x) isolation_kernel_dist(x, psi = 16),
  main = "iVAT with Isolation kernel")


## large data sets can be used directly. Larger data sets are sampled.
x <- create_lines_data(10000)
VAT(x, main = "VAT for Lines (data)")
#> Using a random sample of 1000 of 10000 objects. Use 'sample = NULL' to plot all objects.


## dissplot is another visualization of clustering tendency that uses a 
## different ordering strategy which may show the structure better
dissplot(x)
#> Using a random sample of 1000 of 10000 objects. Use 'sample = NULL' to plot all objects.
#> Registered S3 method overwritten by 'gclus':
#>   method         from     
#>   reorder.hclust seriation
```
