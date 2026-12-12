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
  sample_method = "random",
  main = "VAT plot",
  ...
)

iVAT(
  x,
  upper_tri = TRUE,
  lower_tri = TRUE,
  sample = 1000,
  dist_measure = "euclidean",
  sample_method = "random",
  main = "iVAT plot",
  ...
)

ggVAT(
  x,
  upper_tri = TRUE,
  lower_tri = TRUE,
  sample = 1000,
  dist_measure = "euclidean",
  sample_method = "random",
  ...
)

ggiVAT(
  x,
  upper_tri = TRUE,
  lower_tri = TRUE,
  sample = 1000,
  dist_measure = "euclidean",
  sample_method = "random",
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

- sample_method:

  `"random"` (default) draws a simple random sample. `"mmrs"` uses
  maximin random sampling (see
  [`sample_mmrs()`](https://michael.hahsler.net/seriation/reference/sample_methods.md)),
  which keeps outliers and objects of small clusters in the sample, but
  over-represents sparse regions. For data matrices, MMRS supports the
  distance measures `"euclidean"`, `"manhattan"`, `"maximum"` and
  `"minkowski"`. `"kmeans"` uses the objects closest to the centers of a
  k-means clustering (see
  [`sample_kmeans()`](https://michael.hahsler.net/seriation/reference/sample_methods.md)).
  It only works for data matrices with `dist_measure = "euclidean"`.
  `"d2"` uses D2 sampling (see
  [`sample_d2()`](https://michael.hahsler.net/seriation/reference/sample_methods.md)),
  a randomized version of maximin sampling; it supports the same
  distance measures as MMRS.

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
object.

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

iVAT uses
[`path_dist()`](https://michael.hahsler.net/seriation/reference/dist_transform.md)
to redefine the distance between two objects by the minimax (bottleneck)
path distance (Havens and Bezdek, 2012). Two points in the same
chain-like cluster get a small distance, because every hop along the
chain is small. See
[`path_dist()`](https://michael.hahsler.net/seriation/reference/dist_transform.md)
for details and for the relationship to single-linkage clustering. Other
distance transformations (e.g., kernels) can be used with the argument
`dist_measure`, see
[`gaussian_kernel_dist()`](https://michael.hahsler.net/seriation/reference/dist_transform.md)
and
[`isolation_kernel_dist()`](https://michael.hahsler.net/seriation/reference/dist_transform.md).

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

A related visualization of clustering tendency is available as
[`dissplot()`](https://michael.hahsler.net/seriation/reference/dissplot.md).
The patterns in VAT images can be interpreted like those in
dissimilarity plots (see the vignette [Visual Patterns in Dissimilarity
Plots](https://michael.hahsler.net/seriation/articles/visual_patterns.html)).

## References

Bezdek, J.C. and Hathaway, R.J. (2002): VAT: a tool for visual
assessment of (cluster) tendency. *Proceedings of the 2002 International
Joint Conference on Neural Networks (IJCNN '02)*, Volume: 3, 2225–2230.

Havens, T.C. and Bezdek, J.C. (2012): An Efficient Formulation of the
Improved Visual Assessment of Cluster Tendency (iVAT) Algorithm, *IEEE
Transactions on Knowledge and Data Engineering,* **24**(5), 813–822.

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
[`profile_plot()`](https://michael.hahsler.net/seriation/reference/profile_plot.md),
[`sample_methods`](https://michael.hahsler.net/seriation/reference/sample_methods.md)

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


## other distance transformations (e.g., kernels) are available, see ? path_dist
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
