# Visual Analysis for Cluster Tendency Assessment (VAT/iVAT/sVAT/siVAT)

Implements Visual Analysis for Cluster Tendency Assessment (VAT; Bezdek
and Hathaway, 2002), Improved Visual Analysis for Cluster Tendency
Assessment (iVAT; Wang et al, 2010) and their scalable versions sVAT and
siVAT (Hathaway et al, 2006) for large data sets.

## Usage

``` r
VAT(
  x,
  upper_tri = TRUE,
  lower_tri = TRUE,
  sample = 1000,
  dist_measure = "euclidean",
  use_sample_weights = 500,
  main = "VAT plot",
  ...
)

iVAT(
  x,
  upper_tri = TRUE,
  lower_tri = TRUE,
  sample = 1000,
  dist_measure = "euclidean",
  use_sample_weights = 500,
  main = "iVAT plot",
  ...
)

sVAT(
  x,
  upper_tri = TRUE,
  lower_tri = TRUE,
  sample = 1000,
  dist_measure = "euclidean",
  use_sample_weights = 500,
  main = "sVAT plot",
  ...
)

siVAT(
  x,
  upper_tri = TRUE,
  lower_tri = TRUE,
  sample = 1000,
  dist_measure = "euclidean",
  use_sample_weights = 500,
  main = "siVAT plot",
  ...
)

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

ggsVAT(
  x,
  upper_tri = TRUE,
  lower_tri = TRUE,
  sample = 1000,
  dist_measure = "euclidean",
  ...
)

ggsiVAT(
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
  distances. For data with mixed numeric and categorical columns,
  calculate a [dist](https://rdrr.io/r/stats/dist.html) object first
  (e.g., with
  [`cluster::daisy()`](https://rdrr.io/pkg/cluster/man/daisy.html); see
  Foss et al., 2019, for an overview of distances for mixed-type data).

- upper_tri, lower_tri:

  a logical indicating whether to show the upper or lower triangle of
  the VAT matrix.

- sample:

  `NULL`, a single integer, a vector of object indices or a function. If
  `x` contains more than `sample` objects (rows for data), then a random
  sample of `sample` objects is drawn using
  [`sample_random()`](https://michael.hahsler.net/seriation/reference/sample_methods.md)
  and used instead of all objects. This keeps the runtime and the size
  of the plot manageable for large data sets. A message is shown when a
  sample is used. Use [`set.seed()`](https://rdrr.io/r/base/Random.html)
  for reproducible samples or `NULL` to always use all objects. For
  other sampling methods, use a function that is called with `x` and
  returns a take vector, e.g., `\(x) sample_kmeans(x, size = 1000)`, or
  a vector of at least 2 object indices (a take vector, e.g., the result
  of `sample_mmrs(x, 500)`). See
  [sample_methods](https://michael.hahsler.net/seriation/reference/sample_methods.md)
  for the available sampling methods. If the sample has different
  weights (attribute `weight` of the sample, e.g., the sizes of the
  k-means clusters or the MMRS partitions), then the sampled objects are
  drawn with a size proportional to their weight (see
  `use_sample_weights`), so the sizes of the clusters in the plot
  reflect the data.

- dist_measure:

  used only if `x` is a data matrix or a data.frame. Either the name of
  a distance measure supported by
  [`stats::dist()`](https://rdrr.io/r/stats/dist.html) (`"euclidean"`,
  `"maximum"`, `"manhattan"`, `"canberra"`, `"binary"` or `"minkowski"`;
  the data needs to be numeric) or a function that takes the (sampled)
  data (matrix or data.frame, objects are rows) and returns a
  [dist](https://rdrr.io/r/stats/dist.html) object, or a
  [dist](https://rdrr.io/r/stats/dist.html) object for all rows of `x`
  (e.g., `dist_snn(x, k = 5)`). The sample is always taken from the data
  first (see `sample`) and a given
  [dist](https://rdrr.io/r/stats/dist.html) object is subsetted to the
  sample. Use a function (e.g., `function(x) dist_snn(x, k = 5)`) to
  calculate the dissimilarities only for the sample. Default is
  `"euclidean"`. See
  [`dissplot()`](https://michael.hahsler.net/seriation/reference/dissplot.md)
  for examples.

- use_sample_weights:

  if the sample has weights (see
  [sample_methods](https://michael.hahsler.net/seriation/reference/sample_methods.md)),
  draw sampled objects with a size proportional to their weight (the
  size of the cells in `VAT()`,
  [`dissplot()`](https://michael.hahsler.net/seriation/reference/dissplot.md)
  and
  [`copheneticVAT()`](https://michael.hahsler.net/seriation/reference/copheneticVAT.md),
  the symbol area in
  [`order_plot()`](https://michael.hahsler.net/seriation/reference/order_plot.md)
  and the bar width in
  [`profile_plot()`](https://michael.hahsler.net/seriation/reference/profile_plot.md))?
  `TRUE`, `FALSE` (equal sizes) or, for the plots with an image
  (`VAT()`,
  [`dissplot()`](https://michael.hahsler.net/seriation/reference/dissplot.md)
  and
  [`copheneticVAT()`](https://michael.hahsler.net/seriation/reference/copheneticVAT.md)),
  a number (default 500) that is the maximal number of objects for which
  weights are used. Drawing cells of different sizes is slow for many
  objects and the sizes make little visible difference for large
  samples, so above the number the fast image with equal sizes is drawn
  and a message is shown. The default for
  [`order_plot()`](https://michael.hahsler.net/seriation/reference/order_plot.md)
  and
  [`profile_plot()`](https://michael.hahsler.net/seriation/reference/profile_plot.md)
  is `TRUE`. The ggplot2 versions do not use weights.

- main:

  title of the plot. The ggplot2 versions have no `main` argument: add a
  title with
  [`ggplot2::labs()`](https://ggplot2.tidyverse.org/reference/labs.html).

- ...:

  further arguments are passed on to
  [`pimage`](https://michael.hahsler.net/seriation/reference/pimage.md)
  for the regular plots and
  [`ggpimage`](https://michael.hahsler.net/seriation/reference/pimage.md)
  for the ggplot2 plots. The regular plots use base graphics and can be
  combined with `par(mfrow)` and
  [`layout()`](https://rdrr.io/r/graphics/layout.html).

## Value

`VAT()`, `iVAT()`, `sVAT()` and `siVAT()` return invisibly a list with
the elements `order` (the order shown as indices of the used objects, a
[ser_permutation_vector](https://michael.hahsler.net/seriation/reference/ser_permutation_vector.md)
(the object labels are its names and
[`get_method()`](https://michael.hahsler.net/seriation/reference/ser_permutation_vector.md)
gives the seriation method)), `sample` (the row numbers of the objects
in `x` that were used, so `sample[order]` is the order in terms of the
rows of `x`; all rows if no sample is used), `weight` (the weights of
the sampled objects, `NULL` if all objects have the same weight, see
below), and `dist` (the [dist](https://rdrr.io/r/stats/dist.html) object
of the used objects in their original order; for `iVAT()` and `siVAT()`
this element is called `dist_path` and contains the minimax path
distances). `ggVAT()`, `ggiVAT()`, `ggsVAT()` and `ggsiVAT()` return a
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
[`dist_path()`](https://michael.hahsler.net/seriation/reference/dist_transform.md)
to redefine the distance between two objects by the minimax path
distance (Havens and Bezdek, 2012). Two points in the same chain-like
cluster get a small distance, because every hop along the chain is
small. See
[`dist_path()`](https://michael.hahsler.net/seriation/reference/dist_transform.md)
for details and for the relationship to single-linkage clustering. Other
distance transformations (e.g., kernels) can be used with the argument
`dist_measure`, see
[`dist_gaussian_kernel()`](https://michael.hahsler.net/seriation/reference/dist_transform.md)
and
[`dist_isolation_kernel()`](https://michael.hahsler.net/seriation/reference/dist_transform.md).

`iVAT()` orders the objects with the VAT order (see above) of the
transformed distances `dist_path(d)`, so the order can differ from the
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

### sVAT and siVAT

sVAT (scalable VAT; Hathaway et al, 2006) is VAT for large data sets.
Since the full dissimilarity matrix is too large to calculate and to
show, VAT is applied to a sample of the objects that is drawn using
maximin random sampling (MMRS, see
[`sample_mmrs()`](https://michael.hahsler.net/seriation/reference/sample_methods.md)).
In contrast to a simple random sample, MMRS keeps objects from small
clusters and outliers in the sample, so that the number of clusters in
the plot is not underestimated. The sample over-represents sparse
regions, but the sampled objects are drawn with a size proportional to
the number of objects they represent (see `sample`), so the sizes of the
dark blocks reflect the sizes of the clusters (the ggplot2 versions do
not use weights). Drawing cells of different sizes is slow for many
objects, so weights are only used for samples with up to 500 objects
(see argument `use_sample_weights`). For larger samples, the fast image
with equal sizes is drawn and a message is shown. `sVAT()` is `VAT()`
with `sample = function(x) sample_mmrs(x, size)` and `siVAT()` is
`iVAT()` with the same sample (`ggsVAT()` and `ggsiVAT()` are the
ggplot2 versions), where `size` is the argument `sample`. For data
matrices, the distance measures `"euclidean"`, `"manhattan"`,
`"maximum"` and `"minkowski"` are supported since the distances to the
sampled objects are calculated directly without creating the full
distance matrix. Use the argument `sample` of `VAT()` or `iVAT()` for
other sampling methods (see
[sample_methods](https://michael.hahsler.net/seriation/reference/sample_methods.md)).
Sampling is not the only way to deal with large data: Deshpande and
Kumar (2024) calculate the VAT order and the iVAT image of big Euclidean
data without the full distance matrix by using a k-d tree to find the
minimum spanning tree (not implemented here). clusiVAT (Kumar et al.,
2013) uses the sVAT sample to estimate the number of clusters and then
extends the clusters to all objects.

### Sampling

Calculating path distances for `iVAT()` and `ggiVAT()` needs time that
grows with the cube of the number of objects, so sampling (argument
`sample`) is especially important for them.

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

Hathaway, R.J., Bezdek, J.C., and Huband, J.M. (2006): Scalable visual
assessment of cluster tendency for large data sets. *Pattern
Recognition,* 39(7), 1315–1324.
<https://doi.org/10.1016/j.patcog.2006.02.011>

Deshpande, K.V. and D. Kumar (2024): Time and Memory Scalable Algorithms
for Clustering Tendency Assessment of Big Data. *Information Sciences,*
**664**, 120324.
[doi:10.1016/j.ins.2024.120324](https://doi.org/10.1016/j.ins.2024.120324)

Foss, A.H., M. Markatou and B. Ray (2019): Distance Metrics and
Clustering Methods for Mixed-type Data. *International Statistical
Review,* **87**(1), 80–109.
[doi:10.1111/insr.12274](https://doi.org/10.1111/insr.12274)

Kumar, D., M. Palaniswami, S. Rajasegarar, C. Leckie, J.C. Bezdek and
T.C. Havens (2013): clusiVAT: A Mixed Visual/Numerical Clustering
Algorithm for Big Data. *Proceedings of the 2013 IEEE International
Conference on Big Data,* 112–117.

Wang L., U.T.V. Nguyen, J.C. Bezdek, C.A. Leckie and K. Ramamohanarao
(2010): iVAT and aVAT: Enhanced Visual Analysis for Cluster Tendency
Assessment, *Proceedings of the PAKDD 2010, Part I, LNAI 6118,* 16–27.

## See also

Other plots:
[`VATdt()`](https://michael.hahsler.net/seriation/reference/VATdt.md),
[`bertinplot()`](https://michael.hahsler.net/seriation/reference/bertinplot.md),
[`copheneticVAT()`](https://michael.hahsler.net/seriation/reference/copheneticVAT.md),
[`dissplot()`](https://michael.hahsler.net/seriation/reference/dissplot.md),
[`hmap_dist()`](https://michael.hahsler.net/seriation/reference/hmap.md),
[`order_plot()`](https://michael.hahsler.net/seriation/reference/order_plot.md),
[`palette`](https://michael.hahsler.net/seriation/reference/palette.md),
[`pimage()`](https://michael.hahsler.net/seriation/reference/pimage.md),
[`plot_order`](https://michael.hahsler.net/seriation/reference/plot_order.md),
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


## VAT returns the order 
o <- VAT(x, main = "VAT for Lines")

o
#> VAT(): Order of the objects used for plotting
#>   objects in the order: 250
#>   seriation method:     MST_VAT
#>   distance measure:     euclidean
#>   sample:               none (all objects are used)
#>   elements:             order, sample, weight, dist

order_plot(x, order = o)


## ggplot2 version
if (require("ggplot2")) {
  ggVAT(d) + labs(title = "VAT")
}
#> Loading required package: ggplot2


## create iVAT which shows strong blocks for the three lines
iVAT(x, main = "iVAT for Lines")


## same plot is created by
VAT(x, dist_measure = dist_path())

pimage(dist_path(x), order = "MST_VAT")


## other distance transformations (e.g., kernels) are available, see ? dist_path
iVAT(x, dist_measure = function(x) dist_isolation_kernel(x, psi = 16),
  main = "iVAT with Isolation kernel")


## large data sets can be used directly. Larger data sets are sampled.
x <- create_lines_data(10000)
VAT(x, main = "VAT for Lines (data)")
#> Using a random sample of 1000 of 10000 objects. Use 'sample = NULL' to plot all objects.


## sVAT and siVAT use maximin random sampling which keeps small clusters
## and outliers in the sample
x <- create_mixture_data(10000, k = 3, size = c(10, 10, 1), outliers = 10)
plot(x)


sVAT(x, sample = 50, use_sample_weights = FALSE)
#> Using a maximin random (MMRS) sample of 50 of 10000 objects. Use 'sample = NULL' to plot all objects.


# this implementation can size the points so the clusters are represented 
# proportional.
o <- sVAT(x, sample = 50, use_sample_weights = TRUE)
#> Using a maximin random (MMRS) sample of 50 of 10000 objects. Use 'sample = NULL' to plot all objects.


# the resulting order can be visualized
order_plot(x, order = o)
#> Using a maximin random (MMRS) sample of 50 of 10000 objects. Use 'sample = NULL' to plot all objects.


siVAT(x)
#> Using a maximin random (MMRS) sample of 1000 of 10000 objects. Use 'sample = NULL' to plot all objects.
#> Sample weights are not used to speed up plotting. Use 'use_sample_weights = TRUE' to use proportional cell sizes.
```
