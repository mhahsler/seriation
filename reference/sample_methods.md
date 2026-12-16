# Sampling Methods to Reduce the Number of Objects

Functions to draw a sample of objects from a large data set or a
distance matrix. The sample is used by the plotting functions (e.g.,
[`VAT()`](https://michael.hahsler.net/seriation/reference/VAT.md),
[`dissplot()`](https://michael.hahsler.net/seriation/reference/dissplot.md),
[`order_plot()`](https://michael.hahsler.net/seriation/reference/order_plot.md))
via their argument `sample` to reduce the number of objects. All
functions return the indices of the sampled objects and share the
interface `sample_*(x, size, ...)`.

## Usage

``` r
sample_random(
  x,
  size,
  dist_measure = NULL,
  cluster = NULL,
  outliers = c("sample", "keep", "remove"),
  remove_small_clusters = NULL
)

sample_mmrs(x, size, k = 10L, dist_measure = "euclidean")

sample_kmeans(
  x,
  size,
  dist_measure = "euclidean",
  remove_small_clusters = NULL,
  iter.max = 10L,
  nstart = 1L
)

sample_d2(x, size, dist_measure = "euclidean")

sample_leader(x, size = NULL, dist_measure = "euclidean", radius = NULL)
```

## Arguments

- x:

  a `dist` object or a data matrix or data.frame with objects as rows.
  `sample_kmeans()` needs a data matrix.

- size:

  the number of objects in the sample. If `x` has not more than `size`
  objects, then all objects are returned (with a warning if `size` is
  larger than the number of objects).

- dist_measure:

  used only if `x` is a data matrix or a data.frame: the name of a
  distance measure (see Details). `sample_random()` does not use a
  distance measure and ignores `dist_measure`. `sample_kmeans()` only
  works for Euclidean distance and stops with an error if `dist_measure`
  is not `"euclidean"`.

- cluster:

  a clustering vector with one entry per object for stratified sampling
  in `sample_random()`. A list with a `cluster` or `clustering` element
  (e.g., the result of
  [`stats::kmeans()`](https://rdrr.io/r/stats/kmeans.html)) is also
  accepted. `0` indicates noise (outliers). `NULL` means no
  stratification.

- outliers:

  how to handle outliers (objects with cluster 0) in `sample_random()`
  with `cluster`: `"sample"` (default) samples them like any other
  cluster, `"keep"` includes all outliers in the sample and `"remove"`
  removes them before sampling.

- remove_small_clusters:

  `NULL` or a number; remove objects in clusters with fewer than this
  number of members before sampling (`sample_random()` with `cluster`).
  Counts are taken after outliers are removed. For `sample_kmeans()`,
  the representatives of k-means clusters with fewer members are removed
  from the sample. This can be used to drop outliers that form their own
  tiny clusters, but the sample then contains fewer than `size` objects.
  It is not used if all objects are returned.

- k:

  the number of distinguished objects used by `sample_mmrs()` (an
  overestimate of the number of clusters). It is limited to `size`.

- iter.max, nstart:

  passed on to [`stats::kmeans()`](https://rdrr.io/r/stats/kmeans.html)
  by `sample_kmeans()`. Clustering does not need to converge, so a
  warning about convergence is suppressed.

- radius:

  the distance within which objects are represented by a leader in
  `sample_leader()`. `NULL` (default) means that the radius is chosen so
  that there are at most `size` leaders.

## Value

A sorted integer vector (a take vector) with the indices of the sampled
objects (rows of `x` or objects in the `dist` object). The attribute
`"sample_method"` contains the name of the sampling method (`"random"`,
`"mmrs"`, `"kmeans"`, `"d2"` or `"leader"`). It is used in the message
when a take vector is used as `sample` in plotting functions. The
attribute `"weight"` contains for each sampled object the number of
objects it represents (they add up to the number of objects, unless
objects were removed or all objects are returned with weight 1). For
`sample_random()` it is the size of the stratum divided by the number of
sampled objects in the stratum, for `sample_mmrs()` the same for the
partitions, for `sample_kmeans()` the size of the k-means cluster and
for `sample_d2()` the number of objects closest to the sampled object
and for `sample_leader()` the number of objects assigned to the leader
(the attribute `"radius"` contains the radius used). The weights can be
used with the argument `weight` of
[`pimage()`](https://michael.hahsler.net/seriation/reference/pimage.md)
to show the sample in proportion to the data.

## Methods

- `sample_random()` draws objects uniformly at random without
  replacement. It is fast and reflects the density of the data, but
  small clusters and outliers are likely to be missed. It works for
  `dist` objects and data and does not need any distance calculation
  (`dist_measure` is not used and ignored; it only exists for a
  consistent interface). If a clustering is given in `cluster`, then a
  *stratified* random sample is drawn: the clusters are the strata and
  the number of objects drawn from a cluster is proportional to its size
  (largest remainder method), but at least one object per cluster if
  `size` is not smaller than the number of clusters. Noise points
  (cluster 0, e.g., from
  [`dbscan::dbscan()`](https://michael.hahsler.net/dbscan/reference/dbscan.html))
  are handled by `outliers`: `"sample"` (default) treats them as their
  own stratum, `"keep"` always includes all outliers in the sample (if
  there are at least `size` outliers, then a random sample of the
  outliers is returned with a warning) and `"remove"` removes them
  before sampling. Clusters with fewer than `remove_small_clusters`
  objects can also be removed before sampling. Removed objects are never
  sampled. If the remaining objects are not more than `size`, all of
  them are returned.

- `sample_mmrs()` implements maximin random sampling (MMRS) that was
  introduced for scalable VAT (Hathaway et al., 2006). It works in three
  steps:

  1.  `k` *distinguished objects* are selected by maximin
      (farthest-point) sampling: the first object is drawn at random and
      each further object is the one that is farthest away from all
      objects selected so far.

  2.  Each object is assigned to its nearest distinguished object (a
      partition of the data).

  3.  The remaining `size - k` objects are drawn at random from the
      partitions. The number of objects drawn from a partition is
      proportional to the number of its objects (rounded using the
      largest remainder method).

  Since the distinguished objects are spread over the data, small
  clusters and outliers are very likely represented in the sample, while
  random sampling alone may miss them. As a consequence, the sample
  over-represents sparse regions: the density of objects and the size of
  clusters in the sample do not reflect the data. The proportional
  allocation and the default value for `k` are choices of this
  implementation that differ in some details from the algorithm in the
  original paper (Hathaway et al., 2006): the paper starts with the
  first object and this implementation with a random object; the paper
  draws \\\lceil n \|S_t\| / N \rceil\\ objects at random from each
  partition \\S_t\\ (the distinguished object is not necessarily
  included), so the sample size is only approximately `size`, while this
  implementation always includes the distinguished objects and
  distributes the remaining objects with the largest remainder method,
  so the sample has exactly `size` objects; and `k` is chosen by the
  user in the paper (the examples use 5). MMRS is also used by clusiVAT
  (Kumar et al., 2013) to find clusters in big data: it shows a VAT
  image of the sample to estimate the number of clusters and then
  extends the labels to all objects using the nearest prototype (not
  implemented here).

- `sample_kmeans()` clusters the data into `size` clusters using k-means
  ([`stats::kmeans()`](https://rdrr.io/r/stats/kmeans.html)) and uses
  the object closest to each cluster center as the representative of the
  cluster. The sample consists of real objects, so the indices can be
  used to subset the data. Since k-means centers follow the density of
  the data, the sample is an evenly spread, thinned-out version of the
  data. Compared with MMRS, small clusters and outliers are less likely
  to be represented unless `size` is large. k-means is only available
  for data with Euclidean distance. It does not work with `dist` objects
  or other distance measures. If the data contains not more than `size`
  distinct objects, then the first object of each distinct row is
  returned. With `remove_small_clusters`, the representatives of k-means
  clusters with fewer members are dropped.

- `sample_d2()` chooses each new object with a probability proportional
  to the squared distance (D\\^2\\) to the nearest object that is
  already in the sample. This is the seeding strategy of the k-means++
  algorithm (Arthur and Vassilvitskii, 2007). The first object is chosen
  uniformly at random. D\\^2\\ sampling is a randomized version of the
  maximin sampling used in MMRS: Objects far away from the sample
  (outliers and small clusters) are likely to be selected, but the
  choice is not deterministic, so a single extreme object does not
  always dominate the sample. Objects already in the sample, and objects
  identical to them, are never selected again. Dense regions are
  under-represented compared with the data.

- `sample_leader()` (`sample_method = "leader"`) uses the leader
  algorithm (Hartigan, 1975). The objects are processed in random order.
  An object that is not within distance `radius` of an existing leader
  becomes a new leader. All objects within `radius` of it that are not
  yet represented by another leader are assigned to it. The leaders are
  the sample, so every object in the data is within `radius` of a
  sampled object. Isolated objects and small clusters always become
  leaders, and dense regions are thinned out to a spacing of about
  `radius`, so the sample is similar to MMRS. In contrast to the other
  methods, the sample size is controlled by `radius` and the number of
  leaders is not known in advance. If `radius` is not given, it is found
  by bisection so that there are at most `size` leaders (usually a
  little fewer). If `radius` is given, then `size` is not used and the
  number of leaders can be large for a small `radius`. The leaders
  depend on the order of the objects, which is random, so use
  [`set.seed()`](https://rdrr.io/r/base/Random.html) for reproducible
  samples. The implementation does not use a spatial index (e.g., a k-d
  tree), so it works for `dist` objects and all supported distance
  measures.

## Using the sampling methods in plots

The plotting functions (e.g.,
[`VAT()`](https://michael.hahsler.net/seriation/reference/VAT.md),
[`dissplot()`](https://michael.hahsler.net/seriation/reference/dissplot.md))
have the argument `sample`. A single number (default 1000) draws a
random sample with `sample_random()`. Other sampling methods are used by
passing a function that creates the sample (or the result of a sampling
function, a take vector):

    VAT(x, sample = \(x) sample_mmrs(x, size = 500))
    VAT(x, sample = function(x) sample_mmrs(x, size = 500))
    VAT(x, sample = sample_mmrs(x, 500))

If `sample` is a function, then the plotting function calls it with the
data. Since the sample is created inside the plotting function, the
sampling happens before the dissimilarities are calculated.

The attribute `"sample_method"` of the result is used in the message
that is shown when a sample is used. The attribute `"weight"` is used by
[`VAT()`](https://michael.hahsler.net/seriation/reference/VAT.md) and
[`dissplot()`](https://michael.hahsler.net/seriation/reference/dissplot.md)
to draw the sampled objects with a size proportional to the number of
objects they represent.
[`sVAT()`](https://michael.hahsler.net/seriation/reference/VAT.md) and
[`siVAT()`](https://michael.hahsler.net/seriation/reference/VAT.md) use
MMRS.

## Choosing a method

Random sampling is fast and keeps the density of the data, but small
clusters and outliers are likely to be missing from the sample, which
can hide cluster structure. It is the default of the plotting functions.
When small clusters or outliers matter (e.g., for cluster tendency
assessment with
[`VAT()`](https://michael.hahsler.net/seriation/reference/VAT.md) or
[`dissplot()`](https://michael.hahsler.net/seriation/reference/dissplot.md)),
we recommend MMRS. It works for `dist` objects and data, and is fast.
Note that MMRS over-represents sparse regions, so the sizes of clusters
in a sample do not reflect the data.
[`VAT()`](https://michael.hahsler.net/seriation/reference/VAT.md),
[`dissplot()`](https://michael.hahsler.net/seriation/reference/dissplot.md)
and
[`pimage()`](https://michael.hahsler.net/seriation/reference/pimage.md)
use the weights of the sample to draw objects with a size proportional
to the number of objects they represent. k-means sampling gives an
evenly thinned-out sample for Euclidean data and D\\^2\\ sampling is a
randomized alternative to MMRS that can be slow for large data. Leader
sampling guarantees that every object is within `radius` of a sampled
object, which is useful if the sample needs a fixed resolution.

## Time complexity

MMRS needs the distances of all objects to `k` objects, i.e., it runs in
\\O(n k)\\ time (plus \\O(n p k)\\ to calculate the distances for data
with \\p\\ columns). D\\^2\\ sampling needs the distances of all objects
to every sampled object, i.e., it runs in \\O(n s)\\ time for a `dist`
object and in \\O(n p s)\\ time for data, where \\s\\ is the sample
size. Neither needs to calculate the full distance matrix. Leader
sampling needs the distances of all objects to each leader, i.e., \\O(n
L)\\ time for \\L\\ leaders. If `radius` is not given, this is repeated
about 30 times for the bisection (a pass stops as soon as there are more
than `size` leaders). k-means uses
[`stats::kmeans()`](https://rdrr.io/r/stats/kmeans.html) which needs
\\O(n s p)\\ time per iteration and can be slow for a large `size`.
Random sampling runs in \\O(n)\\ time or less.

## Distance measures

For data matrices, MMRS and D\\^2\\ sampling support the distance
measures `"euclidean"`, `"manhattan"`, `"maximum"` and `"minkowski"`
(with `p = 2`). All methods except random sampling do not support data
with missing values. Use
[`set.seed()`](https://rdrr.io/r/base/Random.html) for reproducible
samples.

## References

Hathaway, R.J., Bezdek, J.C., and Huband, J.M. (2006): Scalable visual
assessment of cluster tendency for large data sets. *Pattern
Recognition,* **39**(7), 1315–1324.
<https://doi.org/10.1016/j.patcog.2006.02.011>

Kumar, D., M. Palaniswami, S. Rajasegarar, C. Leckie, J.C. Bezdek and
T.C. Havens (2013): clusiVAT: A Mixed Visual/Numerical Clustering
Algorithm for Big Data. *Proceedings of the 2013 IEEE International
Conference on Big Data,* 112–117.

Hartigan, J.A. (1975): *Clustering Algorithms.* John Wiley & Sons.

Arthur, D. and Vassilvitskii, S. (2007): k-means++: The advantages of
careful seeding. *Proceedings of the Eighteenth Annual ACM-SIAM
Symposium on Discrete Algorithms (SODA '07),* 1027–1035.

## Author

Michael Hahsler

## Examples

``` r
set.seed(1234)
# two large clusters, a small cluster and 10 outliers
x <- create_mixture_data(2000, k = 3, size = c(50, 20, 1), outliers = 10)

# helper to show a sample (red) in a scatter plot of the data (gray). The
# symbol area is proportional to the weights if they differ.
plot_sample <- function(x, take, main = NULL, ...) {
  w <- attr(take, "weight")
  cex <- if (length(unique(w)) > 1L) 0.5 + 2 * sqrt(w / max(w)) else 1
  plot(x[, 1:2], pch = 19, col = "gray", main = main, ...)
  points(x[take, 1:2], col = "red", pch = 19, cex = cex)
}

# compare the samples (red) with the data (gray)
op <- par(mfrow = c(3, 2))
for (m in c("random", "mmrs", "kmeans", "d2", "leader")) {
  take <- get(paste0("sample_", m))(x, 50)
  plot_sample(x, take, main = m)
}
par(op)


# stratified random sampling using a clustering (cluster 0 = noise)
cl <- attr(x, "id")
take <- sample_random(x, 50, cluster = cl)
table(cl[take])
#> 
#>  0  1  2  3 
#>  1 34 14  1 
plot_sample(x, take, main = "Stratified Sampling")


# keep all outliers in the sample
take <- sample_random(x, 50, cluster = cl, outliers = "keep")
table(cl[take])
#> 
#>  0  1  2  3 
#> 10 28 11  1 
plot_sample(x, take, main = "Stratified Sampling (keep outliers)")


# remove outliers and clusters with less than 100 members before sampling
take <- sample_random(x, 50, cluster = cl, outliers = "remove")
table(cl[take])
#> 
#>  1  2  3 
#> 35 14  1 
plot_sample(x, take, main = "Stratified Sampling (remove outliers)")


take <- sample_random(x, 50, cluster = cl, remove_small_clusters = 100)
table(cl[take])
#> 
#>  1  2 
#> 36 14 
plot_sample(x, take, main = "Stratified Sampling (remove small clusters)")


# all but sample_kmeans() also work for dist objects
sample_random(dist(x), 50)
#>  [1]   27   40   54  161  167  185  258  313  382  394  406  416  457  462  510
#> [16]  599  638  699  740  764  798  920  958  998 1016 1047 1066 1267 1356 1361
#> [31] 1433 1438 1473 1503 1507 1516 1608 1611 1639 1666 1684 1719 1739 1758 1825
#> [46] 1835 1836 1962 1984 1991
#> attr(,"sample_method")
#> [1] "random"
#> attr(,"weight")
#>  [1] 40 40 40 40 40 40 40 40 40 40 40 40 40 40 40 40 40 40 40 40 40 40 40 40 40
#> [26] 40 40 40 40 40 40 40 40 40 40 40 40 40 40 40 40 40 40 40 40 40 40 40 40 40

# use the sampling methods in the plots with a function that creates the
# sample (the sampling is done by the plotting function)
VAT(x, sample = \(x) sample_mmrs(x, size = 50))
#> Using a maximin random (MMRS) sample of 50 of 2000 objects. Use 'sample = NULL' to plot all objects.

profile_plot(x, sample = \(x) sample_random(x, size = 50))
#> Using a random sample of 50 of 2000 objects. Use 'sample = NULL' to plot all objects.

order_plot(x, sample = \(x) sample_kmeans(x, size = 50))
#> Using a k-means representative sample of 50 of 2000 objects. Use 'sample = NULL' to plot all objects.

order_plot(x, sample = \(x) sample_kmeans(x, size = 50, remove_small_clusters = 5))
#> Using a k-means representative sample of 45 of 2000 objects. Use 'sample = NULL' to plot all objects.


# the take vector can also be calculated first
VAT(x, sample = sample_mmrs(x, 50))
#> Using a maximin random (MMRS) sample of 50 of 2000 objects. Use 'sample = NULL' to plot all objects.


# a number is a stratified random sample if dissplot() has a clustering
dissplot(x, cluster = cl, sample = 50)
#> Using a random sample of 50 of 2000 objects. Use 'sample = NULL' to plot all objects.


# siVAT is sVAT with MMRS sampling
set.seed(1)
siVAT(x, sample = 50)
#> Using a maximin random (MMRS) sample of 50 of 2000 objects. Use 'sample = NULL' to plot all objects.

set.seed(1)
iVAT(x, sample = \(x) sample_mmrs(x, size = 50))
#> Using a maximin random (MMRS) sample of 50 of 2000 objects. Use 'sample = NULL' to plot all objects.
```
