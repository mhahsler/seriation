# Sampling Methods to Reduce the Number of Objects

Functions to draw a sample of objects from a large data set or a
distance matrix. The sample is used by the plotting functions (e.g.,
[`VAT()`](https://michael.hahsler.net/seriation/reference/VAT.md),
[`dissplot()`](https://michael.hahsler.net/seriation/reference/dissplot.md),
[`order_plot()`](https://michael.hahsler.net/seriation/reference/order_plot.md))
with the argument `sample_method` to reduce the number of objects. All
functions return the indices of the sampled objects and share the
interface `sample_*(x, size, ...)`.

## Usage

``` r
sample_random(x, size, dist_measure = "euclidean")

sample_mmrs(x, size, k = 10L, dist_measure = "euclidean")

sample_kmeans(x, size, iter.max = 10L, nstart = 1L)

sample_d2(x, size, dist_measure = "euclidean")
```

## Arguments

- x:

  a `dist` object or a data matrix or data.frame with objects as rows.
  `sample_kmeans()` needs a data matrix.

- size:

  the number of objects in the sample. If `x` has not more than `size`
  objects, then all objects are returned.

- dist_measure:

  used only if `x` is a data matrix or a data.frame: the name of a
  distance measure (see Details). Ignored by `sample_random()`.

- k:

  the number of distinguished objects used by `sample_mmrs()` (an
  overestimate of the number of clusters). It is limited to `size`.

- iter.max, nstart:

  passed on to [`stats::kmeans()`](https://rdrr.io/r/stats/kmeans.html)
  by `sample_kmeans()`. Clustering does not need to converge, so a
  warning about convergence is suppressed.

## Value

A sorted integer vector with the indices of the sampled objects (rows of
`x` or objects in the `dist` object).

## Methods

- `sample_random()` (`sample_method = "random"`) draws objects uniformly
  at random without replacement. It is fast and reflects the density of
  the data, but small clusters and outliers are likely to be missed. It
  works for `dist` objects and data and does not need any distance
  calculation (`dist_measure` is accepted only for a consistent
  interface and ignored).

- `sample_mmrs()` (`sample_method = "mmrs"`) implements maximin random
  sampling (MMRS) that was introduced for scalable VAT (Hathaway et al.,
  2006). It works in three steps:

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
  allocation in step 3 and the default value for `k` are choices of this
  implementation. The exact rules in the original paper were not
  consulted.

- `sample_kmeans()` (`sample_method = "kmeans"`) clusters the data into
  `size` clusters using k-means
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
  returned.

- `sample_d2()` (`sample_method = "d2"`) chooses each new object with a
  probability proportional to the squared distance (D\\^2\\) to the
  nearest object that is already in the sample. This is the seeding
  strategy of the k-means++ algorithm (Arthur and Vassilvitskii, 2007).
  The first object is chosen uniformly at random. D\\^2\\ sampling is a
  randomized version of the maximin sampling used in MMRS: Objects far
  away from the sample (outliers and small clusters) are likely to be
  selected, but the choice is not deterministic, so a single extreme
  object does not always dominate the sample. Objects already in the
  sample, and objects identical to them, are never selected again. Dense
  regions are under-represented compared with the data.

## Choosing a method

The plotting functions use `sample_method = "random"` by default. It is
fast and keeps the density of the data, but small clusters and outliers
are likely to be missing from the sample, which can hide cluster
structure. When small clusters or outliers matter (e.g., for cluster
tendency assessment with
[`VAT()`](https://michael.hahsler.net/seriation/reference/VAT.md) or
[`dissplot()`](https://michael.hahsler.net/seriation/reference/dissplot.md)),
we recommend `"mmrs"`. It works for `dist` objects and data, and is
fast. Note that MMRS over-represents sparse regions, so the sizes of
clusters in the plot do not reflect the data. `"kmeans"` gives an evenly
thinned-out sample for Euclidean data, and `"d2"` is a randomized
alternative to MMRS that can be slow for large data.

## Time complexity

MMRS needs the distances of all objects to `k` objects, i.e., it runs in
\\O(n k)\\ time (plus \\O(n p k)\\ to calculate the distances for data
with \\p\\ columns). D\\^2\\ sampling needs the distances of all objects
to every sampled object, i.e., it runs in \\O(n s)\\ time for a `dist`
object and in \\O(n p s)\\ time for data, where \\s\\ is the sample
size. Neither needs to calculate the full distance matrix. k-means uses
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
Recognition,* 2006. <https://doi.org/10.1016/j.patcog.2006.02.011>

Arthur, D. and Vassilvitskii, S. (2007): k-means++: The advantages of
careful seeding. *Proceedings of the Eighteenth Annual ACM-SIAM
Symposium on Discrete Algorithms (SODA '07),* 1027–1035.

## See also

Other plots:
[`VAT()`](https://michael.hahsler.net/seriation/reference/VAT.md),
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
set.seed(1234)
# two large clusters, a small cluster and 10 outliers
x <- create_mixture_data(2000, k = 3, size = c(10, 10, 1), outliers = 10)

# compare the samples (red) with the data (gray)
op <- par(mfrow = c(2, 2))
for (m in c("random", "mmrs", "kmeans", "d2")) {
  take <- get(paste0("sample_", m))(x, 50)
  plot(x, pch = 19, col = "gray", main = m)
  points(x[take, ], col = "red", pch = 19)
}

par(op)

# all but sample_kmeans() also work for dist objects
sample_random(dist(x), 50)
#>  [1]   96  101  109  194  226  238  245  281  295  326  356  362  402  480  515
#> [16]  539  683  734  746  807  825  842  906  951  954  976 1028 1066 1083 1086
#> [31] 1166 1303 1315 1333 1349 1390 1466 1510 1557 1575 1588 1667 1699 1741 1746
#> [46] 1754 1781 1851 1897 1965
sample_mmrs(dist(x), 50)
#>  [1]   25   54   68   87  209  233  234  235  244  311  341  429  433  443  466
#> [16]  511  680  756  824  834  842  878  879  992 1114 1123 1152 1164 1193 1212
#> [31] 1257 1275 1294 1304 1340 1367 1388 1429 1532 1556 1579 1623 1774 1806 1861
#> [46] 1886 1906 1944 1952 1970
sample_d2(dist(x), 50)
#>  [1]   25  103  112  118  167  171  235  249  253  301  320  399  453  474  558
#> [16]  625  683  684  698  716  752  808  842  854  950  955  965 1084 1094 1152
#> [31] 1233 1270 1281 1501 1513 1533 1561 1579 1653 1690 1709 1742 1756 1795 1800
#> [46] 1825 1932 1938 1944 1974

# use the sampling methods in the plots
o <- VAT(x, sample = 50, sample_method = "kmeans")
#> Using a k-means representative sample of 50 of 2000 objects. Use 'sample = NULL' to plot all objects.

order_plot(x[o$sample, ], o$order)


# use MMRS to create sVAT and siVAT
o <- VAT(x, sample = 50, sample_method = "mmrs", main = "sVAT plot")
#> Using a maximin random (MMRS) sample of 50 of 2000 objects. Use 'sample = NULL' to plot all objects.

order_plot(x[o$sample, ], o$order)


iVAT(x, sample = 50, sample_method = "mmrs", main = "siVAT plot")
#> Using a maximin random (MMRS) sample of 50 of 2000 objects. Use 'sample = NULL' to plot all objects.
```
