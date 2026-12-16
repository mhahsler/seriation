# VATdt: Estimating the Number of Clusters by Diagonal Tracing

Implements the diagonal tracing algorithm VATdt (Hu, 2012) to estimate
the number of clusters from the ordered dissimilarity matrix. The method
traces the band along the diagonal of the (VAT-)ordered dissimilarity
matrix with moving averages and reports a new cluster whenever the
resulting d-curve shows a high-low pattern. Different from
[`profile_plot()`](https://michael.hahsler.net/seriation/reference/profile_plot.md),
which shows the distance to the closest earlier object, VATdt averages
dissimilarities over a band and several rows and has a built-in rule to
find the number of clusters.

## Usage

``` r
VATdt(
  x,
  order = "MST_VAT",
  sample = 1000,
  dist_measure = "euclidean",
  m = NULL,
  M = NULL,
  w = NULL,
  ceiling = 0.04,
  floor = 0,
  curves = FALSE,
  main = "VATdt",
  sub = NULL,
  ...
)

VATdt_k(
  x,
  order = "MST_VAT",
  sample = 1000,
  dist_measure = "euclidean",
  m = NULL,
  M = NULL,
  w = NULL,
  ceiling = 0.04,
  floor = 0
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

- order:

  the order used for the diagonal tracing: the name of a seriation
  method for distance matrices (see
  [`list_seriation_methods()`](https://michael.hahsler.net/seriation/reference/registry_for_seriation_methods.md)),
  or the result of a plot function like
  [`VAT()`](https://michael.hahsler.net/seriation/reference/VAT.md) (see
  [`find_order()`](https://michael.hahsler.net/seriation/reference/find_order.md)).
  The default is the order used by
  [`VAT()`](https://michael.hahsler.net/seriation/reference/VAT.md);
  other orders can be used, but the method was developed for the VAT
  order.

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

- m, M, w:

  number of rows used by the m- and the M-curve and the width of the
  band. The default values are calculated from the number of objects
  \\n\\ as described in Details.

- ceiling, floor:

  thresholds on the d-curve used to find high-low patterns.

- curves:

  logical; also show the r-, m- and M-curves?

- main, sub, ...:

  title, subtitle and further arguments passed on to
  [`graphics::plot()`](https://rdrr.io/r/graphics/plot.default.html).

## Value

`VATdt()` returns invisibly a list with the elements `k` (the estimated
number of clusters), `borders` (the positions in the order where a
high-low pattern ended; there are `k - 1` of them), `d` (the d-curve),
`r`, `m`, `M` (the other curves), `parameters` (the values used for `m`,
`M`, `w`, `ceiling` and `floor`), `order` (the order used as a
[ser_permutation_vector](https://michael.hahsler.net/seriation/reference/ser_permutation_vector.md)),
`sample` and `dist_measure`. `VATdt_k()` returns only `k`.

## Details

Let \\R\\ be the dissimilarity matrix ordered by `order` and scaled so
that its largest value is 1. The following curves are calculated for
positions \\i = 1, \ldots, n\\ in the order.

- The **r-curve** is the average of the dissimilarities of row \\i\\ to
  the (at most) `w` objects directly before it: \\r_i = \frac{1}{i -
  \ell_i}\sum\_{j=\ell_i}^{i-1} R\_{ij}\\ with \\\ell_i = \max(1, i -
  w)\\ and \\r_1 = 0\\.

- The **m-curve** is the average of all elements \\R\_{kl}\\ below the
  diagonal (\\l \< k\\) with \\\max(1, i-m+1) \le k \le i\\ and
  \\\max(1, i-w) \le l \le i-1\\ (the elements in up to `m` rows above
  row \\i\\ that fall in the band of width `w`). It is a less noisy
  version of the r-curve.

- The **M-curve** is calculated like the m-curve with `M` instead of
  `m`. It shows the long-term trend.

- The **d-curve** is the difference of the m- and M-curve. A border
  between two clusters creates a high-low pattern: a peak when the band
  moves out of a block, followed by a valley since the M-curve reacts
  slower.

A new cluster is reported every time the d-curve reaches the `ceiling`
and later falls to the `floor`. The estimated number of clusters is
therefore the number of high-low patterns plus one. Following Hu (2012),
the defaults are \\m = \lceil 0.05 n \rceil\\, \\M = 5m\\, \\w = 3m\\,
`ceiling = 0.04` and `floor = 0`, where \\n\\ is the number of (sampled)
objects.

The VAT order starts with a randomly chosen object (see
[`seriate()`](https://michael.hahsler.net/seriation/reference/seriate.md)),
so use [`set.seed()`](https://rdrr.io/r/base/Random.html) for replicable
results.

The method does not find the cluster members, only the existence of
clusters. The reported positions (`borders`) only roughly match the
cluster borders in the order. Clusters that are blended or very
different in size may be missed; the paper suggests then decreasing `m`
and `w`. The method can also report clusters for data without structure
(e.g., a small sample from a single normal distribution), as shown in
the paper.

The dissimilarities are scaled by their maximum, so the result does not
change if all dissimilarities are multiplied by a constant. This scaling
happens after the sample is drawn and `dist_measure` is applied.

## References

Hu, Y. (2012): VATdt: Visual Assessment of Cluster Tendency Using
Diagonal Tracing. *American Journal of Computational Mathematics,*
**2**(1), 27–41.
[doi:10.4236/ajcm.2012.21004](https://doi.org/10.4236/ajcm.2012.21004)

## See also

Other plots:
[`VAT()`](https://michael.hahsler.net/seriation/reference/VAT.md),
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
set.seed(1)
x <- create_mixture_data(250, k = 3, sd = 4, outliers = 0)
plot(x, col = attr(x, "id")+1L, asp = 1)


res <- VATdt(x)

res$k
#> [1] 2
res$borders
#> [1] 170

# show also the other curves
VATdt(x, curves = TRUE)


# the estimated number of clusters only
VATdt_k(x)
#> [1] 2

# The ordered dissimilarity matrix for comparison
VAT(x)
```
