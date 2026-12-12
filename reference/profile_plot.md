# Profile Plot: A 1D View of the Cluster Structure in a Seriation Order

Plots for each object in a seriation order the distance to the closest
object that comes earlier in the order. Objects inside a compact cluster
have small values. Moving on to the next cluster requires a large step,
so cluster borders show up as spikes. The profile is a 1D alternative to
the dissimilarity image shown by
[`dissplot()`](https://michael.hahsler.net/seriation/reference/dissplot.md)
or [`VAT()`](https://michael.hahsler.net/seriation/reference/VAT.md)
where clusters are dark blocks along the diagonal.

## Usage

``` r
profile_plot(
  x,
  order = "GW_single",
  type = c("h", "l"),
  sample = 1000,
  dist_measure = "euclidean",
  sample_method = "random",
  main = "Seriation profile plot",
  sub = NULL,
  ...
)

ggprofile_plot(
  x,
  order = "GW_single",
  type = c("h", "l"),
  sample = 1000,
  dist_measure = "euclidean",
  sample_method = "random",
  ...
)

profile_values(
  x,
  order = "GW_single",
  sample = 1000,
  dist_measure = "euclidean",
  sample_method = "random"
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

- order:

  the order used for the profile: the name of a seriation method for
  distance matrices (see
  [`list_seriation_methods()`](https://michael.hahsler.net/seriation/reference/registry_for_seriation_methods.md)),
  `TRUE` (default method), `FALSE` (identity), a function that creates
  the order from a `dist` object, or an existing order (e.g., a
  [ser_permutation_vector](https://michael.hahsler.net/seriation/reference/ser_permutation_vector.md)
  or an integer vector). See
  [`find_order()`](https://michael.hahsler.net/seriation/reference/find_order.md).

- type:

  what type of plot should be drawn: `"h"` draws vertical lines
  (histogram-like, makes the spikes easy to see) and `"l"` draws a line.
  See the argument `type` in
  [`graphics::plot()`](https://rdrr.io/r/graphics/plot.default.html).

- sample:

  integer; number of objects to sample for larger data sets (`NULL`
  means no sampling). Sampling is only used if `order` is created by
  seriation (not for an existing order).

- dist_measure:

  distance measure used if `x` is a data set. Either the name of a
  measure supported by
  [`stats::dist()`](https://rdrr.io/r/stats/dist.html) or a function
  that returns a [dist](https://rdrr.io/r/stats/dist.html) object for
  the rows of a data matrix.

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

  title of the plot created by `profile_plot()`. The ggplot2 version has
  no `main` argument: add a title with
  [`ggplot2::labs()`](https://ggplot2.tidyverse.org/reference/labs.html).

- sub:

  subtitle of the plot created by `profile_plot()` shown below the
  title. The default `NULL` shows the distance measure and the seriation
  method (e.g., "Euclidean distance · GW_single order"). Use `""` to
  show no subtitle.

- ...:

  further arguments are passed on to
  [`graphics::plot()`](https://rdrr.io/r/graphics/plot.default.html).
  For example, `log = "y"` shows the profile on a logarithmic scale. For
  `ggprofile_plot()`, they are passed on to
  [`ggplot2::geom_linerange()`](https://ggplot2.tidyverse.org/reference/geom_linerange.html)
  (`type = "h"`) or
  [`ggplot2::geom_line()`](https://ggplot2.tidyverse.org/reference/geom_path.html)
  (`type = "l"`), e.g., `color` or `linewidth`. Use
  [`ggplot2::scale_y_log10()`](https://ggplot2.tidyverse.org/reference/scale_continuous.html)
  for a logarithmic scale.

## Value

`profile_plot()` returns invisibly a list with the elements `order` (the
order used as indices of the used objects; a
[ser_permutation_vector](https://michael.hahsler.net/seriation/reference/ser_permutation_vector.md)
with the object labels as names and the seriation method, see
[`get_method()`](https://michael.hahsler.net/seriation/reference/ser_permutation_vector.md)),
`profile` (the heights of the bars: one value for each object in the
order, where the first value is `NA` since the first object has no
earlier objects), `dist_measure` (the name of the distance measure used:
the name of the measure for data, the method of a
[dist](https://rdrr.io/r/stats/dist.html) object, `"custom"` for a
function or `"given"` if the method of a
[dist](https://rdrr.io/r/stats/dist.html) object is not known), and
`sample` (the row numbers of the objects in `x` that were used, so
`sample[order]` is the order in terms of the rows of `x`; all rows if no
sample is used). `ggprofile_plot()` returns a
[`ggplot2::ggplot()`](https://ggplot2.tidyverse.org/reference/ggplot.html)
object. `profile_values()` returns only the profile as a numeric vector.

## Details

For a seriation order \\\pi\\ of \\n\\ objects, the profile value at
position \\i\\ is the distance to the nearest object that comes earlier
in the order:

\$\$p_i = \min\_{j \< i} d(\pi_i, \pi_j), \\ i = 2, \ldots, n,\$\$

where \\d\\ is the dissimilarity and \\p_1\\ is undefined (`NA`). A peak
marks a jump of the order to a different cluster. A strong cluster shows
as a peak followed by a valley.

The profile can be calculated for any order, but it is only informative
for orders that place the objects of a cluster next to each other (like
the orders created by `"MST_VAT"`, `"OLO"`, `"GW"`, or `"TSP"`). For
orders that mix clusters, the profile has many spikes. For data with low
clustering tendency, no clear peaks will be visible.

**Relationship to other methods:**

- OPTICS (Ankerst et al, 1999) produces similar cluster profiles. If the
  order is created by method `"MST_VAT"` (the order used by
  [`VAT()`](https://michael.hahsler.net/seriation/reference/VAT.md)),
  the profile contains the weights of the edges of the minimum spanning
  tree in the order they are added by Prim's algorithm. Cutting the
  largest of these edges results in single-link clusters. The profile is
  equivalent to the reachability plot of OPTICS (Ankerst et al, 1999)
  with `minPts = 2` (see
  [`dbscan::optics()`](https://michael.hahsler.net/dbscan/reference/optics.html)),
  where valleys are clusters.

- VATdt (Hu, 2012) also traces the diagonal of the ordered dissimilarity
  matrix as 1D curves, but it differs in several ways. Its d-curve is
  computed from averages of the matrix values in bands around the
  diagonal and is processed with a set of fixed parameters, so the curve
  depends on band widths and smoothing. The profile here uses no bands
  and no parameters: it is the exact distance to the nearest earlier
  object, so single peaks are not averaged away. VATdt is tied to the
  VAT order, while the profile can be computed for any seriation order.
  VATdt also includes an automatic procedure to find the number of
  clusters from the curve, which is not part of this function.

## References

Hu, Y. (2012): VATdt: Visual Assessment of Cluster Tendency Using
Diagonal Tracing. *American Journal of Computational Mathematics,*
**2**(1), 27–41.
[doi:10.4236/ajcm.2012.21004](https://doi.org/10.4236/ajcm.2012.21004)

Ankerst, M., Breunig, M. M., Kriegel, H. P., and Sander, J. (1999):
OPTICS: Ordering Points To Identify the Clustering Structure. *ACM
SIGMOD Record,* **28**(2), 49–60.
[doi:10.1145/304181.304187](https://doi.org/10.1145/304181.304187)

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
[`sample_methods`](https://michael.hahsler.net/seriation/reference/sample_methods.md)

## Author

Michael Hahsler

## Examples

``` r
set.seed(2)

n <- 400

x <- cbind(
 x = runif(4, 0, 1) + rnorm(n, sd = 0.1),
 y = runif(4, 0, 1) + rnorm(n, sd = 0.1)
)

plot(x, col=rep(1:4, times = 100), asp = 1)


# Spikes in the profile mark the borders between the 4 clusters shown as 
# valleys. The plot returns the used order which can be used in other plots. 
o <- profile_plot(x)

order_plot(x, order = o)


# Use a line
profile_plot(x, type = "l")


# Use cophenetic distances
profile_plot(x, dist_measure = cophenetic_dist)

profile_plot(x, dist_measure = 
                function(x) cophenetic_dist(x, hclust_method = "complete"))


o <- profile_plot(x, order = "TSP")

order_plot(x, order = o)


# Use the MST order of OPTICS
profile_plot(x, order = "MST_OPTICS")

# Equivalent to: plot(dbscan::optics(x, minPts = 2))

if (require("dbscan")) {
### Reachability distance is not symmetric and a matrix
# rd(o, q) = max(core(o), d(o, q))
reachability_dist <- function(x, minPts = 4) {
  d  <- as.matrix(dist(x))
  cd <- matrix(dbscan::coredist(x, minPts), nrow = nrow(d), ncol = ncol(d))
  pmax(d, cd)
}

# seriation's MST only works with symmetric distances, so we use only the 
# upper triangles.
profile_plot(x, order = "MST_OPTICS", dist_measure = function(x)
        as.dist(reachability_dist(x, minPts = 5), upper = TRUE))

# the plot is comparable to the reachability plot from OPTICS which uses
# the whole matrix
plot(dbscan::optics(x, minPts = 5))
}
#> Loading required package: dbscan
#> 
#> Attaching package: ‘dbscan’
#> The following object is masked from ‘package:stats’:
#> 
#>     as.dendrogram


```
