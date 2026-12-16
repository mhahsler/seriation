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
  use_sample_weights = TRUE,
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
  ...
)

profile_values(
  x,
  order = "GW_single",
  sample = 1000,
  dist_measure = "euclidean"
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
  size of the cells in
  [`VAT()`](https://michael.hahsler.net/seriation/reference/VAT.md),
  [`dissplot()`](https://michael.hahsler.net/seriation/reference/dissplot.md)
  and
  [`copheneticVAT()`](https://michael.hahsler.net/seriation/reference/copheneticVAT.md),
  the symbol area in
  [`order_plot()`](https://michael.hahsler.net/seriation/reference/order_plot.md)
  and the bar width in `profile_plot()`)? `TRUE`, `FALSE` (equal sizes)
  or, for the plots with an image
  ([`VAT()`](https://michael.hahsler.net/seriation/reference/VAT.md),
  [`dissplot()`](https://michael.hahsler.net/seriation/reference/dissplot.md)
  and
  [`copheneticVAT()`](https://michael.hahsler.net/seriation/reference/copheneticVAT.md)),
  a number (default 500) that is the maximal number of objects for which
  weights are used. Drawing cells of different sizes is slow for many
  objects and the sizes make little visible difference for large
  samples, so above the number the fast image with equal sizes is drawn
  and a message is shown. The default for
  [`order_plot()`](https://michael.hahsler.net/seriation/reference/order_plot.md)
  and `profile_plot()` is `TRUE`. The ggplot2 versions do not use
  weights.

- main:

  title of the plot. The ggplot2 versions have no `main` argument: add a
  title with
  [`ggplot2::labs()`](https://ggplot2.tidyverse.org/reference/labs.html).

- sub:

  subtitle of the plot shown below the title. The default `NULL` shows
  the distance measure and the seriation method (e.g., "Euclidean
  distance · GW_single order"). Use `""` to show no subtitle.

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
sample is used). If the sample has weights that are not all equal (see
[sample_methods](https://michael.hahsler.net/seriation/reference/sample_methods.md)),
`weight` (the weights of the used objects in their original order) is
also returned. `ggprofile_plot()` returns a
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
  clusters from the curve, which is not part of this function. It is
  available as
  [`VATdt()`](https://michael.hahsler.net/seriation/reference/VATdt.md).

Sampling (argument `sample`) is only used if `order` is created by
seriation (not for an existing order).

If the sample has weights (e.g., from
[`sample_kmeans()`](https://michael.hahsler.net/seriation/reference/sample_methods.md))
and the weights are not all equal, `profile_plot()` draws the width of
each bar (or the spacing of the line points) proportional to the weight
of the object, so the x-axis shows the number of represented objects.

## References

Hu, Y. (2012): VATdt: Visual Assessment of Cluster Tendency Using
Diagonal Tracing. *American Journal of Computational Mathematics,*
**2**(1), 27–41.
[doi:10.4236/ajcm.2012.21004](https://doi.org/10.4236/ajcm.2012.21004)

Ankerst, M., Breunig, M. M., Kriegel, H. P., and Sander, J. (1999):
OPTICS: Ordering Points To Identify the Clustering Structure. *ACM
SIGMOD Record,* **28**(2), 49–60.
[doi:10.1145/304181.304187](https://doi.org/10.1145/304181.304187)

Bezdek, J.C. and Hathaway, R.J. (2002): VAT: a tool for visual
assessment of (cluster) tendency. *Proceedings of the 2002 International
Joint Conference on Neural Networks (IJCNN '02),* Volume: 3, 2225–2230.

Hahsler, M. and Hornik, K. (2011): Dissimilarity plots: A visual
exploration tool for partitional clustering. *Journal of Computational
and Graphical Statistics,* **20**(2), 335–354.
[doi:10.1198/jcgs.2010.09139](https://doi.org/10.1198/jcgs.2010.09139)

## See also

Other plots:
[`VAT()`](https://michael.hahsler.net/seriation/reference/VAT.md),
[`VATdt()`](https://michael.hahsler.net/seriation/reference/VATdt.md),
[`bertinplot()`](https://michael.hahsler.net/seriation/reference/bertinplot.md),
[`copheneticVAT()`](https://michael.hahsler.net/seriation/reference/copheneticVAT.md),
[`dissplot()`](https://michael.hahsler.net/seriation/reference/dissplot.md),
[`hmap_dist()`](https://michael.hahsler.net/seriation/reference/hmap.md),
[`order_plot()`](https://michael.hahsler.net/seriation/reference/order_plot.md),
[`palette`](https://michael.hahsler.net/seriation/reference/palette.md),
[`pimage()`](https://michael.hahsler.net/seriation/reference/pimage.md),
[`plot_order`](https://michael.hahsler.net/seriation/reference/plot_order.md)

## Author

Michael Hahsler

## Examples

``` r
set.seed(2)

# four clusters in random order
x <- create_mixture_data(400, k = 4, sd = .5)
plot(x, col = attr(x, "id"), asp = 1)


# Spikes in the profile mark the borders between the 4 clusters shown as 
# valleys. The plot returns the used order which can be used in other plots. 
o <- profile_plot(x)

o
#> profile_plot(): Order of the objects used for plotting
#>   objects in the order: 400
#>   seriation method:     GW_single
#>   distance measure:     euclidean
#>   sample:               none (all objects are used)
#>   elements:             order, profile, sample, dist_measure

order_plot(x, order = o)


# Use a line
profile_plot(x, type = "l")


# Use cophenetic distances
profile_plot(x, dist_measure = dist_cophenetic)

profile_plot(x, dist_measure = 
                function(x) dist_cophenetic(x, hclust_method = "complete"))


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



# With sampling. Bars are resized depending on the sampled points represent
profile_plot(x, sample = \(x) sample_mmrs(x, size = 20))
#> Using a maximin random (MMRS) sample of 20 of 400 objects. Use 'sample = NULL' to plot all objects.

```
