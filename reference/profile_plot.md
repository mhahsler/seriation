# Profile Plot: Profile of a Seriation Order

Plots the seriation profile of an order. The profile is defined as the
distance between an object and the objects before it in the order. This
distances are visualized as a bar chart.

## Usage

``` r
profile_plot(
  x,
  order = "GW_single",
  bandwidth = 1,
  bandwidth_aggregation = min,
  bandwidth_pairs = c("previous", "window"),
  type = c("h", "l"),
  mark_jumps = NULL,
  sample = 1000,
  dist_measure = "euclidean",
  use_sample_weights = TRUE,
  main = "Seriation profile",
  sub = NULL,
  ...
)

ggprofile_plot(
  x,
  order = "GW_single",
  bandwidth = 1,
  bandwidth_aggregation = min,
  bandwidth_pairs = c("previous", "window"),
  type = c("h", "l"),
  mark_jumps = NULL,
  sample = 1000,
  dist_measure = "euclidean",
  ...
)

profile_values(
  x,
  order = "GW_single",
  bandwidth = 1,
  bandwidth_aggregation = min,
  bandwidth_pairs = c("previous", "window"),
  sample = 1000,
  dist_measure = "euclidean"
)
```

## Arguments

- x:

  a `dist` object or a data set (a data matrix or a data.frame with
  objects as rows). For a data set, the distances between objects are
  calculated using `dist_measure` after sampling).

- order:

  the order used for the seriation profile: the name of a seriation
  method for distance matrices (see
  [`list_seriation_methods()`](https://michael.hahsler.net/seriation/reference/registry_for_seriation_methods.md)),
  `TRUE` (default method), `FALSE` (identity), a function that creates
  the order from a `dist` object, or an existing order (e.g., a
  [ser_permutation_vector](https://michael.hahsler.net/seriation/reference/ser_permutation_vector.md)
  or an integer vector). See
  [`find_order()`](https://michael.hahsler.net/seriation/reference/find_order.md).

- bandwidth:

  the number of previous objects in the order that are used. The profile
  value of an object is the aggregated by `bandwidth_aggregation`. The
  default is 1. `Inf` uses all previous objects (similar to the
  reachability plot of OPTICS).

- bandwidth_aggregation:

  the function (or its name) used to combine the distances into the
  profile value. The default is `min`. Other useful choices are `mean`,
  `median` and `max`. It is called with a numeric vector of distances
  and needs to return a single number.

- bandwidth_pairs:

  which distances are aggregated for each object: `"previous"` (default)
  uses the distances from the object to the `bandwidth` objects before
  it. `"window"` uses all pairwise distances among the `bandwidth + 1`
  objects in a window centered on the object (truncated at the ends of
  the order). The window version needs a finite `bandwidth`, takes \\O(n
  b^2)\\ time and makes only sense for aggregations like `mean`,
  `median` or `max` (a warning is given for `min`, since the smallest of
  many pairwise distances is not informative).

- type:

  what type of plot should be drawn: `"h"` draws vertical lines
  (histogram-like, makes the spikes easy to see) and `"l"` draws a line.
  See the argument `type` in
  [`graphics::plot()`](https://rdrr.io/r/graphics/plot.default.html).

- mark_jumps:

  `NULL` (default) or a number. Profile values (distances) larger than
  `mark_jumps` are shown in red. The same threshold can be used in
  [`order_plot()`](https://michael.hahsler.net/seriation/reference/order_plot.md)
  to mark the corresponding jumps along the path.

- sample:

  a single integer for the random sample size (default: 1000), a vector
  of object indices, a sampling function or `NULL` (no sampling). For
  other sampling methods, use a function that is called with `x` and
  returns a take vector, e.g., `\(x) sample_mmrs(x, size = 1000)`. See
  [sample_methods](https://michael.hahsler.net/seriation/reference/sample_methods.md)
  for the available sampling methods.

- dist_measure:

  used only if `x` is a data matrix or a data.frame. Either the name of
  a distance measure supported by
  [`stats::dist()`](https://rdrr.io/r/stats/dist.html) or a distance
  function that returns a [dist](https://rdrr.io/r/stats/dist.html)
  object. Default is `"euclidean"`.

- use_sample_weights:

  if the sample has weights (see
  [sample_methods](https://michael.hahsler.net/seriation/reference/sample_methods.md)),
  draw sampled objects with a size proportional to their weight. Since
  this is only fast and useful for small plots, a number (default: 500)
  can be specified for the maximal number of objects for which weights
  are used for drawing. The ggplot2 versions do not use weights.

- main:

  title of the plot. The ggplot2 versions have no `main` argument, add a
  title with
  [`ggplot2::labs()`](https://ggplot2.tidyverse.org/reference/labs.html).

- sub:

  subtitle of the plot shown below the title. The default `NULL` shows
  the distance measure and the seriation method. Use `""` to show no
  subtitle.

- ...:

  further arguments are passed on to
  [`graphics::plot()`](https://rdrr.io/r/graphics/plot.default.html).
  For example, `log = "y"` shows the seriation profile on a logarithmic
  scale. For `ggprofile_plot()`, they are passed on to
  [`ggplot2::geom_linerange()`](https://ggplot2.tidyverse.org/reference/geom_linerange.html).

## Value

`profile_plot()` returns invisibly a list with the elements `order` (the
order used as indices), `profile` (heights of the bars), `dist_measure`,
and `sample` (the row numbers of the objects in `x` that were used) If
the sample has weights `weight` is also returned.

`ggprofile_plot()` returns a
[`ggplot2::ggplot()`](https://ggplot2.tidyverse.org/reference/ggplot.html)
object.

`profile_values()` returns only the seriation profile as a numeric
vector.

## Details

For a seriation order, similar objects are close to each other in the
order. Visualizing the distance between ab object and its predecessors
in the order can show patterns (e.g., groups in the data).

For each object in the order, the distance to the closest of the
`bandwidth` objects that come directly before it in the order (by
default only the previous object).

Objects inside a compact cluster have small values (valleys). Moving on
to the next cluster requires a large step, so cluster borders show up as
spikes. The seriation profile is a 1D alternative to the dissimilarity
image shown by
[`dissplot()`](https://michael.hahsler.net/seriation/reference/dissplot.md).
It scales to a much larger number of objects.

For a seriation order \\\pi\\ of \\n\\ objects, the seriation profile
value at position \\i\\ is the distance to the nearest of the \\b\\
objects (the `bandwidth`) that come directly before it in the order:

\$\$p_i = \min\_{\max(1, i-b) \le j \< i} d(\pi_i, \pi_j), \\ i = 2,
\ldots, n,\$\$

where \\d\\ is the dissimilarity and \\p_1\\ is undefined (`NA`). With
`bandwidth = 1` (default), \\p_i\\ is the distance between consecutive
objects. With `bandwidth = Inf`, all earlier objects are used and
\\p_i\\ is the distance to the closest object that comes earlier in the
order. The minimum can be replaced by another aggregation function with
`bandwidth_aggregation`: `mean` (average linkage-like, smoother and
similar to the band averages in VATdt) or `max` (complete linkage-like,
shows the extent of a cluster). Note that a border between clusters is
then elevated for the next `bandwidth` objects, and that the values of
different aggregations are not comparable.

With `bandwidth_pairs = "window"`, the profile value at position \\i\\
aggregates not only the distances from object \\i\\ to its predecessors,
but all pairwise distances among the `bandwidth + 1` objects in a window
centered on object \\i\\ (the triangle of the distance matrix inside the
window): \\\pi\_{i - \lceil b/2 \rceil}, \ldots, \pi\_{i + \lfloor b/2
\rfloor}\\. It measures how compact the window is instead of how far the
new object is from the previous objects. The window is centered so that
a border between clusters peaks at the border. This is smoother, but the
border is blurred over about `bandwidth` positions. At the ends of the
order, the window is truncated. With `bandwidth = 1`, both versions are
the same (the first value is `NA`).

A peak marks a jump of the order to a different cluster. A strong
cluster shows as a peak followed by a valley.

The seriation profile can be calculated for any order, but it is only
informative for orders that place the objects of a cluster next to each
other (like the orders created by `"MST"`, `"OLO"`, `"GW"`, or `"TSP"`).
For orders that mix clusters, the seriation profile has many spikes. For
data with low clustering tendency, no clear peaks will be visible.

**Relationship to other methods:**

- OPTICS (Ankerst et al, 1999) produces a similar reachability plot.
  OPTIICS uses the reachability distance, arranges the objects by the
  order in which they are added by Prim's algorithm to the minimum
  spanning tree (seriation method `"MST"`), and creates a seriation
  profile with `bandwidth = Inf`. The seriation profile on distances
  with `bandwidth = Inf` is equivalent to the reachability plot of
  OPTICS with `minPts = 2` (see
  [`dbscan::optics()`](https://michael.hahsler.net/dbscan/reference/optics.html)),
  where valleys are clusters.

- VATdt (Hu, 2012) also traces the diagonal of the ordered dissimilarity
  matrix as 1D curves, but it differs in several ways. Its d-curve is
  computed from averages of the matrix values in bands around the
  diagonal and is processed with a set of fixed parameters, so the curve
  depends on band widths and smoothing. The seriation profile here uses
  by default a minimum over the `bandwidth` previous objects instead of
  averages and no smoothing, so single peaks are not averaged away.
  VATdt is tied to the VAT order, while the seriation profile can be
  computed for any seriation order. VATdt also includes an automatic
  procedure to find the number of clusters from the curve, which is not
  part of this function.

Sampling (argument `sample`) is only used if `order` is created by
seriation (not for an existing order). An existing order of a sample can
be used with `sample` set to the sampled objects (a vector with the rows
of `x`, in the same order as the objects in `order` before it is
applied, e.g., the result of
[`sample_mmrs()`](https://michael.hahsler.net/seriation/reference/sample_methods.md);
see
[`extend_order()`](https://michael.hahsler.net/seriation/reference/extend_order.md)).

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
[`bertinplot()`](https://michael.hahsler.net/seriation/reference/bertinplot.md),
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
x <- create_mixture_data(300, k = 4, 
      size = c(2, 2, 1, 1), sd = 2, outliers = 20)
plot(x, col = attr(x, "id") + 1, asp = 1)


# Spikes in the seriation profile show the borders 
# between the 4 clusters shown as valleys. 
# The plot returns the used order which can be used in other plots. 
o <- profile_plot(x)

o
#> profile_plot(): Order of the objects used for plotting
#>   objects in the order: 300
#>   seriation method:     GW_single
#>   distance measure:     euclidean
#>   sample:               none (all objects are used)
#>   elements:             order, profile, sample, dist_measure

# Mark distances larger than 5 in red 
profile_plot(x, order = o, mark_jumps = 5)


# Order plot can show the jumps. Note that it shows any jump,
# not just distances to any points before in the order.  
order_plot(x, order = o, mark_jumps = 5)


# The order also contains the order as a vector and a reordered dendrogram
str(get_order(o))
#>  Named int [1:300] 217 26 84 229 149 170 103 56 293 43 ...
#>  - attr(*, "names")= chr [1:300] "217" "26" "84" "229" ...
plot(get_hclust(o), labels = FALSE)


# Smooth the profile: median distances to the previous 10 objects using lines
profile_plot(x, order = o, type = "l", bandwidth = 10)


# Use the median instead of the min
profile_plot(x, o, type = "l",  bandwidth = 10, 
             bandwidth_aggregation = median)


# Use the geometric mean
profile_plot(x, o, type = "l", bandwidth = 10, 
             bandwidth_aggregation = \(x)  exp(mean(log(x))))


# Average of all pairwise distances in a window centered on each object
# (compactness of the window)
profile_plot(x, o, type = "l", bandwidth = 5, 
             bandwidth_aggregation = mean, bandwidth_pairs = "window")


# Using cophenetic distances can make the clusters more visible
profile_plot(x, o, dist_measure = \(x)
  cophenetic(hclust(dist(x), method = "complete")),
  mark_jumps = 20)


# Visualize TSP order
o <- profile_plot(x, order = "TSP")

order_plot(x, order = o, mark_jumps = 3)


# Use the MST order of OPTICS
profile_plot(x, order = \(d) seriate(d, "MST",
  control = list(start = 1L, ties = "lower_id")), bandwidth = Inf)


if (require("dbscan")) {
# Equivalent to: 
plot(dbscan::optics(x, minPts = 2))

### Use reachability distances: seriation's MST only works with symmetric 
# distances, so we use only the upper triangle here.
profile_plot(x,
  order = \(d) seriate(d, "MST",
    control = list(start = 1L, ties = "lower_id")),
  bandwidth = Inf,
  dist_measure = \(x)
    as.dist(dbscan::reachdist(x, minPts = 5), upper = TRUE))

# the plot is comparable to the reachability plot from OPTICS which uses
# the asymmetric measure which results in a different cluster order.
plot(dbscan::optics(x, minPts = 5))
}
#> Loading required package: dbscan
#> 
#> Attaching package: ‘dbscan’
#> The following object is masked from ‘package:stats’:
#> 
#>     as.dendrogram




# With sampling. Bars are resized depending on the sampled points represent
set.seed(1234)
o <- profile_plot(x, sample = \(x) sample_mmrs(x, size = 20),
                  mark_jumps = 10)
#> Using a maximin random (MMRS) sample of 20 of 300 objects. Use 'sample = NULL' to plot all objects.

order_plot(x, o, mark_jumps = 10)
#> Using a maximin random (MMRS) sample of 20 of 300 objects. Use 'sample = NULL' to plot all objects.

order_plot(x, o, mark_jumps = 10, 
           jump_args = list(col = NULL), 
           show_direction = FALSE) 
#> Using a maximin random (MMRS) sample of 20 of 300 objects. Use 'sample = NULL' to plot all objects.
```
