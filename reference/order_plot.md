# Order Plot: Show a Seriation Order in a 2D Projection of the Data

Projects the objects into two dimensions and draws the seriation order
as a path through the projected objects. This shows how the order moves
through the data: a good order for clustered data visits all objects of
a cluster before it jumps to the next cluster, and a good order for data
along a curve follows the curve.

## Usage

``` r
order_plot(
  x,
  order = "GW_single",
  sample = 1000,
  dist_measure = "euclidean",
  line_args = NULL,
  show_direction = TRUE,
  use_sample_weights = TRUE,
  main = "Order plot",
  sub = NULL,
  ...
)

ggorder_plot(
  x,
  order = "GW_single",
  sample = 1000,
  dist_measure = "euclidean",
  line_args = NULL,
  show_direction = TRUE,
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

- order:

  the order shown: the name of a seriation method for distance matrices
  (see
  [`list_seriation_methods()`](https://michael.hahsler.net/seriation/reference/registry_for_seriation_methods.md)),
  `TRUE` (default method), `FALSE` (identity), a function that creates
  the order from a `dist` object, or an existing order (e.g., a
  [ser_permutation_vector](https://michael.hahsler.net/seriation/reference/ser_permutation_vector.md)
  or an integer vector). See
  [`find_order()`](https://michael.hahsler.net/seriation/reference/find_order.md).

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

- line_args:

  a list with additional arguments for
  [`graphics::lines()`](https://rdrr.io/r/graphics/lines.html) (e.g.,
  `col`, `lwd`, `lty`) used to draw the order. The default is a red
  line. For `ggorder_plot()`, the list is passed on to
  [`ggplot2::geom_path()`](https://ggplot2.tidyverse.org/reference/geom_path.html)
  (e.g., `color`, `linewidth`).

- show_direction:

  logical; show the direction of the order by marking the first object
  with a circle and adding an arrow head to the last step of the path
  pointing to the last object. Both use the color of the path (red by
  default, see `line_args`).

- use_sample_weights:

  if the sample has weights (see
  [sample_methods](https://michael.hahsler.net/seriation/reference/sample_methods.md)),
  draw sampled objects with a size proportional to their weight (the
  size of the cells in
  [`VAT()`](https://michael.hahsler.net/seriation/reference/VAT.md),
  [`dissplot()`](https://michael.hahsler.net/seriation/reference/dissplot.md)
  and
  [`copheneticVAT()`](https://michael.hahsler.net/seriation/reference/copheneticVAT.md),
  the symbol area in `order_plot()` and the bar width in
  [`profile_plot()`](https://michael.hahsler.net/seriation/reference/profile_plot.md))?
  `TRUE`, `FALSE` (equal sizes) or, for the plots with an image
  ([`VAT()`](https://michael.hahsler.net/seriation/reference/VAT.md),
  [`dissplot()`](https://michael.hahsler.net/seriation/reference/dissplot.md)
  and
  [`copheneticVAT()`](https://michael.hahsler.net/seriation/reference/copheneticVAT.md)),
  a number (default 500) that is the maximal number of objects for which
  weights are used. Drawing cells of different sizes is slow for many
  objects and the sizes make little visible difference for large
  samples, so above the number the fast image with equal sizes is drawn
  and a message is shown. The default for `order_plot()` and
  [`profile_plot()`](https://michael.hahsler.net/seriation/reference/profile_plot.md)
  is `TRUE`. The ggplot2 versions do not use weights.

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
  [`graphics::plot()`](https://rdrr.io/r/graphics/plot.default.html)
  which draws the objects (e.g., `pch`, `col`, `main`). For
  `ggorder_plot()`, they are passed on to
  [`ggplot2::geom_point()`](https://ggplot2.tidyverse.org/reference/geom_point.html)
  (e.g., `color`, `size`).

## Value

`order_plot()` returns invisibly a list with the elements `order` (the
order shown as row indices of `coordinates`; a
[ser_permutation_vector](https://michael.hahsler.net/seriation/reference/ser_permutation_vector.md)
with the object labels as names and the seriation method, see
[`get_method()`](https://michael.hahsler.net/seriation/reference/ser_permutation_vector.md)),
`coordinates` (the 2D coordinates of the plotted objects, one row per
object), `sample` (the row numbers of the objects in `x` that were used,
so `sample[order]` is the order in terms of the rows of `x`; all rows if
no sample is used), and `weight` (only if weights are used: the weights
of the plotted objects), `explained` (the proportion of explained
variance, `NA` if the data are not projected), and `dist_measure` (the
name of the distance measure used: the name of the measure for data, the
method of a [dist](https://rdrr.io/r/stats/dist.html) object, `"custom"`
for a function or `"given"` if the method of a
[dist](https://rdrr.io/r/stats/dist.html) object is not known).
`ggorder_plot()` returns a
[`ggplot2::ggplot()`](https://ggplot2.tidyverse.org/reference/ggplot.html)
object.

## Details

The projection depends on the input:

- For a data set (matrix or data.frame), the data are projected with
  principal component analysis
  ([`stats::prcomp()`](https://rdrr.io/r/stats/prcomp.html)). Data with
  exactly two columns are plotted as they are.

- For a [dist](https://rdrr.io/r/stats/dist.html) object, the objects
  are projected with classical multidimensional scaling
  ([`stats::cmdscale()`](https://rdrr.io/r/stats/cmdscale.html)).

If the data are projected, the proportion of the variance explained by
the two dimensions is shown as the subtitle. For MDS, it is the
proportion of the sum of the positive eigenvalues that is covered by the
first two (see `GOF` in
[`stats::cmdscale()`](https://rdrr.io/r/stats/cmdscale.html)). A low
value means that the 2D plot distorts the distances substantially, and
the path may look worse than it is. You can replace the subtitle with
the argument `sub` (`ggorder_plot()`: add
[`ggplot2::labs()`](https://ggplot2.tidyverse.org/reference/labs.html)).
No subtitle is shown for data with two columns.

The path connecting the objects in the order is drawn with
[`graphics::lines()`](https://rdrr.io/r/graphics/lines.html).

Sampling (argument `sample`) is only used if `order` is created by
seriation (not for an existing order). The explained variance of a
projection is shown at the bottom of the plot.

If the sample has weights (e.g., from
[`sample_kmeans()`](https://michael.hahsler.net/seriation/reference/sample_methods.md),
see
[sample_methods](https://michael.hahsler.net/seriation/reference/sample_methods.md))
and the weights are not all equal, `order_plot()` draws each object with
a symbol area proportional to its weight (`cex`; a `cex` given in `...`
is multiplied by this factor).

## See also

Other plots:
[`VAT()`](https://michael.hahsler.net/seriation/reference/VAT.md),
[`VATdt()`](https://michael.hahsler.net/seriation/reference/VATdt.md),
[`bertinplot()`](https://michael.hahsler.net/seriation/reference/bertinplot.md),
[`copheneticVAT()`](https://michael.hahsler.net/seriation/reference/copheneticVAT.md),
[`dissplot()`](https://michael.hahsler.net/seriation/reference/dissplot.md),
[`hmap_dist()`](https://michael.hahsler.net/seriation/reference/hmap.md),
[`palette`](https://michael.hahsler.net/seriation/reference/palette.md),
[`pimage()`](https://michael.hahsler.net/seriation/reference/pimage.md),
[`plot_order`](https://michael.hahsler.net/seriation/reference/plot_order.md),
[`profile_plot()`](https://michael.hahsler.net/seriation/reference/profile_plot.md)

## Author

Michael Hahsler

## Examples

``` r
set.seed(1234)
# three clusters in random order
x <- create_mixture_data(150, k = 3, sd = .5, outliers = 10)

# Original randomized order
order_plot(x, order = "Identity")


# Data are plotted as they are (2 columns); the path visits one cluster
# after the other. The plot invisibly returns the found order.
o <- order_plot(x, order = "TSP")

str(o)
#> List of 5
#>  $ order       : 'ser_permutation_vector' Named int [1:150] 27 60 120 96 107 82 35 116 73 84 ...
#>   ..- attr(*, "names")= chr [1:150] "27" "60" "120" "96" ...
#>   ..- attr(*, "method")= chr "TSP"
#>  $ coordinates : num [1:150, 1:2] -5.39 9.65 -4.18 -5.01 -5.6 ...
#>  $ sample      : int [1:150] 1 2 3 4 5 6 7 8 9 10 ...
#>  $ explained   : num NA
#>  $ dist_measure: chr "euclidean"
#>  - attr(*, "plot")= chr "order_plot"
#>  - attr(*, "n")= int 150
#>  - attr(*, "dist_measure")= chr "euclidean"
#>  - attr(*, "class")= chr "plot_order"

# Distance matrix: the projection uses MDS
d <- dist(x)
order_plot(d, order = "OLO")


# Use an existing order and change the line
o <- seriate(d, "GW")
order_plot(d, order = o, 
           line_args = list(col = "blue", lwd = 2, lty = 2))


# With sampling. Points are resized depending on the sampled points represent
order_plot(x, sample = \(x) sample_mmrs(x, size = 15))
#> Using a maximin random (MMRS) sample of 15 of 150 objects. Use 'sample = NULL' to plot all objects.
```
