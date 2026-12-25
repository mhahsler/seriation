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
  mark_jumps = NULL,
  jump_args = list(lty = "dashed"),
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
  mark_jumps = NULL,
  jump_args = list(linetype = "dashed"),
  ...
)
```

## Arguments

- x:

  a `dist` object or a data set (a data matrix or a data.frame with
  objects as rows). For a data set, the distances between objects are
  calculated using `dist_measure` after sampling).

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

- line_args:

  a list with additional arguments for
  [`graphics::lines()`](https://rdrr.io/r/graphics/lines.html) (e.g.,
  `col`, `lwd`, `lty`) used to draw the order. The default is a red
  line. For `ggorder_plot()`, the list is passed on to
  [`ggplot2::geom_path()`](https://ggplot2.tidyverse.org/reference/geom_path.html)
  (e.g., `color`, `linewidth`).

- show_direction:

  logical; show the direction of the order by marking the first object
  with a large circle, the last object with a smaller circle, and adding
  an arrow head to the last step of the path. All use the color of the
  path (red by default, see `line_args`).

- mark_jumps:

  `NULL` (default) or a number. Steps of the path that are longer than
  `mark_jumps` (the Euclidean distance between the two objects in the 2D
  plot) are drawn with the arguments in `jump_args` (a dashed line by
  default). This makes jumps between clusters visible.

- jump_args:

  a list with arguments for drawing the jumps (see `mark_jumps`) in the
  same format as `line_args`. They replace the arguments in `line_args`
  for the jumps (e.g., `list(lty = "dotted", col = "orange")`). The
  default is `list(lty = "dashed")` (`ggorder_plot()`:
  `list(linetype = "dashed")`).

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
  [`graphics::plot()`](https://rdrr.io/r/graphics/plot.default.html)
  which draws the objects (e.g., `pch`, `col`, `main`). The default
  aspect ratio is `asp = 1` so distances in the 2D plot are not
  distorted; use `asp = NA` to fill the plot region. For
  `ggorder_plot()`, add
  [`ggplot2::coord_fixed()`](https://ggplot2.tidyverse.org/reference/coord_fixed.html)
  to the plot to get a fixed aspect ratio; its `...` arguments are
  passed on to
  [`ggplot2::geom_point()`](https://ggplot2.tidyverse.org/reference/geom_point.html)
  (e.g., `color`, `size`).

## Value

`order_plot()` returns invisibly a list with the elements `order` (the
order shown as row indices of `coordinates`; a
[ser_permutation](https://michael.hahsler.net/seriation/reference/ser_permutation.md)
like the result of
[`seriate()`](https://michael.hahsler.net/seriation/reference/seriate.md).
Use
[`get_order()`](https://michael.hahsler.net/seriation/reference/get_order.md)
to get the order as an integer vector with the object labels as names.
The seriation method is available with `get_method(order[[1]])`. If the
order was created by a hierarchical method (e.g., `"GW"` or `"OLO"`),
then `order[[1]]` also contains the dendrogram (an `hclust` object for
the plotted objects), else it is a
[ser_permutation_vector](https://michael.hahsler.net/seriation/reference/ser_permutation_vector.md)),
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
seriation (not for an existing order). An existing order of a sample can
be used with `sample` set to the sampled objects (a vector with the rows
of `x`, in the same order as the objects in `order` before it is
applied, e.g., the result of
[`sample_mmrs()`](https://michael.hahsler.net/seriation/reference/sample_methods.md);
see
[`extend_order()`](https://michael.hahsler.net/seriation/reference/extend_order.md)).
The explained variance of a projection is shown at the bottom of the
plot.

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
[`bertinplot()`](https://michael.hahsler.net/seriation/reference/bertinplot.md),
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
x <- create_mixture_data(50, k = 3, sd = .5, outliers = 10)

# Original randomized order
order_plot(x, order = "Identity")


# Order plot with default reordering
o <- order_plot(x)

o
#> order_plot(): Order of the objects used for plotting
#>   objects in the order: 50
#>   seriation method:     GW_single
#>   distance measure:     euclidean
#>   sample:               none (all objects are used)
#>   elements:             order, coordinates, sample, explained, dist_measure

str(get_order(o))
#>  Named int [1:50] 23 20 32 19 29 13 7 9 25 40 ...
#>  - attr(*, "names")= chr [1:50] "23" "20" "32" "19" ...
plot(get_hclust(o))


# Mark jumps (distance > 2) with dashed lines
order_plot(x, o, mark_jumps = 2)


# Distance matrix: the projection uses MDS
d <- dist(x)
order_plot(d, order = "OLO_complete")


# Use an existing order and change the line and do not show the direction
o <- seriate(d, "GW_single")
order_plot(d, order = o, show_direction = FALSE,
           line_args = list(col = "blue", lwd = 2, lty = 2))


# With sampling. Points are resized depending on the sampled points represent
set.seed(1234)
o <- order_plot(x, sample = \(x) sample_mmrs(x, size = 20), mark_jumps = 5)
#> Using a maximin random (MMRS) sample of 20 of 50 objects. Use 'sample = NULL' to plot all objects.

order_plot(x, o, mark_jumps = 5,  
           jump_args = list(col = NULL), show_direction = FALSE)
#> Using a maximin random (MMRS) sample of 20 of 50 objects. Use 'sample = NULL' to plot all objects.
```
