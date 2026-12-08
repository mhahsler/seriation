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
  main = "Order plot",
  ...
)

ggorder_plot(
  x,
  order = "GW_single",
  sample = 1000,
  dist_measure = "euclidean",
  line_args = NULL,
  ...
)
```

## Arguments

- x:

  a `dist` object or a data set (a data matrix or a data.frame with
  objects as rows). Note that only objects of class
  [dist](https://rdrr.io/r/stats/dist.html) are interpreted as
  distances.

- order:

  the order shown. Either the name of a seriation method for distance
  matrices (see
  [`list_seriation_methods()`](https://michael.hahsler.net/seriation/reference/registry_for_seriation_methods.md)),
  or an existing order as a
  [ser_permutation_vector](https://michael.hahsler.net/seriation/reference/ser_permutation_vector.md),
  [ser_permutation](https://michael.hahsler.net/seriation/reference/ser_permutation.md)
  or an integer vector with the order of the objects.

- sample:

  integer; number of objects to sample for larger data sets (`NULL`
  means no sampling). Sampling is only used if `order` is the name of a
  seriation method.

- dist_measure:

  distance measure used to seriate if `x` is a data set. Either the name
  of a measure supported by
  [`stats::dist()`](https://rdrr.io/r/stats/dist.html) or a function
  that returns a [dist](https://rdrr.io/r/stats/dist.html) object for
  the rows of a data matrix.

- line_args:

  a list with additional arguments for
  [`graphics::lines()`](https://rdrr.io/r/graphics/lines.html) (e.g.,
  `col`, `lwd`, `lty`) used to draw the order. The default is a red
  line. For `ggorder_plot()`, the list is passed on to
  [`ggplot2::geom_path()`](https://ggplot2.tidyverse.org/reference/geom_path.html)
  (e.g., `color`, `linewidth`).

- main:

  title of the plot created by `order_plot()`. The ggplot2 version has
  no `main` argument: add a title with
  [`ggplot2::labs()`](https://ggplot2.tidyverse.org/reference/labs.html).

- ...:

  further arguments are passed on to
  [`graphics::plot()`](https://rdrr.io/r/graphics/plot.default.html)
  which draws the objects (e.g., `pch`, `col`, `main`, `sub`). For
  `ggorder_plot()`, they are passed on to
  [`ggplot2::geom_point()`](https://ggplot2.tidyverse.org/reference/geom_point.html)
  (e.g., `color`, `size`).

## Value

`order_plot()` returns invisibly a list with the elements `coordinates`
(the 2D coordinates of the plotted objects, one row per object), `order`
(the order shown, as row indices of `coordinates`), `sample` (the row
numbers of the objects in `x` that were used, so `sample[order]` is the
order in terms of the rows of `x`; all rows if no sample is used), and
`explained` (the proportion of explained variance, `NA` if the data are
not projected). `ggorder_plot()` returns a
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

## See also

Other plots:
[`VAT()`](https://michael.hahsler.net/seriation/reference/VAT.md),
[`bertinplot()`](https://michael.hahsler.net/seriation/reference/bertinplot.md),
[`copheneticVAT()`](https://michael.hahsler.net/seriation/reference/copheneticVAT.md),
[`dissplot()`](https://michael.hahsler.net/seriation/reference/dissplot.md),
[`hmap()`](https://michael.hahsler.net/seriation/reference/hmap.md),
[`palette`](https://michael.hahsler.net/seriation/reference/palette.md),
[`pimage()`](https://michael.hahsler.net/seriation/reference/pimage.md),
[`profile_plot()`](https://michael.hahsler.net/seriation/reference/profile_plot.md)

## Author

Michael Hahsler

## Examples

``` r
set.seed(1234)
x <- rbind(
  cbind(rnorm(50, 0, .5), rnorm(50, 0, .5)),
  cbind(rnorm(50, 5, .5), rnorm(50, 5, .5)),
  cbind(rnorm(50, 10, .5), rnorm(50, 0, .5))
)
x <- x[sample(nrow(x)), ]

# Original randomized order
order_plot(x, order = "Identity")


# Data are plotted as they are (2 columns); the path visits one cluster
# after the other
order_plot(x, order = "TSP")


# Distance matrix: the projection uses MDS
d <- dist(x)
order_plot(d, order = "OLO")


# Use an existing order and change the line
o <- seriate(d, "GW")
order_plot(d, order = o, 
           line_args = list(col = "blue", lwd = 2, lty = 2))
```
