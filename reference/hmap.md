# Plot Heat Map Reordered Using Seriation

Provides heatmaps reordered using several different seriation methods.
For general seriation orders, distance matrices are shown in the
margins. For hierarchical clustering-based, dendrograms can be shown.

## Usage

``` r
hmap_dist(
  x,
  order = "OLO_complete",
  sample = 1000,
  dist_measure = "euclidean",
  scale = c("none", "row", "column"),
  col = NULL,
  main = "",
  sub = NULL,
  asp = NA,
  zlim = NULL,
  showdist = "both",
  margins = NULL,
  margin_parameter = list(),
  prop = NULL,
  ...
)

hmap_dendrogram(
  x,
  order = "OLO_complete",
  sample = 1000,
  dist_measure = "euclidean",
  scale = c("none", "row", "column"),
  col = NULL,
  row_labels = NULL,
  col_labels = NULL,
  sub = NULL,
  ...
)

gghmap(
  x,
  distfun = stats::dist,
  order = "OLO_complete",
  control = NULL,
  scale = c("none", "row", "column"),
  asp = NA,
  prop = NULL,
  ...
)

hmap(
  x,
  distfun = stats::dist,
  order = "OLO_complete",
  control = NULL,
  scale = c("none", "row", "column"),
  plot_margins = "auto",
  col = NULL,
  col_dist = grays(power = 2),
  row_labels = NULL,
  col_labels = NULL,
  margin_parameter = list(),
  ...
)
```

## Arguments

- x:

  a matrix or a dissimilarity matrix of class dist. If a dissimilarity
  matrix is used, then `distfun`/`dist_measure` is ignored.

- order:

  a character string with the name of the seriation method used (see
  [`seriate.dist()`](https://michael.hahsler.net/seriation/reference/seriate.md)),
  a character vector with two names (the methods used for the rows and
  for the columns; not for [dist](https://rdrr.io/r/stats/dist.html)
  objects) or an existing order: the result of a seriation function (see
  [`find_order()`](https://michael.hahsler.net/seriation/reference/find_order.md))
  with the permutations for the rows and columns (for a
  [dist](https://rdrr.io/r/stats/dist.html) object, one permutation). If
  the order contains dendrograms (e.g., for `"OLO_complete"`) then
  [`stats::heatmap()`](https://rdrr.io/r/stats/heatmap.html) is used to
  show them in the margins of `hmap()`, otherwise reordered distance
  matrices are shown instead. The former argument `method` was renamed
  to `order`. Using `method` is deprecated and gives a warning.

- sample:

  `NULL`, a single integer, a vector of object indices or a function
  (see
  [`order_plot()`](https://michael.hahsler.net/seriation/reference/order_plot.md)).
  If `x` has more than `sample` rows, a random sample of rows is shown
  (only used if the order is created by seriation, not for an existing
  order). The columns are not sampled. Use `NULL` to always show all
  rows.

- dist_measure:

  used only if `x` is a data matrix or a data.frame. Either the name of
  a distance measure supported by
  [`stats::dist()`](https://rdrr.io/r/stats/dist.html) (`"euclidean"`,
  `"maximum"`, `"manhattan"`, `"canberra"`, `"binary"` or `"minkowski"`)
  or a function that takes a matrix (objects are rows) and returns a
  [dist](https://rdrr.io/r/stats/dist.html) object. The measure is used
  for the rows and the columns (the transposed data).

- scale:

  character indicating if the values should be centered and scaled in
  either the row direction or the column direction, or none. Default is
  none.

- col:

  a list of colors used.

- main:

  plot title.

- sub:

  subtitle of the plot (for `hmap()` pass it in `...`). The default
  `NULL` shows the distance measure and the seriation method (e.g.,
  "Euclidean distance · OLO_complete order"). Use `""` to show no
  subtitle.

- asp:

  the aspect ratio of the cells in the image (height divided by width).
  `1` gives square cells and the default `NA` fills the available space.

- zlim:

  vector with two elements giving the range (min, max) for representing
  the values in the matrix.

- showdist:

  which seriated distance matrices to show: `"both"` (default), `"row"`,
  `"column"` or `"none"`.

- margins:

  number of lines for the labels below and right of the image
  (calculated automatically if `NULL`).

- margin_parameter:

  a list with options for the two distance matrices in the margins:
  `col` (colors, default `grays(power = 2)`) and `key` (logical; show a
  color key for each distance matrix? default `TRUE`).

- prop:

  deprecated; use `asp = 1` instead of `prop = TRUE` and `asp = NA`
  instead of `prop = FALSE`.

- ...:

  further arguments. For `hmap_dist()` they are passed on to
  [`pimage()`](https://michael.hahsler.net/seriation/reference/pimage.md).
  Otherwise they are passed on to
  [`stats::heatmap()`](https://rdrr.io/r/stats/heatmap.html).

- row_labels, col_labels:

  a logical indicating if row and column labels in `x` should be
  displayed. If `NULL` then labels are displayed if the `x` contains the
  appropriate dimname and the number of labels is 25 or less. A
  character vector of the appropriate length with labels can also be
  supplied.

- distfun:

  function used to compute the distance (dissimilarity) between both
  rows and columns (`hmap()` and `gghmap()` only; for `gghmap()`, this
  parameter is passed on in `control`). `hmap_dist()` and
  `hmap_dendrogram()` use `dist_measure`.

- control:

  a list of control options passed on to the seriation algorithm
  specified in `order` (only `hmap()`; for the other functions seriate
  with
  [`seriate()`](https://michael.hahsler.net/seriation/reference/seriate.md)
  and pass the result as `order`).

- plot_margins:

  character indicating what to show in the margins. Options are:
  `"auto"`, `"dendrogram"`, `"distances"`, or `"none"`.

- col_dist:

  colors used for displaying distances. Same as `margin_parameter$col`.

## Value

An invisible list with elements:

- rowInd, colInd:

  index permutation vectors.

- reorder_method:

  name of the method used to reorder the matrix.

The list may contain additional elements (dendrograms, colors, etc).

## Details

### Heatmaps with distance matrices

`hmap_dist()` draws the heat map with
[`pimage()`](https://michael.hahsler.net/seriation/reference/pimage.md)
and adds the seriated distance matrices of the rows (left) and the
columns (top) in the margins. This follows the matrix visualization
approach of Legát (2005) and can be used with any seriation method or
manually created orders. Additional arguments in `...` (e.g., `zlim`,
`key`, `keylab`, `sub`) are passed on to
[`pimage()`](https://michael.hahsler.net/seriation/reference/pimage.md).
The distance matrices options are set with `margin_parameter`.

### Heatmaps with dendrograms

For dendrogram-based heat maps, the arguments are passed on to
[`stats::heatmap()`](https://rdrr.io/r/stats/heatmap.html) in stats. The
following arguments for
[`heatmap()`](https://rdrr.io/r/stats/heatmap.html) cannot be used:
`Rowv`, `Colv`, `hclustfun`, `reorderfun`.

### Deprecated: hmap()

`hmap()` is deprecated. It is only kept for compatibility and chooses
between `hmap_dist()` and `hmap_dendrogram()` with `plot_margins`. Use
`hmap_dist()` or `hmap_dendrogram()` instead.

## References

Legát, D. (2005): Matrix Visualization. *WDS'05 Proceedings of
Contributed Papers, Part I,* 126–131. Prague: Matfyzpress.

## See also

Other plots:
[`VAT()`](https://michael.hahsler.net/seriation/reference/VAT.md),
[`bertinplot()`](https://michael.hahsler.net/seriation/reference/bertinplot.md),
[`dissplot()`](https://michael.hahsler.net/seriation/reference/dissplot.md),
[`order_plot()`](https://michael.hahsler.net/seriation/reference/order_plot.md),
[`palette`](https://michael.hahsler.net/seriation/reference/palette.md),
[`pimage()`](https://michael.hahsler.net/seriation/reference/pimage.md),
[`plot_order`](https://michael.hahsler.net/seriation/reference/plot_order.md),
[`profile_plot()`](https://michael.hahsler.net/seriation/reference/profile_plot.md)

## Author

Michael Hahsler

## Examples

``` r
# we will use a sampe of 50 trees from the Wood dataset
data("Wood")
set.seed(1234)
Wood <- Wood[sample(nrow(Wood), 50), ]

# Default heatmap does Euclidean distance, hierarchical clustering with
# complete-link and optimal leaf ordering. Note that the rows are
# ordered top-down in the seriation order (stats::heatmap orders in reverse)
hmap_dendrogram(Wood, main = "Wood")

hmap_dist(Wood, main = "Wood")


# Heatmap with correlation-based distance, green-red color (greenred is
# predefined) and optimal leaf ordering and no row label
dist_cor <- function(x) as.dist(sqrt(2 * (1 - cor(t(x)))))
hmap_dendrogram(Wood, dist_measure = dist_cor, col = greenred(100),
  main = "Wood")


# large matrices: a random sample of the rows is shown (default: 1000)
hmap_dist(Wood, sample = 10)
#> Using a random sample of 10 of 50 objects. Use 'sample = NULL' to plot all objects.


# a different distance measure for rows and columns
hmap_dist(Wood, dist_measure = "manhattan")


# Heatmap for distances
d <- dist(Wood)
hmap_dendrogram(d, main = "Wood")


# order-based with dissimilarity matrices
hmap_dist(Wood, order = "MDS_angle", col = greenred(100),
  keylab = "norm. Expression", main = "Wood", 
  margin_parameter = list(col = greens(100, power = 2)))


# use different seriation methods for the rows and the columns
hmap_dist(Wood, order = c("OLO_complete", "Identity"))


# Manually create a simple heatmap with pimage.
o <- seriate(Wood, method = "OLO_ward")
o
#> object of class ‘ser_permutation’, ‘list’
#> contains permutation vectors for 2-mode data
#> 
#>   vector length seriation method
#> 1            50         OLO_ward
#> 2             6         OLO_ward

pimage(Wood, o)


# an existing order (the result of seriate()) can also be used with hmap()
hmap_dist(Wood, order = o)

hmap_dendrogram(Wood, order = o)


# Note: method heatmap calculates reordered hclust objects which can be used
#       for many heatmap implementations like the standard implementation in
#       package stats.
heatmap(Wood, Rowv = as.dendrogram(o[[1]]), Colv = as.dendrogram(o[[2]]))


# ggplot 2 version does not support dendrograms in the margin (for now)
if (require("ggplot2")) {
  library("ggplot2")

  gghmap(Wood) + labs(title = "Wood", subtitle = "Optimal leaf ordering")

  gghmap(Wood, distfun = dist_cor) +
    labs(title = "Wood", subtitle = "Reordered by correlation between observations") +
    scale_fill_gradient2(low = "darkgreen", high = "red")
}
#> Scale for fill is already present.
#> Adding another scale for fill, which will replace the existing scale.
```
