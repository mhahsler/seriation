# Plot Heat Map Reordered Using Seriation

Provides heatmaps reordered using several different seriation methods.
This includes dendrogram based reordering with optimal leaf order and
matrix seriation-based heat maps.

## Usage

``` r
hmap(
  x,
  distfun = stats::dist,
  method = "OLO_complete",
  control = NULL,
  scale = c("none", "row", "column"),
  plot_margins = "auto",
  col = NULL,
  col_dist = grays(power = 2),
  row_labels = NULL,
  col_labels = NULL,
  ...
)

gghmap(
  x,
  distfun = stats::dist,
  method = "OLO_complete",
  control = NULL,
  scale = c("none", "row", "column"),
  prop = FALSE,
  ...
)
```

## Arguments

- x:

  a matrix or a dissimilarity matrix of class dist. If a dissimilarity
  matrix is used, then the `distfun` is ignored.

- distfun:

  function used to compute the distance (dissimilarity) between both
  rows and columns. For `gghmap()`, this parameter is passed on in
  `control`.

- method:

  a character strings indicating the used seriation algorithm (see
  [`seriate.dist()`](https://michael.hahsler.net/seriation/reference/seriate.md)).
  If the method results in a dendrogram then
  [`stats::heatmap()`](https://rdrr.io/r/stats/heatmap.html) is used to
  show the dendrograms, otherwise reordered distance matrices are shown
  instead.

- control:

  a list of control options passed on to the seriation algorithm
  specified in `method`.

- scale:

  character indicating if the values should be centered and scaled in
  either the row direction or the column direction, or none. Default is
  none.

- plot_margins:

  character indicating what to show in the margins. Options are:
  `"auto"`, `"dendrogram"`, `"distances"`, or `"none"`.

- col:

  a list of colors used.

- col_dist:

  colors used for displaying distances.

- row_labels, col_labels:

  a logical indicating if row and column labels in `x` should be
  displayed. If `NULL` then labels are displayed if the `x` contains the
  appropriate dimname and the number of labels is 25 or less. A
  character vector of the appropriate length with labels can also be
  supplied.

- ...:

  further arguments passed on to
  [`stats::heatmap()`](https://rdrr.io/r/stats/heatmap.html).

- prop:

  logical; change the aspect ratio so cells in the image have a equal
  width and height.

## Value

An invisible list with elements:

- rowInd, colInd:

  index permutation vectors.

- reorder_method:

  name of the method used to reorder the matrix.

The list may contain additional elements (dendrograms, colors, etc).

## Details

For dendrogram based heat maps, the arguments are passed on to
[`stats::heatmap()`](https://rdrr.io/r/stats/heatmap.html) in stats. The
following arguments for
[`heatmap()`](https://rdrr.io/r/stats/heatmap.html) cannot be used:
`margins`, `Rowv`, `Colv`, `hclustfun`, `reorderfun`.

For dendrogram based heat maps,
[`stats::heatmap()`](https://rdrr.io/r/stats/heatmap.html) creates its
own layout (using
[`graphics::layout()`](https://rdrr.io/r/graphics/layout.html)), so
these plots cannot be combined with `par(mfrow)` or
[`layout()`](https://rdrr.io/r/graphics/layout.html).

Heat maps that show the seriated distance matrices in the margins
(`plot_margins = "distances"`) and heat maps without margins
(`plot_margins = "none"`) are drawn with
[`pimage()`](https://michael.hahsler.net/seriation/reference/pimage.md)
using base graphics in a single plot, so they can be combined with
`par(mfrow)`, [`layout()`](https://rdrr.io/r/graphics/layout.html) and
[`split.screen()`](https://rdrr.io/r/graphics/screen.html). For distance
margins, the distances between the rows are shown left of the image and
the distances between the columns above the image. Both are drawn as
squares (of the size of the image's height and width), each with its own
color range and color key: the key for the row distances is above the
row distances and the key for the column distances is right of the
column distances. The row labels and the color key of the image are
shown right of the image (as in
[`pimage()`](https://michael.hahsler.net/seriation/reference/pimage.md)).
The title is centered over the image and the row distances. Further
arguments include:

- `prop` a logical indicating whether the height and width of `x` should
  be plotted proportional to its dimensions.

- `showdist` Display seriated dissimilarity matrices? Values are
  `"none"`, `"both"`, `"rows"` or `"columns"`.

- `key` which color keys are shown: `"none"` (or `FALSE`), `"matrix"`
  (the key for the image) or `"both"` (the default, also `TRUE`; the key
  for the image and the keys for the distance matrices shown in the
  margins).

- `key.lab` Label plotted next to the color key.

- `margins` the margins for the labels below and right of the image are
  calculated automatically or can be specified as a vector of two
  numbers (in lines).

- `zlim` range of values displayed.

- `col`, `col_dist` color palettes used.

- `main` plot title and `keylab` label of the color key.

## See also

Other plots:
[`VAT()`](https://michael.hahsler.net/seriation/reference/VAT.md),
[`bertinplot()`](https://michael.hahsler.net/seriation/reference/bertinplot.md),
[`copheneticVAT()`](https://michael.hahsler.net/seriation/reference/copheneticVAT.md),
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
data("Wood")

# Default heatmap does Euclidean distance, hierarchical clustering with
# complete-link and optimal leaf ordering. Note that the rows are
# ordered top-down in the seriation order (stats::heatmap orders in reverse)
hmap(Wood, main = "Wood (opt. leaf ordering)")

hmap(Wood, plot_margins = "distances", main = "Wood (opt. leaf ordering)")


# Heatmap with correlation-based distance, green-red color (greenred is
# predefined) and optimal leaf ordering and no row label
dist_cor <- function(x) as.dist(sqrt(1 - cor(t(x))))
hmap(Wood, distfun = dist_cor, col = greenred(100),
  main = "Wood (reordered by corr. between obs.)")


# Heatmap for distances
d <- dist(Wood)
hmap(d, main = "Wood (Euclidean distances)")


# order-based with dissimilarity matrices
hmap(Wood, method = "MDS_angle",
  col = greenred(100), col_dist = greens(100, power = 2),
  keylab = "norm. Expression", main = "Wood (reordered with distances)")


# Manually create a simple heatmap with pimage.
o <- seriate(Wood, method = "heatmap",
   control = list(dist_fun = dist, seriation_method = "OLO_ward"))
o
#> object of class ‘ser_permutation’, ‘list’
#> contains permutation vectors for 2-mode data
#> 
#>   vector length seriation method
#> 1           136          Heatmap
#> 2             6          Heatmap

pimage(Wood, o)


# Note: method heatmap calculates reordered hclust objects which can be used
#       for many heatmap implementations like the standard implementation in
#       package stats.
heatmap(Wood, Rowv = as.dendrogram(o[[1]]), Colv = as.dendrogram(o[[2]]))


# ggplot 2 version does not support dendrograms in the margin (for now)
if (require("ggplot2")) {
  library("ggplot2")

  gghmap(Wood) + labs(title = "Wood", subtitle = "Optimal leaf ordering")

  dist_cor <- function(x) as.dist(sqrt(1 - cor(t(x))))
  gghmap(Wood, distfun = dist_cor) +
    labs(title = "Wood", subtitle = "Reordered by correlation between observations") +
    scale_fill_gradient2(low = "darkgreen", high = "red")

  gghmap(d, prop = TRUE) +
    labs(title = "Wood", subtitle = "Euclidean distances, reordered")
}
#> Scale for fill is already present.
#> Adding another scale for fill, which will replace the existing scale.
```
