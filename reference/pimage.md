# Permutation Image Plot

Provides methods for matrix shading, i.e., displaying a color image for
matrix (including correlation matrices and data frames) and `dist`
objects given an optional permutation. Compared with
[image](https://rdrr.io/r/graphics/image.html) in graphics, it
represents rows and columns in the same order as in the provided matrix
and it includes a color key.

## Usage

``` r
pimage(
  x,
  order = FALSE,
  col = NULL,
  main = "",
  sub = NULL,
  xlab = "",
  ylab = "",
  zlim = NULL,
  key = TRUE,
  keylab = "",
  symkey = TRUE,
  upper_tri = TRUE,
  lower_tri = TRUE,
  diag = TRUE,
  row_labels = NULL,
  col_labels = NULL,
  asp = NULL,
  flip_axes = FALSE,
  reverse_columns = FALSE,
  weight = NULL,
  prop = NULL,
  ...
)

ggpimage(
  x,
  order = NULL,
  zlim = NULL,
  upper_tri = TRUE,
  lower_tri = TRUE,
  diag = TRUE,
  row_labels = NULL,
  col_labels = NULL,
  asp = NULL,
  flip_axes = FALSE,
  reverse_columns = FALSE,
  prop = NULL,
  ...
)

pimage_grid(
  x,
  order = FALSE,
  col = NULL,
  main = "",
  sub = NULL,
  xlab = "",
  ylab = "",
  zlim = NULL,
  key = TRUE,
  keylab = "",
  symkey = TRUE,
  upper_tri = TRUE,
  lower_tri = TRUE,
  diag = TRUE,
  row_labels = NULL,
  col_labels = NULL,
  asp = NULL,
  flip_axes = FALSE,
  reverse_columns = FALSE,
  weight = NULL,
  prop = NULL,
  ...,
  newpage = TRUE,
  pop = TRUE,
  gp = NULL
)
```

## Arguments

- x:

  a matrix, a data.frame, a table (e.g., a contingency table created
  with [`table()`](https://rdrr.io/r/base/table.html)), or an object of
  class `dist`.

- order:

  a logical where `FALSE` (the default) means no reordering and `TRUE`
  applies a permutation using the default seriation method for the type
  of `x`. Alternatively, the name of a seriation method, a function that
  creates the order, or any object that can be coerced to class
  `ser_permutation` can be supplied. See
  [`find_order()`](https://michael.hahsler.net/seriation/reference/find_order.md).

- col:

  a list of colors used. If `NULL`, a gray scale is used (for matrix
  larger values are displayed darker and for `dist` smaller distances
  are darker). For matrices containing logical data, black and white is
  used. For matrices containing negative values a symmetric diverging
  color palette is used.

- main:

  plot title.

- sub:

  plot subtitle shown right below the title. `NULL` (default) shows no
  subtitle.

- xlab, ylab:

  labels for the x and y axes.

- zlim:

  vector with two elements giving the range (min, max) for representing
  the values in the matrix.

- key:

  logical; add a color key? No key is available for logical matrices.

- keylab:

  string plotted next to the color key.

- symkey:

  logical; if `x` contains negative values, should the color palate be
  symmetric (zero is in the middle)?

- upper_tri, lower_tri, diag:

  a logical indicating whether to show the upper triangle, the lower
  triangle or the diagonal of the (distance) matrix.

- row_labels, col_labels:

  a logical indicating if row and column labels in `x` should be
  displayed. If `NULL` then labels are displayed if the `x` contains the
  appropriate dimname and the number of labels is 25 or less. A
  character vector of the appropriate length with labels can also be
  supplied.

- asp:

  the aspect ratio of the cells (height divided by width, see
  [`graphics::plot.window()`](https://rdrr.io/r/graphics/plot.window.html)).
  `asp = 1` gives square cells and `NA` fills the plot region. The
  default `NULL` uses `1` for distance matrices and symmetric matrices
  and `NA` for other matrices.

- flip_axes:

  logical; exchange rows and columns for plotting.

- reverse_columns:

  logical; revers the order of how the columns are displayed.

- weight:

  `NULL` (default) or a vector with a positive weight for each row of
  `x`. For distance matrices the weights are used for rows and columns.
  For other matrices, the weights are used for rows and a list with the
  two elements (weights for rows, weights for columns; `NULL` means
  equal weights) can be used to also weight the columns. Weights are
  given in the original order of the objects and are reordered with
  `order`. Weighted images draw every cell as a rectangle and are slower
  for large matrices.

- prop:

  deprecated; use `asp = 1` instead of `prop = TRUE` and `asp = NA`
  instead of `prop = FALSE`.

- ...:

  if `order` is the name of a seriation method then further arguments
  are passed on to the seriation method, otherwise they are ignored.

- newpage, pop, gp:

  used only by `pimage_grid()`: start plot on a new page, pop the
  viewports after plotting, and use the supplied `gpar` object (see
  grid).

## Value

Invisibly returns the
[ser_permutation](https://michael.hahsler.net/seriation/reference/ser_permutation.md)
that was used to order the image (the identity permutation if `order` is
`NULL`).

## Details

The permutation image plot arranges colored rectangles (pixels) to
represent the values in the matrix. The rectangles represent a matrix in
its original row and column orientation
([`graphics::image()`](https://rdrr.io/r/graphics/image.html) reverses
the rows). This makes visual inspection of matrices easier. Rows and
columns can be permuted resulting in a simple heatmap display.

The
[`dissplot()`](https://michael.hahsler.net/seriation/reference/dissplot.md)
provides a convenient interface for plotting distance date including,
sampling, ordering and grouping with clustering.

Three implementations are provided: `pimage()` uses base graphics,
`pimage_grid()` uses the grid graphics engine and `ggpimage()` uses
ggplot2.

**Base graphics plot:** `pimage()` draws with
[`graphics::image()`](https://rdrr.io/r/graphics/image.html) using
`useRaster = TRUE`, which is fast for large matrices. If weights are
provided then the rectangles are sized proportional to the weights. Note
that this makes the plot slow for larger matrices.

**Grid-based plot:** `pimage_grid()` has the same interface as
`pimage()` with the additional arguments `newpage`, `pop` and `gp`. The
viewports used for plotting are called: `"plot"`, `"image"` and
`"colorkey"`. You can use grid functions to manipulate the plots.

**ggplot2-based plot:** A ggplot2 object is returned. Colors, axis
limits and other visual aspects can be added using standard ggplot2
functions (`labs`, `scale_fill_continuous`, `labs`, etc.).

## See also

Other plots:
[`VAT()`](https://michael.hahsler.net/seriation/reference/VAT.md),
[`bertinplot()`](https://michael.hahsler.net/seriation/reference/bertinplot.md),
[`dissplot()`](https://michael.hahsler.net/seriation/reference/dissplot.md),
[`hmap_dist()`](https://michael.hahsler.net/seriation/reference/hmap.md),
[`order_plot()`](https://michael.hahsler.net/seriation/reference/order_plot.md),
[`palette`](https://michael.hahsler.net/seriation/reference/palette.md),
[`plot_order`](https://michael.hahsler.net/seriation/reference/plot_order.md),
[`profile_plot()`](https://michael.hahsler.net/seriation/reference/profile_plot.md)

## Author

Christian Buchta and Michael Hahsler

## Examples

``` r
set.seed(1234)
data(iris)
x <- as.matrix(iris[sample(nrow(iris), 20) , -5])

pimage(x)

pimage(x, asp = 1)


# default ordering for matrix is PCA
pimage(x, order = TRUE)


# use heatmap with OLO_single reordering for both margins instead
pimage(x, order = "OLO_single")


# A matrix with positive and negative values
x_scaled <- scale(x)
pimage(x_scaled, order = TRUE)


## Example: Distance Matrix
d <- dist(x)
pimage(d)

o <- pimage(d, order = TRUE)

o
#> object of class ‘ser_permutation’, ‘list’
#> contains permutation vectors for 1-mode data
#> 
#>   vector length seriation method
#> 1            20         Spectral

# Suppress the upper triangle and diagonal
pimage(d, order = TRUE, upper_tri = FALSE, diag = FALSE)


# Show only distances that are smaller than 2 using limits on z.
pimage(d, order = TRUE, zlim = c(0, 3))


# Add a subtitle below the title
pimage(d, order = TRUE, 
       main = "Iris Distance Matrix", 
       sub = "Seriated with the default method")


## the base graphics version can be used with par(mfrow) or layout()
op <- par(mfrow = c(1, 2))
pimage(x, main = "Data")
pimage(d, order = TRUE, main = "Distances")

par(op)

## weighted images: We take as sample using mmrs and
## plot the rectangles proportional to the number of points represented by
## each sampled point.
set.seed(1234)
take <- sample_mmrs(x, 10)
d_sample <- dist(x[take, ])
pimage(d_sample, order = TRUE, 
       weight = attr(take, "weight"), 
       main = "Weighted by cluster size")



## ggplot2 Examples
if (require("ggplot2")) {

library("ggplot2")

set.seed(1234)
data(iris)
x <- as.matrix(iris[sample(nrow(iris), 20) , -5])

ggpimage(x)
ggpimage(x, asp = 1)


# A matrix with positive and negative values
x_scaled <- scale(x)
ggpimage(x_scaled, order = TRUE)

## Example: Distance Matrix
ggpimage(d, order = TRUE)

# Show only distances that are smaller than 2 using limits on z.
ggpimage(d, order = TRUE, zlim = c(0, 2))

## Example: Custom themes and colors
# Reorder matrix, use custom colors, add a title,
# and hide colorkey.
ggpimage(x) +
  theme(legend.position = "none") +
  labs(title = "Random Data") + xlab("Variables")

# Add lines
ggpimage(x) +
  geom_hline(yintercept = seq(0, nrow(x)) + .5) +
  geom_vline(xintercept = seq(0, ncol(x)) + .5)

# Use custom color palettes: Gray scale, Colorbrewer (provided in ggplot2) and colorspace
ggpimage(d, order = seriate(d), upper_tri = FALSE) +
  scale_fill_gradient(low = "black", high = "white", na.value = "white")

ggpimage(d, order = seriate(d), upper_tri = FALSE) +
  scale_fill_distiller(palette = "Spectral", direction = +1, na.value = "white")
}
#> Scale for fill is already present.
#> Adding another scale for fill, which will replace the existing scale.
#> Scale for fill is already present.
#> Adding another scale for fill, which will replace the existing scale.
```
