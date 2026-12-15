# Permutation Image Plot

Provides methods for matrix shading, i.e., displaying a color image for
matrix (including correlation matrices and data frames) and `dist`
objects given an optional permutation. The plot arranges colored
rectangles to represent the values in the matrix. This visualization is
also know as a heatmap. Three implementations are provided: `pimage()`
uses base graphics, `pimage_grid()` uses the grid graphics engine and
`ggpimage()` uses ggplot2.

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
  prop = NULL,
  flip_axes = FALSE,
  reverse_columns = FALSE,
  weight = NULL,
  ...
)

ggpimage(x, order = NULL, ...)

# S3 method for class 'matrix'
ggpimage(
  x,
  order = NULL,
  zlim = NULL,
  upper_tri = TRUE,
  lower_tri = TRUE,
  diag = TRUE,
  row_labels = NULL,
  col_labels = NULL,
  prop = isSymmetric(x),
  flip_axes = FALSE,
  reverse_columns = FALSE,
  ...
)

# S3 method for class 'dist'
ggpimage(
  x,
  order = NULL,
  zlim = NULL,
  upper_tri = TRUE,
  lower_tri = TRUE,
  diag = TRUE,
  row_labels = NULL,
  col_labels = NULL,
  prop = TRUE,
  flip_axes = FALSE,
  reverse_columns = FALSE,
  ...
)

pimage_grid(x, order = FALSE, ...)

# S3 method for class 'matrix'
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
  prop = isSymmetric(x),
  flip_axes = FALSE,
  reverse_columns = FALSE,
  weight = NULL,
  ...,
  newpage = TRUE,
  pop = TRUE,
  gp = NULL
)

# S3 method for class 'table'
pimage_grid(x, order = NULL, ...)

# S3 method for class 'data.frame'
pimage_grid(x, order = NULL, ...)

# S3 method for class 'dist'
pimage_grid(
  x,
  order = NULL,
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
  prop = TRUE,
  flip_axes = FALSE,
  reverse_columns = FALSE,
  weight = NULL,
  ...,
  newpage = TRUE,
  pop = TRUE,
  gp = NULL
)
```

## Arguments

- x:

  a matrix, a data.frame, or an object of class `dist`.

- order:

  a logical where `FALSE` means no reordering and `TRUE` applies a
  permutation using the default seriation method for the type of `x`.
  Alternatively, the name of a seriation method, a function that creates
  the order, or any object that can be coerced to class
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

  plot subtitle shown right below the title in a smaller, non-bold font.
  `NULL` (default) shows no subtitle.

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

- prop:

  logical; change the aspect ratio so cells in the image have a equal
  width and height.

- flip_axes:

  logical; exchange rows and columns for plotting.

- reverse_columns:

  logical; revers the order of how the columns are displayed.

- weight:

  `NULL` (default) or a vector with a positive weight for each row of
  `x`. If a weight vector is given, then the width (and height) of a
  cell is proportional to the weight of its object, so objects that
  represent several objects (e.g., from sampling, see
  [sample_methods](https://michael.hahsler.net/seriation/reference/sample_methods.md))
  take up more space. For distance matrices the weights are used for
  rows and columns. For other matrices, the weights are used for rows
  and a list with the two elements (weights for rows, weights for
  columns; `NULL` means equal weights) can be used to also weight the
  columns. Weights are given in the original order of the objects and
  are reordered with `order`. If `weight` is `NULL` and `order` is the
  result of a plot function that returns weights (e.g.,
  [`VAT()`](https://michael.hahsler.net/seriation/reference/VAT.md) on a
  sample; see
  [`find_order()`](https://michael.hahsler.net/seriation/reference/find_order.md)),
  then these weights are used. The default uses cells of equal size.
  Weighted images draw every cell as a rectangle and are slower for
  large matrices.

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

Plots a matrix in its original row and column orientation
([image](https://rdrr.io/r/graphics/image.html) in stats reverses the
rows). This means, in a plot the columns become the x-coordinates and
the rows the y-coordinates (in reverse order).

**Base graphics plot:** `pimage()` draws with
[`graphics::image()`](https://rdrr.io/r/graphics/image.html) using
`useRaster = TRUE`, which is fast for large matrices. It uses only the
plot region and the margins of the current figure (the color key is
drawn in the right margin), so it can be combined with `par(mfrow)`,
`par(mfcol)`,
[`graphics::layout()`](https://rdrr.io/r/graphics/layout.html) or
[`graphics::split.screen()`](https://rdrr.io/r/graphics/screen.html) to
put several plots on a page. The graphics parameters `mar`, `pty` and
`xpd` are restored on exit. With `prop = TRUE` the image is placed in
the middle of the figure.

**Grid-based plot:** `pimage_grid()` has the same interface as
`pimage()` with the additional arguments `newpage`, `pop` and `gp`. The
viewports used for plotting are called: `"plot"`, `"image"` and
`"colorkey"`. Use grid functions to manipulate the plots (see Examples
section).

**ggplot2-based plot:** A ggplot2 object is returned. Colors, axis
limits and other visual aspects can be added using standard ggplot2
functions (`labs`, `scale_fill_continuous`, `labs`, etc.).

## See also

Other plots:
[`VAT()`](https://michael.hahsler.net/seriation/reference/VAT.md),
[`bertinplot()`](https://michael.hahsler.net/seriation/reference/bertinplot.md),
[`copheneticVAT()`](https://michael.hahsler.net/seriation/reference/copheneticVAT.md),
[`dissplot()`](https://michael.hahsler.net/seriation/reference/dissplot.md),
[`hmap()`](https://michael.hahsler.net/seriation/reference/hmap.md),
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

pimage(x, prop = TRUE)


# default ordering is PCA
pimage(x, order = TRUE, prop = TRUE)


# use heatmap with OLO for both margins instead
pimage(x, order = "OLO", prop = TRUE)


# A matrix with positive and negative values
x_scaled <- scale(x)
pimage(x_scaled, order = TRUE, prop = TRUE)


## Example: Distance Matrix
# Show a reordered distance matrix (distances between rows).
# Dark means low distance. The aspect ratio is automatically fixed to 1:1
# using prop = TRUE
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


## Example: Correlation Matrix
# we calculate correlation between rows and seriate the matrix
# and seriate by converting the correlations into distances.
# pimage reorders then rows and columns with c(o, o).
r <- cor(t(x))
o <- seriate(as.dist(sqrt(1 - r)))
pimage(r, order = c(o, o),
  upper_tri = FALSE, diag = FALSE,
  zlim = c(-1, 1),
  reverse_columns = TRUE,
  main = "Correlation matrix")


# Add a subtitle below the title
pimage(d, order = TRUE, main = "Distances", sub = "seriated with the default method")


## the base graphics version can be used with par(mfrow) or layout()
op <- par(mfrow = c(1, 2))
pimage(x, main = "Data")
pimage(d, order = TRUE, main = "Distances")

par(op)

##-------------------------------------------------------------
## grid version: pimage_grid()
# Add to the plot using functions in package grid
# Note: pop = FALSE allows us to manipulate viewports
library("grid")
pimage_grid(x, order = TRUE, pop = FALSE)

# available viewports are: "main", "colorkey", "plot", "image"
current.vpTree()
#> viewport[ROOT]->(viewport[GRID.VP.129]->(viewport[main], viewport[GRID.VP.130]->(viewport[GRID.VP.131]->(viewport[colorkey]->(viewport[colorkey]), viewport[plot]->(viewport[image]))))) 

# Highlight cell 2/2 with a red arrow
# Note: columns are x and rows are y.
downViewport(name = "image")
grid.lines(x = c(1, 2), y = c(-1, 2), arrow = arrow(),
  default.units = "native", gp = gpar(col = "red", lwd = 3))

# add a red box around the first 4 rows of the 2nd column
grid.rect(x = 1 + .5 , y = 4 + .5, width = 1, height = 4,
  hjust = 0, vjust = 1,
  default.units = "native", gp = gpar(col = "red", lwd = 3, fill = NA))

## remove the viewports
popViewport(0)


## weighted images: the size of a cell is proportional to the number of
## objects it represents (here, the size of the k-means clusters)
x_large <- create_mixture_data(2000, k = 3, size = c(10, 10, 1), outliers = 10)
take <- sample_kmeans(x_large, 60)
d_sample <- dist(x_large[take, ])
o <- seriate(d_sample, "MST_VAT")
pimage(d_sample, o, main = "Equal cell sizes")

pimage(d_sample, o, weight = attr(take, "weight"), main = "Weighted by cluster size")


## put several pimage_grid() plots on a page (use grid viewports and newpage = FALSE)
# set up grid layout
library(grid)
grid.newpage()
top_vp <- viewport(layout = grid.layout(nrow = 1, ncol = 2,
  widths = unit(c(.4, .6), units = "npc")))
col1_vp <- viewport(layout.pos.row = 1, layout.pos.col = 1, name = "col1_vp")
col2_vp <- viewport(layout.pos.row = 1, layout.pos.col = 2, name = "col2_vp")
splot <- vpTree(top_vp, vpList(col1_vp, col2_vp))
pushViewport(splot)

seekViewport("col1_vp")
o <- seriate(d)
pimage_grid(x, c(o, NA), col_labels = FALSE, main = "Data",
  newpage = FALSE)

seekViewport("col2_vp")
## add the reordered dissimilarity matrix for rows
pimage_grid(d, o, main = "Distances",
  newpage = FALSE)

popViewport(0)



##-------------------------------------------------------------
## ggplot2 Examples
if (require("ggplot2")) {

library("ggplot2")

set.seed(1234)
data(iris)
x <- as.matrix(iris[sample(nrow(iris), 20) , -5])

ggpimage(x, prop = TRUE)


# A matrix with positive and negative values
x_scaled <- scale(x)
ggpimage(x_scaled, order = TRUE, prop = TRUE)

## Example: Distance Matrix
# Show a reordered distance matrix (distances between rows).
# Dark means low distance. The aspect ratio is automatically fixed to 1:1
# using prop = TRUE
d <- dist(x)
ggpimage(d, order = TRUE)

# Show only distances that are smaller than 2 using limits on z.
ggpimage(d, order = TRUE, zlim = c(0, 2))

## Example: Correlation Matrix
# we calculate correlation between rows and seriate the matrix
r <- cor(t(x))
o <- seriate(as.dist(sqrt(1 - cor(t(x)))))
ggpimage(r, order = c(o, o),
  upper_tri = FALSE, diag = FALSE,
  zlim = c(-1, 1),
  reverse_columns = TRUE) + labs(title = "Correlation matrix")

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
