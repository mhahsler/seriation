# Cophenetic Visual Analysis for Cluster Tendency Assessment (copheneticVAT)

Shows the dissimilarities between objects and their cophenetic distances
(i.e., the distances represented by a hierarchical clustering) in a
single image. The lower triangle shows the original dissimilarities in
the order of a hierarchical clustering based seriation method. The upper
triangle shows the cophenetic distances of the same hierarchical
clustering. Dark cells represent small distances.

## Usage

``` r
copheneticVAT(
  x,
  hclust_method = "single",
  order = "OLO",
  sample = 1000,
  dist_measure = "euclidean",
  transform = "stretch",
  col = rev(blues(100)),
  main = "copheneticVAT plot",
  sub = NULL,
  ...
)

ggcopheneticVAT(
  x,
  hclust_method = "single",
  order = "OLO",
  sample = 1000,
  dist_measure = "euclidean",
  transform = "stretch",
  ...
)

cophenetic_dist(x, dist_measure = "euclidean", hclust_method = "single")
```

## Arguments

- x:

  a `dist` object or a data set (a data matrix or a data.frame with
  objects as rows). For a data set, the distances between objects are
  calculated internally using `dist_measure` (after sampling, see
  `sample`). Note that only objects of class
  [dist](https://rdrr.io/r/stats/dist.html) are interpreted as
  distances.

- hclust_method:

  the linkage method for hierarchical clustering used to calculate the
  cophenetic distances. Any method supported by
  [`stats::hclust()`](https://rdrr.io/r/stats/hclust.html) can be used.
  Default `"single"`.

- order:

  the seriation method used to reorder the leaves of the dendrogram:
  `"OLO"` (optimal leaf ordering), `"GW"` (Gruvaeus-Wainer heuristic) or
  `"HC"` (the order of
  [`stats::hclust()`](https://rdrr.io/r/stats/hclust.html)). The name is
  not case sensitive.

- sample:

  integer; number of objects to sample for larger data sets (`NULL`
  means no sampling). A message is shown when a sample is used.

- dist_measure:

  used only if `x` is a data matrix or a data.frame. Either the name of
  a distance measure supported by
  [`stats::dist()`](https://rdrr.io/r/stats/dist.html) or a function
  that takes the data (matrix or data.frame, objects are rows) and
  returns a [dist](https://rdrr.io/r/stats/dist.html) object. Default is
  `"euclidean"`.

- transform:

  how the distances (original and cophenetic) are transformed before
  plotting: `"none"`, `"rank"` (rank rescaled to 0 to 1), `"sqrt"`
  (square root) or `"stretch"` (cophenetic distances rescaled to the
  range of the original distances). The default is `"stretch"`.

- col:

  colors used for the image. Small distances are dark by default.

- main:

  title of the plot.

- sub:

  subtitle of the plot shown below the title (see
  [`pimage()`](https://michael.hahsler.net/seriation/reference/pimage.md)).
  The default `NULL` shows the used distance measure, the linkage method
  and the leaf reordering method (e.g., "Euclidean distance · single
  link · OLO order"). Use `""` to show no subtitle.

- ...:

  further arguments are passed on to
  [`pimage()`](https://michael.hahsler.net/seriation/reference/pimage.md)
  for `copheneticVAT()` and to
  [`ggpimage()`](https://michael.hahsler.net/seriation/reference/pimage.md)
  for `ggcopheneticVAT()`.

## Value

`copheneticVAT()` returns invisibly a list with the elements `order`
(the order shown as indices of the used objects, a
[ser_permutation_vector](https://michael.hahsler.net/seriation/reference/ser_permutation_vector.md)
(the object labels are its names and
[`get_method()`](https://michael.hahsler.net/seriation/reference/ser_permutation_vector.md)
gives the seriation method)), `sample` (the row numbers of the objects
in `x` that were used, so `sample[order]` is the order in terms of the
rows of `x`; all rows if no sample is used), `hclust` (the
[stats::hclust](https://rdrr.io/r/stats/hclust.html) object) and
`cophenetic` (the [dist](https://rdrr.io/r/stats/dist.html) object with
the cophenetic distances for the used objects in their original order).
`ggcopheneticVAT()` returns a
[`ggplot2::ggplot()`](https://ggplot2.tidyverse.org/reference/ggplot.html)
object. `cophenetic_dist()` returns a
[dist](https://rdrr.io/r/stats/dist.html) object with the cophenetic
distances.

## Details

The iper triangle shows the larger structure of the data by using the
cophenetic distance between objects. The cophenetic distance between two
objects is the height at which they are merged in the dendrogram (see
`cophenetic_dist()`). For `"single"` linkage by
[`iVAT()`](https://michael.hahsler.net/seriation/reference/VAT.md). The
default clustering linkage is `"average"`, which gives a tradeoff
between detecting elongated clusters and suppress noise vs detecting
spherical clusters that may overlap.

The lower triangle is a regular dissimilarity plot (see
[`dissplot()`](https://michael.hahsler.net/seriation/reference/dissplot.md)),
so it shows the same patterns: dark blocks along the diagonal are
compact clusters, bands around the diagonal are elongated clusters that
form chains, smaller blocks inside larger blocks are nested clusters,
dark blocks away from the diagonal are related groups, thin light rows
and columns are outliers, and a checkerboard pattern means no cluster
structure. How to recognize and interpret each pattern is explained in
the vignette [Visual Patterns in Dissimilarity
Plots](https://michael.hahsler.net/seriation/articles/visual_patterns.html).
The upper triangle removes this detail and only shows the cluster
hierarchy found by the linkage method as blocks of constant distance.

Comparing both triangles shows how well the hierarchical clustering
represents the dissimilarities: Clusters are seen as dark blocks along
the diagonal in both triangles, and the upper triangle shows these
blocks with sharp edges because cophenetic distances form an
ultrametric. Differences between the two triangles show where the
clustering distorts the original distances. For single linkage, the
cophenetic distances are never larger than the original distances, so
the upper triangle is darker than the lower triangle. For complete
linkage, they are never smaller, so the upper triangle is lighter.

The scale of the original distances and of the cophenetic distances can
be quite different (e.g., for data with outliers or very different
cluster sizes), which makes the structure hard to see. The argument
`transform` changes the values before plotting:

- `"stretch"`: the cophenetic distances (upper triangle) are linearly
  rescaled so that their range (minimum to maximum) is the same as the
  range of the original distances (lower triangle). Both triangles then
  use the full color range, which makes the block structure of the
  cophenetic distances visible even if they are much smaller (single
  linkage) or larger (complete linkage) than the original distances. The
  values in the two triangles are then no longer directly comparable.

- `"none"`: plot the distances.

- `"rank"`: all off-diagonal values of both triangles are replaced by
  their rank (ties get the average rank) rescaled to the interval 0
  to 1. The colors are spread evenly over the image. The order of the
  distances is preserved, but the differences between distances are not.

- `"sqrt"`: the square root of the distances compresses large distances.
  `"rank"` and `"sqrt"` are applied to both triangles, so they stay
  comparable.

The color key shows the transformed values and its label names the
transformation (for `"stretch"` the key has the scale of the original
distances). Use the argument `keylab` to change the label
(`copheneticVAT()`) or
[`ggplot2::labs()`](https://ggplot2.tidyverse.org/reference/labs.html)
with `fill` (`ggcopheneticVAT()`). Use `zlim` (passed on to
[`pimage()`](https://michael.hahsler.net/seriation/reference/pimage.md)
or
[`ggpimage()`](https://michael.hahsler.net/seriation/reference/pimage.md))
to cut off the color range instead.

The order is created by reordering the leaves of the dendrogram with the
seriation method `order` (e.g., `"OLO"`), see
[`seriate()`](https://michael.hahsler.net/seriation/reference/seriate.md).
It uses the same dendrogram for the cophenetic distances, so the order
is consistent with them. Any linkage method of
[`stats::hclust()`](https://rdrr.io/r/stats/hclust.html) can be used.
The cophenetic distances do not depend on the order.

`cophenetic_dist()` calculates only the cophenetic distances between
objects as a [dist](https://rdrr.io/r/stats/dist.html) object. It
accepts a [dist](https://rdrr.io/r/stats/dist.html) object or a data
set, and any linkage method of
[`stats::hclust()`](https://rdrr.io/r/stats/hclust.html). With the
default `hclust_method = "single"`, the result is equal to the minimax
path distance calculated by
[`path_dist()`](https://michael.hahsler.net/seriation/reference/VAT.md).

## References

Hahsler M, Buchta C, Hornik K (2026). seriation: Infrastructure for
Ordering Objects Using Seriation.
[doi:10.32614/CRAN.package.seriation](https://doi.org/10.32614/CRAN.package.seriation)
. R package version 1.6.1, https://CRAN.R-project.org/package=seriation.

## See also

[`VAT()`](https://michael.hahsler.net/seriation/reference/VAT.md),
[`iVAT()`](https://michael.hahsler.net/seriation/reference/VAT.md),
`cophenetic_dist()`,
[`path_dist()`](https://michael.hahsler.net/seriation/reference/VAT.md),
[`dissplot()`](https://michael.hahsler.net/seriation/reference/dissplot.md)

Other plots:
[`VAT()`](https://michael.hahsler.net/seriation/reference/VAT.md),
[`bertinplot()`](https://michael.hahsler.net/seriation/reference/bertinplot.md),
[`dissplot()`](https://michael.hahsler.net/seriation/reference/dissplot.md),
[`hmap()`](https://michael.hahsler.net/seriation/reference/hmap.md),
[`order_plot()`](https://michael.hahsler.net/seriation/reference/order_plot.md),
[`palette`](https://michael.hahsler.net/seriation/reference/palette.md),
[`pimage()`](https://michael.hahsler.net/seriation/reference/pimage.md),
[`profile_plot()`](https://michael.hahsler.net/seriation/reference/profile_plot.md)

## Author

Michael Hahsler

## Examples

``` r
## lines data set
set.seed(1234)
x <- create_lines_data(250)
plot(x)


## single linkage: the upper triangle is the iVAT image.
## The lower triangle shows the pattern of three elongated clusters (chains):
## three diagonal bands that fade away from the diagonal. The upper triangle
## shows the three clusters as blocks with sharp edges.
copheneticVAT(x)

copheneticVAT(x, hclust_method = "complete")



## do not stretch the scale for the cophenetic distances
copheneticVAT(x, transform = "none")


## The iris data set
data(iris)
copheneticVAT(scale(iris[, 1:4]), hclust_method = "average")
```
