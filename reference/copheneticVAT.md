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
  use_sample_weights = 500,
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

- transform:

  how the distances (original and cophenetic) are transformed before
  plotting: `"none"`, `"rank"` (rank rescaled to 0 to 1), `"sqrt"`
  (square root) or `"stretch"` (cophenetic distances rescaled to the
  range of the original distances). The default is `"stretch"`.

- use_sample_weights:

  if the sample has weights (see
  [sample_methods](https://michael.hahsler.net/seriation/reference/sample_methods.md)),
  draw sampled objects with a size proportional to their weight (the
  size of the cells in
  [`VAT()`](https://michael.hahsler.net/seriation/reference/VAT.md),
  [`dissplot()`](https://michael.hahsler.net/seriation/reference/dissplot.md)
  and `copheneticVAT()`, the symbol area in
  [`order_plot()`](https://michael.hahsler.net/seriation/reference/order_plot.md)
  and the bar width in
  [`profile_plot()`](https://michael.hahsler.net/seriation/reference/profile_plot.md))?
  `TRUE`, `FALSE` (equal sizes) or, for the plots with an image
  ([`VAT()`](https://michael.hahsler.net/seriation/reference/VAT.md),
  [`dissplot()`](https://michael.hahsler.net/seriation/reference/dissplot.md)
  and `copheneticVAT()`), a number (default 500) that is the maximal
  number of objects for which weights are used. Drawing cells of
  different sizes is slow for many objects and the sizes make little
  visible difference for large samples, so above the number the fast
  image with equal sizes is drawn and a message is shown. The default
  for
  [`order_plot()`](https://michael.hahsler.net/seriation/reference/order_plot.md)
  and
  [`profile_plot()`](https://michael.hahsler.net/seriation/reference/profile_plot.md)
  is `TRUE`. The ggplot2 versions do not use weights.

- col:

  colors used for the image. Small distances are dark by default.

- main:

  title of the plot. The ggplot2 versions have no `main` argument: add a
  title with
  [`ggplot2::labs()`](https://ggplot2.tidyverse.org/reference/labs.html).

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
rows of `x`; all rows if no sample is used), `weight` (the weights of
the sampled objects in their original order, `NULL` if all objects have
the same weight or `use_sample_weights = FALSE`), `hclust` (the
[stats::hclust](https://rdrr.io/r/stats/hclust.html) object) and
`cophenetic` (the [dist](https://rdrr.io/r/stats/dist.html) object with
the cophenetic distances for the used objects in their original order).
`ggcopheneticVAT()` returns a
[`ggplot2::ggplot()`](https://ggplot2.tidyverse.org/reference/ggplot.html)
object.

## Details

The upper triangle shows the larger structure of the data by using the
cophenetic distance between objects. The cophenetic distance between two
objects is the height at which they are merged in the dendrogram (Sokal
and Rohlf, 1962; see
[`dist_cophenetic()`](https://michael.hahsler.net/seriation/reference/dist_transform.md)).
For `"single"` linkage by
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

The cophenetic distances alone can be calculated with
[`dist_cophenetic()`](https://michael.hahsler.net/seriation/reference/dist_transform.md).

## References

Sokal, R.R. and F.J. Rohlf (1962): The Comparison of Dendrograms by
Objective Methods, *Taxon,* **11**(2), 33–40.
[doi:10.2307/1217208](https://doi.org/10.2307/1217208)

Hahsler M, Buchta C, Hornik K (2026). seriation: Infrastructure for
Ordering Objects Using Seriation.
[doi:10.32614/CRAN.package.seriation](https://doi.org/10.32614/CRAN.package.seriation)
. R package version 1.6.1, https://CRAN.R-project.org/package=seriation.

## See also

[`VAT()`](https://michael.hahsler.net/seriation/reference/VAT.md),
[`iVAT()`](https://michael.hahsler.net/seriation/reference/VAT.md),
[`dist_cophenetic()`](https://michael.hahsler.net/seriation/reference/dist_transform.md),
[`dist_path()`](https://michael.hahsler.net/seriation/reference/dist_transform.md),
[`dissplot()`](https://michael.hahsler.net/seriation/reference/dissplot.md)

Other plots:
[`VAT()`](https://michael.hahsler.net/seriation/reference/VAT.md),
[`VATdt()`](https://michael.hahsler.net/seriation/reference/VATdt.md),
[`bertinplot()`](https://michael.hahsler.net/seriation/reference/bertinplot.md),
[`dissplot()`](https://michael.hahsler.net/seriation/reference/dissplot.md),
[`hmap_dist()`](https://michael.hahsler.net/seriation/reference/hmap.md),
[`order_plot()`](https://michael.hahsler.net/seriation/reference/order_plot.md),
[`palette`](https://michael.hahsler.net/seriation/reference/palette.md),
[`pimage()`](https://michael.hahsler.net/seriation/reference/pimage.md),
[`plot_order`](https://michael.hahsler.net/seriation/reference/plot_order.md),
[`profile_plot()`](https://michael.hahsler.net/seriation/reference/profile_plot.md)

## Author

Michael Hahsler

## Examples

``` r
## lines data set
set.seed(1234)
x <- create_lines_data(250)
plot(x)


## The upper triangle shows the three clusters as blocks with sharp edges.
## The lower triangle shows the pattern of three elongated clusters (chains):
## three diagonal bands that fade away from the diagonal. 
o <- copheneticVAT(x)

order_plot(x, o)


## do not stretch the scale for the cophenetic distances
copheneticVAT(x, transform = "none")


## The iris data set using distances shows two separated groups
data(iris)
d <- dist(scale(iris[, 1:4]))
o <- copheneticVAT(d, hclust_method = "average")

order_plot(d, o)
```
