# Dissimilarity Plot

Visualizes a dissimilarity matrix using matrix shading, reordering,
grouping and sampling. Dissimilarity plots can be used to uncover hidden
structure in the data and visually judge clustering tendency of data as
well as cluster quality.

## Usage

``` r
dissplot(
  x,
  cluster = NULL,
  order = list(inter_cluster = "QAP_LS", intra_cluster = "GW_single"),
  control = NULL,
  sample = 1000,
  dist_measure = "euclidean",
  outliers = c("sample", "keep", "remove"),
  remove_small_clusters = NULL,
  options = NULL,
  ...
)

# S3 method for class 'reordered_cluster_dissimilarity_matrix'
plot(x, options = NULL, ...)

# S3 method for class 'reordered_cluster_dissimilarity_matrix'
print(x, ...)

ggdissplot(
  x,
  cluster = NULL,
  order = list(inter_cluster = "QAP_LS", intra_cluster = "GW_single"),
  control = NULL,
  sample = 1000,
  dist_measure = "euclidean",
  outliers = c("sample", "keep", "remove"),
  remove_small_clusters = NULL,
  options = NULL,
  ...
)
```

## Arguments

- x:

  a `dist` object or a data set (a data matrix or a data.frame with
  objects as rows). For a data set, the distances between objects are
  calculated using `dist_measure` after sampling).

- cluster:

  `NULL` or an integer vector of the same length as the number of
  objects in `x` indicating the cluster membership for each object. The
  return values of popular clustering algorithms (e.g.,
  \[stats::kmeans()) can also be used.

- order:

  If no clustering is specified then a single seriation method or an
  existing order can used see
  ([`find_order()`](https://michael.hahsler.net/seriation/reference/find_order.md)).
  If a list is passed, then the intra cluster method is used.

  If a clustering is specified, then a list with three named elements
  can be used to specify the seriation methods. The elements are:

  - `inter_cluster`: seriation method for reordering the clusters when
    `cluster` is specified (default: `"QAP_LS"`).

  - `intra_cluster`: seriation method for the objects within clusters,
    or for all objects if there are no clusters (default:
    `"GW_single"`).

  - `aggregation`: controls how inter cluster dissimilarities are
    computed from the given dissimilarity matrix. The choices are
    `"avg"` (average pairwise dissimilarities; average-link), `"min"`
    (minimal pairwise dissimilarities; single-link), `"max"` (maximal
    pairwise dissimilarities; complete-link), and `"Hausdorff"` (pairs
    up each point from one cluster with the most similar point from the
    other cluster and then uses the largest dissimilarity of paired up
    points). (default: `"avg"`).

  For convenience, `order` can also be a single seriation method name
  (used for clusters and within clusters), `FALSE` or `NA` (no
  reordering; with `cluster`, only the clusters are put together),
  `TRUE` (the default list), or an existing order returned by
  [`seriate()`](https://michael.hahsler.net/seriation/reference/seriate.md)
  or another plot function (see
  [`find_order()`](https://michael.hahsler.net/seriation/reference/find_order.md)).

- control:

  a list of control options passed on to the seriation algorithm. In
  case of two different seriation algorithms, `control` can contain a
  list of two named elements (`inter_cluster` and `intra_cluster`)
  containing each a list with the control options for the respective
  algorithm.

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

- outliers:

  how to handle outliers (objects with cluster 0, e.g., from
  [`dbscan::dbscan()`](https://michael.hahsler.net/dbscan/reference/dbscan.html)).
  `"sample"` (default) samples them like any other cluster, `"keep"`
  always includes all outliers in a random sample (see
  [`sample_random()`](https://michael.hahsler.net/seriation/reference/sample_methods.md))
  and `"remove"` removes them before sampling and plotting. Needs
  `cluster`.

- remove_small_clusters:

  `NULL` or a number; remove all objects in clusters with fewer than
  this number of members before sampling and plotting (counted after
  outliers are removed). Needs `cluster`. The remaining clusters are
  renumbered consecutively.

- options:

  a list with options for plotting the matrix. For `dissplot()`, options
  in `...` are added to this list. `ggdissplot()` supports only the
  options `lower_tri`, `upper_tri`, `diag`, `cluster_labels`,
  `cluster_lines` and `reverse_columns` (see the section on
  `ggdissplot()`).

  - `plot` a logical indicating if a plot should be produced. if
    `FALSE`, the returned object can be plotted later using the function
    `plot` which takes as the second argument a list of plotting options
    (see `options` below).

  - `use_sample_weights` `TRUE`, `FALSE` or a number (default 500)
    indicating whether to draw the objects with a size proportional to
    the weights of the sampled objects (see `sample`). A number is the
    maximal number of objects for which weights are used. Above it, the
    fast image with equal sizes is drawn and a message is shown. Use
    `FALSE` for equal sizes.

  - `lower_tri`, `upper_tri` a logical indicating whether to show the
    lower or the upper triangle of the matrix. The default for
    `lower_tri` is `TRUE` and for `upper_tri` it is `"average"`, which
    shows the average dissimilarity of each cluster pair (if there are
    no clusters, the dissimilarities are shown).

  - `diag` a logical indicating whether to show the diagonal (default
    `TRUE`).

  - `cluster_labels` a logical indicating whether to display cluster
    labels in the plot (default `TRUE`).

  - `cluster_lines` a logical indicating whether to draw lines to
    separate clusters (default `TRUE`).

  - `reverse_columns` a logical indicating if the clusters are displayed
    on the diagonal from north-west to south-east (`FALSE`; default) or
    from north-east to south-west (`TRUE`).

  - `threshold` a numeric. If used, only plot distances below the
    threshold are displayed. `zlim` (default: the range of the whole
    matrix before the threshold is applied) and the color key are not
    changed, but the part of the key above the threshold is white.

  - `col` colors used for the image plot.

  - `key` a logical indicating whether to place a color key right of the
    plot.

  - `zlim` range of values to display (defaults to range `x`).

  - `axes` `"auto"` (default; row labels for less than 25 objects),
    `"y"` (row labels), `"x"` (column labels), `"both"` or `"none"`. The
    row labels are shown left of the plot.

  - `main` title for the plot.

  - `sub` subtitle shown right below the title in a smaller, non-bold
    font. The default `NULL` shows the distance measure and the
    seriation methods (e.g., "Euclidean distance · QAP_LS/GW_single
    order": the method for the order of the clusters and the method
    within the clusters). Use `""` to show no subtitle.

- ...:

  further arguments are added to `options`.

## Value

`dissplot()` returns an invisible object of class
`reordered_cluster_dissimilarity_matrix` with the following elements
([`print()`](https://rdrr.io/r/base/print.html) shows a summary and the
names of the available elements):

- x_reordered:

  the reordered (and sampled) `dist` object that is plotted.

- labels:

  `NULL` or the cluster labels in the plotted order.

- order:

  `NULL` or a
  [ser_permutation](https://michael.hahsler.net/seriation/reference/ser_permutation.md)
  (the same type as the result of
  [`seriate()`](https://michael.hahsler.net/seriation/reference/seriate.md))
  giving the order used to plot `x`. Use
  [`get_order()`](https://michael.hahsler.net/seriation/reference/get_order.md)
  to get the order as an integer vector (the object labels are its
  names). If the whole matrix is reordered by a hierarchical seriation
  method (no clusters are given), then the permutation also contains the
  dendrogram (an `hclust` object, see `order[[1]]`). With clusters, the
  order is a combination of the order of the clusters and the order
  within clusters, and no dendrogram is available.

- cluster_order:

  `NULL` or integer vector giving the order of the clusters as plotted.

- seriation_methods:

  list with the seriation methods used between (`inter_cluster`) and
  within (`intra_cluster`) clusters.

- aggregation_method:

  how the dissimilarities between clusters were aggregated.

- cluster_dissimilarities:

  `NULL` or the matrix of aggregated dissimilarities between the
  clusters (in plotted order).

- sil:

  `NULL` or the silhouette information of the objects.

- diss_measure:

  the `method` attribute of the dissimilarity matrix.

- weight:

  the weights of the sampled objects in the plotted order (only if a
  sample with weights was used).

- dist_measure:

  name of the distance measure used (e.g., `"euclidean"`).

- k:

  `NULL` or integer scalar giving the number of clusters generated.

- description:

  a `data.frame` containing information (label, size, average
  intra-cluster dissimilarity and the average silhouette) for the
  clusters as displayed in the plot (from top/left to bottom/right).

This object can be used for plotting via `plot(x, options = NULL, ...)`,
where `x` is the object and `options` contains a list with plotting
options (see above).

`ggdissplot()` returns a ggplot2 object representing the plot.

The plot description as an object of class
`reordered_cluster_dissimilarity_matrix`.

## Details

`dissplot()` provides a convenient interface to
[`pimage()`](https://michael.hahsler.net/seriation/reference/pimage.md)
for visualizing pairwise distances between objects. It allows to
visualize patterns in data, assess clustering tendency, and assess
cluster quality (implementing the method from Hahsler and Hornik, 2011).

`dissplot()` can be used along with
[`order_plot()`](https://michael.hahsler.net/seriation/reference/order_plot.md)
and
[`profile_plot()`](https://michael.hahsler.net/seriation/reference/profile_plot.md)
to inspect patterns in data.

### Interpretation of visual patterns

A reordered dissimilarity matrix makes the structure of the data visible
as patterns of dark and light regions. Compact clusters are dark squares
or blocks along the diagonal. Each block is a group of objects that are
similar to one another, and lighter bands between blocks show that
different groups are well separated. Sharp block edges and a strong
contrast between the blocks and their surroundings point to
well-separated, compact clusters. Blurry or low-contrast blocks mean the
clusters overlap or are loosely defined. The number of blocks gives a
rough estimate of the number of clusters, and their sizes show the
relative cluster sizes. Some patterns are less clear-cut:

- Diagonal block: A compact cluster.

- Diagonal band: An elongated cluster that forms a chain.

- Nested structure: Smaller dark blocks sitting inside larger ones
  suggest a hierarchy of clusters.

- Off-diagonal bands or blocks: Dark off-diagonal blocks suggest that
  two groups are related, or that a cluster is split in the ordering.

- Isolated outliers: Single light rows and columns that cut across the
  matrix mark objects far from everything else.

- Checkerboard pattern: If no pattern emerges, the data may have no
  cluster structure, or the chosen dissimilarity measure or ordering
  method may not suit it.

The vignette [Visual Inspection of Seriation
Patterns](https://michael.hahsler.net/seriation/articles/visual_patterns.html)
shows examples of these patterns.

### Assessing clustering tendency

If no cluster labels are provided, the whole distance matrix is
reordered using seriation. The default seriation method is
`"GW_single"`, a fast method based on single-link hierarchical
clustering with a fast leaf-reordering heuristic.

Potential clusters are visible as dark blocks along the main diagonal
and other patterns can be interpreted in the way described above. This
can be used to visually judge the clustering tendency of the data
similar to visualizations like
[`VAT()`](https://michael.hahsler.net/seriation/reference/VAT.md) and
[`iVAT()`](https://michael.hahsler.net/seriation/reference/VAT.md).

### Assessing clustering quality

If clusters are provided as a cluster vector in `cluster`, then objects
belonging to the same cluster are displayed in consecutive order. The
placement of clusters (inter cluster order) and the within cluster
(intra cluster) order is obtained by a seriation algorithm which tries
to place large similarities/small dissimilarities close to the diagonal.
Compact clusters are visible as dark squares (low dissimilarity) on the
diagonal of the plot. The plot can also be used to visualize cluster
quality (see Ling 1973).

`cluster` can be an integer vector with cluster assignments for each
object or the result of a clustering function can also be used: a list
with an element `cluster` (e.g., from
[`stats::kmeans()`](https://rdrr.io/r/stats/kmeans.html) or
[`dbscan::dbscan()`](https://michael.hahsler.net/dbscan/reference/dbscan.html))
or `clustering` (e.g., from
[`cluster::pam()`](https://rdrr.io/pkg/cluster/man/pam.html)) is
unpacked.

For intra-cluster reordering, the special method `"silhouette_width"` is
available to order objects in clusters by their silhouette width
(Rousseeuw 1987).

### Runtime and sampling

Note that many seriation methods are very expensive which restrict the
use to very small datasets. The implementation defaults to a fast
heuristic method and sampling.

Typical displays do not have the resolution to visualize 1000s of
points, sw we use sampling for larger data sets. If more than `sample`
objects (default is 1000) are supplied, a simple random sample of
`sample` objects is drawn (together with the corresponding `cluster`
labels) and seriated and plotted. For a data set, the sample is drawn
before the distances are calculated, so the full distance matrix is
never created. If `cluster` is given, the random sample is stratified by
cluster (see
[`sample_random()`](https://michael.hahsler.net/seriation/reference/sample_methods.md)),
so every cluster is represented. Other sampling methods (see `sample`)
do not use `cluster` unless a function with a `cluster` argument is
given, so small clusters may be missing in the plot. Clusters that lose
all their objects are removed and the remaining clusters are renumbered
consecutively if needed and a warning is issued. A message reports when
a sample is used.

Use [`set.seed()`](https://rdrr.io/r/base/Random.html) to make the plot
reproducible or set `sample = NULL` to always plot all objects (this can
be very slow and memory intensive for large data sets).

### ggdissplot()

`ggdissplot()` returns a ggplot2 object that can be modified with the
usual ggplot2 functions (e.g.,
[`labs()`](https://ggplot2.tidyverse.org/reference/labs.html) and
`scale_fill_*()`). It uses the arguments for the order, the clustering
and the sampling of `dissplot()` and supports the following `options` (a
list; same mechanism as for `dissplot()`):

- `lower_tri`, `upper_tri` show the lower or the upper triangle
  (default: `TRUE` and `"average"`).

- `diag` show the diagonal (default `TRUE`).

- `cluster_labels` show the cluster labels at the top (default `TRUE`).

- `cluster_lines` draw lines between the clusters (default `TRUE`).

- `reverse_columns` show the clusters on the diagonal from north-east to
  south-west (default `FALSE`).

See the options of `dissplot()` below for their description. The other
options of `dissplot()` (`plot`, `use_sample_weights`, `threshold`,
`col`, `key`, `zlim`, `axes`, `main`, `sub`, `gp_lines` and `gp_labels`)
are not available for `ggdissplot()`: use ggplot2 functions to change
the colors, the labels and the title. Further arguments in `...` are
passed on to
[`ggpimage()`](https://michael.hahsler.net/seriation/reference/pimage.md)
(e.g., `zlim`). Sample weights are not used.

## References

Foss, A.H., M. Markatou and B. Ray (2019): Distance Metrics and
Clustering Methods for Mixed-type Data. *International Statistical
Review,* **87**(1), 80–109.
[doi:10.1111/insr.12274](https://doi.org/10.1111/insr.12274)

Hahsler, M. and Hornik, K. (2011): Dissimilarity plots: A visual
exploration tool for partitional clustering. *Journal of Computational
and Graphical Statistics,* **10**(2):335–354.
[doi:10.1198/jcgs.2010.09139](https://doi.org/10.1198/jcgs.2010.09139)

Ling, R.F. (1973): A computer generated aid for cluster analysis.
*Communications of the ACM,* **16**(6), 355–361.
[doi:10.1145/362248.362263](https://doi.org/10.1145/362248.362263)

Rousseeuw, P.J. (1987): Silhouettes: A graphical aid to the
interpretation and validation of cluster analysis. *Journal of
Computational and Applied Mathematics,* **20**(1), 53–65.
[doi:10.1016/0377-0427(87)90125-7](https://doi.org/10.1016/0377-0427%2887%2990125-7)

Strehl, A. and Ghosh, J. (2003): Relationship-based clustering and
visualization for high-dimensional data mining. *INFORMS Journal on
Computing,* **15**(2), 208–230.
[doi:10.1287/ijoc.15.2.208.14448](https://doi.org/10.1287/ijoc.15.2.208.14448)

## See also

Other plots:
[`VAT()`](https://michael.hahsler.net/seriation/reference/VAT.md),
[`bertinplot()`](https://michael.hahsler.net/seriation/reference/bertinplot.md),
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
set.seed(1234)
data("iris")

# shuffle rows
x_iris <- iris[sample(seq(nrow(iris))), -5]
d <- dist(x_iris)

# Plot original matrix
dissplot(x_iris, order = "Identity", main = "Original Distance Matrix")


# Plot reordered matrix to assess clustering tendency
dissplot(x_iris)


# Plot from a distance matrix
dissplot(d)

# Use a function to calculate other dissimilarities
# Correlation distance
dissplot(x_iris, 
  dist_measure = \(x) structure(as.dist(1 - cor(t(x))), method = "correlation"))


# Sample
dissplot(x_iris, sample = 10)
#> Using a random sample of 10 of 150 objects. Use 'sample = NULL' to plot all objects.

dissplot(x_iris, sample = \(x) sample_mmrs(x, size = 10))
#> Using a maximin random (MMRS) sample of 10 of 150 objects. Use 'sample = NULL' to plot all objects.


# Assess the a k-means clustering and 3 clusters (which does not work well!)
l <- kmeans(x_iris, centers = 3)$cluster
dissplot(x_iris, cluster = l, main = "k-means")


# Use par(mfrow) to place several plots on a page
op <- par(mfrow = c(2, 2))

# Visualize the clustering (using Spectral between clusters and MDS within)
res <- dissplot(d, l, order = list(inter_cluster = "Spectral",
                                    intra_cluster = "MDS"),
    main = "K-Means + Seriation")

# More visualization options. Note that we reuse the reordered object res!
# color: use 10 shades red-blue, biased towards small distances
plot(res, main = "K-Means + Seriation (red-blue + biased)",
    col= bluered(10, bias = .5))

# Threshold (using zlim) and cubic scale to highlight differences
plot(res, main = "K-Means + Seriation (cubic + threshold)",
    zlim = c(0, 2), col = grays(100, power = 3))

# Use gray scale with logistic transformation
plot(res, main = "K-Means + Seriation (logistic scale)",
  col = gray(
    plogis(seq(max(res$x_reordered), min(res$x_reordered), length.out = 100),
      location = 2, scale = 1/2, log.p = FALSE)
    ))


par(op)

# The reordered_cluster_dissimilarity_matrix object
res
#> dissplot(): Reordered dissimilarity matrix
#>   objects in the matrix: 150
#>   distance measure:      euclidean
#>   clusters:              3
#>   cluster order method:  Spectral
#>   within clusters:       MDS
#>   cluster aggregation:   avg
#>   sample:                none (all objects are used)
#>   elements:              x_reordered, labels, seriation_methods, aggregation_method, k, cluster_dissimilarities, sil, order, cluster_order, diss_measure, description, dist_measure
#> 
#> cluster description
#>   position label size aggregated_dissimilarity avg_silhouette_width
#> 1        1     2   96                 1.019014           0.62148628
#> 2        2     1   21                 1.391158           0.07624005
#> 3        3     3   33                 0.574240           0.49471909

## --------------------------------------------------------------------
## ggplot-based dissplot
if (require("ggplot2")) {

library("ggplot2")

# Assess the clustering tendency
ggdissplot(x_iris) +
  labs(title = "Dissimilarity Plot")

# Assess cluster quality of k-means clustering and 3 clusters
cl <- kmeans(x_iris, centers = 3)
ggdissplot(x_iris, cluster = cl) +
  labs(title = "Clustering Quality (K-means)", fill = "Distances\n(Euclidean)")

# Use manipulate scale using package scales
library("scales")

# Threshold (using limit and na.value) and cubic scale to highlight differences
cubic_dist_trans <- trans_new(
  name = "cubic",
  # note that we have to do the inverse transformation for distances
  transform = function(x) x^(1/3),
  inverse = function(x) x^3
)

ggdissplot(x_iris, cl) +
  labs(title = "Clustering Quality (K-means)", subtitle = "cubic + biased color scale") +
  scale_fill_gradient(low = "black", high = "white",
    limits = c(0,2), na.value = "white",
    transform = cubic_dist_trans)

# Use gray scale with logistic transformation
logis_2_.5_dist_trans <- trans_new(
  name = "Logistic transform (location, scale)",
  # note that we have to do the inverse transformation for distances
  transform = function(x) plogis(x, location = 2, scale = .5, log.p = FALSE),
  inverse = function(x) qlogis(x, location = 2, scale = .5, log.p = FALSE),
)

ggdissplot(x_iris, l) +
  labs(title = "Clustering Quality (K-means)", subtitle = "logistic color scale") +
  scale_fill_gradient(low = "black", high = "white",
    transform = logis_2_.5_dist_trans,
    breaks = c(0, 1, 2, 3, 4))
}
#> Scale for fill is already present.
#> Adding another scale for fill, which will replace the existing scale.
#> Scale for fill is already present.
#> Adding another scale for fill, which will replace the existing scale.
```
