# Dissimilarity Plot

Visualizes a dissimilarity matrix using seriation and matrix shading
using the method developed by Hahsler and Hornik (2011). Entries with
lower dissimilarities (higher similarity) are plotted darker.
Dissimilarity plots can be used to uncover hidden structure in the data
and visually judge clustering tendency of data as well as cluster
quality.

## Usage

``` r
dissplot(
  x,
  cluster = NULL,
  method = list(inter_cluster = "QAP_LS", intra_cluster = "GW_single"),
  control = NULL,
  sample = 1000,
  dist_measure = "euclidean",
  outliers = c("sample", "keep", "remove"),
  remove_small_clusters = NULL,
  lower_tri = TRUE,
  upper_tri = "average",
  diag = TRUE,
  cluster_labels = TRUE,
  cluster_lines = TRUE,
  reverse_columns = FALSE,
  use_sample_weights = 500,
  options = NULL,
  ...
)

# S3 method for class 'reordered_cluster_dissimilarity_matrix'
plot(
  x,
  lower_tri = TRUE,
  upper_tri = "average",
  diag = TRUE,
  options = NULL,
  ...
)

# S3 method for class 'reordered_cluster_dissimilarity_matrix'
print(x, ...)

ggdissplot(
  x,
  cluster = NULL,
  method = list(inter_cluster = "QAP_LS", intra_cluster = "GW_single"),
  control = NULL,
  sample = 1000,
  dist_measure = "euclidean",
  outliers = c("sample", "keep", "remove"),
  remove_small_clusters = NULL,
  lower_tri = TRUE,
  upper_tri = "average",
  diag = TRUE,
  cluster_labels = TRUE,
  cluster_lines = TRUE,
  reverse_columns = FALSE,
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

- cluster:

  `NULL` or an integer vector of the same length as rows/columns in `x`
  indicating the cluster membership for each object in `x` as
  consecutive integers starting with one. The cluster labels are used to
  reorder the matrix. The result of a clustering function can also be
  used: a list with an element `cluster` (e.g., from
  [`stats::kmeans()`](https://rdrr.io/r/stats/kmeans.html) or
  [`dbscan::dbscan()`](https://michael.hahsler.net/dbscan/reference/dbscan.html))
  or `clustering` (e.g., from
  [`cluster::pam()`](https://rdrr.io/pkg/cluster/man/pam.html)) is
  unpacked. The former name of this argument, `labels`, is deprecated
  and still accepted via `...`.

- method:

  a list with three named elements

  - `inter_cluster`: seriation method for objects within clusters
    (default: `"GW_single"`)

  - `intra_cluster`: seriation method for reordering clusters when
    `cluster` are specified (default: `"spectral"`).

  - `aggregation`: controls how inter cluster dissimilarities are
    computed from from the given dissimilarity matrix. The choices are
    `"avg"` (average pairwise dissimilarities; average-link), `"min"`
    (minimal pairwise dissimilarities; single-link), `"max"` (maximal
    pairwise dissimilarities; complete-link), and `"Hausdorff"` (pairs
    up each point from one cluster with the most similar point from the
    other cluster and then uses the largest dissimilarity of paired up
    points). (default: `"avg"`).

- control:

  a list of control options passed on to the seriation algorithm. In
  case of two different seriation algorithms, `control` can contain a
  list of two named elements (`inter_cluster` and `intra_cluster`)
  containing each a list with the control options for the respective
  algorithm.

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
  `"euclidean"`. See `dissplot()` for examples.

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

- upper_tri, lower_tri, diag:

  a logical indicating whether to show the upper triangle, the lower
  triangle or the diagonal of the (distance) matrix.

- cluster_labels:

  a logical indicating whether to display cluster labels in the plot.

- cluster_lines:

  a logical indicating whether to draw lines to separate clusters.

- reverse_columns:

  a logical indicating if the clusters are displayed on the diagonal
  from north-west to south-east (`FALSE`; default) or from north-east to
  south-west (`TRUE`).

- use_sample_weights:

  if the sample has weights (see
  [sample_methods](https://michael.hahsler.net/seriation/reference/sample_methods.md)),
  draw sampled objects with a size proportional to their weight (the
  size of the cells in
  [`VAT()`](https://michael.hahsler.net/seriation/reference/VAT.md),
  `dissplot()` and
  [`copheneticVAT()`](https://michael.hahsler.net/seriation/reference/copheneticVAT.md),
  the symbol area in
  [`order_plot()`](https://michael.hahsler.net/seriation/reference/order_plot.md)
  and the bar width in
  [`profile_plot()`](https://michael.hahsler.net/seriation/reference/profile_plot.md))?
  `TRUE`, `FALSE` (equal sizes) or, for the plots with an image
  ([`VAT()`](https://michael.hahsler.net/seriation/reference/VAT.md),
  `dissplot()` and
  [`copheneticVAT()`](https://michael.hahsler.net/seriation/reference/copheneticVAT.md)),
  a number (default 500) that is the maximal number of objects for which
  weights are used. Drawing cells of different sizes is slow for many
  objects and the sizes make little visible difference for large
  samples, so above the number the fast image with equal sizes is drawn
  and a message is shown. The default for
  [`order_plot()`](https://michael.hahsler.net/seriation/reference/order_plot.md)
  and
  [`profile_plot()`](https://michael.hahsler.net/seriation/reference/profile_plot.md)
  is `TRUE`. The ggplot2 versions do not use weights.

- options:

  a list with options for plotting the matrix (`dissplot` only).

  - `plot` a logical indicating if a plot should be produced. if
    `FALSE`, the returned object can be plotted later using the function
    `plot` which takes as the second argument a list of plotting options
    (see `options` below).

  - `silhouettes` removed (a warning is shown if `TRUE`).

  - `use_sample_weights` `TRUE`, `FALSE` or a number (default 500)
    indicating whether to draw the objects with a size proportional to
    the weights of the sampled objects (see `sample`). A number is the
    maximal number of objects for which weights are used. Above it, the
    fast image with equal sizes is drawn and a message is shown. Use
    `FALSE` for equal sizes. For `dissplot()` this is also available as
    the argument `use_sample_weights`.

  - `threshold` a numeric. If used, only plot distances below the
    threshold are displayed. Consider also using `zlim` for this
    purpose.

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
    seriation methods (e.g., "Euclidean distance · QAP_LS cluster order
    · GW_single within clusters"). Use `""` to show no subtitle.

  - `gp_lines`, `gp_labels` objects of class `gpar` (see
    [`grid::gpar()`](https://rdrr.io/r/grid/gpar.html)) containing
    graphical parameters for the cluster lines and cluster labels (only
    `col`, `lwd`, `lty`, `cex` and `fontsize` are used).

  - `newpage`, `pop`, `gp` are not used anymore.

- ...:

  `dissplot()`: further arguments are added to `options`. `ggdissplot()`
  further arguments are passed on to
  [`ggpimage()`](https://michael.hahsler.net/seriation/reference/pimage.md).

## Value

`dissplot()` returns an invisible object of class
`cluster_proximity_matrix` with the following elements:

- order:

  `NULL` or a
  [ser_permutation_vector](https://michael.hahsler.net/seriation/reference/ser_permutation_vector.md)
  giving the order used to plot `x`. The object labels are its names and
  [`get_method()`](https://michael.hahsler.net/seriation/reference/ser_permutation_vector.md)
  gives the seriation method.

- cluster_order:

  `NULL` or integer vector giving the order of the clusters as plotted.

- method:

  vector of character strings indicating the seriation methods used for
  plotting `x`.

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

`dissplot()` can be used to visually judge the data's clustering
tendency and the quality of a clustering.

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

The vignette [Visual Patterns in Dissimilarity
Plots](https://michael.hahsler.net/seriation/articles/visual_patterns.html)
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

If clusters are provided as a cluster vector in `cluster`, then Objects
belonging to the same cluster are displayed in consecutive order. The
placement of clusters and the within cluster order is obtained by a
seriation algorithm which tries to place large similarities/small
dissimilarities close to the diagonal. Compact clusters are visible as
dark squares (low dissimilarity) on the diagonal of the plot. The plot
can also be used to visualize cluster quality (see Ling 1973).

The default method for intra-cluster seriation is `"GW_single"`, a fast
method based on single-link hierarchical clustering with a fast
leaf-reordering heuristic. For intra-cluster reordering, the special
method `"silhouette_width"` is available to order objects in clusters by
their silhouette width.

Clusters are by default reordered using `"QAP_LS"`, a heuristic that
optimizes the linear seriation problem criterion and moves similar
clusters closer together.

The silhouette panel (Rousseeuw 1987) that could be added with the
option `silhouettes` in earlier versions was removed since the plot now
uses base graphics. The option is ignored with a warning. The silhouette
width can still be used to order objects within clusters (see `method`).

See
[`seriate()`](https://michael.hahsler.net/seriation/reference/seriate.md)
for other available seriation methods for distance matrices.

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

### More plotting options

`dissplot()` draws now with base graphics (using the same code as
[`pimage()`](https://michael.hahsler.net/seriation/reference/pimage.md)),
The grid options `gp`, `newpage` and `pop` of earlier versions are not
used anymore (a warning is shown), while `gp_lines` and `gp_labels` are
still accepted: the elements `col`, `lwd`, `lty`, `cex` and `fontsize`
of the [`grid::gpar()`](https://rdrr.io/r/grid/gpar.html) objects are
translated to base graphics.

A `ggplot` version is available as `ggdissplot()`.

A 1D view of the seriation order is available with
[`profile_plot()`](https://michael.hahsler.net/seriation/reference/profile_plot.md),
and
[`order_plot()`](https://michael.hahsler.net/seriation/reference/order_plot.md)
shows the order as a path through a 2D projection of the data.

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
[`VATdt()`](https://michael.hahsler.net/seriation/reference/VATdt.md),
[`bertinplot()`](https://michael.hahsler.net/seriation/reference/bertinplot.md),
[`copheneticVAT()`](https://michael.hahsler.net/seriation/reference/copheneticVAT.md),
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
dissplot(x_iris, method = "Identity", main = "Original Distance Matrix")


# Plot reordered matrix to assess clustering tendency
dissplot(x_iris)


# Plot from a distance matrix
dissplot(d)

# Use a function to calculate other dissimilarities
# Correlation distance
dissplot(x_iris, 
  dist_measure = function(x) as.dist(1 - cor(t(x))),
  main = "Data (correlation distance)")

  
# Cophenetic distance: the height at which two objects are first merged 
# in the dendrogram. This is equivalent to VAT's dist_path() and makes
# clusters more visible.
dissplot(x_iris, 
  dist_measure = dist_cophenetic,
  main = "Data (cophenetic distance)")


# Assess the a k-means clustering and 3 clusters (which does not work well!)
l <- kmeans(x_iris, centers = 3)$cluster
dissplot(x_iris, cluster = l, main = "k-means")


# Order the objects in the clusters by their silhouette width
dissplot(x_iris, cluster = l,
  method = list(inter_cluster = "QAP_LS", intra_cluster = "silhouette"))


# Use par(mfrow) to place several plots on a page
op <- par(mfrow = c(2, 2))

# Visualize the clustering (using Spectral between clusters and MDS within)
res <- dissplot(d, l, method = list(inter_cluster = "Spectral",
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
#> object of class 'reordered_cluster_dissimilarity_matrix'
#> matrix dimensions: 150 x 150 
#> dissimilarity measure: 'euclidean'
#> number of clusters k: 3 
#> 
#> cluster description
#>   position label size aggregated_dissimilarity avg_silhouette_width
#> 1        1     3   38                0.6968169            0.4511051
#> 2        2     2   62                1.0338691            0.4173199
#> 3        3     1   50                1.0229060            0.7981405
#> 
#> used seriation methods
#> inter-cluster: 'Spectral'
#> intra-cluster: 'MDS'
#> 
#> dissimilarity aggregation method: 'avg'
names(res)
#>  [1] "x_reordered"             "labels"                 
#>  [3] "seriation_methods"       "aggregation_method"     
#>  [5] "k"                       "cluster_dissimilarities"
#>  [7] "sil"                     "order"                  
#>  [9] "cluster_order"           "diss_measure"           
#> [11] "description"             "dist_measure"           

## --------------------------------------------------------------------
## ggplot-based dissplot
if (require("ggplot2")) {

library("ggplot2")

# Assess the clustering tendency
ggdissplot(x_iris) +
  labs(title = "Dissimilarity Plot")

# Assess cluster quality of k-means clustering and 3 clusters
l <- kmeans(x_iris, centers = 3)$cluster
ggdissplot(x_iris, cluster = l) +
  labs(title = "Clustering Quality (K-means)", fill = "Distances\n(Euclidean)")

# show only lower triangle
ggdissplot(x_iris, cluster = l, lower_tri = TRUE, upper_tri = FALSE) +
  labs(title = "Clustering Quality (K-means)")

# Diverging color palette with manual set midpoint and different seriation methods
ggdissplot(x_iris, l, method = list(inter_cluster = "ARSA", 
                               intra_cluster = "Spectral")) +
  labs(title = "Clustering Quality (K-means)", subtitle = "biased color scale") +
  scale_fill_gradient2(midpoint = 2)

# Use manipulate scale using package scales
library("scales")

# Threshold (using limit and na.value) and cubic scale to highlight differences
cubic_dist_trans <- trans_new(
  name = "cubic",
  # note that we have to do the inverse transformation for distances
  transform = function(x) x^(1/3),
  inverse = function(x) x^3
)

ggdissplot(x_iris, l) +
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
#> Scale for fill is already present.
#> Adding another scale for fill, which will replace the existing scale.
```
