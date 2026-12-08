# Visual Analysis for Cluster Tendency Assessment (VAT/iVAT)

Implements Visual Analysis for Cluster Tendency Assessment (VAT; Bezdek
and Hathaway, 2002) and Improved Visual Analysis for Cluster Tendency
Assessment (iVAT; Wang et al, 2010).

## Usage

``` r
VAT(
  x,
  upper_tri = TRUE,
  lower_tri = TRUE,
  sample = 1000,
  dist_measure = "euclidean",
  main = "VAT plot",
  ...
)

iVAT(
  x,
  upper_tri = TRUE,
  lower_tri = TRUE,
  sample = 1000,
  dist_measure = "euclidean",
  main = "iVAT plot",
  ...
)

path_dist(x, dist_measure = "euclidean")

ggVAT(
  x,
  upper_tri = TRUE,
  lower_tri = TRUE,
  sample = 1000,
  dist_measure = "euclidean",
  ...
)

ggiVAT(
  x,
  upper_tri = TRUE,
  lower_tri = TRUE,
  sample = 1000,
  dist_measure = "euclidean",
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
  distances.

- upper_tri, lower_tri:

  a logical indicating whether to show the upper or lower triangle of
  the VAT matrix.

- sample:

  `NULL` or a single integer. If `x` contains more than `sample` objects
  (rows for data), then a random sample of `sample` objects is drawn and
  used instead of all objects. This keeps the runtime and the size of
  the plot manageable for large data sets. This is especially important
  for `iVAT()` and `ggiVAT()` since calculating path distances needs
  time that grows with the cube of the number of objects. A message is
  shown when a sample is used. Use
  [`set.seed()`](https://rdrr.io/r/base/Random.html) for reproducible
  samples or `NULL` to always use all objects.

- dist_measure:

  used only if `x` is a data matrix or a data.frame. Either the name of
  a distance measure supported by
  [`stats::dist()`](https://rdrr.io/r/stats/dist.html) (`"euclidean"`,
  `"maximum"`, `"manhattan"`, `"canberra"`, `"binary"` or `"minkowski"`;
  the data needs to be numeric) or a function that takes the data
  (matrix or data.frame, objects are rows) and returns a
  [dist](https://rdrr.io/r/stats/dist.html) object. Default is
  `"euclidean"`. See
  [`dissplot()`](https://michael.hahsler.net/seriation/reference/dissplot.md)
  for examples.

- main:

  title of the plot created by `VAT()` and `iVAT()`. The ggplot2
  versions have no `main` argument: add a title with
  [`ggplot2::labs()`](https://ggplot2.tidyverse.org/reference/labs.html).

- ...:

  further arguments are passed on to
  [`pimage`](https://michael.hahsler.net/seriation/reference/pimage.md)
  for the regular plots and
  [`ggpimage`](https://michael.hahsler.net/seriation/reference/pimage.md)
  for the ggplot2 plots.

## Value

The plot functions return nothing. `path_dist()` returns a
[dist](https://rdrr.io/r/stats/dist.html) object with the minimax path
distances.

## Details

### VAT

VAT sorts a dissimilarity matrix using a Prim’s minimum spanning tree
(MST) algorithm and reorders points (rows and columns) using the order
in which data points are added to the tree. This order keeps closely
clustered points together, since once the tree enters a tight group of
points, the shortest remaining distances are all to other members of
that same group. Prim’s algorithm exhausts every point inside that
cluster before it is forced to take a large jump across empty space to
reach the next cluster. Therefore, VAT groups nearby points together and
clusters appear as dark square blocks along the main diagonal when the
reordered distance matrix is plotted.

The order used by VAT is available as the seriation method `"MST"`
(`seriate(d, method = "MST")`, see
[`seriate()`](https://michael.hahsler.net/seriation/reference/seriate.md)).
The method is named after the minimum spanning tree that creates the
order, while `VAT()` is the plot that shows the reordered dissimilarity
matrix.

The MST order can also be visualized in 1D with
[`profile_plot()`](https://michael.hahsler.net/seriation/reference/profile_plot.md).
The profile shows the weights of the MST edges in the order they are
added by Prim's algorithm, so cluster borders appear as spikes.
[`order_plot()`](https://michael.hahsler.net/seriation/reference/order_plot.md)
shows the order as a path through a 2D projection of the data.

### iVAT

iVAT uses `path_dist()` to redefine the distance between two objects by
the minimax (bottleneck) path distance (Fischer et al, 2001; Havens and
Bezdek, 2012). It is the minimum, over all possible paths between the
two objects, of the maximum edge weight along the path. Two points in
the same chain-like cluster get a small distance, because every hop
along the chain is small. The same distance equals the largest edge on
the path between them in the minimum spanning tree.

This transformation does not change the order of objects compared to
VAT, it just makes the block structure more visible. The transformation
chains points in a cluster of any shape together and makes the
separation of clusters more pronounced. An issue is that overlapping
clusters and noise points can be adversely affected by chaining.

**Relationship to single-linkage clustering:** The minimax path distance
is the cophenetic distance of single-linkage hierarchical clustering.
That is, the height at which two objects are first merged in the
dendrogram created by `hclust(d, method = "single")` is their minimax
path distance, so `path_dist(d)` is equal to
`cophenetic(hclust(d, method = "single"))`, which is also available as
[`cophenetic_dist()`](https://michael.hahsler.net/seriation/reference/copheneticVAT.md).
This follows from the fact that the single-linkage dendrogram can be
obtained from the minimum spanning tree (Gower and Ross, 1969). The iVAT
image is therefore the VAT-ordered single-linkage cophenetic distance
matrix, and the clusters shown are single-linkage clusters. The minimax
path distance is also known as the bottleneck distance (Hu, 1961) and is
used in machine learning as the minimax distance (Kim and Choi, 2007).

A related visualization of clustering tendency is available as
[`dissplot()`](https://michael.hahsler.net/seriation/reference/dissplot.md).
The patterns in VAT images can be interpreted like those in
dissimilarity plots (see the vignette [Visual Patterns in Dissimilarity
Plots](https://michael.hahsler.net/seriation/articles/visual_patterns.html)).

## References

Bezdek, J.C. and Hathaway, R.J. (2002): VAT: a tool for visual
assessment of (cluster) tendency. *Proceedings of the 2002 International
Joint Conference on Neural Networks (IJCNN '02)*, Volume: 3, 2225–2230.

Fischer, B., T. Zöller, and J.M. Buhmann (2001): Path Based Pairwise
Data Clustering with Application to Texture Segmentation. In: *Energy
Minimization Methods in Computer Vision and Pattern Recognition (EMMCVPR
2001), LNCS 2134,* 235–250.

Fischer, B. and J.M. Buhmann (2003): Path-Based Clustering for Grouping
of Smooth Curves and Texture Segmentation, *IEEE Transactions on Pattern
Analysis and Machine Intelligence,* **25**(4), 513–518.
[doi:10.1109/TPAMI.2003.1190577](https://doi.org/10.1109/TPAMI.2003.1190577)

Gower, J.C. and G.J.S. Ross (1969): Minimum Spanning Trees and Single
Linkage Cluster Analysis, *Journal of the Royal Statistical Society,
Series C (Applied Statistics),* **18**(1), 54–64.
[doi:10.2307/2346439](https://doi.org/10.2307/2346439)

Havens, T.C. and Bezdek, J.C. (2012): An Efficient Formulation of the
Improved Visual Assessment of Cluster Tendency (iVAT) Algorithm, *IEEE
Transactions on Knowledge and Data Engineering,* **24**(5), 813–822.

Hu, T.C. (1961): The Maximum Capacity Route Problem, *Operations
Research,* **9**(6), 898–900.
[doi:10.1287/opre.9.6.898](https://doi.org/10.1287/opre.9.6.898)

Kim, K.-H. and S. Choi (2007): Neighbor Search with Global Geometry: A
Minimax Message Passing Algorithm, *Proceedings of the 24th
International Conference on Machine Learning (ICML 2007),* 401–408.
[doi:10.1145/1273496.1273547](https://doi.org/10.1145/1273496.1273547)

Wang L., U.T.V. Nguyen, J.C. Bezdek, C.A. Leckie and K. Ramamohanarao
(2010): iVAT and aVAT: Enhanced Visual Analysis for Cluster Tendency
Assessment, *Proceedings of the PAKDD 2010, Part I, LNAI 6118,* 16–27.

## See also

Other plots:
[`bertinplot()`](https://michael.hahsler.net/seriation/reference/bertinplot.md),
[`copheneticVAT()`](https://michael.hahsler.net/seriation/reference/copheneticVAT.md),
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
set.seed(2)

## lines data set from Havens and Bezdek (2011)
x <- create_lines_data(250)
plot(x, xlim=c(-5,5), ylim=c(-3,3), cex=.2)

d <- dist(x)

## create regular VAT
VAT(x, main = "VAT for Lines")

# same plot
pimage(d, seriate(d, "MST"))


## ggplot2 version
if (require("ggplot2")) {
  ggVAT(d) + labs(title = "VAT")
}
#> Loading required package: ggplot2


## create iVAT which shows visually the three lines
iVAT(x, main = "iVAT for Lines")


## same plot is created by
VAT(x, dist_measure = path_dist)

pimage(path_dist(x), order = "MST")


## cophenetic distance for single linkage is equivalent to path_dist
pimage(cophenetic_dist(x), order = "MST")


## large data sets can be used directly. Larger data sets are sampled.
x <- create_lines_data(10000)
VAT(x, main = "VAT for Lines (data)")
#> Using a random sample of 1000 of 10000 objects. Use 'sample = NULL' to plot all objects.


## dissplot is another visualization of clustering tendency that uses a 
## different ordering strategy which may show the structure better
dissplot(x)
#> Using a random sample of 1000 of 10000 objects. Use 'sample = NULL' to plot all objects.
#> Registered S3 method overwritten by 'gclus':
#>   method         from     
#>   reorder.hclust seriation
```
