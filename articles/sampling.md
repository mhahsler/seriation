# How to Visualize Clusters in Large Data Sets Using Sampling

## Introduction

Seriation plots like
[`VAT()`](https://michael.hahsler.net/seriation/reference/VAT.md),
[`order_plot()`](https://michael.hahsler.net/seriation/reference/order_plot.md)
and
[`profile_plot()`](https://michael.hahsler.net/seriation/reference/profile_plot.md)
show the cluster structure of a data set. They need the distances
between all pairs of objects, so the memory and the time they need grow
with the square of the number of objects. A data set with 10,000 objects
already has 50 million distances. A screen also has only about 1000
pixels to show them. For larger data sets, the plots therefore work on a
**sample** of the objects.

This vignette shows

- how the plotting functions sample (argument `sample`),
- why a simple random sample can hide small clusters and outliers,
- how other sampling methods (see
  [`?sample_methods`](https://michael.hahsler.net/seriation/reference/sample_methods.md))
  keep them, and
- how the plots show a sample in proportion to the data using weights.

``` r

library("seriation")

set.seed(1234)
```

## Data

We create a data set with 10,000 objects: two large clusters, a small
cluster that contains only 1.4% of the objects, and 10 outliers.

``` r

x <- create_mixture_data(10000, k = 3, size = c(50, 20, 1), outliers = 10)
cl <- attr(x, "id")
table(cl)
```

    ## cl
    ##    0    1    2    3 
    ##   10 7035 2814  141

``` r

plot(x, col = cl + 1L, pch = 20, cex = .5, main = "Data (colored by group)")
```

![](sampling_files/figure-html/data-1.png)

The small cluster and the outliers are the interesting part of this
data. We want to see them in the plots.

## Plotting a sample

All plots that need distances have the argument `sample`. The default is
1000. If the data has more objects, then a random sample of this size is
drawn first and used for the plot. For data matrices, the sample is
drawn **before** the distances are calculated, so the full distance
matrix is never created. A message tells you that a sample was used. Use
`sample = NULL` to use all objects.

The following VAT plot uses a random sample of 100 objects.

``` r

r <- VAT(x, sample = 100)
```

    ## Using a random sample of 100 of 10000 objects. Use 'sample = NULL' to plot all objects.

![](sampling_files/figure-html/random-1.png)

The plot shows two dark blocks. The small cluster and the outliers are
not visible. The reason is the sample: the small cluster contains only
1.4% of the objects, so a random sample of 100 objects contains on
average 1.4 of its objects and often none. The returned list contains
the used objects in `sample`, so we can check which objects are in the
sample.

``` r

table(cl[r$sample])
```

    ## 
    ##  1  2  3 
    ## 67 32  1

With a random sample the number of objects in a group is proportional to
its size. This is a good sample to estimate how large the groups are. It
is a poor sample to find small clusters and outliers.

## Sampling methods that keep small clusters

For cluster visualization, we want the sample to contain objects from
every region of the data. The package provides several sampling methods
(see
[`?sample_methods`](https://michael.hahsler.net/seriation/reference/sample_methods.md)).
They all have the interface `sample_*(x, size)` and return the indices
of the sampled objects. We can use them with the argument `sample` by
giving a function that creates the sample from the data:

``` r

VAT(x, sample = \(x) sample_mmrs(x, size = 100))
```

Maximin random sampling (MMRS; Hathaway et al., 2006) first selects
objects that are far from each other, so small clusters and outliers are
very likely represented. Then it assigns the remaining objects to these
objects and draws the rest of the sample at random from these groups.
[`sVAT()`](https://michael.hahsler.net/seriation/reference/VAT.md)
(scalable VAT) is
[`VAT()`](https://michael.hahsler.net/seriation/reference/VAT.md) with
MMRS sampling, so it is a convenient shortcut.

``` r

r <- sVAT(x, sample = 100, use_sample_weights = FALSE)
```

    ## Using a maximin random (MMRS) sample of 100 of 10000 objects. Use 'sample = NULL' to plot all objects.

![](sampling_files/figure-html/mmrs-1.png)

``` r

table(cl[r$sample])
```

    ## 
    ##  0  1  2  3 
    ##  7 65 26  2

The sample now contains outliers (group 0) and more objects of the small
cluster than the random sample, so the plot shows more of the sparse
regions of the data. The sample is still small, so a cluster with 1.4%
of the objects is represented by only a few objects. A larger sample or
one of the other methods below spreads the sample more strongly.

Here each sampled object has the same size in the plot, so the blocks do
not show how large the clusters are. For that we use **weights**.

## Weights: showing the sample in proportion to the data

Each sampling method stores in the attribute `weight` the number of
objects each sampled object represents.

``` r

take <- sample_mmrs(x, size = 100)
summary(attr(take, "weight"))
```

    ##    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
    ##     1.0   108.2   108.2   100.0   108.2   108.2

``` r

sum(attr(take, "weight"))
```

    ## [1] 10000

Objects in dense regions represent many objects and outliers represent
only themselves.
[`VAT()`](https://michael.hahsler.net/seriation/reference/VAT.md),
[`copheneticVAT()`](https://michael.hahsler.net/seriation/reference/copheneticVAT.md)
and
[`dissplot()`](https://michael.hahsler.net/seriation/reference/dissplot.md)
use the weights to draw each object with a size proportional to its
weight. Then the size of the dark blocks reflects the size of the
clusters. Use `use_sample_weights = FALSE` for equal sizes. Drawing
cells of different sizes is slow for many objects (about 2 seconds for
1000 objects and about 10 seconds for 2000), and the weights of large
samples differ little. Therefore, `use_sample_weights` is a number
(default 500): weights are only used for samples with up to 500 objects.
For larger samples, the fast image with equal sizes is drawn and a
message is shown. Use `use_sample_weights = TRUE` to always use weights.

``` r

op <- par(mfrow = c(1, 2))
sVAT(x, sample = 100, use_sample_weights = FALSE, main = "sVAT (equal sizes)")
```

    ## Using a maximin random (MMRS) sample of 100 of 10000 objects. Use 'sample = NULL' to plot all objects.

``` r

sVAT(x, sample = 100, use_sample_weights = TRUE, main = "sVAT (weighted)")
```

    ## Using a maximin random (MMRS) sample of 100 of 10000 objects. Use 'sample = NULL' to plot all objects.

![](sampling_files/figure-html/weighted-1.png)

``` r

par(op)
```

The weighted plot shows the same sample, but now the size of the blocks
is proportional to the number of objects they represent. The outliers
and the small cluster only take up thin strips, which is how large they
are in the data. Both views are useful: the first one is good to find
small structures and the second one to judge their size.

## Other sampling methods

The other sampling methods select different samples. The following plot
shows 100 sampled objects (red) for each method. We define a helper
function that shows a sample in a scatter plot of the data (gray). The
size of the sampled objects is proportional to their weight.

``` r

plot_sample <- function(x, take, main = NULL, ...) {
  w <- attr(take, "weight")
  cex <- if (length(unique(w)) > 1L) 0.5 + 2 * sqrt(w / max(w)) else 1
  plot(x[, 1:2], pch = 20, col = "gray", main = main, ...)
  points(x[take, 1:2], col = "red", pch = 20, cex = cex)
}

methods <- c("random", "mmrs", "kmeans", "d2", "leader")
op <- par(mfrow = c(2, 3), mar = c(2, 2, 3, 1))
for (m in methods) {
  take <- get(paste0("sample_", m))(x, 100)
  plot_sample(x, take, main = m, xlab = "", ylab = "")
}
par(op)
```

![](sampling_files/figure-html/methods-1.png)

The VAT plots of these samples (each sampled object has the same size)
show how the samples differ.

``` r

op <- par(mfrow = c(2, 3), mar = c(1, 1, 3, 5))
for (m in methods) {
  take <- get(paste0("sample_", m))(x, 100)
  VAT(x, sample = take, use_sample_weights = FALSE, main = m)
}
```

    ## Using a random sample of 100 of 10000 objects. Use 'sample = NULL' to plot all objects.

    ## Using a maximin random (MMRS) sample of 100 of 10000 objects. Use 'sample = NULL' to plot all objects.

    ## Using a k-means representative sample of 100 of 10000 objects. Use 'sample = NULL' to plot all objects.

    ## Using a D2 sample of 100 of 10000 objects. Use 'sample = NULL' to plot all objects.

    ## Using a leader sample of 100 of 10000 objects. Use 'sample = NULL' to plot all objects.

``` r

par(op)
```

![](sampling_files/figure-html/methods-vat-1.png)

In this example, only the leader sample shows the small cluster as a
third block, because it contains the most objects from it (see the table
below). The other samples are dominated by the two large clusters.

The table shows how many objects of each group are in each sample.

``` r

t(sapply(methods, function(m) {
  take <- get(paste0("sample_", m))(x, 100)
  table(factor(cl[take], levels = sort(unique(cl))))
}))
```

    ##         0  1  2  3
    ## random  0 79 20  1
    ## mmrs    7 65 26  2
    ## kmeans  2 69 28  1
    ## d2      9 51 32  8
    ## leader 10 40 35 15

(The columns are the groups; 0 are the outliers.)

- [`sample_random()`](https://michael.hahsler.net/seriation/reference/sample_methods.md)
  follows the density of the data, so it is the fastest method, but it
  misses small clusters and outliers.
- [`sample_mmrs()`](https://michael.hahsler.net/seriation/reference/sample_methods.md)
  and
  [`sample_d2()`](https://michael.hahsler.net/seriation/reference/sample_methods.md)
  favor sparse regions. D2 sampling is a randomized version of the
  maximin selection used by MMRS.
- [`sample_leader()`](https://michael.hahsler.net/seriation/reference/sample_methods.md)
  guarantees that every object is within a `radius` of a sampled object,
  so the resolution is fixed.
- [`sample_kmeans()`](https://michael.hahsler.net/seriation/reference/sample_methods.md)
  gives an evenly thinned-out sample for Euclidean data. The
  representatives follow the density, so small clusters are only found
  if the sample is large enough.

## Using a sample in `order_plot()` and `profile_plot()`

[`order_plot()`](https://michael.hahsler.net/seriation/reference/order_plot.md)
and
[`profile_plot()`](https://michael.hahsler.net/seriation/reference/profile_plot.md)
also have the argument `sample` and use the same sampling functions.
[`order_plot()`](https://michael.hahsler.net/seriation/reference/order_plot.md)
shows the objects in 2D (a projection of the data) and connects them in
the order of the seriation.
[`profile_plot()`](https://michael.hahsler.net/seriation/reference/profile_plot.md)
shows the distance between neighboring objects in the order (the
reachability distance): a spike marks a jump between two clusters. If
the sample has weights, then
[`order_plot()`](https://michael.hahsler.net/seriation/reference/order_plot.md)
draws the objects with a symbol area proportional to the weight and
[`profile_plot()`](https://michael.hahsler.net/seriation/reference/profile_plot.md)
draws bars with a width proportional to the weight.

``` r

op <- par(mfrow = c(1, 2))
order_plot(x, order = "MST_VAT", sample = \(x) sample_mmrs(x, size = 100))
```

    ## Using a maximin random (MMRS) sample of 100 of 10000 objects. Use 'sample = NULL' to plot all objects.

``` r

profile_plot(x, order = "MST_VAT", sample = \(x) sample_mmrs(x, size = 100))
```

    ## Using a maximin random (MMRS) sample of 100 of 10000 objects. Use 'sample = NULL' to plot all objects.

![](sampling_files/figure-html/order-profile-1.png)

``` r

par(op)
```

The order plot shows the two large clusters, a few objects of the small
cluster and the outliers, which are connected by long segments of the
path. The profile plot has a spike for each long jump in the order. The
width of the bars shows how many objects they represent.

## Reusing a sample

The plots return the order and the sample (see
[`?plot_order`](https://michael.hahsler.net/seriation/reference/plot_order.md)).
Printing the result shows a summary.

``` r

r <- sVAT(x, sample = 100)
```

    ## Using a maximin random (MMRS) sample of 100 of 10000 objects. Use 'sample = NULL' to plot all objects.

![](sampling_files/figure-html/plot_order-1.png)

``` r

r
```

    ## sVAT(): Order of the objects used for plotting
    ##   objects in the order: 100
    ##   seriation method:     MST_VAT
    ##   distance measure:     euclidean
    ##   sample:               100 of 10000 objects (maximin random (MMRS) sample)
    ##   weights:              1 to 108 (represented objects per sampled object, total 10000)
    ##   elements:             order, sample, weight, dist

The result can be used as `order` in other plots. If the data contains
all objects, then the sample and the weights in the result are used, so
all plots show the same objects. This makes it easy to compare plots.

``` r

op <- par(mfrow = c(1, 2))
order_plot(x, order = r)
```

    ## Using a maximin random (MMRS) sample of 100 of 10000 objects. Use 'sample = NULL' to plot all objects.

``` r

profile_plot(x, order = r)
```

    ## Using a maximin random (MMRS) sample of 100 of 10000 objects. Use 'sample = NULL' to plot all objects.

![](sampling_files/figure-html/reuse-1.png)

``` r

par(op)
```

The same is possible with
[`pimage()`](https://michael.hahsler.net/seriation/reference/pimage.md),
but there we use the distance matrix of the sample that is returned in
`dist`.

``` r

pimage(r$dist, r)
```

![](sampling_files/figure-html/pimage-1.png)

For data that has been reduced by a sample, you can also use methods
that are too slow for the full data.
[`iVAT()`](https://michael.hahsler.net/seriation/reference/VAT.md)
replaces the distances by minimax path distances (see
[`?VAT`](https://michael.hahsler.net/seriation/reference/VAT.md)), which
sharpens the cluster structure. Its run time grows with the cube of the
number of objects, so a sample is needed for large data.
[`siVAT()`](https://michael.hahsler.net/seriation/reference/VAT.md) is
[`iVAT()`](https://michael.hahsler.net/seriation/reference/VAT.md) with
MMRS sampling. clusiVAT (Kumar et al., 2013) also uses an MMRS sample to
estimate the number of clusters and then extends the clusters to all
objects. Deshpande and Kumar (2024) avoid sampling for big Euclidean
data by computing the minimum spanning tree with a k-d tree. Neither is
implemented in `seriation`.

``` r

r_i <- siVAT(x, sample = 100)
```

    ## Using a maximin random (MMRS) sample of 100 of 10000 objects. Use 'sample = NULL' to plot all objects.

![](sampling_files/figure-html/siVAT-1.png)

## Choosing a sampling method

| Goal | Method |
|:---|:---|
| Fast overview, estimating the size of clusters | random sample (default, `sample = 1000`) |
| Cluster tendency assessment: find small clusters and outliers | MMRS ([`sVAT()`](https://michael.hahsler.net/seriation/reference/VAT.md), [`siVAT()`](https://michael.hahsler.net/seriation/reference/VAT.md), [`sample_mmrs()`](https://michael.hahsler.net/seriation/reference/sample_methods.md)) |
| Randomized alternative to MMRS | [`sample_d2()`](https://michael.hahsler.net/seriation/reference/sample_methods.md) |
| A fixed resolution (every object is near a sampled object) | [`sample_leader()`](https://michael.hahsler.net/seriation/reference/sample_methods.md) |
| An evenly thinned-out version of Euclidean data | [`sample_kmeans()`](https://michael.hahsler.net/seriation/reference/sample_methods.md) |
| Samples from a given clustering | stratified random sample: `dissplot(x, cluster = cl, sample = 500)` |

More details are in
[`?sample_methods`](https://michael.hahsler.net/seriation/reference/sample_methods.md).
A few more hints:

- The sample size is a tradeoff: with more objects, the plot shows more
  detail, but needs more time
  ([`iVAT()`](https://michael.hahsler.net/seriation/reference/VAT.md)
  needs the most). The default of 1000 is a reasonable start.
- Use [`set.seed()`](https://rdrr.io/r/base/Random.html) to make plots
  with sampling reproducible and look at several samples to see if the
  patterns are stable.
- MMRS, D2 and leader sampling only calculate the distances of all
  objects to the objects they select (not all pairs of objects), so they
  do not need the full distance matrix and run in time that grows
  linearly with the number of objects.

## References

- Hathaway, R.J., Bezdek, J.C., and Huband, J.M. (2006): Scalable visual
  assessment of cluster tendency for large data sets. *Pattern
  Recognition,* **39**(7), 1315–1324.
  [doi:10.1016/j.patcog.2006.02.011](https://doi.org/10.1016/j.patcog.2006.02.011)
- Deshpande, K.V. and Kumar, D. (2024): Time and memory scalable
  algorithms for clustering tendency assessment of big data.
  *Information Sciences,* **664**,
  120324. [doi:10.1016/j.ins.2024.120324](https://doi.org/10.1016/j.ins.2024.120324)
- Kumar, D., Palaniswami, M., Rajasegarar, S., Leckie, C., Bezdek, J.C.
  and Havens, T.C. (2013): clusiVAT: A mixed visual/numerical clustering
  algorithm for big data. *Proceedings of the 2013 IEEE International
  Conference on Big Data,* 112–117.
- Bezdek, J.C. and Hathaway, R.J. (2002): VAT: a tool for visual
  assessment of (cluster) tendency. *Proceedings of the 2002
  International Joint Conference on Neural Networks (IJCNN ’02),*
  **3**:2225–2230.
- Arthur, D. and Vassilvitskii, S. (2007): k-means++: The advantages of
  careful seeding. *Proceedings of the Eighteenth Annual ACM-SIAM
  Symposium on Discrete Algorithms (SODA ’07),* 1027–1035.
- Hartigan, J.A. (1975): *Clustering Algorithms.* John Wiley & Sons.
- Hahsler M, Buchta C, Hornik K (2026): *seriation: Infrastructure for
  Ordering Objects Using Seriation*. R package version 1.6.1.
  <https://doi.org/10.32614/CRAN.package.seriation>
