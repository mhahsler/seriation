# Seriation of Large Data Sets Using Sampling

## Introduction

Most seriation methods need the complete distance matrix between all
objects. Its size grows quadratically with the number of objects \\n\\,
and many seriation methods have a time complexity of \\O(n^2)\\ or
\\O(n^3)\\. This makes it impractical to seriate (or to visualize) very
large data sets directly. This vignette shows how the package
**seriation** ([Hahsler et al.
2008](#ref-seriation:Hahsler+Hornik:2008)) uses a *sample* of the
objects to reduce the problem size. The idea was introduced for visual
cluster tendency assessment of large data sets in scalable VAT
([Hathaway et al. 2006](#ref-seriation:Hathaway:2006)) and clusiVAT
([Kumar et al. 2013](#ref-seriation:Kumar:2013)). We will

1.  compare the sampling methods,
2.  seriate a sample,
3.  let the plotting functions do the sampling, and
4.  extend the order of the sample to all objects.

``` r

library(seriation)
set.seed(1234)
```

## A large data set with a small cluster and outliers

We create 10,000 objects in two dimensions: three clusters of very
different size (about 4,100, 820 and 40 objects) and 20 outliers using
[`create_mixture_data()`](https://michael.hahsler.net/seriation/reference/create_lines_data.md).
The attribute `"id"` contains the cluster of each object (0 is an
outlier). Note: We only use 10,000 points so the vignette renders fast.

``` r

x <- create_mixture_data(10000, k = 3, size = c(100, 20, 1), outliers = 20)
id <- attr(x, "id")
table(id)
#> id
#>    0    1    2    3 
#>   20 8248 1650   82

plot(x, col = id + 1, pch = 16, cex = .5, asp = 1,
  main = "Data (outliers are black)")
```

![](sampling_files/figure-html/data-1.png)

The distance matrix of all objects already needs a considerable amount
of memory, and the time complexity of most seriation methods (see the
vignette on [implemented
methods](https://michael.hahsler.net/seriation/articles/seriation_methods_dist.md))
grows quickly with the number of objects. The `complexity` field of the
methods gives the worst-case time complexity.

``` r

m <- c("GW", "OLO", "TSP", "MDS", "Spectral")
sapply(m, function(m) get_seriation_method("dist", m)$complexity)
#>             GW            OLO            TSP            MDS       Spectral 
#>       "O(n^3)"       "O(n^3)" "O(rep * n^2)"       "O(n^3)"       "O(n^3)"

# size of the distance matrix of n objects in MB
n <- c(1000, 5000, 20000, 100000, 1000000)
data.frame(n = format(n, big.mark = ",", scientific = FALSE),
  size_MB = round(n * (n - 1) / 2 * 8 / 1024^2))
#>           n size_MB
#> 1     1,000       4
#> 2     5,000      95
#> 3    20,000    1526
#> 4   100,000   38147
#> 5 1,000,000 3814693
```

## Sampling methods

The sampling functions (see
[`?sample_methods`](https://michael.hahsler.net/seriation/reference/sample_methods.md))
share the interface `sample_*(x, size, ...)` and return the indices of
the sampled objects (called a *take* vector). They work for data and,
except for
[`sample_kmeans()`](https://michael.hahsler.net/seriation/reference/sample_methods.md),
also for `dist` objects. The implemented methods are:

- [`sample_random()`](https://michael.hahsler.net/seriation/reference/sample_methods.md)
  draws objects uniformly at random without replacement. It is fast and
  keeps the density of the data. A clustering can be used for stratified
  sampling.
- [`sample_mmrs()`](https://michael.hahsler.net/seriation/reference/sample_methods.md)
  implements maximin random sampling (MMRS) ([Hathaway et al.
  2006](#ref-seriation:Hathaway:2006)). It selects distinguished objects
  by farthest-point sampling and draws the remaining objects at random
  from the groups of objects closest to each of them. It is used by
  scalable VAT and clusiVAT ([Kumar et al.
  2013](#ref-seriation:Kumar:2013)).
- [`sample_kmeans()`](https://michael.hahsler.net/seriation/reference/sample_methods.md)
  clusters the data with k-means ([Hartigan and Wong
  1979](#ref-seriation:Hartigan:1979)) and uses the object closest to
  each cluster center. It gives an evenly thinned-out sample and needs
  Euclidean data.
- [`sample_d2()`](https://michael.hahsler.net/seriation/reference/sample_methods.md)
  draws each new object with a probability proportional to its squared
  distance to the closest object already in the sample. This is the
  seeding of k-means++ ([Arthur and Vassilvitskii
  2007](#ref-seriation:Arthur:2007)) and a randomized version of maximin
  sampling.
- [`sample_leader()`](https://michael.hahsler.net/seriation/reference/sample_methods.md)
  uses the leader algorithm ([Hartigan
  1975](#ref-seriation:Hartigan:1975)). An object that is farther than
  `radius` from all leaders becomes a new leader, so every object is
  within `radius` of a sampled object.

We draw a sample of 100 objects using each of the methods.

``` r

samplers <- list(
  random = sample_random,
  mmrs = sample_mmrs,
  kmeans = sample_kmeans,
  d2 = sample_d2,
  leader = sample_leader
)

samples <- lapply(samplers, function(f) f(x, 100))

par(mfrow = c(2, 3), mar = c(2, 2, 2, 1))
for (n in names(samples)) {
  plot(x, col = "gray80", pch = 16, cex = .4, asp = 1, main = n,
    xlab = "", ylab = "")
  points(x[samples[[n]], ], col = "red", pch = 16, cex = .6)
}
```

![](sampling_files/figure-html/samplers-1.png)

Random sampling reflects the density of the data, but misses the small
cluster and the outliers. The other methods spread the sample over the
data and are much more likely to represent small clusters and outliers.
The table shows how many objects of the small cluster (3) and how many
outliers (0) are in each sample.

``` r

t(sapply(samples, function(s)
  c(size = length(s), small_cluster = sum(id[s] == 3), outliers = sum(id[s] == 0))))
#>        size small_cluster outliers
#> random  100             1        0
#> mmrs    100             2        7
#> kmeans  100             1        6
#> d2      100             4       19
#> leader  100            14       20
```

Maximin random sampling (MMRS,
[`sample_mmrs()`](https://michael.hahsler.net/seriation/reference/sample_methods.md))
is a good default if small clusters and outliers matter. It is fast and
works for data and distance matrices. Note that the samples of MMRS,
D\\^2\\ and leader sampling over-represent sparse regions: the sizes of
the clusters in the sample do not reflect the sizes in the data. To
correct for this, the sampling functions add the attribute `"weight"`
with the number of objects each sampled object represents.

``` r

s <- sample_mmrs(x, 100)
attributes(s)$sample_method
#> [1] "mmrs"
summary(attr(s, "weight"))
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>     1.0   108.3   110.0   100.0   110.0   110.0
sum(attr(s, "weight"))  # the weights add up to the number of objects
#> [1] 10000
```

## Seriation of a sample

The sample is used like any other data. We calculate the distance matrix
for the 100 sampled objects only, seriate it, and visualize the result
with
[`pimage()`](https://michael.hahsler.net/seriation/reference/pimage.md).

``` r

d <- dist(x[s, ])
o <- seriate(d, method = "GW")
#> Registered S3 method overwritten by 'gclus':
#>   method         from     
#>   reorder.hclust seriation
o
#> object of class 'ser_permutation', 'list'
#> contains permutation vectors for 1-mode data
#> 
#>   vector length seriation method
#> 1           100               GW

pimage(d, o, main = "Sample of 100 objects (GW)")
pimage(d, o, main = "Sample of 100 objects (GW, weighted)", weight = attr(s, "weight"))
```

![](sampling_files/figure-html/seriate_sample-1.png)![](sampling_files/figure-html/seriate_sample-2.png)

The small cluster and the outliers are part of the sample, so they are
visible in the ordered dissimilarity matrix. The weighted version makes
the outliers almost disappear since they only represent a single point.

## Using samples in the plots

The plotting functions
[`dissplot()`](https://michael.hahsler.net/seriation/reference/dissplot.md),
[`order_plot()`](https://michael.hahsler.net/seriation/reference/order_plot.md)
and
[`profile_plot()`](https://michael.hahsler.net/seriation/reference/profile_plot.md)
have the argument `sample`. A single number draws a random sample of
this size (the default is 1000 objects). A function creates the sample
from the data, so the sampling happens before the distances are
calculated. The result of a sampling function can also be used.

``` r

set.seed(1234)
dissplot(x, method = "GW_single", sample = \(x) sample_mmrs(x, 100))
#> Using a maximin random (MMRS) sample of 100 of 10000 objects. Use 'sample = NULL' to plot all objects.
```

![](sampling_files/figure-html/dissplot-1.png)

[`dissplot()`](https://michael.hahsler.net/seriation/reference/dissplot.md)
draws each sampled object with a width and height proportional to its
weight, so the sizes of the clusters in the plot represent the sizes in
the data. The order plot shows the order as a path through a 2D
projection of the data. The symbol area is proportional to the weight.

``` r

set.seed(1234)
o <- order_plot(x, order = "GW_single", sample = \(x) sample_mmrs(x, 100),
  mark_jumps = 5)
#> Using a maximin random (MMRS) sample of 100 of 10000 objects. Use 'sample = NULL' to plot all objects.
```

![](sampling_files/figure-html/order_plot-1.png)

The plot functions return the order that was used together with the
sample and the weights.

``` r

o
#> order_plot(): Order of the objects used for plotting
#>   objects in the order: 100
#>   seriation method:     GW_single
#>   distance measure:     euclidean
#>   sample:               100 of 10000 objects (maximin random (MMRS) sample)
#>   weights:              1 to 110 (represented objects per sampled object, total 10000)
#>   elements:             order, coordinates, sample, explained, dist_measure, weight
```

The returned order can be used in other plots. The plot then uses the
same sample, so the plots are consistent. The seriation profile shows
the distance between consecutive objects in the order (see
[`?profile_plot`](https://michael.hahsler.net/seriation/reference/profile_plot.md)).
Peaks mark the borders between clusters and the outliers. The width of
the bars is proportional to the weight of the sampled objects.

``` r

profile_plot(x, order = o)
#> Using a maximin random (MMRS) sample of 100 of 10000 objects. Use 'sample = NULL' to plot all objects.
```

![](sampling_files/figure-html/profile_plot-1.png)

For comparison, the default random sample (1000 objects) misses most of
the outliers and the small cluster, even with the much larger sample
size.

``` r

o_random <- order_plot(x, order = "GW")
#> Using a random sample of 1000 of 10000 objects. Use 'sample = NULL' to plot all objects.
```

![](sampling_files/figure-html/default_sample-1.png)

## Extending the order to all objects

The plots above only show the sampled objects.
[`extend_order()`](https://michael.hahsler.net/seriation/reference/extend_order.md)
extends the order of the sample to all objects, so we get a seriation of
the complete data set without seriating or even calculating all
distances. It works in two steps:

1.  Each object is assigned to its closest sampled object (its
    *representative*). Sampled objects represent themselves. For data,
    only the distances between all objects and the sampled objects are
    needed (here 10,000 x 100). They are calculated in chunks of
    `chunk_size` objects to limit the memory used. For a `dist` object,
    the distances are taken from the matrix.
2.  The objects of each group (a representative and the objects assigned
    to it) are placed in the order of the sample, so the groups follow
    the order of their representatives.

The method `"seriate"` (default) and `"distance"` order the objects
within the same group:

- `"distance"` sorts the objects by their distance to the
  representative. It is fast and needs no seriation, but it ignores in
  which direction an object lies. The objects of a group form a spike
  going away from the representative, so the transition to the next
  group can be a long jump.

- `"seriate"` seriates the objects of each group individually and
  orients the group so that the transition from the previous group is
  short. By default, the seriation method used for the sample is used
  (here `"GW"`). Another method can be specified with `seriation_method`
  (and `control`). If the method of the sample cannot be used for `dist`
  objects, a warning is given and `"TSP"` is used.

  If the seriation method is `"TSP"`, the first and last object of the
  path through each group are fixed using the `start` and `end` control
  arguments of the TSP method (see
  [`?seriate`](https://michael.hahsler.net/seriation/reference/seriate.md)).
  The centers between the representative and the previous/next
  representative are added to the group as fixed start and end cities.
  The path through a group thus starts near the end of the previous
  group and ends near the start of the next group. This usually gives
  the shortest paths. `"Spectral"` can also fix both end points, but
  [`extend_order()`](https://michael.hahsler.net/seriation/reference/extend_order.md)
  only uses the end points for `"TSP"`.

The function takes the result of a plot function with a sample (here `o`
from
[`order_plot()`](https://michael.hahsler.net/seriation/reference/order_plot.md))
which contains the sample and its order.

``` r

o_dist <- extend_order(x, o, method = "distance")
o_seriate <- extend_order(x, o, method = "seriate")
o_seriate_tsp <- extend_order(x, o, method = "seriate", seriation_method = "TSP")
#> Warning: executing %dopar% sequentially: no parallel backend registered
o_seriate_tsp
#> object of class 'ser_permutation', 'list'
#> contains permutation vectors for 1-mode data
#> 
#>   vector length                  seriation method
#> 1         10000 GW_single (extended: TSP/seriate)
```

The result is a `ser_permutation` like the result of
[`seriate()`](https://michael.hahsler.net/seriation/reference/seriate.md).
The seriation method (see
[`get_method()`](https://michael.hahsler.net/seriation/reference/ser_permutation_vector.md))
names the method of the sample, the seriation method for the groups and
the extension method. The attribute `representative` of the permutation
vector contains the representative of each object. The extended order
can be used in all plots and for
[`permute()`](https://michael.hahsler.net/seriation/reference/permute.md).
Here, we plot the extended orders using all objects (`sample = NULL`).

``` r

order_plot(x, order = o_dist, sample = NULL, mark_jumps = 5,
  main = "Extended order (distance)")
order_plot(x, order = o_seriate, sample = NULL, mark_jumps = 5,
  main = "Extended order (seriate)")
order_plot(x, order = o_seriate_tsp, sample = NULL, mark_jumps = 5,
  main = "Extended order (seriate with TSP)")
```

![](sampling_files/figure-html/extended_order_plot-1.png)![](sampling_files/figure-html/extended_order_plot-2.png)![](sampling_files/figure-html/extended_order_plot-3.png)

The seriation profile of an extended order shows the transitions between
all objects. Long jumps between groups are visible as peaks.

``` r

profile_plot(x, order = o_dist, sample = NULL, main = "distance")
profile_plot(x, order = o_seriate_tsp, sample = NULL, main = "seriate with TSP")
```

![](sampling_files/figure-html/extended_profile-1.png)![](sampling_files/figure-html/extended_profile-2.png)

We compare the orders by the length of the path through all objects (the
sum of the distances between consecutive objects; smaller is better). A
random order is shown for reference.

``` r

m <- as.matrix(x)
path_length <- function(o) {
  o <- get_order(o)
  sum(sqrt(rowSums((m[o[-1], ] - m[o[-length(o)], ])^2)))
}

round(c(
  random = path_length(seriate(x, "Random")),
  distance = path_length(o_dist),
  seriate = path_length(o_seriate),
  seriate_TSP = path_length(o_seriate_tsp)
))
#>      random    distance     seriate seriate_TSP 
#>       63044        3043        1063         840
```

All methods find the order of the clusters and the overall structure
using a fraction of the memory and time needed for seriation of all
objects. The order within a group is only based on the objects of the
group, so the extended orders are typically not as good as a seriation
of the complete data. Method `"seriate"` creates shorter paths than
`"distance"` because the order within the groups follows the data, and
using `"TSP"` is typically the shortest since it fixes the end points of
each group and thus connects the groups well. It needs to seriate each
group, which is expensive for large groups. Use a larger sample (smaller
groups) to improve the order within the groups.

An existing order of a manually drawn sample can also be extended. The
sample (here `s`) needs to be given with the order in the same order as
the objects in the order.

``` r

d_s <- dist(x[s, ])
o_manual <- seriate(d_s, method = "OLO_complete")
o_all <- extend_order(x, o_manual, sample = s, seriation_method = "TSP")
o_all
#> object of class 'ser_permutation', 'list'
#> contains permutation vectors for 1-mode data
#> 
#>   vector length                     seriation method
#> 1         10000 OLO_complete (extended: TSP/seriate)
```

## Practical advice

- Use
  [`sample_mmrs()`](https://michael.hahsler.net/seriation/reference/sample_methods.md)
  or another sampling method that spreads the sample (D\\^2\\ or leader
  sampling) if small clusters and outliers matter. Use random sampling
  or k-means sampling (for Euclidean data) to keep the density of the
  data.
- [`sample_mmrs()`](https://michael.hahsler.net/seriation/reference/sample_methods.md),
  [`sample_random()`](https://michael.hahsler.net/seriation/reference/sample_methods.md),
  and
  [`sample_leader()`](https://michael.hahsler.net/seriation/reference/sample_methods.md)
  with a fixed radius, are much faster and scale for larger data sets.
- Increase the sample size until the structure in the plots does not
  change anymore. Using different random seeds helps to check how stable
  the result is.
- Use
  [`extend_order()`](https://michael.hahsler.net/seriation/reference/extend_order.md)
  to get an order for all objects from the order of a sample. Use
  `method = "seriate"` with `seriation_method = "TSP"` for short paths
  and `method = "distance"` if speed is more important than quality.
- Sampling is only used by the plot functions if the order is created by
  seriation. A given order is used as it is and the plot uses all
  objects.
- All plots that use samples show a message with the sample size. Use
  `sample = NULL` to use all objects for smaller data sets.

## References

Arthur, David, and Sergei Vassilvitskii. 2007. “K-Means++: The
Advantages of Careful Seeding.” *Proceedings of the Eighteenth Annual
ACM-SIAM Symposium on Discrete Algorithms (SODA ’07)*, 1027–35.

Hahsler, Michael, Kurt Hornik, and Christian Buchta. 2008. “Getting
Things in Order: An Introduction to the R Package Seriation.” *Journal
of Statistical Software* 25 (3): 1–34.
<https://doi.org/10.18637/jss.v025.i03>.

Hartigan, J. A., and M. A. Wong. 1979. “Algorithm AS 136: A k-Means
Clustering Algorithm.” *Journal of the Royal Statistical Society. Series
C (Applied Statistics)* 28 (1): 100–108.
<https://doi.org/10.2307/2346830>.

Hartigan, John A. 1975. *Clustering Algorithms*. Wiley.

Hathaway, Richard J., James C. Bezdek, and Jacalyn M. Huband. 2006.
“Scalable Visual Assessment of Cluster Tendency for Large Data Sets.”
*Pattern Recognition* 39 (7): 1315–24.
<https://doi.org/10.1016/j.patcog.2006.02.011>.

Kumar, Dheeraj, Marimuthu Palaniswami, Sutharshan Rajasegarar,
Christopher Leckie, James C. Bezdek, and Timothy C. Havens. 2013.
“clusiVAT: A Mixed Visual/Numerical Clustering Algorithm for Big Data.”
*2013 IEEE International Conference on Big Data*, 112–17.
<https://doi.org/10.1109/BigData.2013.6691561>.
