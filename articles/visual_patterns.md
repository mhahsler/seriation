# Visual Inspection of Seriation Patterns

## Introduction

A dissimilarity plot ([Hahsler and Hornik
2011](#ref-seriation:Hahsler+Kornik:2011))
([`dissplot()`](https://michael.hahsler.net/seriation/reference/dissplot.md))
shows the reordered dissimilarity matrix of a data set as an image.
Small dissimilarities are dark and large dissimilarities are light.
Seriation places similar objects next to each other, so the structure of
the data appears as patterns of dark and light regions. This vignette
compares different typical patterns seen when reordering dissimilarity
matrices and relates them to the original data. This is useful to
**interpret seriation results** and also to **assess the clustering
tendency** of a dataset. To see the patterns better, we also show
[`order_plot()`](https://michael.hahsler.net/seriation/reference/order_plot.md)
and
[`profile_plot()`](https://michael.hahsler.net/seriation/reference/profile_plot.md).
The plots are created with the R package **seriation** ([Hahsler et al.
2008](#ref-seriation:Hahsler+Hornik:2008)).

## Data creation

``` r

library("seriation")

set.seed(1234)
```

Helper functions create the data. `gauss()` creates a 2D Gaussian
cluster, `ring()` creates a ring-shaped cluster, `noise()` creates
uniform random points in a rectangle, and `shuffle()` randomizes the
order of the objects, so the order of the rows cannot influence the
result.

``` r

# n points from a 2D Gaussian
gauss <- function(n, center, sd) {
  cbind(x = rnorm(n, center[1], sd), y = rnorm(n, center[2], sd))
}

# n points on a ring with Gaussian noise
ring <- function(n, center, radius, sd) {
  t <- runif(n, 0, 2 * pi)
  cbind(x = center[1] + radius * cos(t) + rnorm(n, sd = sd),
        y = center[2] + radius * sin(t) + rnorm(n, sd = sd))
}

# n uniform random points in the rectangle [min, max]
noise <- function(n, min, max) {
  cbind(x = runif(n, min[1], max[1]), y = runif(n, min[2], max[2]))
}

# randomize the order of the objects
shuffle <- function(x) x[sample(nrow(x)), ]
```

## Pattern summary

We will look at examples of the following prototypical patterns.

| Pattern | What it looks like | What it means |
|----|----|----|
| Diagonal block | Dark square on the diagonal | Compact cluster |
| Diagonal band | Dark band around the diagonal that fades toward its ends | Elongated cluster that forms a chain |
| Nested structure | Small dark blocks inside larger blocks | Hierarchy of clusters |
| Off-diagonal block | Dark block away from the diagonal | Related groups, or a cluster split in the ordering |
| Isolated outliers | Light rows and columns across the matrix | Objects far from everything else |
| Checkerboard pattern | Small light and dark patches without blocks or bands | No cluster structure, or an unsuitable dissimilarity or ordering method |

The appearance of the plot depends on the ordering algorithm, so it is
good practice to confirm an interesting pattern with a second seriation
method.

## Diagonal block: a compact cluster

A compact cluster contains objects that are all close to each other.
After reordering, its objects are placed next to each other, and their
small pairwise dissimilarities form a dark square on the diagonal. We
create two compact Gaussian clusters that are well separated.

``` r

x <- shuffle(rbind(gauss(75, c(0, 0), .5), gauss(75, c(5, 5), .5)))

plot(x, pch = 19, col = rgb(0, 0, 0, .5), asp = 1)
dissplot(x)
```

    ## Registered S3 method overwritten by 'gclus':
    ##   method         from     
    ##   reorder.hclust seriation

``` r

order_plot(x, mark_jumps = 5)
profile_plot(x, mark_jumps = 5)
```

![](visual_patterns_files/figure-html/block-1.png)![](visual_patterns_files/figure-html/block-2.png)![](visual_patterns_files/figure-html/block-3.png)![](visual_patterns_files/figure-html/block-4.png)

The dissplot shows two dark squares along the diagonal, one for each
cluster. The squares are uniform and have sharp edges, which means all
objects in a cluster are similar to each other. The region outside the
squares is light because the two clusters are far apart. The size of
each square is proportional to the number of objects in the cluster.

Below are the order plot which shows the order as a line connecting the
points. We see that the order visits the clusters one after the other
with a large jump between the clusters.

The profile plot shows for each object the distance to the nearest
object that comes earlier in the order. Objects inside a compact cluster
have small values. When the order jumps to a new cluster or to an
outlier, the value is large and shows as a spike. The spike followed by
the first valley shows the jump the start the second cluster, which
corresponds to the corner of a diagonal block.

## Diagonal band: an elongated cluster that forms a chain

In an elongated cluster, objects at the two ends are far apart, but each
object is close to its neighbors along the chain. After reordering, the
objects are arranged along the chain. Dissimilarity is small near the
diagonal and increases gradually with the distance from the diagonal.
This forms a dark band instead of a block. We create a compact Gaussian
cluster and an elongated cluster that follows a curve.

``` r

t <- runif(150, 0, pi)
chain <- cbind(x = 4 * cos(t) + 6, y = 4 * sin(t)) + rnorm(300, sd = .2)
x <- shuffle(rbind(chain, gauss(75, c(6, 7), .4)))

plot(x, pch = 19, col = rgb(0, 0, 0, .5), asp = 1)
dissplot(x)
order_plot(x, mark_jumps = 5)
profile_plot(x, mark_jumps = 5)
```

![](visual_patterns_files/figure-html/band-1.png)![](visual_patterns_files/figure-html/band-2.png)![](visual_patterns_files/figure-html/band-3.png)![](visual_patterns_files/figure-html/band-4.png)

The compact cluster is again a dark block. The elongated cluster is a
band around the diagonal that fades to light toward the corners of its
region, because its two ends are far from each other. The band is the
typical signature of a chain-like structure, which is hard to describe
with a single center. It is also the pattern that distance based methods
like k-means do not handle well.

## Nested structure: a hierarchy of clusters

If clusters consist of smaller sub-clusters, we see dark blocks inside
larger blocks. Here we create two clusters, and each consists of two
smaller sub-clusters that are close together.

``` r

x <- shuffle(rbind(
  gauss(50, c(0, 0), .25), gauss(50, c(2.5, 0), .25),
  gauss(50, c(10, 10), .25), gauss(50, c(10, 12.5), .25)
))

plot(x, pch = 19, col = rgb(0, 0, 0, .5), asp = 1)
dissplot(x)
order_plot(x, mark_jumps = 1)
profile_plot(x, mark_jumps = 1)
```

![](visual_patterns_files/figure-html/nested-1.png)![](visual_patterns_files/figure-html/nested-2.png)![](visual_patterns_files/figure-html/nested-3.png)![](visual_patterns_files/figure-html/nested-4.png)

The plot has two large dark blocks on the diagonal. Each of them
contains two smaller and slightly darker blocks. The darker color shows
that dissimilarities within a sub-cluster are smaller than
dissimilarities between the sub-clusters of the same cluster. The plot
can be read at two levels of detail: two clusters or four clusters.
Which one is more useful depends on the application.

## Off-diagonal blocks: related groups

A dark block away from the diagonal means that objects from two
different parts of the ordering are similar to each other. Seriation
places every object only once along the diagonal. If the data form a
closed loop, the two ends of the ordering are close in the data but far
apart in the matrix. The loop is cut open somewhere, and the similarity
between its two ends shows up in the corners of the matrix, away from
the diagonal. We create a ring-shaped cluster.

``` r

x <- shuffle(ring(300, c(0, 0), 3, .15))

plot(x, pch = 19, col = rgb(0, 0, 0, .5), asp = 1)
dissplot(x)
order_plot(x)
profile_plot(x)
```

![](visual_patterns_files/figure-html/offdiag-1.png)![](visual_patterns_files/figure-html/offdiag-2.png)![](visual_patterns_files/figure-html/offdiag-3.png)![](visual_patterns_files/figure-html/offdiag-4.png)

The ring appears as a band around the diagonal, as in the previous
example. In the lower-left and upper-right corners, the dissimilarity
gets darker again instead of continuing to grow lighter. These corners
compare the two ends of the ordering, which are the two sides of the
point where the ring was cut. Dark off-diagonal blocks of this type show
that two groups are related. They also appear when a cluster is split
into two parts that are placed apart, because the two parts are similar
to each other. In that case, the dark block suggests combining the two
parts into one cluster.

## Isolated outliers: light rows and columns

An outlier is far away from all other objects. Its dissimilarity to
every object is large, so its row and its column are light across the
whole matrix. We add five outliers to two compact clusters.

``` r

outliers <- rbind(c(-8, 10), c(14, -6), c(15, 14), c(-6, -8), c(5, -12))
x <- shuffle(rbind(gauss(75, c(0, 0), .5), gauss(75, c(5, 5), .5), outliers))

plot(x, pch = 19, col = rgb(0, 0, 0, .5), asp = 1)
dissplot(x)
dissplot(x, options = list(threshold = 10))
dissplot(x, options = list(zlim = c(0,10)))
order_plot(x, mark_jumps = 5)
profile_plot(x, mark_jumps = 5)
```

![](visual_patterns_files/figure-html/outliers-1.png)![](visual_patterns_files/figure-html/outliers-2.png)![](visual_patterns_files/figure-html/outliers-3.png)![](visual_patterns_files/figure-html/outliers-4.png)![](visual_patterns_files/figure-html/outliers-5.png)![](visual_patterns_files/figure-html/outliers-6.png)

The first dissimilarity plot uses the default color scale. The two
clusters are visible as dark blocks, but the outliers are hard to see.
They appear only as very thin, slightly lighter lines at the border of
the matrix, because the color scale has to cover the large distances to
the outliers (up to 30), and this leaves little contrast for the much
smaller distances between the clusters. The outliers do not have a dark
region around the diagonal because they do not belong to any cluster.

Two options make the outliers easier to see:

- `threshold = 10` only displays distances below 10. Larger distances
  are left white, so the rows and columns of the outliers turn into
  white lines. The remaining distances still use the whole color range
  up to 30, so the contrast between the clusters does not improve.
- `zlim = c(0, 10)` stretches the color scale to the range 0 to 10 and
  displays all larger distances with the lightest color. The distances
  between the clusters (about 7) are now clearly lighter than the
  distances within the clusters, and the outliers stand out as the
  lightest rows and columns.

A thin light line is often the first hint that data cleaning or an
outlier-robust method is needed.

## Checkerboard pattern: no structure

If the objects are spread out evenly, there are no groups. We create
uniform random data.

``` r

set.seed(1000)
x <- noise(300, c(0, 0), c(10, 10))

plot(x, pch = 19, col = rgb(0, 0, 0, .5), asp = 1)
dissplot(x)
order_plot(x)
profile_plot(x)
```

![](visual_patterns_files/figure-html/uniform-1.png)![](visual_patterns_files/figure-html/uniform-2.png)![](visual_patterns_files/figure-html/uniform-3.png)![](visual_patterns_files/figure-html/uniform-4.png)

The plot has no clear blocks or bands. It shows an irregular
checkerboard of small light and dark patches, and it is darkest along
the diagonal, where seriation puts the nearest neighbors. The patches
are random fluctuations and do not represent clusters. This pattern
means that the data most likely have no cluster structure. The same gray
look can also appear for data that do have clusters. This happens if the
chosen dissimilarity measure does not capture the groups (for example,
the clusters differ in only a few of many variables) or if the seriation
method fails to find a good order. It is useful to try another
dissimilarity measure or seriation method (see the arguments
`dist_measure` and `method` in
[`dissplot()`](https://michael.hahsler.net/seriation/reference/dissplot.md))
before concluding that there is no structure.

## References

Hahsler, Michael, and Kurt Hornik. 2011. “Dissimilarity Plots: A Visual
Exploration Tool for Partitional Clustering.” *Journal of Computational
and Graphical Statistics* 20 (2): 335–54.
<https://doi.org/10.1198/jcgs.2010.09139>.

Hahsler, Michael, Kurt Hornik, and Christian Buchta. 2008. “Getting
Things in Order: An Introduction to the R Package Seriation.” *Journal
of Statistical Software* 25 (3): 1–34.
<https://doi.org/10.18637/jss.v025.i03>.
