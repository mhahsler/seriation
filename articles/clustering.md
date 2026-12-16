# How to Assess Cluster Quality Using Dissimilarity Plots

## Introduction

Dissimilarity plots ([Hahsler and Hornik, 2011](#references)) can be
used to visually assess the clustering tendency of data and inspect the
the quality of a clustering solution. The plot uses an image plot of the
reordered dissimilarity matrix. For inspecting clustering solutions, the
plot is organized by clusters to display the clustered data. This
display allows the user to visually assess clustering quality.
Dissimilarity plots are implemented in the R package `seriation`.

## How to use and interpret dissimilarity plots

We load the used packages and set a seed for the random number generator
to make the examples reproducible.

``` r

library("seriation")
library("ggplot2")
library("dplyr")

set.seed(1234)
```

We will use the small Ruspini dataset from package `cluster`, which is a
popular dataset for illustrating clustering techniques. It consists of
75 points in two-dimensional space with four clearly distinguishable
groups and thus is easy to cluster.

The data points (rows) are called objects. We randomize the order of the
objects to avoid the order of the data affecting the methods.

``` r

library(cluster)
data(ruspini)
ruspini <- ruspini |> sample_frac()
head(ruspini)
```

    ##     x   y
    ## 28 38 143
    ## 22 32 149
    ## 9  18  61
    ## 5  13  49
    ## 38 53 144
    ## 16 28  60

``` r

plot(ruspini)
```

![](clustering_files/figure-html/ruspini-1.png)

The scatter plot shows that the data points fall into four well defined
groups.

#### Clustering Tendency Assessment

The following
[`dissplot()`](https://michael.hahsler.net/seriation/reference/dissplot.md)
shows just reordered disimilarities,
[`copheneticVAT()`](https://michael.hahsler.net/seriation/reference/copheneticVAT.md)
shows in the upper triangle the cophenetic distance between points (the
height in the dendrogram when two points are joined in hierarchical
clustering). This often reveals larger cluster structures.

``` r

dissplot(ruspini)
```

    ## Registered S3 method overwritten by 'gclus':
    ##   method         from     
    ##   reorder.hclust seriation

``` r

copheneticVAT(ruspini)
```

![](clustering_files/figure-html/unnamed-chunk-2-1.png)![](clustering_files/figure-html/unnamed-chunk-2-2.png)

If no cluster labels are provided, the whole distance matrix is
reordered using seriation. The default seriation method is
`"GW_single"`, a fast method based on single-link hierarchical
clustering with a fast leaf-reordering heuristic.

Patterns in the plot can be interpreted as follows (see also the
vignette [Visual Patterns in Dissimilarity
Plots](https://michael.hahsler.net/seriation/articles/visual_patterns.md)
for an example of each pattern): A reordered dissimilarity matrix makes
the structure of the data visible as patterns of dark and light regions.
Compact clusters are dark squares or blocks along the diagonal. Each
block is a group of objects that are similar to one another, and lighter
bands between blocks show that different groups are well separated.
Sharp block edges and a strong contrast between the blocks and their
surroundings point to well-separated, compact clusters. Blurry or
low-contrast blocks mean the clusters overlap or are loosely defined.
The number of blocks gives a rough estimate of the number of clusters,
and their sizes show the relative cluster sizes. Some patterns are less
clear-cut:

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

We see four blocks of slightly varying size and intensity representing
the four clusters. The clear block structure suggests a strong
clustering tendency. Darker off-diagonal blocks indicate that the
clusters are close together.

A similar visualization is provided by the method Visual Analysis for
Cluster Tendency Assessment implemented in
\[[`VAT()`](https://michael.hahsler.net/seriation/reference/VAT.md)\]
and
\[[`iVAT()`](https://michael.hahsler.net/seriation/reference/VAT.md)\].

``` r

VAT(ruspini)
iVAT(ruspini)
```

![](clustering_files/figure-html/unnamed-chunk-3-1.png)![](clustering_files/figure-html/unnamed-chunk-3-2.png)

The order used by iVAT and
[`dissplot()`](https://michael.hahsler.net/seriation/reference/dissplot.md)
can also be shown in 1D with
[`profile_plot()`](https://michael.hahsler.net/seriation/reference/profile_plot.md).
It plots for each object the distance to the closest object that comes
earlier in the order. Moving on to the next cluster requires a large
step, so cluster borders show up as tall spikes, while objects inside a
cluster have small values.
[`order_plot()`](https://michael.hahsler.net/seriation/reference/order_plot.md)
projects the data into 2D and connects the objects in the order of the
seriation, so you can see how the order moves through the clusters (see
[Visual Patterns in Dissimilarity
Plots](https://michael.hahsler.net/seriation/articles/visual_patterns.md)).

``` r

profile_plot(ruspini)
order_plot(ruspini)
```

![](clustering_files/figure-html/ruspini_profile-1.png)![](clustering_files/figure-html/ruspini_profile-2.png)

The profile has three tall spikes, which are the three jumps between the
four clusters. The smaller spikes are caused by objects inside the
clusters that are not close to the objects before them. The order plot
shows that the line visits all objects of one cluster before it moves to
the next.

#### Clustering Quality Assessment

If clusters are provided as a cluster vector as `labels`, then objects
belonging to the same cluster are displayed in consecutive order. The
placement of clusters and the within cluster order is obtained by a
seriation algorithm which tries to place large similarities/small
dissimilarities close to the diagonal. Compact clusters are visible as
dark squares (low dissimilarity) on the diagonal of the plot. The plot
can also be used to visualize cluster quality.

The default method for intra-cluster seriation is `"GW_single"`, a fast
method based on single-link hierarchical clustering with a fast
leaf-reordering heuristic. For intra-cluster reordering, the special
method `"silhouette_width"` is available to order objects in clusters by
their silhouette width.

Clusters are by default reordered using `"QAP_LS"`, a heuristic that
optimizes the linear seriation problem criterion and moves similar
clusters closer together.

We cluster the Ruspini data set with k-means to find 4 groups and
produce dissimilarity plot. For comparison, we also add a cluster plot
([`clusplot()`](https://rdrr.io/pkg/cluster/man/clusplot.partition.html)
from package `cluster`) which projects the points into 2D and then shows
clusters as bubbles.

For the dissimilarity plot, we first calculate a distance matrix. We use
the `ggplot2` version of the dissimilarity plot (a non-ggplot version is
available using function
[`dissplot()`](https://michael.hahsler.net/seriation/reference/dissplot.md)
with the same parameters).

``` r

cl_ruspini <- kmeans(ruspini, centers = 4, nstart = 5)

dissplot(ruspini, cl_ruspini$cluster)

clusplot(ruspini, cl_ruspini$cluster, labels = 4)
```

![](clustering_files/figure-html/ruspini4-1.png)![](clustering_files/figure-html/ruspini4-2.png)

The cluster plot (to the right) shows that the clusters were easy to
find.

The dissimilarity plot shows a good clustering structure with the
clusters forming four dark squares. The lower triangle shows the
pairwise distances and the upper triangle shows cluster averages. The
clusters are ordered by similarity indicating that cluster 1 and 3 are
similar and clusters 1 and 2 are the most dissimilar.

Deciding on the number of clusters is a difficult problem. Next, we look
at what happens when we misspecify the number of clusters. First, we use
too few clusters with k = 3.

``` r

cl_ruspini3 <- kmeans(ruspini, centers = 3, nstart = 5)

dissplot(ruspini, cl_ruspini3$cluster)

clusplot(ruspini, cl_ruspini3$cluster, labels = 4)
```

![](clustering_files/figure-html/ruspini3-1.png)![](clustering_files/figure-html/ruspini3-2.png)

In the cluster plot to the right, we see that the cluster plot merges
two clusters together.

The dissimilarity plot shows that cluster 2 actually consists of two
clusters. This can be seen by the two triangles separated by a lighter
square inside the cluster.

Next, we use too many clusters with k=7.

``` r

cl_ruspini7 <- kmeans(ruspini, centers = 7)

dissplot(ruspini, cl_ruspini7$cluster, 
         method = list(inter_cluster = "spectral", intra_cluster = "GW_single"))

clusplot(ruspini, cl_ruspini7$cluster)
```

![](clustering_files/figure-html/ruspini7-1.png)![](clustering_files/figure-html/ruspini7-2.png)

The cluster plot to the right shows that 7 may be a reasonable number to
identify smaller groups. However, the dissimilarity plot also rearranges
the clusters and still clearly shows that there are actually four
well-defined clusters in the data. Dissimilarity plots make detecting a
misspecification of k a lot easier.

## More examples

### A larger data set: Lines

For larger data, we used here 10000 points organized into three line
clusters.

``` r

x_lines <- create_lines_data(10000)
plot(x_lines)
```

![](clustering_files/figure-html/unnamed-chunk-4-1.png)

#### Clustering Tendency

[`dissplot()`](https://michael.hahsler.net/seriation/reference/dissplot.md)
and [`VAT()`](https://michael.hahsler.net/seriation/reference/VAT.md)
sample the data internally down by default to a size of 1000
observations. This speeds up the ordering. The visualization is not
impacted because the display resolution is not large enough to show so
many pixels.

``` r

dissplot(x_lines)
```

![](clustering_files/figure-html/lines1-1.png)

``` r

copheneticVAT(x_lines)
```

![](clustering_files/figure-html/lines1-2.png)

``` r

sVAT(x_lines)
```

![](clustering_files/figure-html/lines1-3.png)

``` r

siVAT(x_lines)
```

![](clustering_files/figure-html/lines1-4.png)

``` r

order_plot(x_lines)
```

![](clustering_files/figure-html/lines1-5.png)

``` r

profile_plot(x_lines, dist_measure = dist_cophenetic)
```

![](clustering_files/figure-html/lines1-6.png)

Structure is visible in the dissimilarity plot. It suggests three
“banded” structures representing the three elongated clusters. The order
indicates that there is a smaller cluster between two larger clusters.
The off-diagonal bands show that the clusters run parallel to each
other. The VAT visualization shows the same, but the ordering is not
clear.

#### Clustering Assessment

K-means clustering does not work on the data since it splits the long
clusters.

``` r

set.seed(1234)
cl <- kmeans(x_lines, centers = 3)$cluster

plot(x_lines, col = cl)
```

![](clustering_files/figure-html/unnamed-chunk-5-1.png)

``` r

dissplot(x_lines, cl)
```

    ## Using a random sample of 1000 of 10000 objects. Use 'sample = NULL' to plot all objects.

    ## Sample weights are not used to speed up plotting. Use 'use_sample_weights = TRUE' to use proportional cell sizes.

![](clustering_files/figure-html/unnamed-chunk-6-1.png) The dissplot
shows one smaller compact cluster, one cluster with two triangles in the
intra-cluster structure below the lower diagonal and one with three
representing the clusters split between two and three lines.

### High dimensional data: Votes

The [Congressional Voting
Records](https://archive.ics.uci.edu/dataset/105/congressional+voting+records)
data set is available via the UCI Repository of Machine Learning
Databases. This data set includes votes (voted for, voted against, not
voted) for each of the 435 congressmen of the U.S. House of
Representatives on the 16 key votes during the second session of 1984.

To preserve the information that some congressmen, possibly on purpose,
did not vote on some topics, we encoded the 16 votes using 32 binary
variables, two for each key vote. A 1 for the first variable codes for a
vote in favor, a 1 for the second variable codes for a vote against, and
a 0 for both indicates that the congressman did not vote on the topic.
Then we used the [Jaccard
index](https://en.wikipedia.org/wiki/Jaccard_index) (called “binary” in
[`dist()`](https://rdrr.io/r/stats/dist.html)) to calculate a
dissimilarity matrix between congressmen.

``` r

library(cluster)

data(Votes, package = "cba")
x <- cba::as.dummy(Votes[-17])
d_votes <- dist(x, method = "binary")
```

#### Clustering Tendency

``` r

dissplot(d_votes)
copheneticVAT(d_votes)

VAT(d_votes)
iVAT(d_votes)

order_plot(d_votes)
profile_plot(d_votes)
```

![](clustering_files/figure-html/unnamed-chunk-8-1.png)![](clustering_files/figure-html/unnamed-chunk-8-2.png)![](clustering_files/figure-html/unnamed-chunk-8-3.png)![](clustering_files/figure-html/unnamed-chunk-8-4.png)![](clustering_files/figure-html/unnamed-chunk-8-5.png)![](clustering_files/figure-html/unnamed-chunk-8-6.png)

Both assessment tools show two blocks representing the two main parties.
The many small blocks indicate that each party consist of many very
small sub-clusters of congressmen that vote consistently with each
other.

#### Clustering Assessment

Since our distances are not Euclidean now, we use PAM for clustering.
[PAM](https://en.wikipedia.org/wiki/K-medoids) is similar to k-means,
but accepts as input a distance matrix. We cluster with k=2, since we
suspect two main political groups in the data.

``` r

labels_votes2 <- pam(d_votes, k=2, cluster.only = TRUE)

dissplot(d_votes, labels_votes2)
clusplot(d_votes, diss = TRUE, labels_votes2, labels = 4)
```

![](clustering_files/figure-html/votes2_run-1.png)![](figures/clusplot_votes2.png)

This clearly gives a good clustering result. The dissimilarity plot
shows that the two groups are slightly different in size (number of
representatives) and that the members of the smaller group vote slightly
more similar with each other (a slightly darker color). We also see that
the clusters are not completely clear inside with lighter streaks on one
side. This is harder to see in the
[`clusplot()`](https://rdrr.io/pkg/cluster/man/clusplot.partition.html)
visualization.

Maybe there are several sub-groups in each political party. We cluster
again with k = 12.

``` r

labels_votes12 <- pam(d_votes, k=12, cluster.only = TRUE)

dissplot(d_votes, labels_votes12) 
clusplot(d_votes, diss = TRUE, labels_votes12, labels = 4)
```

![](clustering_files/figure-html/votes12_run-1.png)![](figures/clusplot_votes12.png)

The cluster plot gets too complicated, but the dissimilarity plot shows
that one group has a very compact core (a dark square) with a few more
clusters more loosely connected. The other group is slightly larger, but
consists of many more diverse clusters. There are two clusters (9 and 3)
with similarity to both groups. Analyzing the party affiliation shows
that the more compact group consists of representatives of the
republican party, while the more diverse group contains democrats.

## Conclusion

Dissimilarity plots scale well with the dimensionality of the data and
by reordering clusters and objects within clusters can provide a very
concise structural representation of the clustering. Dissimilarity plots
are also helpful in spotting the mis-specification of the number of
clusters used for partitioning.

Dissimilarity plots are implemented in the package seriation and are
easy to use. Details on the method can be found in Hahsler and Hornik
(2011).

## References

- Hahsler, M. and Hornik, K. (2011): Dissimilarity plots: A visual
  exploration tool for partitional clustering. *Journal of Computational
  and Graphical Statistics,* **10**(2):335–354.
  [doi:10.1198/jcgs.2010.09139](http://dx.doi.org/10.1198/jcgs.2010.09139)
  (read the
  [preprint](https://michael.hahsler.net/research/paper/dissplot_JCGS2011_preprint.pdf))
- Hahsler M, Buchta C, Hornik K (2026): *seriation: Infrastructure for
  Ordering Objects Using Seriation*. R package version 1.6.1.
  <https://doi.org/10.32614/CRAN.package.seriation>
