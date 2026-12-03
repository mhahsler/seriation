# How to Evaluate Clusters Using Dissimilarity Plots

## Introduction

Dissimilarity plots ([Hahsler and Hornik, 2011](#references)) can be
used to visually assess the clustering tendency of data and inspect the
the quality of a clustering solution. The plot uses an image plot of the
reordered dissimilarity matrix. For inspecting clustering solutions, the
plot is organized by clusters to display the clustered data. This
display allows the user to visually assess clustering quality.
Dissimilarity plots are implemented in the R package `seriation`.

The following examples show how to use dissimilarity plots. The examples
are an updated version of the examples in the paper [Hahsler and Hornik
(2011)](#references) using `tidyverse`, `ggplot2`, and the latest
version of the `seriation` package.

## Examples

We load the used packages and set a seed for the random number generator
to make the examples reproducible.

``` r

library("seriation")
library("ggplot2")
library("dplyr")

set.seed(1234)
```

### A small dataset: Ruspini

The Ruspini dataset from package `cluster` is a popular dataset for
illustrating clustering techniques. It consists of 75 points in
two-dimensional space with four clearly distinguishable groups and thus
is easy to cluster.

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

#### Clustering Tendency

``` r

dissplot(ruspini)
```

    ## Registered S3 method overwritten by 'gclus':
    ##   method         from     
    ##   reorder.hclust seriation

``` r

VAT(ruspini, main = "VAT plot")
```

![](clustering_files/figure-html/unnamed-chunk-2-1.png)![](clustering_files/figure-html/unnamed-chunk-2-2.png)

We see that both VAT and
[`dissplot()`](https://michael.hahsler.net/seriation/reference/dissplot.md)
show very similar results with a clear structure of four clusters shown
as dark blocks around the diagonal.

#### Clustering Assessment

We cluster with k-means to find 4 groups and a produce dissimilarity
plot. For comparison, we also add a cluster plot
([`clusplot()`](https://rdrr.io/pkg/cluster/man/clusplot.partition.html)
from package `cluster`). For the dissimilarity plot, we first calculate
a distance matrix. We use the `ggplot2` version of the dissimilarity
plot (a non-ggplot version is available using function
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

Dissimilarity plots visualize the distances between points in a
[distance matrix](https://en.wikipedia.org/wiki/Distance_matrix). A
distance matrix for n objects is a n \times n matrix with pairwise
distances as values. The diagonal contains the distances between each
object and itself and therefore is always zero. In this visualization,
low distance values are shown using a darker color. The result of a
“good” clustering should be a matrix with low dissimilarity values
forming blocks around the main diagonal corresponding to the clusters.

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

### A larger data set: Lines

For larger data, we used here 10000 points organized into three line
clusters.

``` r

x_lines <- create_lines_data(10000)
plot(x_lines)
```

![](clustering_files/figure-html/unnamed-chunk-3-1.png)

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

    ## Using a random sample of 1000 of 10000 objects. Use 'sample = NULL' to plot all objects.

![](clustering_files/figure-html/lines1-1.png)

``` r

VAT(x_lines)
```

    ## Using a random sample of 1000 of 10000 objects. Use 'sample = NULL' to plot all objects.

![](clustering_files/figure-html/lines1-2.png)

#### Clustering Assessment

K-means clustering does not work on the data since it splits the long
clusters.

``` r

set.seed(1234)
cl <- kmeans(x_lines, centers = 3)$cluster

plot(x_lines, col = cl)
```

![](clustering_files/figure-html/unnamed-chunk-4-1.png)

``` r

dissplot(x_lines, cl)
```

    ## Using a random sample of 1000 of 10000 objects. Use 'sample = NULL' to plot all objects.

![](clustering_files/figure-html/unnamed-chunk-5-1.png) The dissplot
shows one smaller compact cluster, one cluster with two triangles in the
lower diagonal and one with three representing the clusters split
between two and three lines.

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

VAT(d_votes, main = "VAT plot")
```

![](clustering_files/figure-html/unnamed-chunk-7-1.png)![](clustering_files/figure-html/unnamed-chunk-7-2.png)

Both assessment tools show two blocks representing the two main parties.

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

![](clustering_files/figure-html/votes2-1.png)![](clustering_files/figure-html/votes2-2.png)

This clearly gives a good clustering result. The dissimilarity plot
shows that the two groups are slightly different in size (number of
representatives) and that the members of the smaller group vote slightly
more similar with each other (a slightly darker color). We also see that
the clusters are not completely clear inside with lighter streaks on one
side.

Maybe there are several sub-groups in each political party. We cluster
again with k = 12.

``` r

labels_votes12 <- pam(d_votes, k=12, cluster.only = TRUE)

dissplot(d_votes, labels_votes12) 
clusplot(d_votes, diss = TRUE, labels_votes12, labels = 4)
```

![](clustering_files/figure-html/votes12-1.png)![](clustering_files/figure-html/votes12-2.png)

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
