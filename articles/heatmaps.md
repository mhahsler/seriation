# Heatmaps with Package Seriation

## Introduction

A [Heatmap](https://en.wikipedia.org/wiki/Heat_map) uses colored tiles
to represent the values in a data matrix. Patterns can be easily seen if
the rows and columns are appropriately reordered. There are many ways to
reorder a matrix, and the order has a significant impact on the
visualization’s usefulness. The package **seriation** ([Hahsler et al.
2008](#ref-seriation:Hahsler+Hornik:2008)) implements a large number of
reordering methods (see: the list with all implemented seriation methods
for [dissimilarity
data](https://michael.hahsler.net/seriation/articles/seriation_methods_dist.html)
and [data
matrices](https://michael.hahsler.net/seriation/articles/seriation_methods_array.html)).
Reordering methods for matrix visualization are surveyed by Behrisch et
al. ([2016](#ref-seriation:Behrisch:2016)). `seriation` also provides a
set of functions to display reordered heatmaps:

- [`pimage()`](https://michael.hahsler.net/seriation/reference/pimage.md)
- [`hmap()`](https://michael.hahsler.net/seriation/reference/hmap.md),
  [`hmap_dendrogram()`](https://michael.hahsler.net/seriation/reference/hmap.md)
  and
  [`hmap_dist()`](https://michael.hahsler.net/seriation/reference/hmap.md)
- [`gghmap()`](https://michael.hahsler.net/seriation/reference/hmap.md)

### Prepare the data

As an example, we use the `Wood` dataset with the normalized gene
expression data (a sample of 136 genes) for wood formation in poplar
trees in 6 locations. In case the data already has some order, we
randomly reorder rows and columns for this example.

``` r

library("seriation")
data("Wood")
Wood <- Wood[sample(nrow(Wood)), sample(ncol(Wood))]
dim(Wood)
```

    ## [1] 136   6

``` r

DT::datatable(round(Wood, 2))
```

Here is a simple heatmap without reordering. No structure is visible.

``` r

pimage(Wood)
```

![](heatmaps_files/figure-html/unnamed-chunk-2-1.png)

### Reordering in seriation

Many seriation methods are available. The [manual page for
seriate()](https://mhahsler.r-universe.dev/seriation/doc/manual.html#seriate)
describes the methods available in package `seriation`. For
visualization purposes it is important to distinguish between ordering
based on hierarchical clustering which generate dendrograms and other
methods that do not. Also, since heatmaps are created for data matrices,
we need to simultaneously orde rows and columns.

We will first cover dendrogram-based methods and then look at methods
that do not create dendrograms.

#### Heatmaps with dendrogram-based seriation

The function
[`hmap_dendrogram()`](https://michael.hahsler.net/seriation/reference/hmap.md)
automatically calculates distances and dendrograms for rows and columns
and then plots the heatmap. The order method can be supplied.

``` r

hmap_dendrogram(Wood, main = "Wood")
hmap_dendrogram(Wood, order = "HC_mean", main = "Wood")
hmap_dendrogram(Wood, order = "HC_complete", main = "Wood")
hmap_dendrogram(Wood, order = "GW_complete", main = "Wood")
```

    ## Registered S3 method overwritten by 'gclus':
    ##   method         from     
    ##   reorder.hclust seriation

![](heatmaps_files/figure-html/unnamed-chunk-3-1.png)![](heatmaps_files/figure-html/unnamed-chunk-3-2.png)![](heatmaps_files/figure-html/unnamed-chunk-3-3.png)![](heatmaps_files/figure-html/unnamed-chunk-3-4.png)

Here are the manual steps. To reorder data matrices,
[`seriate()`](https://michael.hahsler.net/seriation/reference/seriate.md)
accepts a seriation method for dissimilarities (used for rows and
columns) or a vector with two methods (for rows and for columns).

``` r

o <- seriate(Wood, method = c("OLO", "GW"))
o
```

    ## object of class 'ser_permutation', 'list'
    ## contains permutation vectors for 2-mode data
    ## 
    ##   vector length seriation method
    ## 1           136              OLO
    ## 2             6               GW

This uses the method `"Heatmap"`, which calculates distances between
rows and between columns and then applies the seriation methods. Use
`"Heatmap"` directly for more control, e.g., the special method
`"HC_Mean"` that performs hierarchical clustering and reorders the
dendrogram leaves by the row/column means (as
[`stats::heatmap()`](https://rdrr.io/r/stats/heatmap.html) does).

``` r

o <- seriate(Wood, method = "Heatmap", control = list(seriation_method = "HC_Mean"))
o
```

    ## object of class 'ser_permutation', 'list'
    ## contains permutation vectors for 2-mode data
    ## 
    ##   vector length seriation method
    ## 1           136          HC_Mean
    ## 2             6          HC_Mean

Here we use the row/column mean to reorder the dendrogram. The resulting
order (2 means second dimension, i.e., columns) can be shown, and the
reordered dendrogram and a reordered image can be plotted.

``` r

get_order(o, 2)
```

    ## B A P E C D 
    ## 2 3 5 4 1 6

``` r

plot(o[[2]])

hmap_dendrogram(Wood, order = o, main = "Wood")
```

![](heatmaps_files/figure-html/unnamed-chunk-7-1.png)![](heatmaps_files/figure-html/unnamed-chunk-7-2.png)

Package `DendSer` offers more dendrogram seriation methods. These
methods can be registered using \`register_DendSer()\`\`

``` r

register_DendSer()
```

    ## Registering new seriation method 'DendSer' for 'dist' requested by register_DendSer()

    ## Registering new seriation method 'DendSer_BAR' for 'dist' requested by register_DendSer()

    ## Registering new seriation method 'DendSer_PL' for 'dist' requested by register_DendSer()

    ## Registering new seriation method 'DendSer_LPL' for 'dist' requested by register_DendSer()

    ## Registering new seriation method 'DendSer_ARc' for 'dist' requested by register_DendSer()

    ## Registering new seriation criterion 'ARc' for 'dist' using register_DendSer()

``` r

hmap_dendrogram(Wood, order = "DendSer_BAR", main = "Wood (Banded anti-Robinson)")
```

![](heatmaps_files/figure-html/unnamed-chunk-8-1.png)

### Heatmaps with distance matrices

Instead of dendrograms, also reordered distance matrices can be
displayed in the margins. This follows the matrix visualization approach
of Legát ([2005](#ref-seriation:Legat:2005)), which shows the data
matrix together with the proximity matrices of the rows and the columns,
all permuted by the same seriation orders.

``` r

hmap_dist(Wood, order = "HC_complete", main = "Wood")
```

![](heatmaps_files/figure-html/unnamed-chunk-9-1.png)

Also non-dendrogram-based reordering methods can be used. These methods
reorder rows and columns. Instead of the dendrograms, reordered distance
matrices are shown.

``` r

hmap_dist(Wood, order = "MDS", main = "Wood")
hmap_dist(Wood, order = "MDS_angle", main = "Wood")
hmap_dist(Wood, order = "R2E", main = "Wood")
hmap_dist(Wood, order = "TSP", main = "Wood")
```

![](heatmaps_files/figure-html/unnamed-chunk-10-1.png)![](heatmaps_files/figure-html/unnamed-chunk-10-2.png)![](heatmaps_files/figure-html/unnamed-chunk-10-3.png)![](heatmaps_files/figure-html/unnamed-chunk-10-4.png)

#### Colors with pimage and hmap

Colors can be specified consistently for heatmaps.

``` r

pimage(Wood, col = grays())
hmap_dendrogram(Wood, col = greenred())

hmap_dist(Wood, col = colorRampPalette(c("brown", "orange", "red"))( 100 ) )

hmap_dist(Wood, col = viridis::viridis(100), 
          margin_parameter = list(col = viridis::viridis(100)))
```

![](heatmaps_files/figure-html/unnamed-chunk-11-1.png)![](heatmaps_files/figure-html/unnamed-chunk-11-2.png)![](heatmaps_files/figure-html/unnamed-chunk-11-3.png)![](heatmaps_files/figure-html/unnamed-chunk-11-4.png)

There are many other packages to create color palettes in R like
`RColorBrewer` or `colorspaces`.

### ggplot2

[`gghmap()`](https://michael.hahsler.net/seriation/reference/hmap.md)
currently does not support dendrograms or distances.

``` r

if (!require("ggplot2")) install.packages("ggplot2")
```

    ## Loading required package: ggplot2

``` r

library(ggplot2)
gghmap(Wood, order = "OLO")
```

![](heatmaps_files/figure-html/unnamed-chunk-12-1.png)

## Using seriation with other packages

The package `seriation` can be used to compute reordering for other
heatmap packages.

### heatmap in package stats

This is R’s standard heatmap function.
[`seriate()`](https://michael.hahsler.net/seriation/reference/seriate.md)
can be used to supply the reordered dendrogram.

``` r

o <- seriate(Wood, method = "OLO")
heatmap(Wood, Rowv = as.dendrogram(o[[1]]), Colv = as.dendrogram(o[[2]]))
```

![](heatmaps_files/figure-html/unnamed-chunk-13-1.png)

We can also supply the rank order for any seriation method as weights
and the dendrogram will be reordered as close as possible to the
seriation order.

``` r

o <- seriate(Wood, method = "Spectral")
heatmap(Wood, Rowv =  get_rank(o, 1), Colv =  get_rank(o, 2))
```

![](heatmaps_files/figure-html/unnamed-chunk-14-1.png)

### Package heatmaply

The package creates interactive heatmaps. It already uses the package
`seriation` for parameter `seriate` and supports the `OLO` and `GW`
methods.

``` r

if (!suppressMessages(require("heatmaply"))) install.packages("heatmaply")

library("heatmaply")
heatmaply(Wood, seriate = "OLO", main = "OLO")
```

    ## Warning: Using `size` aesthetic for lines was deprecated in ggplot2 3.4.0.
    ## ℹ Please use `linewidth` instead.
    ## ℹ The deprecated feature was likely used in the dendextend package.
    ##   Please report the issue at <https://github.com/talgalili/dendextend/issues>.
    ## This warning is displayed once per session.
    ## Call `lifecycle::last_lifecycle_warnings()` to see where this warning was
    ## generated.

    ## Warning in .local(x, ...): No method asJSON S3 class: formula
    ## Warning in .local(x, ...): No method asJSON S3 class: formula
    ## Warning in .local(x, ...): No method asJSON S3 class: formula
    ## Warning in .local(x, ...): No method asJSON S3 class: formula
    ## Warning in .local(x, ...): No method asJSON S3 class: formula
    ## Warning in .local(x, ...): No method asJSON S3 class: formula
    ## Warning in .local(x, ...): No method asJSON S3 class: formula
    ## Warning in .local(x, ...): No method asJSON S3 class: formula
    ## Warning in .local(x, ...): No method asJSON S3 class: formula
    ## Warning in .local(x, ...): No method asJSON S3 class: formula
    ## Warning in .local(x, ...): No method asJSON S3 class: formula
    ## Warning in .local(x, ...): No method asJSON S3 class: formula
    ## Warning in .local(x, ...): No method asJSON S3 class: formula
    ## Warning in .local(x, ...): No method asJSON S3 class: formula
    ## Warning in .local(x, ...): No method asJSON S3 class: formula
    ## Warning in .local(x, ...): No method asJSON S3 class: formula
    ## Warning in .local(x, ...): No method asJSON S3 class: formula
    ## Warning in .local(x, ...): No method asJSON S3 class: formula
    ## Warning in .local(x, ...): No method asJSON S3 class: formula
    ## Warning in .local(x, ...): No method asJSON S3 class: formula
    ## Warning in .local(x, ...): No method asJSON S3 class: formula
    ## Warning in .local(x, ...): No method asJSON S3 class: formula
    ## Warning in .local(x, ...): No method asJSON S3 class: formula
    ## Warning in .local(x, ...): No method asJSON S3 class: formula
    ## Warning in .local(x, ...): No method asJSON S3 class: formula
    ## Warning in .local(x, ...): No method asJSON S3 class: formula
    ## Warning in .local(x, ...): No method asJSON S3 class: formula
    ## Warning in .local(x, ...): No method asJSON S3 class: formula

Any dendrogram-based seriation method from `seriation` can be supplied.

``` r

o <- seriate(Wood, method = "Heatmap", seriation_method = "OLO_ward")
heatmaply(Wood, Rowv = o[[1]], Colv = o[[2]], main = "OLO (Ward)")
```

    ## Warning in .local(x, ...): No method asJSON S3 class: formula
    ## Warning in .local(x, ...): No method asJSON S3 class: formula
    ## Warning in .local(x, ...): No method asJSON S3 class: formula
    ## Warning in .local(x, ...): No method asJSON S3 class: formula
    ## Warning in .local(x, ...): No method asJSON S3 class: formula
    ## Warning in .local(x, ...): No method asJSON S3 class: formula
    ## Warning in .local(x, ...): No method asJSON S3 class: formula
    ## Warning in .local(x, ...): No method asJSON S3 class: formula
    ## Warning in .local(x, ...): No method asJSON S3 class: formula
    ## Warning in .local(x, ...): No method asJSON S3 class: formula
    ## Warning in .local(x, ...): No method asJSON S3 class: formula
    ## Warning in .local(x, ...): No method asJSON S3 class: formula
    ## Warning in .local(x, ...): No method asJSON S3 class: formula
    ## Warning in .local(x, ...): No method asJSON S3 class: formula
    ## Warning in .local(x, ...): No method asJSON S3 class: formula
    ## Warning in .local(x, ...): No method asJSON S3 class: formula
    ## Warning in .local(x, ...): No method asJSON S3 class: formula
    ## Warning in .local(x, ...): No method asJSON S3 class: formula
    ## Warning in .local(x, ...): No method asJSON S3 class: formula
    ## Warning in .local(x, ...): No method asJSON S3 class: formula
    ## Warning in .local(x, ...): No method asJSON S3 class: formula
    ## Warning in .local(x, ...): No method asJSON S3 class: formula
    ## Warning in .local(x, ...): No method asJSON S3 class: formula
    ## Warning in .local(x, ...): No method asJSON S3 class: formula
    ## Warning in .local(x, ...): No method asJSON S3 class: formula
    ## Warning in .local(x, ...): No method asJSON S3 class: formula
    ## Warning in .local(x, ...): No method asJSON S3 class: formula
    ## Warning in .local(x, ...): No method asJSON S3 class: formula

### References

Behrisch, Michael, Benjamin Bach, Nathalie Henry Riche, Tobias Schreck,
and Jean-Daniel Fekete. 2016. “Matrix Reordering Methods for Table and
Network Visualization.” *Computer Graphics Forum* 35 (3): 693–716.
<https://doi.org/10.1111/cgf.12935>.

Hahsler, Michael, Kurt Hornik, and Christian Buchta. 2008. “Getting
Things in Order: An Introduction to the R Package Seriation.” *Journal
of Statistical Software* 25 (3): 1–34.
<https://doi.org/10.18637/jss.v025.i03>.

Legát, David. 2005. “Matrix Visualization.” *WDS’05 Proceedings of
Contributed Papers, Part i* (Prague), 126–31.
