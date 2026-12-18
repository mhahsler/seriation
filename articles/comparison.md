# A Comparison of Seriation Methods

## Introduction

Seriation is a combinatorial optimization problem which leads to methods
that are typically quite expensive and slow. The methods vary
significantly in terms of runtime and quality of the resulting order. A
detailed comparison of several popular methods can be found in Hahsler
([2017](#ref-hahsler:Hahsler2016d)).

This document compares the seriation methods available in the package
**seriation** ([Hahsler et al.
2008](#ref-seriation:Hahsler+Hornik:2008)) using the 150 flowers from
the Iris data set that contains three different subspecies of iris
flowers. We first shuffle the flowers which are originally in the order
of subspecies. A limitation of the presentation here is that to make
this vignette run fast, only a single dataset and a single run is used
for the comparison. However, the results will give some general idea
about how the methods compare in practice.

``` r

set.seed(1234)
library("seriation")

data("iris")
x <- as.matrix(iris[sample(nrow(iris), size = 150), -5])
d <- dist(x)
```

## Distance seriation

We first register more seriation methods. Some of these methods require
installing additional packages.

``` r

register_DendSer()
register_optics()
register_smacof()
```

The following methods will be used (a few slow methods and method names
that are alias are skipped).

``` r

methods <- sort(list_seriation_methods("dist"))
skip <- c("BBURCG", "BBWRCG", "Enumerate", "GSA", "SGD", 
          "SGLS", "SPIN_STS", "SPIN_NH",
          "HC", "GW", "OLO", "DendSer"
          )

methods <- setdiff(methods, skip)
methods 
```

    ##  [1] "ARSA"           "DendSer_ARc"    "DendSer_BAR"    "DendSer_LPL"   
    ##  [5] "DendSer_PL"     "GW_average"     "GW_complete"    "GW_single"     
    ##  [9] "GW_ward"        "HC_average"     "HC_complete"    "HC_single"     
    ## [13] "HC_ward"        "Identity"       "isoMDS"         "MDS"           
    ## [17] "MDS_angle"      "MDS_smacof"     "MST"            "OLO_average"   
    ## [21] "OLO_complete"   "OLO_single"     "OLO_ward"       "optics"        
    ## [25] "QAP_2SUM"       "QAP_BAR"        "QAP_Inertia"    "QAP_LS"        
    ## [29] "R2E"            "Random"         "Reverse"        "Sammon_mapping"
    ## [33] "Spectral"       "Spectral_norm"  "TSP"

Details about the method can be found in the [manual page for
`seriate()`](https://mhahsler.r-universe.dev/seriation/doc/manual.html#seriate).

We use a loop to run the function
[`seriate()`](https://michael.hahsler.net/seriation/reference/seriate.md)
with each method and calculate criterion measures which indicate how
good the order is.

``` r

orders <- list()
criterion <- list()
for (m in methods) {
  cat(m)
  tm <- system.time(orders[[m]] <- seriate(d, method = m))
  criterion[[m]] <- data.frame(time = tm[1]+tm[2], rbind(criterion(d, orders[[m]]))) 
  cat(" took", tm[1]+tm[2], "sec.\n")
}
```

    ## ARSA took 0.451 sec.
    ## DendSer_ARc took 0.629 sec.
    ## DendSer_BAR took 0.771 sec.
    ## DendSer_LPL took 0.671 sec.
    ## DendSer_PL took 0.714 sec.
    ## GW_average took 0.003 sec.
    ## GW_complete took 0.002 sec.
    ## GW_single took 0.002 sec.
    ## GW_ward took 0.002 sec.
    ## HC_average took 0.001 sec.
    ## HC_complete took 0.001 sec.
    ## HC_single took 0.002 sec.
    ## HC_ward took 0.002 sec.
    ## Identity took 0.001 sec.
    ## isoMDS took 0.023 sec.
    ## MDS took 0.005 sec.
    ## MDS_angle took 0.006 sec.
    ## MDS_smacof took 0.047 sec.
    ## MST took 0.001 sec.
    ## OLO_average took 0.003 sec.
    ## OLO_complete took 0.002 sec.
    ## OLO_single took 0.002 sec.
    ## OLO_ward took 0.002 sec.
    ## optics took 0.015 sec.
    ## QAP_2SUM took 0.022 sec.
    ## QAP_BAR took 0.034 sec.
    ## QAP_Inertia took 0.024 sec.
    ## QAP_LS took 0.024 sec.
    ## R2E took 0.017 sec.
    ## Random took 0.001 sec.
    ## Reverse took 0.001 sec.
    ## Sammon_mapping took 0.023 sec.
    ## Spectral took 0.007 sec.
    ## Spectral_norm took 0.013 sec.
    ## TSP took 0.006 sec.

``` r

criterion <- do.call(rbind, criterion)
```

### Comparison between methods

We can compare the seriation methods by how similar the orders are that
they produce (measured using Spearman’s rank-order correlation). The
following code calculates distances between orders and then performs
hierarchical clustering.

``` r

dst <- ser_dist(orders) 
hc <- hclust(dst, method = "ward.D")
hc <- permute(hc, order = "OLO", dist = dst)
plot(hc)
```

![](comparison_files/figure-html/unnamed-chunk-5-1.png)

The data can also be visualized using
[`dissplot()`](https://michael.hahsler.net/seriation/reference/dissplot.md).

``` r

dissplot(dst, cluster = cutree(hc, k = 7), options = list(axes= "y"))
```

![](comparison_files/figure-html/method_dissplot-1.png)

Clusters are dark blocks along the main diagonal. Random, Reverse and
Identity are special, because they do not perform seriation. OPTICS, VAT
and HC single are outliers. They are related in the way that they all
can be explained in terms of using the order in which points are added
to a minimum spanning tree (MST). This leaves three larger groups:

- Methods based on hierarchical clustering focused on path length which
  includes OLO, GW, and most DendSer methods.
- Methods that try to optimize the other seriation measures including
  ARSA, QAP, spectral and MDS methods.
- A group with methods that do not optimize a specific seriation
  criterion (e.g., HC with the average-link method).

Here is a table to compare the seriation methods on different criterion
measures. Use the interactive table to sort the methods given different
measures. Note that some are maximized and some should be minimized.
Details about the measures can be found in the [manual page for
`criterion()`](https://mhahsler.r-universe.dev/seriation/doc/manual.html#criterion).

``` r

library(DT)
datatable(round(criterion, 2), extensions = "FixedColumns",
    options = list(paging = TRUE, searching = TRUE, info = FALSE,
      sort = TRUE, scrollX = TRUE, fixedColumns = list(leftColumns = 1))) %>%
    formatRound(columns = colnames(criterion) , mark = "", digits=2)
```

``` r

timing <- sort(setNames(criterion$time, rownames(criterion)), decreasing = TRUE)

old_par <- par(mar = c(10, 4, 4, 2))
barplot(timing, names.arg = names(timing), las = 2, xlab = "")
```

![](comparison_files/figure-html/scatterplot-1.png)

``` r

par(old_par)
```

### Visualize the results

Plot the reordered dissimilarity matrices. Dark blocks along the main
diagonal mean that the order reveals a “cluster” of similar objects. The
Iris dataset contains three species, but two of them are very similar,
so we expect to see one smaller block and one larger block.

To better compare them visually, we first align the seriation orders.
The reason is that an order 1, 2, 3 and 3, 2, 1 are equivalent and just
an artifact of the algorithm. Aligning will reverse some orders so they
are better aligned.

``` r

orders_plot <- orders[order(criterion$AR_deviations)]
orders_plot <- ser_align(orders_plot)

for (n in names(orders_plot)) {
  pimage(d, orders_plot[[n]], main = n , key = FALSE)
}
```

![](comparison_files/figure-html/unnamed-chunk-7-1.png)![](comparison_files/figure-html/unnamed-chunk-7-2.png)![](comparison_files/figure-html/unnamed-chunk-7-3.png)![](comparison_files/figure-html/unnamed-chunk-7-4.png)![](comparison_files/figure-html/unnamed-chunk-7-5.png)![](comparison_files/figure-html/unnamed-chunk-7-6.png)![](comparison_files/figure-html/unnamed-chunk-7-7.png)![](comparison_files/figure-html/unnamed-chunk-7-8.png)![](comparison_files/figure-html/unnamed-chunk-7-9.png)![](comparison_files/figure-html/unnamed-chunk-7-10.png)![](comparison_files/figure-html/unnamed-chunk-7-11.png)![](comparison_files/figure-html/unnamed-chunk-7-12.png)![](comparison_files/figure-html/unnamed-chunk-7-13.png)![](comparison_files/figure-html/unnamed-chunk-7-14.png)![](comparison_files/figure-html/unnamed-chunk-7-15.png)![](comparison_files/figure-html/unnamed-chunk-7-16.png)![](comparison_files/figure-html/unnamed-chunk-7-17.png)![](comparison_files/figure-html/unnamed-chunk-7-18.png)![](comparison_files/figure-html/unnamed-chunk-7-19.png)![](comparison_files/figure-html/unnamed-chunk-7-20.png)![](comparison_files/figure-html/unnamed-chunk-7-21.png)![](comparison_files/figure-html/unnamed-chunk-7-22.png)![](comparison_files/figure-html/unnamed-chunk-7-23.png)![](comparison_files/figure-html/unnamed-chunk-7-24.png)![](comparison_files/figure-html/unnamed-chunk-7-25.png)![](comparison_files/figure-html/unnamed-chunk-7-26.png)![](comparison_files/figure-html/unnamed-chunk-7-27.png)![](comparison_files/figure-html/unnamed-chunk-7-28.png)![](comparison_files/figure-html/unnamed-chunk-7-29.png)![](comparison_files/figure-html/unnamed-chunk-7-30.png)![](comparison_files/figure-html/unnamed-chunk-7-31.png)![](comparison_files/figure-html/unnamed-chunk-7-32.png)![](comparison_files/figure-html/unnamed-chunk-7-33.png)![](comparison_files/figure-html/unnamed-chunk-7-34.png)![](comparison_files/figure-html/unnamed-chunk-7-35.png)

## Matrix seriation

Matrix seriation reorders rows and columns of a data matrix. We perform
the same steps as for distances in the previous section.

``` r

methods <- sort(list_seriation_methods("matrix"))

# AOE if for correlation matrices only
methods <- setdiff(methods, c("AOE"))
methods 
```

    ##  [1] "BEA"              "BEA_TSP"          "BK_unconstrained" "CA"              
    ##  [5] "Heatmap"          "Identity"         "LLE"              "Mean"            
    ##  [9] "PCA"              "PCA_angle"        "Random"           "Reverse"

Performing seriation.

``` r

orders <- list()
criterion <- list()
for (m in methods) {
  cat(m)
  tm <- system.time(orders[[m]] <- seriate(x, method = m))
  criterion[[m]] <- data.frame(time = tm[1]+tm[2], rbind(criterion(x, orders[[m]])))
  cat(" took", tm[1]+tm[2], "sec.\n")
}
```

    ## BEA took 0.02 sec.
    ## BEA_TSP took 0.007 sec.
    ## BK_unconstrained took 0.003 sec.
    ## CA took 0.003 sec.
    ## Heatmap took 0.004 sec.
    ## Identity took 0.001 sec.
    ## LLE took 0.042 sec.
    ## Mean took 0.002 sec.
    ## PCA took 0.002 sec.
    ## PCA_angle took 0.002 sec.
    ## Random took 0.002 sec.
    ## Reverse took 0.001 sec.

``` r

criterion <- do.call(rbind, criterion)
```

### Comparison between methods

``` r

datatable(round(criterion, 2), extensions = "FixedColumns",
    options = list(paging = TRUE, searching = TRUE, info = FALSE,
      sort = TRUE, scrollX = TRUE, fixedColumns = list(leftColumns = 1))) %>%
    formatRound(columns = colnames(criterion) , mark = "", digits = 2)
```

### Visualize the results

``` r

best_to_worse <- order(criterion[["Moore_stress"]], decreasing = FALSE)

orders <- orders[best_to_worse]
criterion <- criterion[best_to_worse, ]
```

``` r

for (n in names(orders))
  pimage(x, orders[[n]], main = n , key = FALSE)
```

![](comparison_files/figure-html/unnamed-chunk-12-1.png)![](comparison_files/figure-html/unnamed-chunk-12-2.png)![](comparison_files/figure-html/unnamed-chunk-12-3.png)![](comparison_files/figure-html/unnamed-chunk-12-4.png)![](comparison_files/figure-html/unnamed-chunk-12-5.png)![](comparison_files/figure-html/unnamed-chunk-12-6.png)![](comparison_files/figure-html/unnamed-chunk-12-7.png)![](comparison_files/figure-html/unnamed-chunk-12-8.png)![](comparison_files/figure-html/unnamed-chunk-12-9.png)![](comparison_files/figure-html/unnamed-chunk-12-10.png)![](comparison_files/figure-html/unnamed-chunk-12-11.png)![](comparison_files/figure-html/unnamed-chunk-12-12.png)

## References

Hahsler, Michael. 2017. “An Experimental Comparison of Seriation Methods
for One-Mode Two-Way Data.” *European Journal of Operational Research*
257: 133–43. <https://doi.org/10.1016/j.ejor.2016.08.066>.

Hahsler, Michael, Kurt Hornik, and Christian Buchta. 2008. “Getting
Things in Order: An Introduction to the R Package Seriation.” *Journal
of Statistical Software* 25 (3): 1–34.
<https://doi.org/10.18637/jss.v025.i03>.
