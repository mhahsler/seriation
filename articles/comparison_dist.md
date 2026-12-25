# A Comparison of Seriation Methods for Dissimilarity Data (dist)

## Introduction

Seriation is a combinatorial optimization problem which leads to methods
that are typically quite expensive and slow. The methods vary
significantly in terms of runtime and quality of the resulting order.  
This document compares the seriation methods for dissimilarity data
(`dist` objects) available in the package **seriation** ([Hahsler et al.
2008](#ref-seriation:Hahsler+Hornik:2008)) using the 150 flowers from
the Iris data set that contains three different subspecies of iris
flowers. We first shuffle the flowers which are originally in the order
of subspecies and then apply different seriation methods. While this
comparison only uses a single data set, the results will give some
general idea about how the methods compare in practice. A detailed
comparison of several popular methods for distance matrices can be found
in Hahsler ([2017](#ref-hahsler:Hahsler2016d)).

``` r

set.seed(1234)
library("seriation")

data("iris")
x <- as.matrix(iris[sample(nrow(iris), size = 100), -5])
d <- dist(x)
```

## Computing the seriation orders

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
          "HC", "GW", "OLO", "DendSer", "MDS_smacof"
          )

methods <- setdiff(methods, skip)
methods 
```

    ##  [1] "ARSA"           "DendSer_ARc"    "DendSer_BAR"    "DendSer_LPL"   
    ##  [5] "DendSer_PL"     "GW_average"     "GW_complete"    "GW_single"     
    ##  [9] "GW_ward"        "HC_average"     "HC_complete"    "HC_single"     
    ## [13] "HC_ward"        "Identity"       "isoMDS"         "MDS"           
    ## [17] "MDS_angle"      "MST"            "OLO_average"    "OLO_complete"  
    ## [21] "OLO_single"     "OLO_ward"       "optics"         "QAP_2SUM"      
    ## [25] "QAP_BAR"        "QAP_Inertia"    "QAP_LS"         "R2E"           
    ## [29] "Random"         "Reverse"        "Sammon_mapping" "Spectral"      
    ## [33] "Spectral_norm"  "TSP"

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

    ## ARSA took 0.127 sec.
    ## DendSer_ARc took 0.306 sec.
    ## DendSer_BAR took 0.279 sec.
    ## DendSer_LPL took 0.378 sec.
    ## DendSer_PL took 0.382 sec.
    ## GW_average took 0.002 sec.
    ## GW_complete took 0.002 sec.
    ## GW_single took 0.002 sec.
    ## GW_ward took 0.002 sec.
    ## HC_average took 0.002 sec.
    ## HC_complete took 0.001 sec.
    ## HC_single took 0.001 sec.
    ## HC_ward took 0.001 sec.
    ## Identity took 0.001 sec.
    ## isoMDS took 0.007 sec.
    ## MDS took 0.002 sec.
    ## MDS_angle took 0.002 sec.
    ## MST took 0.001 sec.
    ## OLO_average took 0.002 sec.
    ## OLO_complete took 0.001 sec.
    ## OLO_single took 0.001 sec.
    ## OLO_ward took 0.002 sec.
    ## optics took 0.008 sec.
    ## QAP_2SUM took 0.007 sec.
    ## QAP_BAR took 0.007 sec.
    ## QAP_Inertia took 0.008 sec.
    ## QAP_LS took 0.008 sec.
    ## R2E took 0.005 sec.
    ## Random took 0.001 sec.
    ## Reverse took 0.001 sec.
    ## Sammon_mapping took 0.009 sec.
    ## Spectral took 0.004 sec.
    ## Spectral_norm took 0.003 sec.
    ## TSP took 0.004 sec.

``` r

criterion <- do.call(rbind, criterion)
```

## Comparison between methods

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

![](comparison_dist_files/figure-html/unnamed-chunk-5-1.png)

The data can also be visualized using
[`dissplot()`](https://michael.hahsler.net/seriation/reference/dissplot.md).

``` r

dissplot(dst, cluster = cutree(hc, k = 7), options = list(axes= "y"))
```

![](comparison_dist_files/figure-html/method_dissplot-1.png)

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

![](comparison_dist_files/figure-html/scatterplot-1.png)

``` r

par(old_par)
```

## Visualize the results

Plot the reordered dissimilarity matrices. Dark blocks along the main
diagonal mean that the order reveals a “cluster” of similar objects. The
Iris dataset contains three species, but two of them are very similar,
so we expect to see one smaller block and one larger block.

To better compare them visually, we first align the seriation orders.
The reason is that an order 1, 2, 3 and 3, 2, 1 are equivalent and just
an artifact of the algorithm. Aligning will reverse some orders so they
are better aligned.

``` r

orders <- ser_align(orders)
names_ordered <- names(orders)[order(criterion$AR_deviations)]

for (n in names_ordered) {
  dissplot(d, order = orders[[n]], options = list(main = n, key = FALSE))
  order_plot(d, orders[[n]], main = n)
  profile_plot(d, orders[[n]], main = n)
  
}
```

![](comparison_dist_files/figure-html/unnamed-chunk-7-1.png)![](comparison_dist_files/figure-html/unnamed-chunk-7-2.png)![](comparison_dist_files/figure-html/unnamed-chunk-7-3.png)![](comparison_dist_files/figure-html/unnamed-chunk-7-4.png)![](comparison_dist_files/figure-html/unnamed-chunk-7-5.png)![](comparison_dist_files/figure-html/unnamed-chunk-7-6.png)![](comparison_dist_files/figure-html/unnamed-chunk-7-7.png)![](comparison_dist_files/figure-html/unnamed-chunk-7-8.png)![](comparison_dist_files/figure-html/unnamed-chunk-7-9.png)![](comparison_dist_files/figure-html/unnamed-chunk-7-10.png)![](comparison_dist_files/figure-html/unnamed-chunk-7-11.png)![](comparison_dist_files/figure-html/unnamed-chunk-7-12.png)![](comparison_dist_files/figure-html/unnamed-chunk-7-13.png)![](comparison_dist_files/figure-html/unnamed-chunk-7-14.png)![](comparison_dist_files/figure-html/unnamed-chunk-7-15.png)![](comparison_dist_files/figure-html/unnamed-chunk-7-16.png)![](comparison_dist_files/figure-html/unnamed-chunk-7-17.png)![](comparison_dist_files/figure-html/unnamed-chunk-7-18.png)![](comparison_dist_files/figure-html/unnamed-chunk-7-19.png)![](comparison_dist_files/figure-html/unnamed-chunk-7-20.png)![](comparison_dist_files/figure-html/unnamed-chunk-7-21.png)![](comparison_dist_files/figure-html/unnamed-chunk-7-22.png)![](comparison_dist_files/figure-html/unnamed-chunk-7-23.png)![](comparison_dist_files/figure-html/unnamed-chunk-7-24.png)![](comparison_dist_files/figure-html/unnamed-chunk-7-25.png)![](comparison_dist_files/figure-html/unnamed-chunk-7-26.png)![](comparison_dist_files/figure-html/unnamed-chunk-7-27.png)![](comparison_dist_files/figure-html/unnamed-chunk-7-28.png)![](comparison_dist_files/figure-html/unnamed-chunk-7-29.png)![](comparison_dist_files/figure-html/unnamed-chunk-7-30.png)![](comparison_dist_files/figure-html/unnamed-chunk-7-31.png)![](comparison_dist_files/figure-html/unnamed-chunk-7-32.png)![](comparison_dist_files/figure-html/unnamed-chunk-7-33.png)![](comparison_dist_files/figure-html/unnamed-chunk-7-34.png)![](comparison_dist_files/figure-html/unnamed-chunk-7-35.png)![](comparison_dist_files/figure-html/unnamed-chunk-7-36.png)![](comparison_dist_files/figure-html/unnamed-chunk-7-37.png)![](comparison_dist_files/figure-html/unnamed-chunk-7-38.png)![](comparison_dist_files/figure-html/unnamed-chunk-7-39.png)![](comparison_dist_files/figure-html/unnamed-chunk-7-40.png)![](comparison_dist_files/figure-html/unnamed-chunk-7-41.png)![](comparison_dist_files/figure-html/unnamed-chunk-7-42.png)![](comparison_dist_files/figure-html/unnamed-chunk-7-43.png)![](comparison_dist_files/figure-html/unnamed-chunk-7-44.png)![](comparison_dist_files/figure-html/unnamed-chunk-7-45.png)![](comparison_dist_files/figure-html/unnamed-chunk-7-46.png)![](comparison_dist_files/figure-html/unnamed-chunk-7-47.png)![](comparison_dist_files/figure-html/unnamed-chunk-7-48.png)![](comparison_dist_files/figure-html/unnamed-chunk-7-49.png)![](comparison_dist_files/figure-html/unnamed-chunk-7-50.png)![](comparison_dist_files/figure-html/unnamed-chunk-7-51.png)![](comparison_dist_files/figure-html/unnamed-chunk-7-52.png)![](comparison_dist_files/figure-html/unnamed-chunk-7-53.png)![](comparison_dist_files/figure-html/unnamed-chunk-7-54.png)![](comparison_dist_files/figure-html/unnamed-chunk-7-55.png)![](comparison_dist_files/figure-html/unnamed-chunk-7-56.png)![](comparison_dist_files/figure-html/unnamed-chunk-7-57.png)![](comparison_dist_files/figure-html/unnamed-chunk-7-58.png)![](comparison_dist_files/figure-html/unnamed-chunk-7-59.png)![](comparison_dist_files/figure-html/unnamed-chunk-7-60.png)![](comparison_dist_files/figure-html/unnamed-chunk-7-61.png)![](comparison_dist_files/figure-html/unnamed-chunk-7-62.png)![](comparison_dist_files/figure-html/unnamed-chunk-7-63.png)![](comparison_dist_files/figure-html/unnamed-chunk-7-64.png)![](comparison_dist_files/figure-html/unnamed-chunk-7-65.png)![](comparison_dist_files/figure-html/unnamed-chunk-7-66.png)![](comparison_dist_files/figure-html/unnamed-chunk-7-67.png)![](comparison_dist_files/figure-html/unnamed-chunk-7-68.png)![](comparison_dist_files/figure-html/unnamed-chunk-7-69.png)![](comparison_dist_files/figure-html/unnamed-chunk-7-70.png)![](comparison_dist_files/figure-html/unnamed-chunk-7-71.png)![](comparison_dist_files/figure-html/unnamed-chunk-7-72.png)![](comparison_dist_files/figure-html/unnamed-chunk-7-73.png)![](comparison_dist_files/figure-html/unnamed-chunk-7-74.png)![](comparison_dist_files/figure-html/unnamed-chunk-7-75.png)![](comparison_dist_files/figure-html/unnamed-chunk-7-76.png)![](comparison_dist_files/figure-html/unnamed-chunk-7-77.png)![](comparison_dist_files/figure-html/unnamed-chunk-7-78.png)![](comparison_dist_files/figure-html/unnamed-chunk-7-79.png)![](comparison_dist_files/figure-html/unnamed-chunk-7-80.png)![](comparison_dist_files/figure-html/unnamed-chunk-7-81.png)![](comparison_dist_files/figure-html/unnamed-chunk-7-82.png)![](comparison_dist_files/figure-html/unnamed-chunk-7-83.png)![](comparison_dist_files/figure-html/unnamed-chunk-7-84.png)![](comparison_dist_files/figure-html/unnamed-chunk-7-85.png)![](comparison_dist_files/figure-html/unnamed-chunk-7-86.png)![](comparison_dist_files/figure-html/unnamed-chunk-7-87.png)![](comparison_dist_files/figure-html/unnamed-chunk-7-88.png)![](comparison_dist_files/figure-html/unnamed-chunk-7-89.png)![](comparison_dist_files/figure-html/unnamed-chunk-7-90.png)![](comparison_dist_files/figure-html/unnamed-chunk-7-91.png)![](comparison_dist_files/figure-html/unnamed-chunk-7-92.png)![](comparison_dist_files/figure-html/unnamed-chunk-7-93.png)![](comparison_dist_files/figure-html/unnamed-chunk-7-94.png)![](comparison_dist_files/figure-html/unnamed-chunk-7-95.png)![](comparison_dist_files/figure-html/unnamed-chunk-7-96.png)![](comparison_dist_files/figure-html/unnamed-chunk-7-97.png)![](comparison_dist_files/figure-html/unnamed-chunk-7-98.png)![](comparison_dist_files/figure-html/unnamed-chunk-7-99.png)![](comparison_dist_files/figure-html/unnamed-chunk-7-100.png)![](comparison_dist_files/figure-html/unnamed-chunk-7-101.png)![](comparison_dist_files/figure-html/unnamed-chunk-7-102.png)

## References

Hahsler, Michael. 2017. “An Experimental Comparison of Seriation Methods
for One-Mode Two-Way Data.” *European Journal of Operational Research*
257: 133–43. <https://doi.org/10.1016/j.ejor.2016.08.066>.

Hahsler, Michael, Kurt Hornik, and Christian Buchta. 2008. “Getting
Things in Order: An Introduction to the R Package Seriation.” *Journal
of Statistical Software* 25 (3): 1–34.
<https://doi.org/10.18637/jss.v025.i03>.
