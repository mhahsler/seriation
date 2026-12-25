# A Comparison of Seriation Methods for Data Matrices

## Introduction

This document compares the seriation methods for data matrices available
in the package **seriation** ([Hahsler et al.
2008](#ref-seriation:Hahsler+Hornik:2008)). Matrix seriation reorders
the rows and columns of a data matrix. The methods vary significantly in
terms of runtime and quality of the resulting order.

We use the 150 flowers from the Iris data set that contains three
different subspecies of iris flowers. We first shuffle the flowers which
are originally in the order of subspecies. A limitation of the
presentation here is that to make this vignette run fast, only a single
dataset and a single run is used for the comparison. However, the
results will give some general idea about how the methods compare in
practice.

Note that also just the flowers can be seriated using a distance matrix.
The comparison of the methods for dissimilarity data can be found in [A
Comparison of Seriation Methods for Dissimilarity
Data](https://michael.hahsler.net/seriation/articles/comparison_dist.md).

``` r

set.seed(1234)
library("seriation")
library("DT")

data("iris")
x <- as.matrix(iris[sample(nrow(iris), size = 150), -5])
```

## Perform seriation

We seriate the rows and columns using several implemented seriation
methods for matrices.

``` r

methods <- sort(list_seriation_methods("matrix"))

# AOE if for correlation matrices, and BK_unconstrained is for binary matrices.
methods <- setdiff(methods, c("AOE", "BK_unconstrained"))
methods 
```

    ##  [1] "BEA"       "BEA_TSP"   "CA"        "Heatmap"   "Identity"  "LLE"      
    ##  [7] "Mean"      "PCA"       "PCA_angle" "Random"    "Reverse"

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

    ## BEA took 0.032 sec.
    ## BEA_TSP took 0.009 sec.
    ## CA took 0.004 sec.
    ## Heatmap took 0.005 sec.
    ## Identity took 0.002 sec.
    ## LLE took 0.059 sec.
    ## Mean took 0.012 sec.
    ## PCA took 0.003 sec.
    ## PCA_angle took 0.003 sec.
    ## Random took 0.002 sec.
    ## Reverse took 0.001 sec.

``` r

criterion <- do.call(rbind, criterion)
```

## Comparison between methods

``` r

datatable(round(criterion, 2), extensions = "FixedColumns",
    options = list(paging = FALSE, searching = TRUE, info = FALSE,
      sort = TRUE, scrollX = TRUE, fixedColumns = list(leftColumns = 1))) %>%
    formatRound(columns = colnames(criterion) , mark = "", digits = 2)
```

## Visualize the results

``` r

best_to_worse <- names(orders)[order(criterion[["Moore_stress"]], decreasing = FALSE)]
```

``` r

for (n in best_to_worse) {
  pimage(x, orders[[n]], main = n , key = FALSE)
  order_plot(x, orders[[n]], main = n)
  profile_plot(x, orders[[n]], main = n)
}
```

![](comparison_array_files/figure-html/unnamed-chunk-6-1.png)![](comparison_array_files/figure-html/unnamed-chunk-6-2.png)![](comparison_array_files/figure-html/unnamed-chunk-6-3.png)![](comparison_array_files/figure-html/unnamed-chunk-6-4.png)![](comparison_array_files/figure-html/unnamed-chunk-6-5.png)![](comparison_array_files/figure-html/unnamed-chunk-6-6.png)![](comparison_array_files/figure-html/unnamed-chunk-6-7.png)![](comparison_array_files/figure-html/unnamed-chunk-6-8.png)![](comparison_array_files/figure-html/unnamed-chunk-6-9.png)![](comparison_array_files/figure-html/unnamed-chunk-6-10.png)![](comparison_array_files/figure-html/unnamed-chunk-6-11.png)![](comparison_array_files/figure-html/unnamed-chunk-6-12.png)![](comparison_array_files/figure-html/unnamed-chunk-6-13.png)![](comparison_array_files/figure-html/unnamed-chunk-6-14.png)![](comparison_array_files/figure-html/unnamed-chunk-6-15.png)![](comparison_array_files/figure-html/unnamed-chunk-6-16.png)![](comparison_array_files/figure-html/unnamed-chunk-6-17.png)![](comparison_array_files/figure-html/unnamed-chunk-6-18.png)![](comparison_array_files/figure-html/unnamed-chunk-6-19.png)![](comparison_array_files/figure-html/unnamed-chunk-6-20.png)![](comparison_array_files/figure-html/unnamed-chunk-6-21.png)![](comparison_array_files/figure-html/unnamed-chunk-6-22.png)![](comparison_array_files/figure-html/unnamed-chunk-6-23.png)![](comparison_array_files/figure-html/unnamed-chunk-6-24.png)![](comparison_array_files/figure-html/unnamed-chunk-6-25.png)![](comparison_array_files/figure-html/unnamed-chunk-6-26.png)![](comparison_array_files/figure-html/unnamed-chunk-6-27.png)![](comparison_array_files/figure-html/unnamed-chunk-6-28.png)![](comparison_array_files/figure-html/unnamed-chunk-6-29.png)![](comparison_array_files/figure-html/unnamed-chunk-6-30.png)![](comparison_array_files/figure-html/unnamed-chunk-6-31.png)![](comparison_array_files/figure-html/unnamed-chunk-6-32.png)![](comparison_array_files/figure-html/unnamed-chunk-6-33.png)

## References

Hahsler, Michael, Kurt Hornik, and Christian Buchta. 2008. “Getting
Things in Order: An Introduction to the R Package Seriation.” *Journal
of Statistical Software* 25 (3): 1–34.
<https://doi.org/10.18637/jss.v025.i03>.
