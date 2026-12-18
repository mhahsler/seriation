# How to use Tree-Penalized Path Length Criterion with Package seriation

## Introduction

The tree-penalized path length criterion was introduced by Aliyev and
Zirbel ([2023](#ref-seriation:Aliyev+Zirbel:2023)).

This short vignette shows how to use the tree-penalized path length
criterion seriation with the R package **seriation** ([Hahsler et al.
2008](#ref-seriation:Hahsler+Hornik:2008)).

The idea of the tree-penalized path length criterion is to apply
TSP-based seriation to a modified distance matrix that incorporates
clustering structure into the distance information. This is achieved by
using the modified distance matrix:

\\T = D \* \beta P\\ where \\P\\ contains the cophenetic distances for a
hierarchical clustering. By adjusting \\\beta\\, the seriation can move
seamlessly from a TSP based only on distances (\\\beta = 0\\) to a
seriation order that represents purely the clustering structure (\\\beta
= \infty\\).

## Numeric Example

We use a sample of the Chameleon data set 7 which comes with the
seriation package and has a cluster structure.

``` r

library("seriation")
data("Chameleon")

x <- chameleon_ds7[sample(1:nrow(chameleon_ds7), 500), ]
plot(x)
```

![](tpPL_files/figure-html/unnamed-chunk-1-1.png)

We calculate the penalty matrix from complete-link hierarchical
clustering. The penalties are the cophenetic distances in the
dendrogram.

``` r

D <- dist(x)

hc <- hclust(D, method = "complete")
plot(hc, labels = FALSE)
```

![](tpPL_files/figure-html/unnamed-chunk-2-1.png)

``` r

P <- cophenetic(hc)
```

Next, we calculate the penalized distance matrix, perform seriation and
calculate the tree-penalized path length seriation criterion. The
seriation criterion can be calculated using the path length criterion on
the modified distance matrix \\F\\.

``` r

beta <- 1
F <- D + beta * P

o <- seriate(F, method = "TSP")
criterion(F, o, method = "Path_length")
```

    ## Path_length 
    ##    28689.18

Finally, we perform TSP seriation using different values for \\\beta\\
to see how the clustering structure emerges more and more in the
seriation result.

``` r

betas <- c(0, .25, .5, 1, 2, 10)

for (beta in betas) {
  F <- D + beta * P
  pimage(F, order = "TSP", main = paste("beta =", beta))
}
```

![](tpPL_files/figure-html/unnamed-chunk-4-1.png)![](tpPL_files/figure-html/unnamed-chunk-4-2.png)![](tpPL_files/figure-html/unnamed-chunk-4-3.png)![](tpPL_files/figure-html/unnamed-chunk-4-4.png)![](tpPL_files/figure-html/unnamed-chunk-4-5.png)![](tpPL_files/figure-html/unnamed-chunk-4-6.png)

We see that as \\\beta\\ is increased the seriation follows more and
more the clustering. For \\\beta\\ approaching \\\infty\\, the seriation
order approaches optimal leaf ordering (OLO).

## References

Aliyev, Denis A., and Craig L. Zirbel. 2023. “Seriation Using
Tree-Penalized Path Length.” *European Journal of Operational Research*
305 (2): 617–29. <https://doi.org/10.1016/j.ejor.2022.06.026>.

Hahsler, Michael, Kurt Hornik, and Christian Buchta. 2008. “Getting
Things in Order: An Introduction to the R Package Seriation.” *Journal
of Statistical Software* 25 (3): 1–34.
<https://doi.org/10.18637/jss.v025.i03>.
