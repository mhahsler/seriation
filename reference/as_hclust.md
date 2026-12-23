# Get the Dendrogram of a Seriation Order as an hclust Object

Seriation methods that are based on hierarchical clustering (e.g.,
`"GW"`, `"OLO"` or `"HC"`) also create a dendrogram. It is stored with
the permutation in the result of
[`seriate()`](https://michael.hahsler.net/seriation/reference/seriate.md).
The plot functions
[`dissplot()`](https://michael.hahsler.net/seriation/reference/dissplot.md),
[`order_plot()`](https://michael.hahsler.net/seriation/reference/order_plot.md)
and
[`profile_plot()`](https://michael.hahsler.net/seriation/reference/profile_plot.md)
return this information as part of the order they used.
[`as.hclust()`](https://rdrr.io/r/stats/as.hclust.html) extracts the
dendrogram as an [hclust](https://rdrr.io/r/stats/hclust.html) object.

## Usage

``` r
# S3 method for class 'ser_permutation_vector'
as.hclust(x, ...)

# S3 method for class 'ser_permutation'
as.hclust(x, dim = 1L, ...)

# S3 method for class 'plot_order'
as.hclust(x, dim = 1L, ...)

# S3 method for class 'reordered_cluster_dissimilarity_matrix'
as.hclust(x, dim = 1L, ...)
```

## Arguments

- x:

  an object of class
  [ser_permutation_vector](https://michael.hahsler.net/seriation/reference/ser_permutation_vector.md),
  [ser_permutation](https://michael.hahsler.net/seriation/reference/ser_permutation.md)
  or the result of
  [`order_plot()`](https://michael.hahsler.net/seriation/reference/order_plot.md),
  [`profile_plot()`](https://michael.hahsler.net/seriation/reference/profile_plot.md)
  or
  [`dissplot()`](https://michael.hahsler.net/seriation/reference/dissplot.md).

- ...:

  further arguments are ignored.

- dim:

  for which dimension should the dendrogram be returned?

## Value

An object of class [hclust](https://rdrr.io/r/stats/hclust.html). An
error is produced if no dendrogram is available.

## Details

The methods work for objects of class
[ser_permutation_vector](https://michael.hahsler.net/seriation/reference/ser_permutation_vector.md),
[ser_permutation](https://michael.hahsler.net/seriation/reference/ser_permutation.md)
(the dendrogram of the permutation for dimension `dim`) and for the
results of the plot functions (classes `plot_order` and
`reordered_cluster_dissimilarity_matrix`; the dendrogram of their
`order`). An error is produced if no dendrogram is available, e.g., if
the order was created by a method that is not based on hierarchical
clustering, if the order was given as a permutation, or if
[`dissplot()`](https://michael.hahsler.net/seriation/reference/dissplot.md)
reordered the objects by clusters. For plots of a sample, the dendrogram
contains only the sampled objects.

The `call` and `method` of the returned
[hclust](https://rdrr.io/r/stats/hclust.html) object are the call of
[`seriate()`](https://michael.hahsler.net/seriation/reference/seriate.md)
and the seriation method (e.g., `"GW_single"`), so
[`print()`](https://rdrr.io/r/base/print.html) and
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) show how the
dendrogram was created. A dendrogram supplied by the user (argument
`hclust` in `control`) is returned unchanged.

## See also

Other permutation:
[`find_order()`](https://michael.hahsler.net/seriation/reference/find_order.md),
[`get_order()`](https://michael.hahsler.net/seriation/reference/get_order.md),
[`permutation_vector2matrix()`](https://michael.hahsler.net/seriation/reference/permutation_vector2matrix.md),
[`permute()`](https://michael.hahsler.net/seriation/reference/permute.md),
[`reorder.hclust()`](https://michael.hahsler.net/seriation/reference/reorder.hclust.md),
[`ser_dist()`](https://michael.hahsler.net/seriation/reference/ser_dist.md),
[`ser_permutation()`](https://michael.hahsler.net/seriation/reference/ser_permutation.md),
[`ser_permutation_vector()`](https://michael.hahsler.net/seriation/reference/ser_permutation_vector.md)

## Author

Michael Hahsler

## Examples

``` r
set.seed(1234)
x <- create_mixture_data(100, k = 3)
d <- dist(x)

# seriation
o <- seriate(d, "GW")
#> Registered S3 method overwritten by 'gclus':
#>   method         from     
#>   reorder.hclust seriation
hc <- as.hclust(o)
hc
#> 
#> Call:
#> seriate(x = d, method = "GW")
#> 
#> Cluster method   : GW 
#> Distance         : euclidean 
#> Number of objects: 100 
#> 
plot(hc, labels = FALSE)


# the result of a plot
r <- profile_plot(d, order = "OLO")

as.hclust(r)
#> 
#> Call:
#> seriate(x = x, method = order)
#> 
#> Cluster method   : OLO 
#> Distance         : euclidean 
#> Number of objects: 100 
#> 

# no dendrogram is available for methods that are not based on hierarchical
# clustering
try(as.hclust(seriate(d, "TSP")))
#> Error : No dendrogram is available for this order (seriation method TSP). Only seriation methods based on hierarchical clustering create a dendrogram.
```
