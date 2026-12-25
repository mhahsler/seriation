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
return this information as part of the order they used. `get_hclust()`
extracts the dendrogram as an
[hclust](https://rdrr.io/r/stats/hclust.html) object. It works like
[`get_order()`](https://michael.hahsler.net/seriation/reference/get_order.md):
for seriations of matrices (class
[ser_permutation](https://michael.hahsler.net/seriation/reference/ser_permutation.md))
the dimension is selected with `dim` (1 = rows, 2 = columns).

## Usage

``` r
get_hclust(x, ...)

# S3 method for class 'ser_permutation_vector'
get_hclust(x, ...)

# S3 method for class 'ser_permutation'
get_hclust(x, dim = 1L, ...)

# S3 method for class 'plot_order'
get_hclust(x, dim = 1L, ...)

# S3 method for class 'reordered_cluster_dissimilarity_matrix'
get_hclust(x, dim = 1L, ...)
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
plot(x, col = attr(x, "id"))

d <- dist(x)

# seriation of a dissimilarity matrix
o <- seriate(d, "GW_single")
hc <- get_hclust(o)
hc
#> 
#> Call:
#> seriate(x = d, method = "GW_single")
#> 
#> Cluster method   : GW_single 
#> Distance         : euclidean 
#> Number of objects: 100 
#> 
plot(hc, labels = FALSE)


# seriation of a data matrix has a dendrogram for rows and columns
data("Wood")
o <- seriate(Wood, "Heatmap")
plot(get_hclust(o, dim = 1), labels = FALSE)

plot(get_hclust(o, dim = 2))


# the result of a plot
r <- profile_plot(d, order = "OLO_single")

get_hclust(r)
#> 
#> Call:
#> seriate(x = x, method = order)
#> 
#> Cluster method   : OLO_single 
#> Distance         : euclidean 
#> Number of objects: 100 
#> 
```
