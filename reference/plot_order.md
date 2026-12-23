# Results of Plots that Order Objects

The plot functions
[`order_plot()`](https://michael.hahsler.net/seriation/reference/order_plot.md),
[`profile_plot()`](https://michael.hahsler.net/seriation/reference/profile_plot.md),
[`VAT()`](https://michael.hahsler.net/seriation/reference/VAT.md) and
[`iVAT()`](https://michael.hahsler.net/seriation/reference/VAT.md)
invisibly return a list of class `plot_order`. It contains the `order`
of the objects that were plotted (a
[ser_permutation](https://michael.hahsler.net/seriation/reference/ser_permutation.md)
like the result of
[`seriate()`](https://michael.hahsler.net/seriation/reference/seriate.md)
which includes the dendrogram if the order was created by a hierarchical
method), the `sample` (the rows of the data that were used, since large
data sets are sampled, see
[sample_methods](https://michael.hahsler.net/seriation/reference/sample_methods.md)),
the `weight` of the sampled objects (if the weights differ) and further
elements that depend on the plot (e.g., the distances or the profile).

## Usage

``` r
# S3 method for class 'plot_order'
print(x, ...)
```

## Arguments

- x:

  an object of class `plot_order`.

- ...:

  further arguments are ignored.

## Value

[`print()`](https://rdrr.io/r/base/print.html) invisibly returns `x`.

## Details

The list can be used as the argument `order` of other plot functions and
of
[`permute()`](https://michael.hahsler.net/seriation/reference/permute.md)
(see
[`find_order()`](https://michael.hahsler.net/seriation/reference/find_order.md)).
[`print()`](https://rdrr.io/r/base/print.html) shows a summary: the
plot, the number of ordered objects, the seriation method, the distance
measure, and, if a sample was used, the sample size, the sampling method
and the weights. The additional information is stored in the attributes
`plot` (the name of the plot function), `n` (the number of objects in
the data before sampling), `sample_method` and `dist_measure`.

## See also

Other plots:
[`VAT()`](https://michael.hahsler.net/seriation/reference/VAT.md),
[`bertinplot()`](https://michael.hahsler.net/seriation/reference/bertinplot.md),
[`dissplot()`](https://michael.hahsler.net/seriation/reference/dissplot.md),
[`hmap_dist()`](https://michael.hahsler.net/seriation/reference/hmap.md),
[`order_plot()`](https://michael.hahsler.net/seriation/reference/order_plot.md),
[`palette`](https://michael.hahsler.net/seriation/reference/palette.md),
[`pimage()`](https://michael.hahsler.net/seriation/reference/pimage.md),
[`profile_plot()`](https://michael.hahsler.net/seriation/reference/profile_plot.md)

## Author

Michael Hahsler

## Examples

``` r
set.seed(1234)
x <- create_mixture_data(2000, k = 3, size = c(10, 10, 1), outliers = 10)

# no sampling
o <- order_plot(x[1:100, ], sample = NULL)

o
#> order_plot(): Order of the objects used for plotting
#>   objects in the order: 100
#>   seriation method:     GW_single
#>   distance measure:     euclidean
#>   sample:               none (all objects are used)
#>   elements:             order, coordinates, sample, explained, dist_measure

# a sample
o <- order_plot(x, sample = 50)
#> Using a random sample of 50 of 2000 objects. Use 'sample = NULL' to plot all objects.

o
#> order_plot(): Order of the objects used for plotting
#>   objects in the order: 50
#>   seriation method:     GW_single
#>   distance measure:     euclidean
#>   sample:               50 of 2000 objects (random sample)
#>   weights:              none
#>   elements:             order, coordinates, sample, explained, dist_measure

# use the result (the sample and the weights) as the order
order_plot(x, order = o)
#> Using a random sample of 50 of 2000 objects. Use 'sample = NULL' to plot all objects.
```
