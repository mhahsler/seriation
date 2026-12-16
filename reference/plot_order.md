# Results of Plots that Order Objects

The plot functions
[`VAT()`](https://michael.hahsler.net/seriation/reference/VAT.md),
[`iVAT()`](https://michael.hahsler.net/seriation/reference/VAT.md),
[`sVAT()`](https://michael.hahsler.net/seriation/reference/VAT.md),
[`siVAT()`](https://michael.hahsler.net/seriation/reference/VAT.md),
[`copheneticVAT()`](https://michael.hahsler.net/seriation/reference/copheneticVAT.md),
[`order_plot()`](https://michael.hahsler.net/seriation/reference/order_plot.md)
and
[`profile_plot()`](https://michael.hahsler.net/seriation/reference/profile_plot.md)
invisibly return a list of class `plot_order`. It contains the `order`
of the objects that were plotted, the `sample` (the rows of the data
that were used, since large data sets are sampled, see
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
[`VATdt()`](https://michael.hahsler.net/seriation/reference/VATdt.md),
[`bertinplot()`](https://michael.hahsler.net/seriation/reference/bertinplot.md),
[`copheneticVAT()`](https://michael.hahsler.net/seriation/reference/copheneticVAT.md),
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
o <- VAT(x[1:100, ], sample = NULL)

o
#> VAT(): Order of the objects used for plotting
#>   objects in the order: 100
#>   seriation method:     MST_VAT
#>   distance measure:     euclidean
#>   sample:               none (all objects are used)
#>   elements:             order, sample, weight, dist

# a sample
o <- sVAT(x, sample = 50)
#> Using a maximin random (MMRS) sample of 50 of 2000 objects. Use 'sample = NULL' to plot all objects.

o
#> sVAT(): Order of the objects used for plotting
#>   objects in the order: 50
#>   seriation method:     MST_VAT
#>   distance measure:     euclidean
#>   sample:               50 of 2000 objects (maximin random (MMRS) sample)
#>   weights:              1 to 47.4 (represented objects per sampled object, total 2000)
#>   elements:             order, sample, weight, dist

# use the result (the sample and the weights) as the order
order_plot(x, order = o)
#> Using a maximin random (MMRS) sample of 50 of 2000 objects. Use 'sample = NULL' to plot all objects.
```
