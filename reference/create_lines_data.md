# Create Simulated Data for Seriation Evaluation

Several functions to create simulated data to evaluate different aspects
of seriation algorithms and criterion functions.

## Usage

``` r
create_lines_data(n = 250)

create_ordered_data(
  n = 250,
  k = 2,
  size = NULL,
  spacing = 6,
  path = "linear",
  sd1 = 1,
  sd2 = 0
)

create_mixture_data(
  n = 1000,
  k = 3,
  size = NULL,
  sd = 1,
  spacing = 10,
  dim = 2,
  outliers = 0,
  outlier_margin = 2
)
```

## Arguments

- n:

  number of data points to create (for `create_mixture_data()` including
  the outliers).

- k:

  number of components.

- size:

  relative size (number of points) of components (length of k). If
  `NULL` then all components have the same size.

- spacing:

  space between the centers of components. The default of 6 means that
  the components will barely touch at `ds1 = 1` (3 standard deviations
  for each Gaussian component).

- path:

  Are the components arranged along a `"linear"` or `"circular"` path?

- sd1:

  variation in the direction along the components. A value greater than
  one means the components are mixing.

- sd2:

  variation perpendicular to the direction along the components. A value
  greater than 0 will introduce anti-Robinson violation events.

- sd:

  standard deviation of the Gaussian components of
  `create_mixture_data()`. A single value or a value for each of the `k`
  components.

- dim:

  number of dimensions of the data created by `create_mixture_data()`.
  The components are arranged in the first two dimensions.

- outliers:

  number of outliers (included in `n`).

- outlier_margin:

  how far outside the component centers outliers can occur in units of
  `spacing`.

## Value

a data.frame with the created data. The data has the attribute `"id"`
with the component each point belongs to (outliers in
`create_mixture_data()` have the id 0).

## Details

`create_lines_data()` recreates the lines data set used in for
[`iVAT()`](https://michael.hahsler.net/seriation/reference/VAT.md) in
Havens and Bezdek (2012).

`create_ordered_data()` (Hahsler et al, 2021) is a versatile function
which creates "orderable" 2D data using Gaussian components along a
linear or circular path. The components are equally spaced (`spacing`)
along the path. The default spacing of 6 ensures that 2 adjacent
components with a standard deviation of one along the direction of the
path will barely touch. The standard deviation along the path is set by
`sd1`. The standard deviation perpendicular to the path is set by `sd2`.
A value larger than zero will result in the data not being perfectly
orderable (i.e., the resulting distance matrix will not be a perfect
pre-anti-Robinson matrix and contain anti-Robinson violation events
after seriation). Note that a circular path always creates anti-Robinson
violation since the circle has to be broken at some point to create a
linear order.

`create_mixture_data()` creates data from a mixture of `k` spherical
Gaussian components with different sizes. The components are arranged on
a circle (`spacing` is its radius) in the first two dimensions.
Optionally, `outliers` can be added: they are drawn uniformly from the
bounding box of the component centers, expanded by
`outlier_margin * spacing`, rejecting locations closer than 4 standard
deviations to a component center. The data is useful to demonstrate the
effect of sampling (e.g.,
[`sample_mmrs()`](https://michael.hahsler.net/seriation/reference/sample_methods.md))
on small clusters and outliers, and for the examples of plots that show
an order.

## References

Havens, T.C. and Bezdek, J.C. (2012): An Efficient Formulation of the
Improved Visual Assessment of Cluster Tendency (iVAT) Algorithm, *IEEE
Transactions on Knowledge and Data Engineering,* **24**(5), 813–822.

Michael Hahsler, Christian Buchta and Kurt Hornik (2021). seriation:
Infrastructure for Ordering Objects Using Seriation. R package version
1.3.2. <https://github.com/mhahsler/seriation>

## See also

[`seriate()`](https://michael.hahsler.net/seriation/reference/seriate.md),
[`criterion()`](https://michael.hahsler.net/seriation/reference/criterion.md),
[`iVAT()`](https://michael.hahsler.net/seriation/reference/VAT.md).

Other data:
[`Chameleon`](https://michael.hahsler.net/seriation/reference/Chameleon.md),
[`Irish`](https://michael.hahsler.net/seriation/reference/Irish.md),
[`Munsingen`](https://michael.hahsler.net/seriation/reference/Munsingen.md),
[`Psych24`](https://michael.hahsler.net/seriation/reference/Psych24.md),
[`SupremeCourt`](https://michael.hahsler.net/seriation/reference/SupremeCourt.md),
[`Townships`](https://michael.hahsler.net/seriation/reference/Townships.md),
[`Wood`](https://michael.hahsler.net/seriation/reference/Wood.md),
[`Zoo`](https://michael.hahsler.net/seriation/reference/Zoo.md),
[`is.robinson()`](https://michael.hahsler.net/seriation/reference/is.robinson.md)

## Author

Michael Hahsler

## Examples

``` r
## lines data set from Havens and Bezdek (2011)
x <- create_lines_data(250)
plot(x, asp = 1, col = attr(x, "id"))


dissplot(x, order = "Identity")

dissplot(x)
#> Registered S3 method overwritten by 'gclus':
#>   method         from     
#>   reorder.hclust seriation


## create_ordered_data can produce many types of "orderable" data

## perfect pre-Anti-Robinson matrix (with a single components)
x <- create_ordered_data(100, k = 1)
plot(x, col = attr(x, "id"))


dissplot(x, order = "Spectral")


## separated components
x <- create_ordered_data(100, k = 5)
plot(x, col = attr(x, "id"))


## overlapping components
x <- create_ordered_data(100, k = 5, sd1 = 2)
plot(x, col = attr(x, "id"))


## introduce anti-Robinson violations (a non-zero y value)
x <- create_ordered_data(100, k = 5, sd1 = 2, sd2 = 5)
plot(x, col = attr(x, "id"))


## circular path (has always violations)
x <- create_ordered_data(100, k = 5, path = "circular", sd1 = 2)
plot(x, col = attr(x, "id"))


## circular path (with more violations violations)
x <- create_ordered_data(100, k = 5, path = "circular", sd1 = 2, sd2 = 1)
plot(x, col = attr(x, "id"))


## Gaussian mixture with 3 clusters of different size
x <- create_mixture_data(1000, k = 3, size = c(10, 5, 1))
plot(x, asp = 1, col = attr(x, "id") + 1)


## add outliers (id = 0 is shown in black)
x <- create_mixture_data(1000, k = 3, size = c(10, 5, 1), outliers = 5)
plot(x, asp = 1, col = attr(x, "id") + 1)
```
