# Find or Create a Seriation Order

Converts the `order` argument used by plotting and permutation functions
(e.g.,
[`pimage()`](https://michael.hahsler.net/seriation/reference/pimage.md),
[`permute()`](https://michael.hahsler.net/seriation/reference/permute.md),
[`profile_plot()`](https://michael.hahsler.net/seriation/reference/profile_plot.md),
[`order_plot()`](https://michael.hahsler.net/seriation/reference/order_plot.md),
and
[`dissplot()`](https://michael.hahsler.net/seriation/reference/dissplot.md))
into a
[ser_permutation](https://michael.hahsler.net/seriation/reference/ser_permutation.md)
object. The argument can be a ready-made order or a specification of how
to create one by seriation.

## Usage

``` r
find_order(x, order, ...)
```

## Arguments

- x:

  the object to be ordered (e.g., a `dist` object or a matrix).

- order:

  the order specification described in the Details section.

- ...:

  if `order` is `TRUE` or the name of a seriation method, then
  additional arguments are passed on to
  [`seriate()`](https://michael.hahsler.net/seriation/reference/seriate.md).
  Otherwise, they are ignored.

## Value

An object of class
[ser_permutation](https://michael.hahsler.net/seriation/reference/ser_permutation.md).

## Details

`order` can be:

- `FALSE`: no reordering (the identity permutation).

- `TRUE`: seriation with the default seriation method for the type of
  `x`.

- A character string with the name of a seriation method appropriate for
  `x` (see
  [`list_seriation_methods()`](https://michael.hahsler.net/seriation/reference/registry_for_seriation_methods.md)).
  Additional arguments in `...` are passed on to
  [`seriate()`](https://michael.hahsler.net/seriation/reference/seriate.md)
  (e.g., `control`).

- A function that is called with `x` as its only argument and returns an
  order, e.g., a
  [ser_permutation](https://michael.hahsler.net/seriation/reference/ser_permutation.md),
  a
  [ser_permutation_vector](https://michael.hahsler.net/seriation/reference/ser_permutation_vector.md)
  or an integer vector. This is a convenient way to use a seriation
  method with parameters, e.g.,
  `function(d) seriate(d, "MST", control = list(start = "largest_distance_lower_id"))`
  or
  `\(d) seriate(d, "MST", control = list(start = "largest_distance_lower_id"))`.

- An existing order: an object of class
  [ser_permutation](https://michael.hahsler.net/seriation/reference/ser_permutation.md),
  [ser_permutation_vector](https://michael.hahsler.net/seriation/reference/ser_permutation_vector.md),
  or any data that can be coerced to these classes (e.g., an integer
  vector). A list with an element `order` (e.g., the value returned by
  [`VAT()`](https://michael.hahsler.net/seriation/reference/VAT.md),
  [`profile_plot()`](https://michael.hahsler.net/seriation/reference/profile_plot.md)
  or
  [`order_plot()`](https://michael.hahsler.net/seriation/reference/order_plot.md))
  is also accepted and its `order` element is used. If the list also has
  an element `weight` (the weights of the sampled objects, see
  [sample_methods](https://michael.hahsler.net/seriation/reference/sample_methods.md)),
  then the plotting functions that support weights
  ([`pimage()`](https://michael.hahsler.net/seriation/reference/pimage.md),
  [`order_plot()`](https://michael.hahsler.net/seriation/reference/order_plot.md)
  and
  [`profile_plot()`](https://michael.hahsler.net/seriation/reference/profile_plot.md))
  use them to draw the objects with a size proportional to their weight
  (for
  [`pimage()`](https://michael.hahsler.net/seriation/reference/pimage.md)
  the objects need to be the sampled objects, e.g., the `dist` object
  returned by
  [`VAT()`](https://michael.hahsler.net/seriation/reference/VAT.md) in
  `dist`). If the list also has an element `sample` (the objects used,
  e.g., from
  [`VAT()`](https://michael.hahsler.net/seriation/reference/VAT.md) with
  sampling) and `x` contains all objects, then
  [`order_plot()`](https://michael.hahsler.net/seriation/reference/order_plot.md)
  and
  [`profile_plot()`](https://michael.hahsler.net/seriation/reference/profile_plot.md)
  use this sample, so `order_plot(x, order = VAT(x, sample = 50))` shows
  the sampled objects. `find_order()` itself only returns the order.

## See also

Other permutation:
[`get_hclust()`](https://michael.hahsler.net/seriation/reference/get_hclust.md),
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
d <- dist(matrix(rnorm(40), ncol = 2))

# identity, default method and a named method
find_order(d, FALSE)
#> object of class ‘ser_permutation’, ‘list’
#> contains permutation vectors for 1-mode data
#> 
#>   vector length seriation method
#> 1            20         Identity
find_order(d, TRUE)
#> object of class ‘ser_permutation’, ‘list’
#> contains permutation vectors for 1-mode data
#> 
#>   vector length seriation method
#> 1            20         Spectral
find_order(d, "OLO_single")
#> object of class ‘ser_permutation’, ‘list’
#> contains permutation vectors for 1-mode data
#> 
#>   vector length seriation method
#> 1            20       OLO_single

# a method with parameters passed on to seriate()
find_order(d, "MST", control = list(start = 1))
#> object of class ‘ser_permutation’, ‘list’
#> contains permutation vectors for 1-mode data
#> 
#>   vector length seriation method
#> 1            20              MST

# a function
find_order(d, \(d) seriate(d, "MST", 
                     control = list(start = "largest_distance_lower_id")))
#> object of class ‘ser_permutation’, ‘list’
#> contains permutation vectors for 1-mode data
#> 
#>   vector length seriation method
#> 1            20              MST

# an existing order
find_order(d, sample(20))
#> object of class ‘ser_permutation’, ‘list’
#> contains permutation vectors for 1-mode data
#> 
#>   vector length seriation method
#> 1            20          unknown
```
