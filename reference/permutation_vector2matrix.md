# Conversion Between Permutation Vector and Permutation Matrix

Converts between permutation vectors and matrices.

## Usage

``` r
permutation_vector2matrix(x)

permutation_matrix2vector(x)
```

## Arguments

- x:

  A permutation vector (any object that can be converted into a
  permutation vector, e.g., a integer vector or a `hclust` object) or a
  matrix representing a permutation. Arguments are checked.

## Value

- `permutation_vector2matrix()`: returns a permutation matrix.

- `permutation_matrix2vector()`: returns the permutation as a integer
  vector.

## See also

Other permutation:
[`find_order()`](https://michael.hahsler.net/seriation/reference/find_order.md),
[`get_hclust()`](https://michael.hahsler.net/seriation/reference/get_hclust.md),
[`get_order()`](https://michael.hahsler.net/seriation/reference/get_order.md),
[`permute()`](https://michael.hahsler.net/seriation/reference/permute.md),
[`reorder.hclust()`](https://michael.hahsler.net/seriation/reference/reorder.hclust.md),
[`ser_dist()`](https://michael.hahsler.net/seriation/reference/ser_dist.md),
[`ser_permutation()`](https://michael.hahsler.net/seriation/reference/ser_permutation.md),
[`ser_permutation_vector()`](https://michael.hahsler.net/seriation/reference/ser_permutation_vector.md)

## Author

Michael Hahsler

## Examples

``` r
## create a random permutation vector
pv <- structure(sample(5), names = paste0("X", 1:5))
pv
#> X1 X2 X3 X4 X5 
#>  2  5  3  4  1 

## convert into a permutation matrix
pm <- permutation_vector2matrix(pv)
pm
#>    X1 X2 X3 X4 X5
#> X1  0  1  0  0  0
#> X2  0  0  0  0  1
#> X3  0  0  1  0  0
#> X4  0  0  0  1  0
#> X5  1  0  0  0  0

## convert back
permutation_matrix2vector(pm)
#> X1 X2 X3 X4 X5 
#>  2  5  3  4  1 
```
