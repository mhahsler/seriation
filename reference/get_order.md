# Extracting Order Information from a Permutation Object

Method to get the order information from an object of class
[ser_permutation](https://michael.hahsler.net/seriation/reference/ser_permutation.md)
or
[ser_permutation_vector](https://michael.hahsler.net/seriation/reference/ser_permutation_vector.md).
Order information can be extracted as a permutation vector, a vector
containing each object's rank or a permutation matrix.

## Usage

``` r
get_order(x, ...)

# S3 method for class 'ser_permutation_vector'
get_order(x, ...)

# S3 method for class 'ser_permutation'
get_order(x, dim = 1, ...)

# S3 method for class 'list'
get_order(x, dim = 1, ...)

# S3 method for class 'plot_order'
get_order(x, dim = 1, ...)

# S3 method for class 'reordered_cluster_dissimilarity_matrix'
get_order(x, dim = 1, ...)

# S3 method for class 'hclust'
get_order(x, ...)

# S3 method for class 'dendrogram'
get_order(x, ...)

# S3 method for class 'integer'
get_order(x, ...)

# S3 method for class 'numeric'
get_order(x, ...)

get_rank(x, ...)

get_permutation_matrix(x, ...)
```

## Arguments

- x:

  an object of class
  [ser_permutation](https://michael.hahsler.net/seriation/reference/ser_permutation.md)
  or
  [ser_permutation_vector](https://michael.hahsler.net/seriation/reference/ser_permutation_vector.md).
  `get_order()` also works for the results of the plot functions
  [`order_plot()`](https://michael.hahsler.net/seriation/reference/order_plot.md),
  [`profile_plot()`](https://michael.hahsler.net/seriation/reference/profile_plot.md)
  and
  [`dissplot()`](https://michael.hahsler.net/seriation/reference/dissplot.md)
  and returns the order that was used.

- ...:

  further arguments are ignored for `get_order()`. For `get_rank()` and
  for `get_permutation_matrix()` the additional arguments are passed on
  to `get_order()` (e.g., as `dim`).

- dim:

  order information for which dimension should be returned?

## Value

Returns an integer permutation vector/a permutation matrix.

## Details

`get_order()` returns the permutation as an integer vector which
arranges the objects in the seriation order. That is, a vector with the
index of the first, second, \\..., n\\-th object in the order defined by
the permutation. These permutation vectors can directly be used to
reorder objects using subsetting with `"["`. *Note:* In seriation we
usually use these order-based permutation vectors. **Note on names:**
While R's [`order()`](https://rdrr.io/r/base/order.html) returns an
unnamed vector, `get_order()` returns names (if available). The names
are the object label corresponding to the index at that position.
Therefore, the names in the order are in the order after the
permutation.

`get_rank()` returns the seriation as an integer vector containing the
rank/position for each objects after the permutation is applied. That
is, a vector with the position of the first, second, \\..., n\\-th
object after permutation. Note: Use
[`order()`](https://rdrr.io/r/base/order.html) to convert ranks back to
an order.

`get_permutation_matrix()` returns a \\n \times n\\ permutation matrix.

## See also

Other permutation:
[`find_order()`](https://michael.hahsler.net/seriation/reference/find_order.md),
[`get_hclust()`](https://michael.hahsler.net/seriation/reference/get_hclust.md),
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
## create a random ser_permutation_vector
## Note that ser_permutation_vector is a single permutation vector
x <- structure(1:10, names = paste0("X", 1:10))
o <- sample(x)
o
#>  X3  X1  X7 X10  X4  X6  X8  X5  X2  X9 
#>   3   1   7  10   4   6   8   5   2   9 

p <- ser_permutation_vector(o)
p
#> object of class ‘ser_permutation_vector’, ‘integer’
#> contains a permutation vector of length 10
#> used seriation method: 'unknown'

get_order(p)
#>  X3  X1  X7 X10  X4  X6  X8  X5  X2  X9 
#>   3   1   7  10   4   6   8   5   2   9 
get_rank(p)
#>  X1  X2  X3  X4  X5  X6  X7  X8  X9 X10 
#>   2   9   1   5   8   6   3   7  10   4 
get_permutation_matrix(p)
#>     X3 X1 X7 X10 X4 X6 X8 X5 X2 X9
#> X3   0  0  1   0  0  0  0  0  0  0
#> X1   1  0  0   0  0  0  0  0  0  0
#> X7   0  0  0   0  0  0  1  0  0  0
#> X10  0  0  0   0  0  0  0  0  0  1
#> X4   0  0  0   1  0  0  0  0  0  0
#> X6   0  0  0   0  0  1  0  0  0  0
#> X8   0  0  0   0  0  0  0  1  0  0
#> X5   0  0  0   0  1  0  0  0  0  0
#> X2   0  1  0   0  0  0  0  0  0  0
#> X9   0  0  0   0  0  0  0  0  1  0

## reorder objects using subsetting, the provided permute function or by
## multiplying the with the permutation matrix. We use here
x[get_order(p)]
#>  X3  X1  X7 X10  X4  X6  X8  X5  X2  X9 
#>   3   1   7  10   4   6   8   5   2   9 
permute(x, p)
#>  X3  X1  X7 X10  X4  X6  X8  X5  X2  X9 
#>   3   1   7  10   4   6   8   5   2   9 
drop(get_permutation_matrix(p) %*%  x)
#>  X3  X1  X7 X10  X4  X6  X8  X5  X2  X9 
#>   3   1   7  10   4   6   8   5   2   9 

## ser_permutation contains one permutation vector for each dimension
p2 <- ser_permutation(p, sample(5))
p2
#> object of class ‘ser_permutation’, ‘list’
#> contains permutation vectors for 2-mode data
#> 
#>   vector length seriation method
#> 1            10          unknown
#> 2             5          unknown

get_order(p2, dim = 2)
#> [1] 1 3 5 2 4
get_rank(p2, dim = 2)
#> [1] 1 4 2 5 3
get_permutation_matrix(p2, dim = 2)
#>      [,1] [,2] [,3] [,4] [,5]
#> [1,]    1    0    0    0    0
#> [2,]    0    0    1    0    0
#> [3,]    0    0    0    0    1
#> [4,]    0    1    0    0    0
#> [5,]    0    0    0    1    0
```
