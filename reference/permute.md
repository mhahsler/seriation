# Permute the Order in Various Objects

Provides the generic function and methods for permuting the order of
various objects including vectors, lists, dendrograms (also `hclust`
objects), the order of observations in a `dist` object, the rows and
columns of a matrix or data.frame, and all dimensions of an array given
a suitable
[ser_permutation](https://michael.hahsler.net/seriation/reference/ser_permutation.md)
object.

## Usage

``` r
permute(x, order, ...)

# S3 method for class 'array'
permute(x, order, margin = NULL, ...)

# S3 method for class 'matrix'
permute(x, order, margin = NULL, ...)

# S3 method for class 'data.frame'
permute(x, order, margin = NULL, ...)

# S3 method for class 'table'
permute(x, order, margin = NULL, ...)

# S3 method for class 'numeric'
permute(x, order, ...)

# S3 method for class 'character'
permute(x, order, ...)

# S3 method for class 'list'
permute(x, order, ...)

# S3 method for class 'dist'
permute(x, order, ...)

# S3 method for class 'dendrogram'
permute(x, order, dist = NULL, ...)

# S3 method for class 'hclust'
permute(x, order, dist = NULL, ...)
```

## Arguments

- x:

  an object (a list, a vector, a `dist` object, a matrix, an array or
  any other object which provides `dim` and standard subsetting with
  `"["`).

- order:

  an object of class
  [ser_permutation](https://michael.hahsler.net/seriation/reference/ser_permutation.md)
  which contains suitable permutation vectors for `x`. Alternatively, a
  character string with the name of a seriation method appropriate for
  `x` can be specified (see
  [`seriate()`](https://michael.hahsler.net/seriation/reference/seriate.md)).
  This will perform seriation and permute `x`. The value `TRUE` will
  permute using the default seriation method.

- ...:

  if `order` is the name of a seriation method, then additional
  arguments are passed on to
  [`seriate()`](https://michael.hahsler.net/seriation/reference/seriate.md).

- margin:

  specifies the dimensions to be permuted as a vector with dimension
  indices. If `NULL`, `order` needs to contain a permutation for all
  dimensions. If a single margin is specified, then `order` can also
  contain a single permutation vector. `margin` are ignored.

- dist:

  the distance matrix used to create the dendrogram. Only needed if
  order is the name of a seriation method.

## Value

A permuted object of the same class as `x`.

## Details

The permutation vectors in
[ser_permutation](https://michael.hahsler.net/seriation/reference/ser_permutation.md)
are suitable if the number of permutation vectors matches the number of
dimensions of `x` and if the length of each permutation vector has the
same length as the corresponding dimension of `x`.

For 1-dimensional/1-mode data (list, vector, `dist`), `order` can also
be a single permutation vector of class
[ser_permutation_vector](https://michael.hahsler.net/seriation/reference/ser_permutation_vector.md)
or data which can be automatically coerced to this class (e.g. a numeric
vector).

For `dendrogram` and `hclust`, subtrees are rotated to represent the
order best possible. If the order is not achieved perfectly then the
user is warned. See also
[`reorder.hclust()`](https://michael.hahsler.net/seriation/reference/reorder.hclust.md)
for reordering `hclust` objects.

## See also

Other permutation:
[`get_order()`](https://michael.hahsler.net/seriation/reference/get_order.md),
[`permutation_vector2matrix()`](https://michael.hahsler.net/seriation/reference/permutation_vector2matrix.md),
[`reorder.hclust()`](https://michael.hahsler.net/seriation/reference/reorder.hclust.md),
[`ser_dist()`](https://michael.hahsler.net/seriation/reference/ser_dist.md),
[`ser_permutation()`](https://michael.hahsler.net/seriation/reference/ser_permutation.md),
[`ser_permutation_vector()`](https://michael.hahsler.net/seriation/reference/ser_permutation_vector.md)

## Author

Michael Hahsler

## Examples

``` r
# List data types for permute
methods("permute")
#>  [1] permute.array*      permute.character*  permute.data.frame*
#>  [4] permute.default*    permute.dendrogram* permute.dist*      
#>  [7] permute.hclust*     permute.list*       permute.matrix*    
#> [10] permute.numeric*    permute.table*     
#> see '?methods' for accessing help and source code

# Permute matrix
m <- matrix(rnorm(10), 5, 2, dimnames = list(1:5, LETTERS[1:2]))
m
#>             A          B
#> 1  0.53594546 -0.6548417
#> 2  0.55222915  1.8208911
#> 3 -0.12658256 -0.8098222
#> 4  0.02289334  0.1094606
#> 5 -0.60641884  0.5118864

# Permute rows and columns
o <- ser_permutation(5:1, 2:1)
o
#> object of class ‘ser_permutation’, ‘list’
#> contains permutation vectors for 2-mode data
#> 
#>   vector length seriation method
#> 1             5          unknown
#> 2             2          unknown

permute(m, o)
#>            B           A
#> 5  0.5118864 -0.60641884
#> 4  0.1094606  0.02289334
#> 3 -0.8098222 -0.12658256
#> 2  1.8208911  0.55222915
#> 1 -0.6548417  0.53594546

## permute only columns
permute(m, o, margin = 2)
#>            B           A
#> 1 -0.6548417  0.53594546
#> 2  1.8208911  0.55222915
#> 3 -0.8098222 -0.12658256
#> 4  0.1094606  0.02289334
#> 5  0.5118864 -0.60641884

## permute using PCA seriation
permute(m, "PCA")
#>             A          B
#> 2  0.55222915  1.8208911
#> 5 -0.60641884  0.5118864
#> 4  0.02289334  0.1094606
#> 1  0.53594546 -0.6548417
#> 3 -0.12658256 -0.8098222

## permute only rows using PCA
permute(m, "PCA", margin = 1)
#>             A          B
#> 2  0.55222915  1.8208911
#> 5 -0.60641884  0.5118864
#> 4  0.02289334  0.1094606
#> 1  0.53594546 -0.6548417
#> 3 -0.12658256 -0.8098222

# Permute data.frames using heatmap seriation (= hierarchical
#  clustering + optimal leaf ordering)
df <- as.data.frame(m)
permute(df, "Heatmap")
#>             A          B
#> 2  0.55222915  1.8208911
#> 5 -0.60641884  0.5118864
#> 4  0.02289334  0.1094606
#> 1  0.53594546 -0.6548417
#> 3 -0.12658256 -0.8098222

# Permute objects in a dist object
d <- dist(m)
d
#>           1         2         3         4
#> 2 2.4757863                              
#> 3 0.6804134 2.7168802                    
#> 4 0.9205327 1.7914214 0.9313560          
#> 5 1.6328658 1.7481300 1.4061140 0.7469809

permute(d, c(3, 2, 1, 4, 5))
#>           3         2         1         4
#> 2 2.7168802                              
#> 1 0.6804134 2.4757863                    
#> 4 0.9313560 1.7914214 0.9205327          
#> 5 1.4061140 1.7481300 1.6328658 0.7469809

permute(d, "Spectral")
#>           3         1         4         5
#> 1 0.6804134                              
#> 4 0.9313560 0.9205327                    
#> 5 1.4061140 1.6328658 0.7469809          
#> 2 2.7168802 2.4757863 1.7914214 1.7481300

# Permute a list
l <- list(a = 1:5, b = letters[1:3], c = 0)
l
#> $a
#> [1] 1 2 3 4 5
#> 
#> $b
#> [1] "a" "b" "c"
#> 
#> $c
#> [1] 0
#> 

permute(l, c(2, 3, 1))
#> $c
#> [1] 0
#> 
#> $a
#> [1] 1 2 3 4 5
#> 
#> $b
#> [1] "a" "b" "c"
#> 

# Permute to reorder dendrogram (see also reorder.hclust)
hc <- hclust(d)
plot(hc)


plot(permute(hc, 5:1))
#> Warning: Dendrogram cannot be perfectly reordered! Using best approximation.


plot(permute(hc, "OLO", dist = d))

plot(permute(hc, "GW", dist = d))
plot(permute(hc, "MDS", dist = d))

plot(permute(hc, "TSP", dist = d))
```
