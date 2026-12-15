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
  permute using the default seriation method. See
  [`find_order()`](https://michael.hahsler.net/seriation/reference/find_order.md)
  for all options.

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
[`find_order()`](https://michael.hahsler.net/seriation/reference/find_order.md),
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
#>            A           B
#> 1 -0.1092200  0.35450366
#> 2  1.7826079 -0.01762635
#> 3 -0.2434447 -1.05655032
#> 4 -1.5271070 -0.83891467
#> 5  0.4918344 -0.01262572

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
#>             B          A
#> 5 -0.01262572  0.4918344
#> 4 -0.83891467 -1.5271070
#> 3 -1.05655032 -0.2434447
#> 2 -0.01762635  1.7826079
#> 1  0.35450366 -0.1092200

## permute only columns
permute(m, o, margin = 2)
#>             B          A
#> 1  0.35450366 -0.1092200
#> 2 -0.01762635  1.7826079
#> 3 -1.05655032 -0.2434447
#> 4 -0.83891467 -1.5271070
#> 5 -0.01262572  0.4918344

## permute using PCA seriation
permute(m, "PCA")
#>            A           B
#> 4 -1.5271070 -0.83891467
#> 3 -0.2434447 -1.05655032
#> 1 -0.1092200  0.35450366
#> 5  0.4918344 -0.01262572
#> 2  1.7826079 -0.01762635

## permute only rows using PCA
permute(m, "PCA", margin = 1)
#>            A           B
#> 4 -1.5271070 -0.83891467
#> 3 -0.2434447 -1.05655032
#> 1 -0.1092200  0.35450366
#> 5  0.4918344 -0.01262572
#> 2  1.7826079 -0.01762635

# Permute data.frames using heatmap seriation (= hierarchical
#  clustering + optimal leaf ordering)
df <- as.data.frame(m)
permute(df, "Heatmap")
#>            A           B
#> 4 -1.5271070 -0.83891467
#> 3 -0.2434447 -1.05655032
#> 1 -0.1092200  0.35450366
#> 5  0.4918344 -0.01262572
#> 2  1.7826079 -0.01762635

# Permute objects in a dist object
d <- dist(m)
d
#>           1         2         3         4
#> 2 1.9280803                              
#> 3 1.4174236 2.2768953                    
#> 4 1.8532811 3.4100920 1.3019809          
#> 5 0.7043084 1.2907832 1.2768766 2.1814852

permute(d, c(3, 2, 1, 4, 5))
#>           3         2         1         4
#> 2 2.2768953                              
#> 1 1.4174236 1.9280803                    
#> 4 1.3019809 3.4100920 1.8532811          
#> 5 1.2768766 1.2907832 0.7043084 2.1814852

permute(d, "Spectral")
#>           2         5         1         3
#> 5 1.2907832                              
#> 1 1.9280803 0.7043084                    
#> 3 2.2768953 1.2768766 1.4174236          
#> 4 3.4100920 2.1814852 1.8532811 1.3019809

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
