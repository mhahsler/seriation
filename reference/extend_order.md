# Extend the Order of a Sample to All Objects

Scale seriation algorithms by extending a seriation order for a small
sample to the original data points.

## Usage

``` r
extend_order(
  x,
  order,
  sample = NULL,
  method = c("seriate", "distance"),
  seriation_method = NULL,
  control = NULL,
  dist_measure = "euclidean",
  chunk_size = 1000L
)
```

## Arguments

- x:

  the data (a matrix or data.frame) or a
  [dist](https://rdrr.io/r/stats/dist.html) object with the distances
  between all `n` objects.

- order:

  the order of the sampled objects. It can be the result of a plot
  function that used a sample (see
  [`order_plot()`](https://michael.hahsler.net/seriation/reference/order_plot.md),
  [`profile_plot()`](https://michael.hahsler.net/seriation/reference/profile_plot.md)
  and
  [plot_order](https://michael.hahsler.net/seriation/reference/plot_order.md)),
  then the sample is taken from the result and `sample` is not needed.
  Otherwise, it is an existing order of the sampled objects (e.g., a
  [ser_permutation](https://michael.hahsler.net/seriation/reference/ser_permutation.md),
  a
  [ser_permutation_vector](https://michael.hahsler.net/seriation/reference/ser_permutation_vector.md)
  or an integer vector with the order of the sampled objects, see
  [`find_order()`](https://michael.hahsler.net/seriation/reference/find_order.md)).

- sample:

  the rows of `x` that are the sampled objects (e.g., the result of a
  sampling function in
  [sample_methods](https://michael.hahsler.net/seriation/reference/sample_methods.md))
  in the same order as the objects in `order` before it is applied. So
  `sample[order]` are the sampled objects in the order. Not needed if
  `order` contains the sample.

- method:

  how the objects assigned to the same representative are ordered:
  `"seriate"` or `"distance"` (see Details).

- seriation_method:

  the seriation method used for the groups for `method = "seriate"` (see
  [`list_seriation_methods()`](https://michael.hahsler.net/seriation/reference/registry_for_seriation_methods.md)
  for methods for `dist` objects). The default `NULL` uses the seriation
  method of `order` if it is known and available for `dist` objects.
  Otherwise, a warning is given and `"TSP"` is used.

- control:

  a list with control parameters for the seriation method used for the
  groups. For `"TSP"`, it contains the parameters of the TSP solver (see
  the `control` argument of the `"TSP"` method in
  [`seriate()`](https://michael.hahsler.net/seriation/reference/seriate.md);
  e.g., `list(method = "two_opt")`).

- dist_measure:

  the distance measure for the data in `x`: the name of a measure for
  [`stats::dist()`](https://rdrr.io/r/stats/dist.html) or a function
  that takes the data and returns a
  [dist](https://rdrr.io/r/stats/dist.html) object (not used for a
  `dist` object in `x`). A [dist](https://rdrr.io/r/stats/dist.html)
  object with the distances between all objects of the data can also be
  supplied.

- chunk_size:

  the distances between the sampled objects and all other objects are
  calculated for chunks of this many objects to limit the memory needed.

## Value

a
[ser_permutation](https://michael.hahsler.net/seriation/reference/ser_permutation.md)
(like the result of
[`seriate()`](https://michael.hahsler.net/seriation/reference/seriate.md))
with the order of all `n` objects. The seriation method (see
[`get_method()`](https://michael.hahsler.net/seriation/reference/ser_permutation_vector.md))
is the method of the order of the sample followed by the extension
method and the seriation method used for the groups, e.g.,
`"GW (extended: distance)"`, `"GW (extended: GW/seriate)"` or
`"GW (extended: TSP/seriate)"`. If the method of the order of the sample
is not known, it is, e.g., `"extended: TSP/seriate"`. The permutation
vector has the attribute `representative` with the row of `x` of the
representative of each object (in the original order of the objects).

## Details

Seriation algorithms do not scale well with problem size typically
needing \\O(n^2)\\ space for the distance matrix and \\O(n^3)\\ time.
This practically limits the use to 100s to the low 1000s of points.

For large data sets, we can seriate a sample of the objects (see
[sample_methods](https://michael.hahsler.net/seriation/reference/sample_methods.md)).
`extend_order()` extends the order of the sampled objects to all
objects. Each object is assigned to its closest sampled object (the
representative) and is placed in the order next to its representative.
The result is a seriation of all objects that avoids needing a complete
distance matrix in memory and reduced time.

### Assignment to representative

- For a `dist` input, the distances are taken from the matrix. For a
  data `matrix`, they come from `dist_measure` (default "euclidean") and
  are computed in chunks of `chunk_size` objects against the sample
  only.

- Each object goes to its closest sampled object. Ties go to the first
  one in the order, and sampled objects represent themselves.

### Order in group

There are two implemented methods to order the objects within a group
when adding them to the overall order:

- `"distance"` sorts the objects by their distance to the
  representative, starting with the representative. This is very fast
  and needs no seriation, but it ignores the direction of the objects
  relative to the representative. The objects of a group form a spike
  going away from the representative and the transition to the next
  group can be a long jump.

- `"seriate"` **(default)** seriates the objects in each group
  (including the representative) individually using the method used for
  the representatives in `order` or the method specified as
  `seriation_method`. The order of a group is reversed if this makes the
  transition from the previous group shorter (the first group is
  oriented towards the representative of the second group). The
  seriation of a group is expensive for large groups, so the sample
  should be large enough to create small groups, and using a faster
  seriation method is recommended.

  **End points for TSP:** If the seriation method is `"TSP"`, the first
  and last object of each group are fixed as the centers of the previous
  and next group representatives. This usually creates shorter paths
  than seriating the groups individually.

## See also

Other sampling:
[`sample_methods`](https://michael.hahsler.net/seriation/reference/sample_methods.md)

## Author

Michael Hahsler

## Examples

``` r
set.seed(1234)

# Three clusters of different density
x <- create_mixture_data(2000, k = 3, 
        size = c(10, 5, 1), sd = 3, outliers = 10)
plot(x, col = attr(x, "id") + 1)


# A manually sampled and seriated order can be extended. We specify here the
# extension seriation method as TSP. Profile plots scale to a large number of 
# objects.
s <- sample_mmrs(x, 100)
o_s <- seriate(dist(x[s, ]), "OLO_single")
profile_plot(x, order = o_s, sample = s)
#> Using a maximin random (MMRS) sample of 100 of 2000 objects. Use 'sample = NULL' to plot all objects.
abline(h = 10, col = "red")

# extend and add the extended profile to the plot
o_all_sample <- extend_order(x, o_s, sample = s, 
                             seriation_method = "GW_single")
o_all_sample
#> object of class ‘ser_permutation’, ‘list’
#> contains permutation vectors for 1-mode data
#> 
#>   vector length                         seriation method
#> 1          2000 OLO_single (extended: GW_single/seriate)
points(profile_values(x, o_all_sample), col = "gray", type = "h")


# The next examples use the build in sampling and seriation in the 
# plot methods.
o <- profile_plot(x, order = "GW_single", 
                  sample = \(x) sample_mmrs(x, 100))
#> Using a maximin random (MMRS) sample of 100 of 2000 objects. Use 'sample = NULL' to plot all objects.

o
#> profile_plot(): Order of the objects used for plotting
#>   objects in the order: 100
#>   seriation method:     GW_single
#>   distance measure:     euclidean
#>   sample:               100 of 2000 objects (maximin random (MMRS) sample)
#>   weights:              1 to 21.9 (represented objects per sampled object, total 2000)
#>   elements:             order, profile, sample, dist_measure, weight

# extend the order to all objects
o_all_seriate <- extend_order(x, o)
o_all_seriate
#> object of class ‘ser_permutation’, ‘list’
#> contains permutation vectors for 1-mode data
#> 
#>   vector length                        seriation method
#> 1          2000 GW_single (extended: GW_single/seriate)
profile_plot(x, order = o_all_seriate)


# just assign the objects assigned to each sampled object 
# (faster, but distances within groups is larger)
o_all_distance <- extend_order(x, o, method = "distance")
o_all_distance
#> object of class ‘ser_permutation’, ‘list’
#> contains permutation vectors for 1-mode data
#> 
#>   vector length               seriation method
#> 1          2000 GW_single (extended: distance)
profile_plot(x, order = o_all_distance)


# use TSP for the groups (fixes the end points of each group)
o_all_tsp <- extend_order(x, o, seriation_method = "TSP")
o_all_tsp
#> object of class ‘ser_permutation’, ‘list’
#> contains permutation vectors for 1-mode data
#> 
#>   vector length                  seriation method
#> 1          2000 GW_single (extended: TSP/seriate)
profile_plot(x, order = o_all_tsp)



# compare the length of the path through all objects (smaller is better)
# this is the sum of the profile plot values

c(seriate = sum(profile_values(x, o_all_seriate), na.rm = TRUE),
  distance = sum(profile_values(x, o_all_distance), na.rm = TRUE), 
  seriate_TSP = sum(profile_values(x, o_all_tsp), na.rm = TRUE),
  random = sum(profile_values(x, "Random"), na.rm = TRUE)
  )
#> Using a random sample of 1000 of 2000 objects. Use 'sample = NULL' to plot all objects.
#>     seriate    distance seriate_TSP      random 
#>    1280.873    2285.476    1104.259   11644.233 
  
```
