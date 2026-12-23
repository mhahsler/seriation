# Register Seriation Based on OPTICS

Use ordering points to identify the clustering structure (OPTICS) for
[`seriate()`](https://michael.hahsler.net/seriation/reference/seriate.md).

## Usage

``` r
register_optics()
```

## Value

Nothing. (The registered method returns an
[hclust](https://rdrr.io/r/stats/hclust.html) object when
[`seriate()`](https://michael.hahsler.net/seriation/reference/seriate.md)
is used.)

## Details

Registers the method `"optics"` for
[`seriate()`](https://michael.hahsler.net/seriation/reference/seriate.md).
This method applies the OPTICS ordering algorithm implemented in
[`dbscan::optics()`](https://michael.hahsler.net/dbscan/reference/optics.html)
to create an ordering.

The method returns the complete hierarchy represented by the OPTICS
reachability plot as an [hclust](https://rdrr.io/r/stats/hclust.html)
object (the leaf order of the hierarchy is the OPTICS order), not only
the order. The [hclust](https://rdrr.io/r/stats/hclust.html) object is
stored in the seriation result like for the hierarchical clustering
methods (e.g., `"HC"`) and can be used to plot a dendrogram or to cut
the tree. For a result `o` of
[`seriate()`](https://michael.hahsler.net/seriation/reference/seriate.md),
the object is available as `o[[1]]` (see
[ser_permutation_vector](https://michael.hahsler.net/seriation/reference/ser_permutation_vector.md))
and `get_order(o)` returns the order.

If the OPTICS reachability order cannot be converted to an
[hclust](https://rdrr.io/r/stats/hclust.html) object (e.g., because of
infinite reachability distances for a finite `eps`), only the order is
returned.

The distance of each object to the closest earlier object in the order
can be shown with
[`profile_plot()`](https://michael.hahsler.net/seriation/reference/profile_plot.md).
For the `"MST"` order with
`control = list(start = 1L, ties = "lower_id")` it is the same as the
OPTICS reachability plot with `minPts = 2`.

**Note:** Package dbscan needs to be installed.

## References

Mihael Ankerst, Markus M. Breunig, Hans-Peter Kriegel, Joerg Sander
(1999). OPTICS: Ordering Points To Identify the Clustering Structure.
*ACM SIGMOD international conference on Management of data,* ACM Press,
pp. 49-60.
[doi:10.1145/304181.304187](https://doi.org/10.1145/304181.304187)

## See also

[`dbscan::optics()`](https://michael.hahsler.net/dbscan/reference/optics.html).

Other seriation:
[`register_DendSer()`](https://michael.hahsler.net/seriation/reference/register_DendSer.md),
[`register_GA()`](https://michael.hahsler.net/seriation/reference/register_GA.md),
[`register_smacof()`](https://michael.hahsler.net/seriation/reference/register_smacof.md),
[`register_tsne()`](https://michael.hahsler.net/seriation/reference/register_tsne.md),
[`register_umap()`](https://michael.hahsler.net/seriation/reference/register_umap.md),
[`register_vegan()`](https://michael.hahsler.net/seriation/reference/register_vegan.md),
[`registry_for_seriation_methods`](https://michael.hahsler.net/seriation/reference/registry_for_seriation_methods.md),
[`seriate()`](https://michael.hahsler.net/seriation/reference/seriate.md),
[`seriate_best()`](https://michael.hahsler.net/seriation/reference/seriate_best.md)

## Examples

``` r

if (FALSE) { # \dontrun{
register_optics()
get_seriation_method("dist", "optics")

data(Wood)

d <- dist(Wood)
o <- seriate(d, method = "optics", minPts = 10)
pimage(d, o)

# plot the order's dendrogram 
plot(o[[1]])

# construct a optics order manually fast without calculating a 
# distance matrix and using a k-d tree and use it to reorder rows

o <- dbscan::optics(Wood)
o

pimage(permute(Wood, order = o, margin = 1))
} # }
```
