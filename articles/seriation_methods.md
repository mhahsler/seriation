# Seriation Methods implemented in the R package seriation

This document contains the seriation methods currently implemented in
the R package `seriation`. The methods are organized by methods for
distance matrices and data matrices.

This list was created for the following version of seriation:

``` r

library("seriation")
packageVersion('seriation')
```

    ## [1] '1.6.1'

Some additional methods need to be registered.

``` r

register_DendSer()
register_optics()
register_smacof()
register_GA()
register_tsne()
register_umap()
register_vegan()
```

Seriation methods on the data `x` can be used in

``` r

seriate(x, method = "Spectral", control = NULL, rep = 1L)
```

The list below shows what seriation criterion (if any) is optimized by
the method.

If the method uses randomization (see randomized below), then `rep` can
be used to run the algorithms several times and return the best
permutation.

Available control parameters can be passed on as a list using the
`control` argument.

The worst-case time complexity of each method is given in big O notation
for the default settings. Here, n is the number of objects (for
matrices, the larger of the number of rows and the number of columns).
Other symbols are names of control parameters or are explained in the
method description.

### Methods for dissimilarity data (dist)

Seriation methods for dissimilarity data reorder the set of objects in
the data. The methods fall into several groups based on the criteria
they try to optimize, constraints (like dendrograms), and the
algorithmic approach.

#### Dendrogram leaf order

These methods create a dendrogram using hierarchical clustering and then
derive the seriation order from the leaf order in the dendrogram. Leaf
reordering may be applied.

##### DendSer

Dendrogram seriation (Earle and Hurley, 2015).

**Details**

Uses heuristic dendrogram seriation to optimize for various criteria
(Earle and Hurley, 2015). The DendSer code has to be first registered
with
[`register_DendSer()`](https://michael.hahsler.net/seriation/reference/register_DendSer.md).
A detailed description can be found on the manual page for
[`register_DendSer()`](https://michael.hahsler.net/seriation/reference/register_DendSer.md).

**Properties**

- optimizes: N/A (specified criterion restricted by dendrogram)
- randomized: FALSE
- time complexity: `O(n^3)`
- registered by: register_DendSer()

**Control parameters**

|  | default | help |
|:---|:---|:---|
| h | NULL | an hclust object (optional) |
| method | “complete” | hclust linkage method |
| criterion | NULL | criterion to optimize the dendrogram for |
| DendSer_args | NULL | more arguments are passed on to DendSer (? DendSer) |
| verbose | FALSE | N/A |

------------------------------------------------------------------------

##### DendSer_ARc

Dendrogram seriation for Anti-Robinson form cost (Earle and Hurley,
2015).

**Properties**

- optimizes:
  [ARc](https://michael.hahsler.net/seriation/articles/seriation_criteria.html#arc)
  (Anti-Robinson form cost restricted by dendrogram)
- randomized: FALSE
- time complexity: `O(n^3)`
- registered by: register_DendSer()

**Control parameters**

|  | default | help |
|:---|:---|:---|
| h | NULL | an hclust object (optional) |
| method | “complete” | hclust linkage method |
| criterion | NULL | criterion to optimize the dendrogram for |
| DendSer_args | NULL | more arguments are passed on to DendSer (? DendSer) |
| verbose | FALSE | N/A |

------------------------------------------------------------------------

##### DendSer_BAR

Dendrogram seriation with BAR (Earle and Hurley, 2015).

**Properties**

- optimizes:
  [BAR](https://michael.hahsler.net/seriation/articles/seriation_criteria.html#bar)
  (banded anti-Robinson form restricted by dendrogram)
- randomized: FALSE
- time complexity: `O(n^3)`
- registered by: register_DendSer()

**Control parameters**

|  | default | help |
|:---|:---|:---|
| h | NULL | an hclust object (optional) |
| method | “complete” | hclust linkage method |
| criterion | NULL | criterion to optimize the dendrogram for |
| DendSer_args | NULL | more arguments are passed on to DendSer (? DendSer) |
| verbose | FALSE | N/A |

------------------------------------------------------------------------

##### DendSer_LPL

Dendrogram seriation for Lazy path length (Earle and Hurley, 2015).

**Properties**

- optimizes:
  [Lazy_path_length](https://michael.hahsler.net/seriation/articles/seriation_criteria.html#lazy_path_length)
  (restricted by dendrogram)
- randomized: FALSE
- time complexity: `O(n^3)`
- registered by: register_DendSer()

**Control parameters**

|  | default | help |
|:---|:---|:---|
| h | NULL | an hclust object (optional) |
| method | “complete” | hclust linkage method |
| criterion | NULL | criterion to optimize the dendrogram for |
| DendSer_args | NULL | more arguments are passed on to DendSer (? DendSer) |
| verbose | FALSE | N/A |

------------------------------------------------------------------------

##### DendSer_PL

Dendrogram seriation for Path length (Earle and Hurley, 2015).

**Properties**

- optimizes:
  [Path_length](https://michael.hahsler.net/seriation/articles/seriation_criteria.html#path_length)
  (restricted by dendrogram)
- randomized: FALSE
- time complexity: `O(n^3)`
- registered by: register_DendSer()

**Control parameters**

|  | default | help |
|:---|:---|:---|
| h | NULL | an hclust object (optional) |
| method | “complete” | hclust linkage method |
| criterion | NULL | criterion to optimize the dendrogram for |
| DendSer_args | NULL | more arguments are passed on to DendSer (? DendSer) |
| verbose | FALSE | N/A |

------------------------------------------------------------------------

##### GW

Using the order of the leaf nodes in a dendrogram obtained by
hierarchical clustering and reordered by the Gruvaeus and Wainer (1972)
heuristic

**Details**

Method `"GW"` and its shortcuts `"GW_single"`, `"GW_average"`,
`"GW_complete"` and `"GW_ward"` use an algorithm developed by Gruvaeus
and Wainer (1972) as implemented in
[`gclus::reorder.hclust()`](https://rdrr.io/pkg/gclus/man/hclust.html)
(Hurley, 2004). The clusters are ordered at each level so that the
objects at the edge of each cluster are adjacent to the nearest object
outside the cluster. The method produces a unique order.

The methods start with a dendrogram created by
[`hclust()`](https://rdrr.io/r/stats/hclust.html). As the `"linkage"`
element in the `control` list, a clustering method (default `"average"`)
can be specified. Alternatively, an `hclust` object can be supplied
using an element named `"hclust"`.

A dendrogram (binary tree) has 2^{n-1} internal nodes (subtrees) and the
same number of leaf orderings. That is, at each internal node, the left
and right subtree (or leaves) can be swapped or, in terms of a
dendrogram, be flipped. The leaf-node reordering heuristic tries to
minimize the Hamiltonian path length restricted by the dendrogram.

**Properties**

- optimizes:
  [Path_length](https://michael.hahsler.net/seriation/articles/seriation_criteria.html#path_length)
  (restricted by dendrogram)
- randomized: FALSE
- time complexity: `O(n^3)`

**Control parameters**

|         | default    | help                                   |
|:--------|:-----------|:---------------------------------------|
| hclust  | NULL       | a precomputed hclust object (optional) |
| linkage | “complete” | hclust method                          |

------------------------------------------------------------------------

##### GW_average

Using the order of the leaf nodes in a dendrogram obtained by
hierarchical clustering and reordered by the Gruvaeus and Wainer (1972)
heuristic (avg.link)

**Properties**

- optimizes:
  [Path_length](https://michael.hahsler.net/seriation/articles/seriation_criteria.html#path_length)
  (restricted by dendrogram)
- randomized: FALSE
- time complexity: `O(n^3)`

**Control parameters**

no parameters

------------------------------------------------------------------------

##### GW_complete

Using the order of the leaf nodes in a dendrogram obtained by
hierarchical clustering and reordered by the Gruvaeus and Wainer (1972)
heuristic (complete link)

**Properties**

- optimizes:
  [Path_length](https://michael.hahsler.net/seriation/articles/seriation_criteria.html#path_length)
  (restricted by dendrogram)
- randomized: FALSE
- time complexity: `O(n^3)`

**Control parameters**

no parameters

------------------------------------------------------------------------

##### GW_single

Using the order of the leaf nodes in a dendrogram obtained by
hierarchical clustering and reordered by the Gruvaeus and Wainer (1972)
heuristic (single link)

**Properties**

- optimizes:
  [Path_length](https://michael.hahsler.net/seriation/articles/seriation_criteria.html#path_length)
  (restricted by dendrogram)
- randomized: FALSE
- time complexity: `O(n^3)`

**Control parameters**

no parameters

------------------------------------------------------------------------

##### GW_ward

Using the order of the leaf nodes in a dendrogram obtained by
hierarchical clustering and reordered by the Gruvaeus and Wainer (1972)
heuristic (Ward’s method)

**Properties**

- optimizes:
  [Path_length](https://michael.hahsler.net/seriation/articles/seriation_criteria.html#path_length)
  (restricted by dendrogram)
- randomized: FALSE
- time complexity: `O(n^3)`

**Control parameters**

no parameters

------------------------------------------------------------------------

##### HC

Using the order of the leaf nodes in a dendrogram obtained by
hierarchical clustering

**Details**

Uses the order of the leaf nodes in a dendrogram obtained by
hierarchical clustering as a simple seriation technique. This method
applies hierarchical clustering
([`stats::hclust()`](https://rdrr.io/r/stats/hclust.html)) to `x`. The
clustering method can be given using a `"linkage"` element in the
`control` list. If omitted, the default `"complete"` is used. For
convenience, the other methods (`"HC_single"`, `"HC_complete"`,
`"HC_average"`, `"HC_ward"`) are provided as shortcuts.

**Properties**

- optimizes: N/A
- randomized: FALSE
- time complexity: `O(n^3)`

**Control parameters**

|         | default    | help                                   |
|:--------|:-----------|:---------------------------------------|
| hclust  | NULL       | a precomputed hclust object (optional) |
| linkage | “complete” | hclust method                          |

------------------------------------------------------------------------

##### HC_average

Using the order of the leaf nodes in a dendrogram obtained by
hierarchical clustering (avg. link).

**Properties**

- optimizes: N/A
- randomized: FALSE
- time complexity: `O(n^3)`

**Control parameters**

no parameters

------------------------------------------------------------------------

##### HC_complete

Using the order of the leaf nodes in a dendrogram obtained by
hierarchical clustering (complete link).

**Properties**

- optimizes: N/A
- randomized: FALSE
- time complexity: `O(n^3)`

**Control parameters**

no parameters

------------------------------------------------------------------------

##### HC_single

Using the order of the leaf nodes in a dendrogram obtained by
hierarchical clustering (single link)

**Properties**

- optimizes: N/A
- randomized: FALSE
- time complexity: `O(n^3)`

**Control parameters**

no parameters

------------------------------------------------------------------------

##### HC_ward

Using the order of the leaf nodes in a dendrogram obtained by
hierarchical clustering (Ward’s method).

**Properties**

- optimizes: N/A
- randomized: FALSE
- time complexity: `O(n^3)`

**Control parameters**

no parameters

------------------------------------------------------------------------

##### OLO

Using the order of the leaf nodes in a dendrogram obtained by
hierarchical clustering and reordered with optimal leaf ordering
(Bar-Joseph et al., 2001)

**Details**

The methods `"OLO"`, `"OLO_single"`, `"OLO_average"`, `"OLO_complete"`
and `"OLO_ward"` start with a dendrogram and produce an optimal leaf
ordering that minimizes the sum of the distances along the (Hamiltonian)
path connecting the leaves in the given order (Bar-Joseph et al., 2001).
The algorithm’s time complexity is O(n^3). Note that non-finite distance
values are not allowed.

**Properties**

- optimizes:
  [Path_length](https://michael.hahsler.net/seriation/articles/seriation_criteria.html#path_length)
  (restricted by dendrogram)
- randomized: FALSE
- time complexity: `O(n^3)`

**Control parameters**

|         | default    | help                                   |
|:--------|:-----------|:---------------------------------------|
| hclust  | NULL       | a precomputed hclust object (optional) |
| linkage | “complete” | hclust method                          |

------------------------------------------------------------------------

##### OLO_average

Using the order of the leaf nodes in a dendrogram obtained by
hierarchical clustering and reordered with optimal leaf ordering
(Bar-Joseph et al., 2001) (avg. link)

**Properties**

- optimizes:
  [Path_length](https://michael.hahsler.net/seriation/articles/seriation_criteria.html#path_length)
  (restricted by dendrogram)
- randomized: FALSE
- time complexity: `O(n^3)`

**Control parameters**

no parameters

------------------------------------------------------------------------

##### OLO_complete

Using the order of the leaf nodes in a dendrogram obtained by
hierarchical clustering and reordered with optimal leaf ordering
(Bar-Joseph et al., 2001) (complete link)

**Properties**

- optimizes:
  [Path_length](https://michael.hahsler.net/seriation/articles/seriation_criteria.html#path_length)
  (restricted by dendrogram)
- randomized: FALSE
- time complexity: `O(n^3)`

**Control parameters**

no parameters

------------------------------------------------------------------------

##### OLO_single

Using the order of the leaf nodes in a dendrogram obtained by
hierarchical clustering and reordered with optimal leaf ordering
(Bar-Joseph et al., 2001) (single link)

**Properties**

- optimizes:
  [Path_length](https://michael.hahsler.net/seriation/articles/seriation_criteria.html#path_length)
  (restricted by dendrogram)
- randomized: FALSE
- time complexity: `O(n^3)`

**Control parameters**

no parameters

------------------------------------------------------------------------

##### OLO_ward

Using the order of the leaf nodes in a dendrogram obtained by
hierarchical clustering and reordered with optimal leaf ordering
(Bar-Joseph et al., 2001) (Ward’s method)

**Properties**

- optimizes:
  [Path_length](https://michael.hahsler.net/seriation/articles/seriation_criteria.html#path_length)
  (restricted by dendrogram)
- randomized: FALSE
- time complexity: `O(n^3)`

**Control parameters**

no parameters

------------------------------------------------------------------------

#### Dimensionality reduction

Find a seriation order by reducing the dimensionality to 1 dimension.
This is typically done by minimizing a stress measure or the
reconstruction error.

##### MDS

Order along the 1D classical metric multidimensional scaling

**Details**

Orders along the 1D classical metric multidimensional scaling. `control`
parameters are passed on to
[`stats::cmdscale()`](https://rdrr.io/r/stats/cmdscale.html).

Note that dimensionality reduction to a single dimension is a very
difficult discrete optimization problem. For example, MDS algorithms
used for a single dimension tend to end up in local optima (see Maier
and De Leeuw, 2015). However, ordering along a single component of MDS
generally provides results that are good enough for applications like
visualization.

**Properties**

- optimizes:
  [MDS_stress](https://michael.hahsler.net/seriation/articles/seriation_criteria.html#mds_stress)
  (Euclidean distances)
- randomized: FALSE
- time complexity: `O(n^3)`

**Control parameters**

|  | default | help |
|:---|:---|:---|
| add | FALSE | make the distances Euclidean using an additive constant (see ? cmdscale) |

------------------------------------------------------------------------

##### MDS_angle

Order by the angular order in the 2D MDS projection space split by the
largest gap

**Details**

Finds a 2D configuration using MDS
([`stats::cmdscale()`](https://rdrr.io/r/stats/cmdscale.html)) to
approximate the eigenvectors of the covariance matrix in the original
data matrix. Orders by the angle in this space and splits the order by
the largest gap between adjacent angles. A similar method was used by
Friendly (2002) to order variables in correlation matrices by angles of
the first two eigenvectors.

**Properties**

- optimizes: N/A
- randomized: FALSE
- time complexity: `O(n^3)`

**Control parameters**

|  | default | help |
|:---|:---|:---|
| add | FALSE | make the distances Euclidean using an additive constant (see ? cmdscale) |

------------------------------------------------------------------------

##### isoMDS

Order along the 1D Kruskal’s non-metric multidimensional scaling

**Details**

Orders along the 1D Kruskal’s non-metric multidimensional scaling
(Kruskal, 1964). Package `vegan` provides optional methods. Call
[`register_vegan()`](https://michael.hahsler.net/seriation/reference/register_vegan.md)
to register `"monoMDS"` and `"metaMDS"`. `"monoMDS"` is an alternative
implementation, and `"metaMDS"` is a version that uses random restarts
for stability. `control` parameters are passed on to
[`MASS::isoMDS()`](https://rdrr.io/pkg/MASS/man/isoMDS.html),
[`vegan::monoMDS()`](https://vegandevs.github.io/vegan/reference/monoMDS.html)
or
[`vegan::metaMDS()`](https://vegandevs.github.io/vegan/reference/metaMDS.html).

**Properties**

- optimizes:
  [MDS_stress](https://michael.hahsler.net/seriation/articles/seriation_criteria.html#mds_stress)
  (with monotonic transformation)
- randomized: FALSE
- time complexity: `O(n^3 + n^2 * maxit)`

**Control parameters**

|       | default | help                                                    |
|:------|:--------|:--------------------------------------------------------|
| add   | 1e-09   | small constant to avoid 0 distances                     |
| maxit | 50      | maximum number of iterations                            |
| trace | FALSE   | trace optimization                                      |
| tol   | 0.001   | convergence tolerance                                   |
| p     | 2       | power for Minkowski distance in the configuration space |

------------------------------------------------------------------------

##### isomap

Isometric feature mapping ordination (Tenenbaum, 2000)

**Details**

Orders along the 1D isometric feature mapping (Tenenbaum, 2000). This
method is available after calling
[`register_vegan()`](https://michael.hahsler.net/seriation/reference/register_vegan.md).
`control` parameters are passed on to
[`vegan::isomap()`](https://vegandevs.github.io/vegan/reference/isomap.html).

**Properties**

- optimizes: N/A (Stress on shortest path distances)
- randomized: FALSE
- time complexity: `O(n^3)`
- registered by: register_vegan()

**Control parameters**

|  | default | help |
|:---|:---|:---|
| k | 30 | number of shortest dissimilarities retained for a point |
| path | “shortest” | method used to estimate the shortest path (“shortest”/“extended”) |

------------------------------------------------------------------------

##### monoMDS

Kruskal’s (1964a,b) non-metric multidimensional scaling (NMDS) using
monotone regression.

**Properties**

- optimizes:
  [MDS_stress](https://michael.hahsler.net/seriation/articles/seriation_criteria.html#mds_stress)
  (Kruskal’s monotone regression stress)
- randomized: TRUE
- time complexity: `O(n^2 * maxit)`
- registered by: register_vegan()

**Control parameters**

|           | default  | help                   |
|:----------|:---------|:-----------------------|
| y         |          | See ? monoMDS for help |
| model     | “global” | N/A                    |
| threshold | 0.8      | N/A                    |
| maxit     | 200      | N/A                    |
| weakties  | TRUE     | N/A                    |
| stress    | 1        | N/A                    |
| scaling   | TRUE     | N/A                    |
| pc        | TRUE     | N/A                    |
| smin      | 1e-04    | N/A                    |
| sfgrmin   | 1e-07    | N/A                    |
| sratmax   | 0.999999 | N/A                    |

------------------------------------------------------------------------

##### metaMDS

Nonmetric Multidimensional Scaling with Stable Solution from Random
Starts.

**Properties**

- optimizes:
  [MDS_stress](https://michael.hahsler.net/seriation/articles/seriation_criteria.html#mds_stress)
  (Kruskal’s monotone regression stress)
- randomized: FALSE
- time complexity: `O(trymax * n^2 * maxit)`
- registered by: register_vegan()

**Control parameters**

|               | default   | help                   |
|:--------------|:----------|:-----------------------|
| distance      | “bray”    | see ? metaMDS for help |
| try           | 20        | N/A                    |
| trymax        | 20        | N/A                    |
| engine        | “monoMDS” | N/A                    |
| autotransform | TRUE      | N/A                    |
| noshare       | FALSE     | N/A                    |
| wascores      | TRUE      | N/A                    |
| expand        | TRUE      | N/A                    |
| trace         | 0         | N/A                    |
| plot          | FALSE     | N/A                    |
| previous.best |           | N/A                    |
| verbose       | FALSE     | N/A                    |

------------------------------------------------------------------------

##### Sammon_mapping

Order along the 1D Sammon’s non-linear mapping

**Details**

Orders along the 1D Sammon’s non-linear mapping (Sammon, 1969).
`control` parameters are passed on to
[`MASS::sammon()`](https://rdrr.io/pkg/MASS/man/sammon.html).

**Properties**

- optimizes:
  [MDS_stress](https://michael.hahsler.net/seriation/articles/seriation_criteria.html#mds_stress)
  (scale free, weighted stress called Sammon’s error)
- randomized: FALSE
- time complexity: `O(n^3 + n^2 * niter)`

**Control parameters**

|  | default | help |
|:---|:---|:---|
| add | 1e-09 | small constant to avoid 0 distances |
| niter | 100 | maximum number of iterations |
| trace | FALSE | trace optimization |
| magic | 0.2 | initial value of the step size constant in diagonal Newton method |
| tol | 1e-04 | tolerance for stopping in units of stress |

------------------------------------------------------------------------

##### MDS_smacof

Seriation based on multidimensional scaling using stress majorization
(de Leeuw & Mair, 2009).

**Details**

Performs seriation using stress majorization with several transformation
functions (de Leeuw and Mair, 2009). This method has to be registered
first using
[`register_smacof()`](https://michael.hahsler.net/seriation/reference/register_smacof.md).

**Properties**

- optimizes:
  [smacof_stress0](https://michael.hahsler.net/seriation/articles/seriation_criteria.html#smacof_stress0)
  (MDS stress)
- randomized: FALSE
- time complexity: `O(n^3 + n^2 * itmax)`
- registered by: register_smacof()

**Control parameters**

|  | default | help |
|:---|:---|:---|
| type | “ratio” | MDS type: “interval”, “ratio”, “ordinal” (nonmetric MDS) |
| init | “torgerson” | start configuration method (“torgerson”/“random”) |
| relax | FALSE | use block relaxation for majorization? |
| modulus | 1 | number of smacof iterations per monotone regression call |
| itmax | 1000 | maximum number of iterations |
| eps | 1e-06 | convergence criterion |
| verbose | FALSE | N/A |

------------------------------------------------------------------------

##### tsne

Use 1D t-distributed stochastic neighbor embedding (t-SNE) of a distance
matrix to create an order (van der Maaten and Hinton, 2008).

**Properties**

- optimizes: N/A
- randomized: TRUE
- time complexity: `O(n^3 + n log n * max_iter)`
- registered by: register_tsne()

**Control parameters**

|            | default | help                                                  |
|:-----------|:--------|:------------------------------------------------------|
| max_iter   | 1000    | number of iterations                                  |
| theta      | 0.5     | speed/accuracy trade-off (increase for less accuracy) |
| perplexity | NULL    | perplexity parameter (calculated as n - 1 / 3)        |
| eta        | 100     | learning rate                                         |
| mds        | TRUE    | start from a classical MDS solution                   |
| verbose    | FALSE   | N/A                                                   |

------------------------------------------------------------------------

##### umap

Use 1D Uniform manifold approximation and projection (UMAP) embedding of
the distances to create an order (McInnes and Healy, 2018)

**Properties**

- optimizes: N/A
- randomized: TRUE
- time complexity: `O(n^2 log n + n * n_neighbors * n_epochs)`
- registered by: register_umap()

**Control parameters**

|                      | default     | help                      |
|:---------------------|:------------|:--------------------------|
| n_neighbors          | NA          | see ? umap::umap for help |
| n_components         | 1           | N/A                       |
| metric               | “euclidean” | N/A                       |
| n_epochs             | 1000        | N/A                       |
| input                | NA          | N/A                       |
| init                 | “spectral”  | N/A                       |
| min_dist             | 0.1         | N/A                       |
| set_op_mix_ratio     | 1           | N/A                       |
| local_connectivity   | 1           | N/A                       |
| bandwidth            | 1           | N/A                       |
| alpha                | 0.001       | N/A                       |
| gamma                | 1           | N/A                       |
| negative_sample_rate | 5           | N/A                       |
| a                    | NA          | N/A                       |
| b                    | NA          | N/A                       |
| spread               | 1           | N/A                       |
| random_state         | NA          | N/A                       |
| transform_state      | NA          | N/A                       |
| knn                  | NA          | N/A                       |
| knn_repeats          | 1           | N/A                       |
| verbose              | FALSE       | N/A                       |
| umap_learn_args      | NA          | N/A                       |

------------------------------------------------------------------------

#### Optimization

These methods try to optimize a seriation criterion directly, typically
using a heuristic approach.

##### ARSA

Minimize the linear seriation criterion using simulated annealing
(Brusco et al, 2008).

**Details**

Anti-Robinson seriation by simulated annealing (Brusco et al., 2008).
The algorithm automatically finds a suitable start temperature and
calculates the needed number of iterations. The algorithm gets slow for
a large number of objects. The speed can be improved by lowering the
cooling parameter `"cool"` or increasing the minimum temperature
`"tmin"`. However, this will decrease the seriation quality. The run
time is proportional to the number of cooling steps `nloop`, which is
determined by the automatically found start temperature, `"tmin"` and
`"cool"`.

**Properties**

- optimizes:
  [LS](https://michael.hahsler.net/seriation/articles/seriation_criteria.html#ls)
  (Linear seriation criterion)
- randomized: TRUE
- time complexity: `O(try_multiplier * n^2 * nloop)`

**Control parameters**

|                   | default | help                                          |
|:------------------|:--------|:----------------------------------------------|
| cool              | 0.5     | cooling factor (smaller means faster cooling) |
| tmin              | 1e-04   | stopping temperature                          |
| swap_to_inversion | 0.5     | probability for swap vs inversion local move  |
| try_multiplier    | 100     | number of local move tries per object         |
| verbose           | FALSE   | N/A                                           |

------------------------------------------------------------------------

##### Enumerate

Enumerate all permutations

**Details**

Finds the optimal permutation given a seriation criterion by complete
enumeration of all permutations.

Note: The number of permutations for n objects is n!. Complete
enumeration is only possible for tiny problems (\< 10 objects) and is
limited on most systems to a problem size of up to 12 objects.

**Properties**

- optimizes: N/A (set via control criterion))
- randomized: FALSE
- time complexity: `O(n! * n^3)`

**Control parameters**

|           | default             | help                          |
|:----------|:--------------------|:------------------------------|
| criterion | “Gradient_weighted” | Criterion measure to optimize |
| verbose   | FALSE               | N/A                           |

------------------------------------------------------------------------

##### BBURCG

Minimize the unweighted row/column gradient by branch-and-bound (Brusco
and Stahl 2005). This is only feasible for a relatively small number of
objects.

**Details**

Gradient measure seriation by branch-and-bound (Brusco and Stahl, 2005).
The methods use branch-and-bound to minimize the unweighted gradient
measure (`"BBURCG"`) and the weighted gradient measure (`"BBWRCG"`).
This type of optimization is only feasible for a small number of objects
(\< 50 objects).

For BBURCG, the control parameter `"eps"` can be used to relax the
problem by defining that a distance needs to be eps larger to count as a
violation. This relaxation will improve the speed, but miss some
Robinson events. The default value is 0.

**Properties**

- optimizes:
  [Gradient_raw](https://michael.hahsler.net/seriation/articles/seriation_criteria.html#gradient_raw)
  (Unweighted gradient condition)
- randomized: FALSE
- time complexity: `O(n!)`

**Control parameters**

|         | default | help                                                     |
|:--------|:--------|:---------------------------------------------------------|
| eps     | 0       | Distances need to be at least eps to count as violations |
| verbose | FALSE   | N/A                                                      |

------------------------------------------------------------------------

##### BBWRCG

Minimize the weighted row/column gradient by branch-and-bound (Brusco
and Stahl 2005). This is only feasible for a relatively small number of
objects.

**Properties**

- optimizes:
  [Gradient_weighted](https://michael.hahsler.net/seriation/articles/seriation_criteria.html#gradient_weighted)
  (Weighted gradient condition)
- randomized: FALSE
- time complexity: `O(n!)`

**Control parameters**

|         | default | help                                                     |
|:--------|:--------|:---------------------------------------------------------|
| eps     | 0       | Distances need to be at least eps to count as violations |
| verbose | FALSE   | N/A                                                      |

------------------------------------------------------------------------

##### GA

Use a genetic algorithm to optimize for various criteria.

**Details**

The GA code has to be first registered with
[`register_GA()`](https://michael.hahsler.net/seriation/reference/register_GA.md).
A detailed description can be found on the manual page for
[`register_GA()`](https://michael.hahsler.net/seriation/reference/register_GA.md).

**Properties**

- optimizes: N/A (specified as parameter criterion)
- randomized: TRUE
- time complexity: `O(maxiter * popSize * n^2)`
- registered by: register_GA()

**Control parameters**

|  | default | help |
|:---|:---|:---|
| criterion | “BAR” | criterion to be optimized |
| suggestions | c(“TSP”, “QAP_LS”, “Spectral”) | seed the population with these seriation methods |
| selection | function (object, r = 2/(<object@popSize> \* (<object@popSize> - 1)), q = <2/object@popSize>, …) { | selection operator function |
| crossover | function (object, parents, …) { if (gaControl(“useRcpp”)) gaperm_oxCrossover_Rcpp(objec | crossover operator function |
| mutation | function (object, parent, …) { if (runif(1) \> ismProb) GA::gaperm_simMutation(object, p | mutation operator function |
| pcrossover | 0.8 | probability for crossover |
| pmutation | 0.1 | probability of mutations |
| popSize | 100 | population size |
| maxiter | 1000 | maximum number of generations |
| run | 50 | stop after run generations without improvement |
| parallel | FALSE | use multiple cores? |
| verbose | FALSE | N/A |

------------------------------------------------------------------------

##### GSA

Minimize a specified seriation measure (criterion) using simulated
annealing. (Hahsler, Hornik, and Buchta, 2023)

**Details**

General simulated annealing (Hahsler, Hornik, and Buchta, 2023)
implements simulated annealing similar to the ARSA method (Brusco et
al., 2008), which can optimize for any criterion measure defined in
`seriation`. By default, the algorithm optimizes for the raw gradient
measure, and is warm started with the result of spectral seriation
(2-Sum problem) since Hahsler (2017) shows that 2-Sum solutions are
similar to solutions for the gradient measure. This method was first
introduced in version 1.5.0 of the R package `seriation`.

Use `warmstart = "random"` for no warm start.

The initial temperature `t0` and minimum temperature `tmin` can be set.
If `t0` is not set, then it is estimated by sampling uphill moves and
setting `t0` such that the median uphill move has a probability of
`tinitialaccept`. Using the cooling rate `cool`, the number of
iterations (cooling steps) `nloop` to go from `t0` to `tmin` is
calculated. The time complexity is given for the default criterion (the
raw gradient measure).

Several popular local neighborhood functions are provided, and new ones
can be defined (see
[`?LS`](https://michael.hahsler.net/seriation/reference/LS.md)). Local
moves are tried in each iteration `nlocal` times the number of objects.

Note that this is an R implementation repeatedly calling the criterion
function, which is very slow.

**Properties**

- optimizes: N/A (set via control criterion)
- randomized: TRUE
- time complexity: `O(nloop * n^4)`

**Control parameters**

|  | default | help |
|:---|:---|:---|
| criterion | “Gradient_raw” | Criterion measure to optimize |
| cool | 0.5 | cooling factor (smaller means faster cooling) |
| t_min | 1e-07 | stopping temperature |
| localsearch | “LS_insert” | used local search move function |
| try_multiplier | 5 | number of local move tries per object |
| t0 | NA | initial temperature (if NA then it is estimated) |
| p_initial_accept | 0.01 | Probability to accept a bad move at time 0 (used for t0 estimation) |
| warmstart | “Random” | permutation or seriation method for warmstart |
| verbose | FALSE | N/A |

------------------------------------------------------------------------

##### SGLS

Improve an existing solution using stochastic greedy local search.
(Hahsler, Hornik, and Buchta, 2023)

**Details**

Stochastic greedy local search (Hahsler, Hornik, and Buchta, 2023)
starts with a solution and repeatedly applies a randomly selected local
move, accepting only moves that improve the specified criterion. This is
stochastic greedy local search over permutations. This method was first
introduced in version 1.5.0 of the R package `seriation`.

Important `control` parameters:

- `"criterion"`: the criterion to optimize
- `"init"`: initial seriation (an order or the name of a seriation
  method)
- `"max_iter"`: number of trials

**Properties**

- optimizes: N/A (set via control criterion)
- randomized: TRUE
- time complexity: `O(max_iter * n^3)`

**Control parameters**

|             | default        | help                                            |
|:------------|:---------------|:------------------------------------------------|
| criterion   | “Gradient_raw” | Criterion measure to optimize                   |
| init        | “Spectral”     | Start permutation or name of a seriation method |
| max_iter    | NULL           | number of iterations                            |
| localsearch | “LS_insert”    | used local search move function                 |
| verbose     | FALSE          | N/A                                             |

------------------------------------------------------------------------

##### QAP_LS

Quadratic assignment problem formulation for seriation solved using a
simulated annealing solver to minimize the Linear Seriation Problem (LS)
criterion (Hubert and Schultz 1976).

**Details**

Quadratic assignment problem seriation (Hahsler, 2017). The methods
`"QAP_LS"`, `"QAP_2SUM"`, `"QAP_BAR"` and `"QAP_Inertia"` formulate the
seriation problem as a quadratic assignment problem and apply a
simulated annealing solver to find a good solution. These methods
minimize the Linear Seriation Problem (LS) formulation (Hubert and
Schultz, 1976), the 2-Sum Problem formulation (Barnard, Pothen, and
Simon, 1993), the banded anti-Robinson form (BAR), or the inertia
criterion.

`control` parameters are passed on to
[`qap::qap()`](https://michael.hahsler.net/qap/reference/qap.html). The
time complexity is given for the default solver of
[`qap::qap()`](https://michael.hahsler.net/qap/reference/qap.html)
(simulated annealing). An important parameter is `rep` to return the
best result from the given number of repetitions with random restarts.
The default is 1, but bigger numbers result in better and more stable
results.

**Properties**

- optimizes:
  [LS](https://michael.hahsler.net/seriation/articles/seriation_criteria.html#ls)
  (Linear seriation criterion)
- randomized: TRUE
- time complexity: `O(rep * n^2)`

**Control parameters**

no parameters

------------------------------------------------------------------------

##### QAP_2SUM

Quadratic assignment problem formulation for seriation solved using a
simulated annealing solver to minimize the 2-Sum Problem criterion
(Barnard, Pothen, and Simon 1993).

**Properties**

- optimizes:
  [2SUM](https://michael.hahsler.net/seriation/articles/seriation_criteria.html#sum)
  (2-sum criterion)
- randomized: TRUE
- time complexity: `O(rep * n^2)`

**Control parameters**

no parameters

------------------------------------------------------------------------

##### QAP_BAR

Quadratic assignment problem formulation for seriation solved using a
simulated annealing solver to minimize the banded anti-Robinson form
(Hahsler, 2017).

**Properties**

- optimizes:
  [BAR](https://michael.hahsler.net/seriation/articles/seriation_criteria.html#bar)
  (Banded anti-robinson form)
- randomized: TRUE
- time complexity: `O(rep * n^2)`

**Control parameters**

|     | default                              | help                       |
|:----|:-------------------------------------|:---------------------------|
| b   | function (n) max(1, floor(n \* 0.2)) | bandwidth (default is 20%) |

------------------------------------------------------------------------

##### QAP_Inertia

Quadratic assignment problem formulation for seriation solved using a
simulated annealing solver to minimize the Inertia criterion (Hahsler,
2017).

**Properties**

- optimizes:
  [Inertia](https://michael.hahsler.net/seriation/articles/seriation_criteria.html#inertia)
- randomized: TRUE
- time complexity: `O(rep * n^2)`

**Control parameters**

no parameters

------------------------------------------------------------------------

##### Spectral

Spectral seriation (Ding and He 2004) uses a relaxation to minimize the
2-Sum Problem (Barnard, Pothen, and Simon 1993). It uses the order of
the Fiedler vector of the similarity matrix’s Laplacian.

**Details**

Spectral seriation (`"Spectral"` and `"Spectral_norm"`, Ding and He,
2004) uses a relaxation to minimize the 2-Sum Problem (Barnard, Pothen,
and Simon, 1993). It uses the order of the Fiedler vector of the
similarity matrix’s (normalized) Laplacian.

Spectral seriation gives a good trade-off between seriation quality and
scalability (see Hahsler, 2017).

**Properties**

- optimizes:
  [2SUM](https://michael.hahsler.net/seriation/articles/seriation_criteria.html#sum)
  (2-sum criterion)
- randomized: FALSE
- time complexity: `O(n^3)`

**Control parameters**

no parameters

------------------------------------------------------------------------

##### Spectral_norm

Spectral seriation (Ding and He 2004) uses a relaxation to minimize the
2-Sum Problem (Barnard, Pothen, and Simon 1993). It uses the order of
the Fiedler vector of the similarity matrix’s normalized Laplacian.

**Properties**

- optimizes:
  [2SUM](https://michael.hahsler.net/seriation/articles/seriation_criteria.html#sum)
  (2-sum criterion)
- randomized: FALSE
- time complexity: `O(n^3)`

**Control parameters**

no parameters

------------------------------------------------------------------------

##### TSP

Minimize Hamiltonian path length with a TSP solver.

**Details**

Uses a traveling salesperson problem solver to minimize the Hamiltonian
path length. The solvers in `TSP` are used (see
[`TSP::solve_TSP()`](https://michael.hahsler.net/TSP/reference/solve_TSP.html)).
The time complexity is given for the default solver (arbitrary insertion
followed by 2-opt improvement, see the `TSP` documentation). Other
solvers have different complexities (exact solvers like Concorde need
exponential time in the worst case). The solver method can be passed on
via the `control` argument, e.g., `control = list(method = "two_opt")`.
The default is the best of 10 runs of the arbitrary insertion heuristic
with 2-opt improvement.

Since a tour returned by a TSP solver is a connected circle and we are
looking for a path representing a linear order, we need to find the best
cutting point. Climer and Zhang (2006) suggest adding a dummy city with
equal distance to each other city before generating the tour. The place
of this dummy city in an optimal tour with minimal length is the best
cutting point (it lies between the most distant cities).

**Properties**

- optimizes:
  [Path_length](https://michael.hahsler.net/seriation/articles/seriation_criteria.html#path_length)
- randomized: TRUE
- time complexity: `O(rep * n^2)`

**Control parameters**

|         | default               | help                                 |
|:--------|:----------------------|:-------------------------------------|
| method  | “arbitrary insertion” | used TSP method (see ? solve_TSP)    |
| rep     | 10                    | number of random restarts            |
| two_opt | TRUE                  | use the 2-opt improvement heuristic? |

------------------------------------------------------------------------

#### Other methods

##### Identity

Identity permutation

**Properties**

- optimizes: N/A
- randomized: FALSE
- time complexity: `O(n)`

**Control parameters**

no parameters

------------------------------------------------------------------------

##### MST_VAT

Order in which the objects are added to a minimum spanning tree (MST) by
Prim’s algorithm as done by VAT (visual assessment of clustering
tendency; Bezdek and Hathaway, 2002): start with an object of the
largest distance and break ties by preferring objects closest to the
most recently added object.

**Details**

Computes the order in which the objects are added to a minimum spanning
tree (MST) by Prim’s algorithm: It starts with an object and repeatedly
adds the object that is closest to any object already in the tree. When
the tree enters a tight group of objects, the closest remaining objects
are the other members of that group. All objects of a compact cluster
are therefore added one after the other before the tree needs to make a
long jump to the next cluster.

`"MST_VAT"` is the order used by the visual assessment of (clustering)
tendency (VAT) of Bezdek and Hathaway (2002). To prevent zigzagging, it
starts with one of the two objects that have the largest pair-wise
distance. Ties are broken by prefering the object clostest to the most
resently added object.

The VAT paper does not specify which of the two objects with the largest
distance is used. The control parameter `start` therefore offers
`"largest_distance_random_id"` (default; one of the two objects chosen
at random), `"largest_distance_lower_id"` and
`"largest_distance_higher_id"` (the object with the lower or higher id
of the pair; if several pairs have the largest distance, the first one
in the distance matrix is used). For replicable results use one of the
last two or set the random number seed with
[`set.seed()`](https://rdrr.io/r/base/Random.html). `start` can also be
the id of an object.

**Properties**

- optimizes: N/A
- randomized: TRUE
- time complexity: `O(n^2)`

**Control parameters**

|  | default | help |
|:---|:---|:---|
| start | “largest_distance_random_id” | start object: an object of the longest edge (“largest_distance_random_id”, “largest_distance_lower_id” or “largest_distance_higher_id”) or the id (index) of an object (e.g., 1 for the first object as in OPTICS) |
| ties | “closest_to_last” | tie-breaking: “lower_id” (smallest id/index, alias “optics”) or “closest_to_last” (prefer objects closest to the most recently added object, alias “VAT”) |

------------------------------------------------------------------------

##### MST_OPTICS

Order in which the objects are added to a minimum spanning tree (MST) by
Prim’s algorithm as done by OPTICS with minPts = 2 and unrestricted eps
(Ankerst et al, 1999): start with the first object and break ties by the
smallest index.

**Details**

Computes the order in which the objects are added to a minimum spanning
tree (MST) by Prim’s algorithm: It starts with an object and repeatedly
adds the object that is closest to any object already in the tree. When
the tree enters a tight group of objects, the closest remaining objects
are the other members of that group. All objects of a compact cluster
are therefore added one after the other before the tree needs to make a
long jump to the next cluster.

`"MST_OPTICS"` is the order of OPTICS (Ankerst et al, 1999) for
`minPts = 2` and an unrestricted neighborhood (`eps = Inf`). This
version always starts with the first object in the data and breaks ties
by prefering objects with lower id, i.e., that are earlier in the
original data set.

**Properties**

- optimizes: N/A
- randomized: FALSE
- time complexity: `O(n^2)`

**Control parameters**

|  | default | help |
|:---|:---|:---|
| start | 1L | start object: an object of the longest edge (“largest_distance_random_id”, “largest_distance_lower_id” or “largest_distance_higher_id”) or the id (index) of an object (e.g., 1 for the first object as in OPTICS) |
| ties | “lower_id” | tie-breaking: “lower_id” (smallest id/index, alias “optics”) or “closest_to_last” (prefer objects closest to the most recently added object, alias “VAT”) |

------------------------------------------------------------------------

##### optics

Use ordering points to identify the clustering structure (OPTICS) to
create an order

**Details**

OPTICS uses the order in which the objects are added to a minimum
spanning tree (MST) based on the mutual-reachability distance.

**Properties**

- optimizes: N/A
- randomized: FALSE
- time complexity: `O(n^2)`
- registered by: register_optics()

**Control parameters**

|  | default | help |
|:---|:---|:---|
| eps | Inf | upper limit of the size of the epsilon neighborhood (see ? optics) |
| minPts | 5 | minimum density for dense neighborhoods |

------------------------------------------------------------------------

##### R2E

Rank-two ellipse seriation (Chen 2002)

**Details**

Rank-two ellipse seriation (Chen, 2002) starts with generating a
sequence of correlation matrices R^1, R^2, \ldots. R^1 is the
correlation matrix of the original distance matrix D (supplied to the
function as `x`), and R^{n+1} = \phi R^n, where \phi calculates the
correlation matrix.

The rank of the matrix R^n falls with increasing n. The first R^n in the
sequence, which has a rank of 2, is found. Projecting all points in this
matrix on the first two eigenvectors, all points fall on an ellipse. The
order of the points on this ellipse is the resulting order.

The ellipse can be cut at the two interception points (top or bottom) of
the vertical axis with the ellipse. In this implementation, the topmost
cutting point is used.

The time complexity is given in terms of k, the number of correlation
matrices that need to be calculated until the rank is 2.

**Properties**

- optimizes: N/A
- randomized: FALSE
- time complexity: `O(k * n^3)`

**Control parameters**

no parameters

------------------------------------------------------------------------

##### Random

Random permutation

**Properties**

- optimizes: N/A
- randomized: TRUE
- time complexity: `O(n)`

**Control parameters**

no parameters

------------------------------------------------------------------------

##### Reverse

Reversed identity permutation

**Properties**

- optimizes: N/A
- randomized: FALSE
- time complexity: `O(n)`

**Control parameters**

no parameters

------------------------------------------------------------------------

##### SPIN_NH

Sorting Points Into Neighborhoods (SPIN) (Tsafrir 2005). Neighborhood
algorithm to concentrate low distance values around the diagonal.

**Details**

Sorting points into neighborhoods (SPIN; Tsafrir et al., 2005).
`"SPIN_NH"` implements the neighborhood algorithm (concentrate low
distance values around the diagonal) with a Gaussian weight matrix
W\_{ij} = exp(-(i-j)^2/n\sigma), where n is the size of the
dissimilarity matrix and \sigma is the variance around the diagonal that
controls the influence of global (large \sigma) or local (small \sigma)
structure.

We use the heuristic suggested in the paper for the linear assignment
problem. We do not terminate as indicated in the algorithm but run all
the iterations since the heuristic does not guarantee that the energy is
strictly decreasing. We also implement the heuristic “annealing” scheme
where \sigma is successively reduced. The parameters in `control` are
`sigma`, which can be a single value or a decreasing sequence (default:
20 to 1 in 10 steps), and `step`, which defines how many update steps
are performed for each value of `alpha`. Via `W_function` a custom
function to create W with the function signature
`function(n, sigma, verbose)` can be specified.

**Properties**

- optimizes: N/A (Energy)
- randomized: FALSE
- time complexity: `O(length(sigma) * step * n^3)`

**Control parameters**

|  | default | help |
|:---|:---|:---|
| sigma | c(20, 17, 15, 13, 11, 9, 7, 5, 3, 1) | emphasize local (small alpha) or global (large alpha) structure. |
| step | 5 | iterations to run for each sigma value. |
| W_function | NULL | custom function to create the weight matrix W |
| verbose | FALSE | N/A |

------------------------------------------------------------------------

##### SPIN_STS

Sorting Points Into Neighborhoods (SPIN) (Tsafrir 2005). Side-to-Side
algorithm which tries to push out large distance values.

**Details**

Sorting points into neighborhoods (SPIN; Tsafrir et al., 2005). Given a
weight matrix W, the SPIN algorithms try to minimize the energy for a
permutation (matrix P) given by F(P) = tr(PDP^TW), where tr denotes the
matrix trace.

`"SPIN_STS"` implements the Side-to-Side algorithm, which tries to push
out large distance values. The default weight matrix suggested in the
paper with W=XX^T and X_i=i-(n+1)/2 is used. We run the algorithm for
`step` (25) iterations and restart the algorithm `nstart` (10) times
with random initial permutations (default values in parentheses).

**Properties**

- optimizes: N/A (Energy)
- randomized: FALSE
- time complexity: `O(nstart * step * n^2)`

**Control parameters**

|         | default                         | help                             |
|:--------|:--------------------------------|:---------------------------------|
| step    | 25L                             | iterations to run                |
| nstart  | 10L                             | number of random restarts        |
| X       | function (n) seq(n) - (n + 1)/2 | matrix to calculate the W matrix |
| verbose | FALSE                           | N/A                              |

------------------------------------------------------------------------

### Methods for data matrices, tables and data.frames

#### Seriating rows and columns simultaneously

Row and column order influence each other.

##### BEA

Bond Energy Algorithm (BEA; McCormick 1972) to maximize the Measure of
Effectiveness of a non-negative matrix.

**Details**

The bond energy algorithm (McCormick et al., 1972) tries to maximize a
non-negative matrix’s Measure of Effectiveness (ME). Due to the
definition of this measure, the tasks of ordering rows and columns are
separable and can be solved independently.

BEA consists of the following three steps:

1.  Place one randomly chosen column.
2.  Try to place each remaining column at each possible position left,
    right and between the already placed columns and calculate every
    time the increase in ME. Choose the column and position which gives
    the largest increase in ME and place the column. Repeat till all
    columns are placed.
3.  Repeat the procedure with rows.

The overall procedure amounts to two approximate traveling salesperson
problems (TSP) where the distance is the -1 times the ME increase. The
BEA algorithm is equivalent to a simple suboptimal TSP heuristic called
‘cheapest insertion’. Several consecutive runs of the algorithm might
improve the energy if a better initial column/row is chosen.

Arabie and Hubert (1990) question its use with non-binary data if the
objective is to find a seriation or one-dimensional orderings of rows
and columns.

**Properties**

- optimizes:
  [ME](https://michael.hahsler.net/seriation/articles/seriation_criteria.html#me)
  (Measure of effectiveness)
- randomized: TRUE
- time complexity: `O(n^3)`

**Control parameters**

no parameters

------------------------------------------------------------------------

##### BEA_TSP

Use a TSP to optimize the Measure of Effectiveness (Lenstra 1974).

**Details**

Since BEA is equivalent to a simple TSP heuristic, we can use better TSP
solvers to get better results (Lenstra, 1974). Distances between rows
are calculated for a M \times N data matrix as d\_{jk} = -
\sum\_{i=1}^{i=M} x\_{ij}x\_{ik}\\ (j,k=0,1,...,N).

Distances between columns are calculated the same way from the
transposed data matrix.

Solving the two TSPs using these distances optimizes the measure of
effectiveness. With an exact TSP solver, the optimal solution can be
found.

`control` parameter: `"method"` is a TSP solver method (see
[`TSP::solve_TSP()`](https://michael.hahsler.net/TSP/reference/solve_TSP.html)).

**Properties**

- optimizes:
  [ME](https://michael.hahsler.net/seriation/articles/seriation_criteria.html#me)
  (Measure of effectiveness)
- randomized: TRUE
- time complexity: `O(n^3 + rep * n^2)`

**Control parameters**

|         | default               | help                                 |
|:--------|:----------------------|:-------------------------------------|
| method  | “arbitrary insertion” | used TSP method (see ? solve_TSP)    |
| rep     | 10                    | number of random restarts            |
| two_opt | TRUE                  | use the 2-opt improvement heuristic? |

------------------------------------------------------------------------

##### BK_unconstrained

Implements the method for binary matrices described in Brower and Kile
(1988). Reorders using the mean row and column position of presences
(1s).

**Details**

Unconstrained Brower and Kile seriation (Brower and Kile, 1988) reorders
0-1 matrices to create a block structure along the diagonal. It
iteratively reorders by the mean row indices of 1s and mean column
indices of 1s until the orders become stable. The time complexity is
given in terms of T, the number of reordering passes needed until the
orders are stable.

`control` parameter: None

**Properties**

- optimizes: N/A
- randomized: FALSE
- time complexity: `O(T * n^2)`

**Control parameters**

no parameters

------------------------------------------------------------------------

##### CA

This method calculates a correspondence analysis of the matrix and
computes an order according to the scores on a correspondence analysis
dimension (Friendly 2023).

**Details**

Correspondence analysis (Friendly, 2023) is designed to help simplify a
mosaic plot or other displays of a matrix of frequencies. It calculates
a correspondence analysis of the matrix and an order for rows and
columns according to the scores on a correspondence analysis dimension.

This is the default method for contingency tables.

`control` parameters:

- `"dim"`: CA dimension used for reordering.
- `"ca_param"`: List with parameters for the call to
  [`ca::ca()`](https://rdrr.io/pkg/ca/man/ca.html).

**Properties**

- optimizes: N/A
- randomized: FALSE
- time complexity: `O(n^3)`

**Control parameters**

|          | default | help                                          |
|:---------|:--------|:----------------------------------------------|
| dim      | 1L      | CA dimension used for reordering              |
| ca_param | NULL    | List with parameters for the call to ca::ca() |

------------------------------------------------------------------------

#### Seriating rows and columns separately using dissimilarities

##### Heatmap

Calculates distances for rows and columns and then independently applies
the specified seriation method for distances.

**Details**

Calculates distances between rows and between columns and then applies
seriation to each. This is the default method for data frames.

`control` parameters:

- `"seriation_method"`: a list with row and column seriation methods.
  The special method `"HC_Mean"` is available to use hierarchical
  clustering with reordering the leaves by the row/column means (see
  [`stats::heatmap()`](https://rdrr.io/r/stats/heatmap.html)). Defaults
  to optimal leaf ordering `"OLO"`.
- `"seriation_control"`: a list with control parameters for row and
  column seriation methods.
- `"dist_fun"`: specify the distance calculation as a function.
- `"scale"`: `"none"`, `"row"`, or `"col"`.

**Properties**

- optimizes: N/A
- randomized: FALSE
- time complexity: `O(n^3)`

**Control parameters**

|  | default | help |
|:---|:---|:---|
| dist_fun | list(row = function (x, method = “euclidean”, diag = FALSE, upper = FALSE, p = 2) { if (!is.n | A named list with functions to calculate row and column distances |
| seriation_method | list(row = “OLO_complete”, col = “OLO_complete”) | A named list with row and column seriation methods |
| seriation_control | list(row = NULL, col = NULL) | named list with control parameters for the seriation methods |
| scale | “none” | Scale “rows”, “cols”, or “none” |
| verbose | FALSE | N/A |

------------------------------------------------------------------------

#### Seriate rows using the data matrix

These methods need access to the data matrix instead of dissimilarities
to reorder objects (rows). The same approach can be applied to columns.

##### LLE

Find an order using 1D locally linear embedding.

**Details**

Performs 1D the non-linear dimensionality reduction method locally
linear embedding (see
[`?lle`](https://michael.hahsler.net/seriation/reference/lle.md)).

**Properties**

- optimizes: N/A
- randomized: FALSE
- time complexity: `O(n^3)`

**Control parameters**

|     | default | help                              |
|:----|:--------|:----------------------------------|
| k   | 30      | used number of neighbors          |
| reg | 2       | regularization method (see ? lle) |

------------------------------------------------------------------------

##### PCA

Uses the projection of the data on its first principal component to
determine the order.

**Details**

Uses the projection of the data on its first principal component (using
[`stats::princomp()`](https://rdrr.io/r/stats/princomp.html)) to
determine the order of rows. Performs the same procedure on the
transposed matrix to obtain the column order.

Note that for a distance matrix calculated from `x` with Euclidean
distance, this method minimizes the least square criterion.

**Properties**

- optimizes: N/A (Least squares for each dimension (for Euclidean
  distances).)
- randomized: FALSE
- time complexity: `O(n^3)`

**Control parameters**

|         | default | help                        |
|:--------|:--------|:----------------------------|
| center  | TRUE    | center the data (mean = 0)? |
| scale   | FALSE   | scale to unit variance?     |
| verbose | FALSE   | FALSE                       |

------------------------------------------------------------------------

##### PCA_angle

Uses the angular order in the 2D PCA projection space split by the
largest gap.

**Details**

For rows, projects the data on the first two principal components and
then orders by the angle in this space. The order is split by the
largest gap between adjacent angles. A similar method was suggested by
Friendly (2002) to order variables in correlation matrices by angles of
the first two eigenvectors. PCA also computes the eigenvectors of the
covariance matrix of the data.

Performs the same process on the transposed matrix for the column order.

**Properties**

- optimizes: N/A
- randomized: FALSE
- time complexity: `O(n^3)`

**Control parameters**

|         | default | help                        |
|:--------|:--------|:----------------------------|
| center  | TRUE    | center the data (mean = 0)? |
| scale   | FALSE   | scale to unit variance?     |
| verbose | FALSE   | FALSE                       |

------------------------------------------------------------------------

##### AOE

Order by the angle of the first two eigenvectors for correlation
matrices (Friendly, 2002)

**Details**

Angular order of the first two eigenvectors (Friendly, 2002). This
method reorders correlation matrices by the angle in the space spanned
by the two largest eigenvectors of the matrix. The order is split by the
largest angle gap. This is the original method proposed by Friendly
(2002).

**Properties**

- optimizes: N/A
- randomized: FALSE
- time complexity: `O(n^3)`

**Control parameters**

no parameters

------------------------------------------------------------------------

##### Mean

Reorders rows and columns by row and column means.

**Details**

Orders by the row/column mean. A transformation can be applied before
calculating the means. The function is specified as control parameter
`"transformation"`. Any function that takes as an input a matrix and
returns the transformed matrix can be used. Examples are `scale` or
`\(x) x^.5`.

**Properties**

- optimizes: N/A
- randomized: FALSE
- time complexity: `O(n^2)`

**Control parameters**

|  | default | help |
|:---|:---|:---|
| transformation | NULL | transformation function applied before calculating means (e.g., scale) |

------------------------------------------------------------------------

##### tsne

Use 1D t-distributed stochastic neighbor embedding (t-SNE) of the rows
of a matrix to create an order (van der Maaten and Hinton, 2008).

**Properties**

- optimizes: N/A
- randomized: TRUE
- time complexity: `O(n^3 + n log n * max_iter)`
- registered by: register_tsne()

**Control parameters**

|            | default | help                                                  |
|:-----------|:--------|:------------------------------------------------------|
| max_iter   | 1000    | number of iterations                                  |
| theta      | 0.5     | speed/accuracy trade-off (increase for less accuracy) |
| perplexity | NULL    | perplexity parameter (calculated as n - 1 / 3)        |
| eta        | 100     | learning rate                                         |
| pca        | TRUE    | start the PCA solution                                |

------------------------------------------------------------------------

##### umap

Use 1D Uniform manifold approximation and projection (UMAP) embedding of
the data to create an order (McInnes and Healy, 2018)

**Properties**

- optimizes: N/A
- randomized: TRUE
- time complexity: `O(n^3 + n * n_neighbors * n_epochs)`
- registered by: register_umap()

**Control parameters**

|                      | default     | help                      |
|:---------------------|:------------|:--------------------------|
| n_neighbors          | NA          | see ? umap::umap for help |
| n_components         | 1           | N/A                       |
| metric               | “euclidean” | N/A                       |
| n_epochs             | 1000        | N/A                       |
| input                | NA          | N/A                       |
| init                 | “spectral”  | N/A                       |
| min_dist             | 0.1         | N/A                       |
| set_op_mix_ratio     | 1           | N/A                       |
| local_connectivity   | 1           | N/A                       |
| bandwidth            | 1           | N/A                       |
| alpha                | 0.001       | N/A                       |
| gamma                | 1           | N/A                       |
| negative_sample_rate | 5           | N/A                       |
| a                    | NA          | N/A                       |
| b                    | NA          | N/A                       |
| spread               | 1           | N/A                       |
| random_state         | NA          | N/A                       |
| transform_state      | NA          | N/A                       |
| knn                  | NA          | N/A                       |
| knn_repeats          | 1           | N/A                       |
| verbose              | FALSE       | N/A                       |
| umap_learn_args      | NA          | N/A                       |

------------------------------------------------------------------------

##### Identity

Identity permutation

**Properties**

- optimizes: N/A
- randomized: FALSE
- time complexity: `O(n)`

**Control parameters**

no parameters

------------------------------------------------------------------------

##### Reverse

Reversed identity permutation

**Properties**

- optimizes: N/A
- randomized: FALSE
- time complexity: `O(n)`

**Control parameters**

no parameters

------------------------------------------------------------------------

##### Random

Random permutation

**Properties**

- optimizes: N/A
- randomized: TRUE
- time complexity: `O(n)`

**Control parameters**

no parameters

------------------------------------------------------------------------

## References

Arabie, P. and L.J. Hubert (1990): The bond energy algorithm revisited,
*IEEE Transactions on Systems, Man, and Cybernetics,* **20**(1),
268–274. <https://doi.org/10.1109/21.47829>

Bar-Joseph, Z., E. D. Demaine, D. K. Gifford, and T. Jaakkola. (2001):
Fast Optimal Leaf Ordering for Hierarchical Clustering.
*Bioinformatics,* **17**(1), 22–29.
<https://doi.org/10.1093/bioinformatics/17.suppl_1.S22>

Barnard, S. T., A. Pothen, and H. D. Simon (1993): A Spectral Algorithm
for Envelope Reduction of Sparse Matrices. *In Proceedings of the 1993
ACM/IEEE Conference on Supercomputing,* 493–502. Supercomputing ’93. New
York, NY, USA: ACM. <https://doi.org/10.1145/169627.169790>

Bezdek, J.C. and Hathaway, R.J. (2002): VAT: a tool for visual
assessment of (cluster) tendency. *Proceedings of the 2002 International
Joint Conference on Neural Networks (IJCNN ’02),* Volume: 3, 2225–2230.
<https://doi.org/10.1109/IJCNN.2002.1007487>

Brower, J.C. and Kile, K.M. (1988): Seriation of an original data matrix
as applied to paleoecology. *Lethaia,* **21**, 79–93.
<https://doi.org/10.1111/j.1502-3931.1988.tb01756.x>

Brusco, M., Koehn, H.F., and Stahl, S. (2008): Heuristic Implementation
of Dynamic Programming for Matrix Permutation Problems in Combinatorial
Data Analysis. *Psychometrika,* **73**(3), 503–522.
<https://doi.org/10.1007/s11336-007-9049-5>

Brusco, M., and Stahl, S. (2005): *Branch-and-Bound Applications in
Combinatorial Data Analysis.* New York: Springer.
<https://doi.org/10.1007/0-387-28810-4>

Chen, C. H. (2002): Generalized Association Plots: Information
Visualization via Iteratively Generated Correlation Matrices.
*Statistica Sinica,* **12**(1), 7–29.

Ding, C. and Xiaofeng He (2004): Linearized cluster assignment via
spectral ordering. *Proceedings of the Twenty-first International
Conference on Machine learning (ICML ’04)*.
<https://doi.org/10.1145/1015330.1015407>

Climer, S. and Xiongnu Zhang (2006): Rearrangement Clustering: Pitfalls,
Remedies, and Applications, *Journal of Machine Learning Research,*
**7**(Jun), 919–943.

D. Earle, C. B. Hurley (2015): Advances in dendrogram seriation for
application to visualization. *Journal of Computational and Graphical
Statistics,* **24**(1), 1–25.

Friendly, M. (2002): Corrgrams: Exploratory Displays for Correlation
Matrices. *The American Statistician,* **56**(4), 316–324.
<https://doi.org/10.1198/000313002533>

Friendly, M. (2023). *vcdExtra: ‘vcd’ Extensions and Additions*. R
package version 0.8-5, <https://CRAN.R-project.org/package=vcdExtra>.

Gruvaeus, G. and Wainer, H. (1972): Two Additions to Hierarchical
Cluster Analysis, *British Journal of Mathematical and Statistical
Psychology,* **25**, 200–206.
<https://doi.org/10.1111/j.2044-8317.1972.tb00491.x>

Hahsler, M. (2017): An experimental comparison of seriation methods for
one-mode two-way data. *European Journal of Operational Research,*
**257**, 133–143. <https://doi.org/10.1016/j.ejor.2016.08.066>

Hahsler M, Buchta C, Hornik K (2023): *seriation: Infrastructure for
Ordering Objects Using Seriation*. R package version 1.5.0.
<https://doi.org/10.32614/CRAN.package.seriation>

Hahsler, M., Hornik, K., and Buchta, C. (2008): Getting things in order:
An introduction to the R package seriation. *Journal of Statistical
Software,* **25**(3), 1–34. <https://doi.org/10.18637/jss.v025.i03>

Hubert, Lawrence, and James Schultz (1976): Quadratic Assignment as a
General Data Analysis Strategy. *British Journal of Mathematical and
Statistical Psychology,* **29**(2). Blackwell Publishing Ltd. 190–241.
<https://doi.org/10.1111/j.2044-8317.1976.tb00714.x>

Hurley, Catherine B. (2004): Clustering Visualizations of
Multidimensional Data. *Journal of Computational and Graphical
Statistics,* **13**(4), 788–806.
<https://doi.org/10.1198/106186004X12425>

Kruskal, J.B. (1964). Nonmetric multidimensional scaling: a numerical
method. *Psychometrika,* **29**, 115–129.

Lenstra, J.K (1974): Clustering a Data Array and the Traveling-Salesman
Problem, *Operations Research,* **22**(2) 413–414.
<https://doi.org/10.1287/opre.22.2.413>

Mair P., De Leeuw J. (2015). Unidimensional scaling. In *Wiley StatsRef:
Statistics Reference Online,* Wiley, New York.
<https://doi.org/10.1002/9781118445112.stat06462.pub2>

McCormick, W.T., P.J. Schweitzer and T.W. White (1972): Problem
decomposition and data reorganization by a clustering technique,
*Operations Research,* **20**(5), 993–1009.
<https://doi.org/10.1287/opre.20.5.993>

McInnes, L and Healy, J, UMAP: Uniform Manifold Approximation and
Projection for Dimension Reduction, ArXiv e-prints 1802.03426, 2018.

Sammon, J. W. (1969) A non-linear mapping for data structure analysis.
*IEEE Trans. Comput.*, **C-18** 401–409.

Tenenbaum, J.B., de Silva, V. & Langford, J.C. (2000) A global network
framework for nonlinear dimensionality reduction. *Science* **290**,
2319-2323.

Tsafrir, D., Tsafrir, I., Ein-Dor, L., Zuk, O., Notterman, D.A. and
Domany, E. (2005): Sorting points into neighborhoods (SPIN): data
analysis and visualization by ordering distance matrices,
*Bioinformatics,* **21**(10) 2301–8.
<https://doi.org/10.1093/bioinformatics/bti329>

van der Maaten, L.J.P.; Hinton, G.E. (Nov 2008). Visualizing Data Using
t-SNE. *Journal of Machine Learning Research*. **9**: 2579–2605.
