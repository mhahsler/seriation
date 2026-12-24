# Seriate Dissimilarity Matrices, Matrices or Arrays

Tries to find a linear order for objects using data in the form of a
dissimilarity matrix (two-way one-mode data), a data matrix (two-way
two-mode data), or a data array (k-way k-mode data). The order can then
be used to reorder the dissimilarity matrix/data matrix using
[`permute()`](https://michael.hahsler.net/seriation/reference/permute.md).

## Usage

``` r
seriate(x, ...)

# S3 method for class 'dist'
seriate(x, method = "Spectral", control = NULL, rep = 1L, ...)

# S3 method for class 'matrix'
seriate(x, method = "PCA", control = NULL, margin = c(1L, 2L), rep = 1L, ...)

# S3 method for class 'array'
seriate(
  x,
  method = "PCA",
  control = NULL,
  margin = seq(length(dim(x))),
  rep = 1L,
  ...
)

# S3 method for class 'data.frame'
seriate(
  x,
  method = "Heatmap",
  control = NULL,
  margin = c(1L, 2L),
  rep = 1L,
  ...
)

# S3 method for class 'table'
seriate(x, method = "CA", control = NULL, margin = c(1L, 2L), ...)
```

## Arguments

- x:

  the data.

- ...:

  further arguments are added to the `control` list.

- method:

  a character string with the name of the seriation method (default:
  varies by data type). For matrices and data frames, the name of a
  seriation method for distance matrices (e.g., `"OLO"`) can also be
  given. A character vector with two methods (e.g., `c("OLO", "GW")`)
  uses the first method for the rows and the second method for the
  columns. This is the preferred way to seriate rows and columns with
  methods for distance matrices. Internally, it uses the `"Heatmap"`
  method. Use `method = "Heatmap"` directly only for more control, e.g.,
  different control options for rows and columns, the distance
  calculation, scaling or the special method `"HC_Mean"` (see
  `get_seriation_method("matrix", "Heatmap")`). Unrecognized `control`
  options are passed on to the distance seriation methods.

- control:

  a list of control options passed on to the seriation algorithm.

- rep:

  number of random restarts for randomized methods. Uses
  [`seriate_rep()`](https://michael.hahsler.net/seriation/reference/seriate_best.md).

- margin:

  an integer vector giving the margin indices (dimensions) to be
  seriated. For example, for a matrix, `1` indicates rows, `2` indicates
  columns, `c(1 ,2)` means rows and columns. Unseriated margins return
  the identity seriation order for that margin.

## Value

Returns an object of class
[ser_permutation](https://michael.hahsler.net/seriation/reference/ser_permutation.md).

## Details

Finding an optimal order is NP-hard for most seriation criteria. For
example, fitting a Robinson structure (the ideal structure for
seriation) to a dissimilarity matrix is NP-hard (Chepoi, Fichet and
Seston, 2009), and many criteria can be formulated as a traveling
salesperson problem (TSP) or a quadratic assignment problem (QAP), which
are both NP-hard (Garey and Johnson, 1979; Sahni and Gonzalez, 1976).
Therefore, most methods are heuristics that find a good, but not
necessarily optimal, order. Hahsler (2017) gives an overview and an
experimental comparison of the methods.

Seriation methods are managed via a registry. See
[`list_seriation_methods()`](https://michael.hahsler.net/seriation/reference/registry_for_seriation_methods.md)
for help. In the following, we focus on discussing the methods provided
by the package seriation. Some methods that use optional packages need
to be registered first using a `register_*()` function.

The available control options, default settings, and a description for
each algorithm can be retrieved using
`get_seriation_method(name = "<seriation method>")`. Some control
parameters are also described in more detail below.

Some methods are very slow, and progress can be printed using the
control parameter `verbose = TRUE`.

Surveys of seriation and matrix reordering methods are given by Liiv
(2010) and by Behrisch et al. (2016) with a focus on visualization.

Many seriation methods (heuristically) optimize (minimize or maximize)
an objective function often called seriation criterion. The value of the
seriation criterion for a given order can be calculated using
[`criterion()`](https://michael.hahsler.net/seriation/reference/criterion.md).
In this manual page, we list the criterion that is optimized by each
method after its description. If no criterion is mentioned, then the
method does not directly optimize a criterion. A definition of the
different seriation criteria can be found on the
[`criterion()`](https://michael.hahsler.net/seriation/reference/criterion.md)
manual page.

A seriation order can be visualized with
[`pimage()`](https://michael.hahsler.net/seriation/reference/pimage.md),
[`dissplot()`](https://michael.hahsler.net/seriation/reference/dissplot.md),
[`profile_plot()`](https://michael.hahsler.net/seriation/reference/profile_plot.md),
and
[`order_plot()`](https://michael.hahsler.net/seriation/reference/order_plot.md).

The available methods are described in the sections below. Methods for
distance matrices are listed first, followed by methods for general
matrices. For general **arrays** no built-in methods are currently
available. The descriptions are created from the entries in the method
registry (see
[registry_for_seriation_methods](https://michael.hahsler.net/seriation/reference/registry_for_seriation_methods.md)).

## Seriation methods for distance matrices (dist)

One-mode two-way data must be provided as a dist object (not a symmetric
matrix). Similarities have to be transformed into dissimilarities.
Seriation algorithms fall into different groups based on the approach. A
list with all methods and the available parameters is available
[here](https://michael.hahsler.net/seriation/articles/seriation_methods_dist.html).
[Hahsler
(2017)](https://michael.hahsler.net/research/paper/EJOR_seriation_2016.pdf)
gives a more detailed description and an experimental comparison of the
most popular methods. The time complexity of a method is given for the
default settings, where \\n\\ is the number of objects.

### Anti-Robinson Optimization

These methods try to reorder the matrix such that values increase when
moving away from the diagonal (i.e., approximate an anti-Robinson
structure).

- **`"ARSA"`**: Minimize the linear seriation criterion using simulated
  annealing (Brusco et al, 2008).

  Anti-Robinson seriation by simulated annealing (Brusco et al., 2008).
  The algorithm automatically finds a suitable start temperature and
  calculates the needed number of iterations. The algorithm gets slow
  for a large number of objects. The speed can be improved by lowering
  the cooling parameter `"cool"` or increasing the minimum temperature
  `"tmin"`. However, this will decrease the seriation quality. The run
  time is proportional to the number of cooling steps `nloop`, which is
  determined by the automatically found start temperature, `"tmin"` and
  `"cool"`.

  Properties:

  - optimizes: `LS` (Linear seriation criterion)

  - randomized: TRUE

  - time complexity: \\O(try\\multiplier \cdot n^2 \cdot nloop)\\

  Control parameters:

  - `cool` (default: `0.5`): cooling factor (smaller means faster
    cooling)

  - `tmin` (default: `1e-04`): stopping temperature

  - `swap_to_inversion` (default: `0.5`): probability for swap vs
    inversion local move

  - `try_multiplier` (default: `100`): number of local move tries per
    object

  - `verbose` (default: `FALSE`)

- **`"BBURCG"`**: Minimize the unweighted row/column gradient by
  branch-and-bound (Brusco and Stahl 2005). This is only feasible for a
  relatively small number of objects.

  Gradient measure seriation by branch-and-bound (Brusco and Stahl,
  2005). The methods use branch-and-bound to minimize the unweighted
  gradient measure (`"BBURCG"`) and the weighted gradient measure
  (`"BBWRCG"`). This type of optimization is only feasible for a small
  number of objects (\< 50 objects).

  For BBURCG, the control parameter `"eps"` can be used to relax the
  problem by defining that a distance needs to be eps larger to count as
  a violation. This relaxation will improve the speed, but miss some
  Robinson events. The default value is 0.

  Properties:

  - optimizes: `Gradient_raw` (Unweighted gradient condition)

  - randomized: FALSE

  - time complexity: \\O(n!)\\

  Control parameters:

  - `eps` (default: `0`): Distances need to be at least eps to count as
    violations

  - `verbose` (default: `FALSE`)

- **`"BBWRCG"`**: Minimize the weighted row/column gradient by
  branch-and-bound (Brusco and Stahl 2005). This is only feasible for a
  relatively small number of objects.

  Properties:

  - optimizes: `Gradient_weighted` (Weighted gradient condition)

  - randomized: FALSE

  - time complexity: \\O(n!)\\

  Control parameters:

  - `eps` (default: `0`): Distances need to be at least eps to count as
    violations

  - `verbose` (default: `FALSE`)

### Dendrogram leaf order

These methods create a dendrogram using hierarchical clustering and then
derive the seriation order from the leaf order in the dendrogram. Leaf
reordering may be applied.

- **`"HC"`**: Using the order of the leaf nodes in a dendrogram obtained
  by hierarchical clustering

  Uses the order of the leaf nodes in a dendrogram obtained by
  hierarchical clustering as a simple seriation technique. This method
  applies hierarchical clustering
  ([`stats::hclust()`](https://rdrr.io/r/stats/hclust.html)) to `x`. The
  clustering method can be given using a `"linkage"` element in the
  `control` list. If omitted, the default `"complete"` is used. For
  convenience, the other methods (`"HC_single"`, `"HC_complete"`,
  `"HC_average"`, `"HC_ward"`) are provided as shortcuts.

  Properties:

  - optimizes: N/A

  - randomized: FALSE

  - time complexity: \\O(n^3)\\

  Control parameters:

  - `hclust` (default: `NULL`): a precomputed hclust object (optional)

  - `linkage` (default: `"complete"`): hclust method

- **`"HC_average"`**: Using the order of the leaf nodes in a dendrogram
  obtained by hierarchical clustering (avg. link).

  Properties:

  - optimizes: N/A

  - randomized: FALSE

  - time complexity: \\O(n^3)\\

  Control parameters: none

- **`"HC_complete"`**: Using the order of the leaf nodes in a dendrogram
  obtained by hierarchical clustering (complete link).

  Properties:

  - optimizes: N/A

  - randomized: FALSE

  - time complexity: \\O(n^3)\\

  Control parameters: none

- **`"HC_single"`**: Using the order of the leaf nodes in a dendrogram
  obtained by hierarchical clustering (single link)

  Properties:

  - optimizes: N/A

  - randomized: FALSE

  - time complexity: \\O(n^3)\\

  Control parameters: none

- **`"HC_ward"`**: Using the order of the leaf nodes in a dendrogram
  obtained by hierarchical clustering (Ward's method).

  Properties:

  - optimizes: N/A

  - randomized: FALSE

  - time complexity: \\O(n^3)\\

  Control parameters: none

- **`"OLO"`**: Using the order of the leaf nodes in a dendrogram
  obtained by hierarchical clustering and reordered with optimal leaf
  ordering (Bar-Joseph et al., 2001)

  The methods `"OLO"`, `"OLO_single"`, `"OLO_average"`, `"OLO_complete"`
  and `"OLO_ward"` start with a dendrogram and produce an optimal leaf
  ordering that minimizes the sum of the distances along the
  (Hamiltonian) path connecting the leaves in the given order
  (Bar-Joseph et al., 2001). The algorithm's time complexity is
  \\O(n^3)\\. Note that non-finite distance values are not allowed.

  Properties:

  - optimizes: `Path_length` (restricted by dendrogram)

  - randomized: FALSE

  - time complexity: \\O(n^3)\\

  Control parameters:

  - `hclust` (default: `NULL`): a precomputed hclust object (optional)

  - `linkage` (default: `"complete"`): hclust method

- **`"OLO_average"`**: Using the order of the leaf nodes in a dendrogram
  obtained by hierarchical clustering and reordered with optimal leaf
  ordering (Bar-Joseph et al., 2001) (avg. link)

  Properties:

  - optimizes: `Path_length` (restricted by dendrogram)

  - randomized: FALSE

  - time complexity: \\O(n^3)\\

  Control parameters: none

- **`"OLO_complete"`**: Using the order of the leaf nodes in a
  dendrogram obtained by hierarchical clustering and reordered with
  optimal leaf ordering (Bar-Joseph et al., 2001) (complete link)

  Properties:

  - optimizes: `Path_length` (restricted by dendrogram)

  - randomized: FALSE

  - time complexity: \\O(n^3)\\

  Control parameters: none

- **`"OLO_single"`**: Using the order of the leaf nodes in a dendrogram
  obtained by hierarchical clustering and reordered with optimal leaf
  ordering (Bar-Joseph et al., 2001) (single link)

  Properties:

  - optimizes: `Path_length` (restricted by dendrogram)

  - randomized: FALSE

  - time complexity: \\O(n^3)\\

  Control parameters: none

- **`"OLO_ward"`**: Using the order of the leaf nodes in a dendrogram
  obtained by hierarchical clustering and reordered with optimal leaf
  ordering (Bar-Joseph et al., 2001) (Ward's method)

  Properties:

  - optimizes: `Path_length` (restricted by dendrogram)

  - randomized: FALSE

  - time complexity: \\O(n^3)\\

  Control parameters: none

- **`"GW"`**: Using the order of the leaf nodes in a dendrogram obtained
  by hierarchical clustering and reordered by the Gruvaeus and
  Wainer (1972) heuristic

  Method `"GW"` and its shortcuts `"GW_single"`, `"GW_average"`,
  `"GW_complete"` and `"GW_ward"` use an algorithm developed by Gruvaeus
  and Wainer (1972) as implemented in
  [`gclus::reorder.hclust()`](https://rdrr.io/pkg/gclus/man/hclust.html)
  (Hurley, 2004). The clusters are ordered at each level so that the
  objects at the edge of each cluster are adjacent to the nearest object
  outside the cluster. The method produces a unique order.

  The methods start with a dendrogram created by
  [`hclust()`](https://rdrr.io/r/stats/hclust.html). As the `"linkage"`
  element in the `control` list, a clustering method (default
  `"average"`) can be specified. Alternatively, an `hclust` object can
  be supplied using an element named `"hclust"`.

  A dendrogram (binary tree) has \\2^{n-1}\\ internal nodes (subtrees)
  and the same number of leaf orderings. That is, at each internal node,
  the left and right subtree (or leaves) can be swapped or, in terms of
  a dendrogram, be flipped. The leaf-node reordering heuristic tries to
  minimize the Hamiltonian path length restricted by the dendrogram.

  Properties:

  - optimizes: `Path_length` (restricted by dendrogram)

  - randomized: FALSE

  - time complexity: \\O(n^3)\\

  Control parameters:

  - `hclust` (default: `NULL`): a precomputed hclust object (optional)

  - `linkage` (default: `"complete"`): hclust method

- **`"GW_average"`**: Using the order of the leaf nodes in a dendrogram
  obtained by hierarchical clustering and reordered by the Gruvaeus and
  Wainer (1972) heuristic (avg.link)

  Properties:

  - optimizes: `Path_length` (restricted by dendrogram)

  - randomized: FALSE

  - time complexity: \\O(n^3)\\

  Control parameters: none

- **`"GW_complete"`**: Using the order of the leaf nodes in a dendrogram
  obtained by hierarchical clustering and reordered by the Gruvaeus and
  Wainer (1972) heuristic (complete link)

  Properties:

  - optimizes: `Path_length` (restricted by dendrogram)

  - randomized: FALSE

  - time complexity: \\O(n^3)\\

  Control parameters: none

- **`"GW_single"`**: Using the order of the leaf nodes in a dendrogram
  obtained by hierarchical clustering and reordered by the Gruvaeus and
  Wainer (1972) heuristic (single link)

  Properties:

  - optimizes: `Path_length` (restricted by dendrogram)

  - randomized: FALSE

  - time complexity: \\O(n^3)\\

  Control parameters: none

- **`"GW_ward"`**: Using the order of the leaf nodes in a dendrogram
  obtained by hierarchical clustering and reordered by the Gruvaeus and
  Wainer (1972) heuristic (Ward's method)

  Properties:

  - optimizes: `Path_length` (restricted by dendrogram)

  - randomized: FALSE

  - time complexity: \\O(n^3)\\

  Control parameters: none

- **`"DendSer"`**: Dendrogram seriation (Earle and Hurley, 2015).

  Uses heuristic dendrogram seriation to optimize for various criteria
  (Earle and Hurley, 2015). The DendSer code has to be first registered
  with
  [`register_DendSer()`](https://michael.hahsler.net/seriation/reference/register_DendSer.md).
  A detailed description can be found on the manual page for
  [`register_DendSer()`](https://michael.hahsler.net/seriation/reference/register_DendSer.md).

  Properties:

  - optimizes: N/A

  - randomized: FALSE

  - time complexity: \\O(n^3)\\

  - registered by:
    [`register_DendSer()`](https://michael.hahsler.net/seriation/reference/register_DendSer.md)

  Control parameters:

  - `h` (default: `NULL`): an hclust object (optional)

  - `method` (default: `"complete"`): hclust linkage method

  - `criterion` (default: `NULL`): criterion to optimize the dendrogram
    for

  - `DendSer_args` (default: `NULL`): more arguments are passed on to
    DendSer (? DendSer)

  - `verbose` (default: `FALSE`)

- **`"DendSer_ARc"`**: Dendrogram seriation for Anti-Robinson form cost
  (Earle and Hurley, 2015).

  Properties:

  - optimizes: `ARc` (Anti-Robinson form cost restricted by dendrogram)

  - randomized: FALSE

  - time complexity: \\O(n^3)\\

  - registered by:
    [`register_DendSer()`](https://michael.hahsler.net/seriation/reference/register_DendSer.md)

  Control parameters:

  - `h` (default: `NULL`): an hclust object (optional)

  - `method` (default: `"complete"`): hclust linkage method

  - `criterion` (default: `NULL`): criterion to optimize the dendrogram
    for

  - `DendSer_args` (default: `NULL`): more arguments are passed on to
    DendSer (? DendSer)

  - `verbose` (default: `FALSE`)

- **`"DendSer_BAR"`**: Dendrogram seriation with BAR (Earle and Hurley,
  2015).

  Properties:

  - optimizes: `BAR` (banded anti-Robinson form restricted by
    dendrogram)

  - randomized: FALSE

  - time complexity: \\O(n^3)\\

  - registered by:
    [`register_DendSer()`](https://michael.hahsler.net/seriation/reference/register_DendSer.md)

  Control parameters:

  - `h` (default: `NULL`): an hclust object (optional)

  - `method` (default: `"complete"`): hclust linkage method

  - `criterion` (default: `NULL`): criterion to optimize the dendrogram
    for

  - `DendSer_args` (default: `NULL`): more arguments are passed on to
    DendSer (? DendSer)

  - `verbose` (default: `FALSE`)

- **`"DendSer_LPL"`**: Dendrogram seriation for Lazy path length (Earle
  and Hurley, 2015).

  Properties:

  - optimizes: `Lazy_path_length` (restricted by dendrogram)

  - randomized: FALSE

  - time complexity: \\O(n^3)\\

  - registered by:
    [`register_DendSer()`](https://michael.hahsler.net/seriation/reference/register_DendSer.md)

  Control parameters:

  - `h` (default: `NULL`): an hclust object (optional)

  - `method` (default: `"complete"`): hclust linkage method

  - `criterion` (default: `NULL`): criterion to optimize the dendrogram
    for

  - `DendSer_args` (default: `NULL`): more arguments are passed on to
    DendSer (? DendSer)

  - `verbose` (default: `FALSE`)

- **`"DendSer_PL"`**: Dendrogram seriation for Path length (Earle and
  Hurley, 2015).

  Properties:

  - optimizes: `Path_length` (restricted by dendrogram)

  - randomized: FALSE

  - time complexity: \\O(n^3)\\

  - registered by:
    [`register_DendSer()`](https://michael.hahsler.net/seriation/reference/register_DendSer.md)

  Control parameters:

  - `h` (default: `NULL`): an hclust object (optional)

  - `method` (default: `"complete"`): hclust linkage method

  - `criterion` (default: `NULL`): criterion to optimize the dendrogram
    for

  - `DendSer_args` (default: `NULL`): more arguments are passed on to
    DendSer (? DendSer)

  - `verbose` (default: `FALSE`)

- **`"MST"`**: Order in which the objects are added to a minimum
  spanning tree (MST) by Prim's algorithm (Bezdek and Hathaway, 2002)

  Computes the order in which the objects are added to a minimum
  spanning tree (MST) by Prim's algorithm: It starts with an object and
  repeatedly adds the object that is closest to any object already in
  the tree. When the tree enters a tight group of objects, the closest
  remaining objects are the other members of that group. All objects of
  a compact cluster are therefore added one after the other before the
  tree needs to make a long jump to the next cluster. This method is
  identical to single-link hierarchical clustering, but is is faster and
  creates a specific leaf order.

  This method is used by visual assessment of (clustering) tendency
  (VAT) of Bezdek and Hathaway (2002). To prevent zigzagging, it starts
  with one of the two objects that have the largest pair-wise distance.
  Ties are broken by prefering the object clostest to the most resently
  added object.

  Properties:

  - optimizes: N/A

  - randomized: TRUE

  - time complexity: \\O(n^2)\\

  Control parameters:

  - `start` (default: `"largest_distance_lower_id"`): start object: an
    object of the longest edge ("largest_distance_random_id",
    "largest_distance_lower_id" or "largest_distance_higher_id") or the
    id (index) of an object (e.g., 1 for the first object)

  - `ties` (default: `"closest_to_last"`): tie-breaking: "lower_id"
    (smallest id/index) or "closest_to_last" (prefer objects closest to
    the most recently added object

- **`"optics"`**: Use ordering points to identify the clustering
  structure (OPTICS) to create an order

  OPTICS uses the order in which the objects are added to a minimum
  spanning tree (MST) based on the mutual-reachability distance.

  Properties:

  - optimizes: N/A

  - randomized: FALSE

  - time complexity: \\O(n^2)\\

  - registered by:
    [`register_optics()`](https://michael.hahsler.net/seriation/reference/register_optics.md)

  Control parameters:

  - `eps` (default: `Inf`): upper limit of the size of the epsilon
    neighborhood (see ? optics)

  - `minPts` (default: `5`): minimum density for dense neighborhoods

### Traveling Salesperson Problem Solvers

These methods minimize the Hamiltonian path length to place similar
points close to each other.

- **`"TSP"`**: Minimize Hamiltonian path length with a TSP solver.

  Uses a traveling salesperson problem solver to minimize the
  Hamiltonian path length. The solvers in `TSP` are used (see
  [`TSP::solve_TSP()`](https://michael.hahsler.net/TSP/reference/solve_TSP.html)).
  The time complexity is given for the default solver (arbitrary
  insertion followed by 2-opt improvement, see the `TSP` documentation).
  Other solvers have different complexities (exact solvers like Concorde
  need exponential time in the worst case). The solver method can be
  passed on via the `control` argument, e.g.,
  `control = list(method = "two_opt")`. The default is the best of 10
  runs of the arbitrary insertion heuristic with 2-opt improvement.

  The objects `start` and `end` (index or label) can be given in
  `control` to fix the first and/or the last object of the order, e.g.,
  `control = list(start = 5, end = 12)`. The fixed objects are connected
  to the dummy city that is used for cutting the tour with distance 0
  and all other objects have a large distance to it.

  Since a tour returned by a TSP solver is a connected circle and we are
  looking for a path representing a linear order, we need to find the
  best cutting point. Climer and Zhang (2006) suggest adding a dummy
  city with equal distance to each other city before generating the
  tour. The place of this dummy city in an optimal tour with minimal
  length is the best cutting point (it lies between the most distant
  cities).

  Properties:

  - optimizes: `Path_length`

  - randomized: TRUE

  - time complexity: \\O(rep \cdot n^2)\\

  Control parameters:

  - `method` (default: `"arbitrary insertion"`): used TSP method (see ?
    solve_TSP)

  - `rep` (default: `10`): number of random restarts

  - `two_opt` (default: `TRUE`): use the 2-opt improvement heuristic?

  - `start` (default: `NULL`): object (index or label) that is the first
    object in the order

  - `end` (default: `NULL`): object (index or label) that is the last
    object in the order

### Quadratic Assignment Heuristics

These methods formulate the optimization problem for several criteria as
a QAP and use a heuristic solver.

- **`"QAP_LS"`**: Quadratic assignment problem formulation for seriation
  solved using a simulated annealing solver to minimize the Linear
  Seriation Problem (LS) criterion (Hubert and Schultz 1976).

  Quadratic assignment problem seriation (Hahsler, 2017). The methods
  `"QAP_LS"`, `"QAP_2SUM"`, `"QAP_BAR"` and `"QAP_Inertia"` formulate
  the seriation problem as a quadratic assignment problem and apply a
  simulated annealing solver to find a good solution. These methods
  minimize the Linear Seriation Problem (LS) formulation (Hubert and
  Schultz, 1976), the 2-Sum Problem formulation (Barnard, Pothen, and
  Simon, 1993), the banded anti-Robinson form (BAR), or the inertia
  criterion.

  `control` parameters are passed on to
  [`qap::qap()`](https://michael.hahsler.net/qap/reference/qap.html).
  The time complexity is given for the default solver of
  [`qap::qap()`](https://michael.hahsler.net/qap/reference/qap.html)
  (simulated annealing). An important parameter is `rep` to return the
  best result from the given number of repetitions with random restarts.
  The default is 1, but bigger numbers result in better and more stable
  results.

  Properties:

  - optimizes: `LS` (Linear seriation criterion)

  - randomized: TRUE

  - time complexity: \\O(rep \cdot n^2)\\

  Control parameters: none

- **`"QAP_2SUM"`**: Quadratic assignment problem formulation for
  seriation solved using a simulated annealing solver to minimize the
  2-Sum Problem criterion (Barnard, Pothen, and Simon 1993).

  Properties:

  - optimizes: `2SUM` (2-sum criterion)

  - randomized: TRUE

  - time complexity: \\O(rep \cdot n^2)\\

  Control parameters: none

- **`"QAP_BAR"`**: Quadratic assignment problem formulation for
  seriation solved using a simulated annealing solver to minimize the
  banded anti-Robinson form (Hahsler, 2017).

  Properties:

  - optimizes: `BAR` (Banded anti-robinson form)

  - randomized: TRUE

  - time complexity: \\O(rep \cdot n^2)\\

  Control parameters:

  - `b` (default: a function): bandwidth (default is 20%)

- **`"QAP_Inertia"`**: Quadratic assignment problem formulation for
  seriation solved using a simulated annealing solver to minimize the
  Inertia criterion (Hahsler, 2017).

  Properties:

  - optimizes: `Inertia`

  - randomized: TRUE

  - time complexity: \\O(rep \cdot n^2)\\

  Control parameters: none

### Spectral Methods

These methods minimize the 2-Sum criterion using the Fiedler vector of
the similarity matrix's Laplacian.

- **`"Spectral"`**: Spectral seriation (Ding and He 2004) uses a
  relaxation to minimize the 2-Sum Problem (Barnard, Pothen, and Simon
  1993). It uses the order of the Fiedler vector of the similarity
  matrix's Laplacian.

  Spectral seriation (`"Spectral"` and `"Spectral_norm"`, Ding and
  He, 2004) uses a relaxation to minimize the 2-Sum Problem (Barnard,
  Pothen, and Simon, 1993). It uses the order of the Fiedler vector of
  the similarity matrix's (normalized) Laplacian.

  Spectral seriation gives a good trade-off between seriation quality
  and scalability (see Hahsler, 2017).

  The first and the last object of the order can be fixed with the
  control arguments `start` and `end` (objects as index or label; both
  need to be given). Their values are fixed to -1 and 1 and the values
  of the other objects are found by solving the resulting system of
  equations of the Laplacian (a Dirichlet problem), so all other objects
  are placed between them.

  Properties:

  - optimizes: `2SUM` (2-sum criterion)

  - randomized: FALSE

  - time complexity: \\O(n^3)\\

  Control parameters:

  - `start` (default: `NULL`)

  - `end` (default: `NULL`)

- **`"Spectral_norm"`**: Spectral seriation (Ding and He 2004) uses a
  relaxation to minimize the 2-Sum Problem (Barnard, Pothen, and Simon
  1993). It uses the order of the Fiedler vector of the similarity
  matrix's normalized Laplacian.

  Spectral seriation (`"Spectral"` and `"Spectral_norm"`, Ding and
  He, 2004) uses a relaxation to minimize the 2-Sum Problem (Barnard,
  Pothen, and Simon, 1993). It uses the order of the Fiedler vector of
  the similarity matrix's (normalized) Laplacian.

  Spectral seriation gives a good trade-off between seriation quality
  and scalability (see Hahsler, 2017).

  Properties:

  - optimizes: `2SUM` (2-sum criterion)

  - randomized: FALSE

  - time complexity: \\O(n^3)\\

  Control parameters: none

### Dimensionality reduction

Find a seriation order by reducing the dimensionality to 1 dimension.
This is typically done by minimizing a stress measure or the
reconstruction error.

- **`"MDS"`**: Order along the 1D classical metric multidimensional
  scaling

  Orders along the 1D classical metric multidimensional scaling.
  `control` parameters are passed on to
  [`stats::cmdscale()`](https://rdrr.io/r/stats/cmdscale.html).

  Note that dimensionality reduction to a single dimension is a very
  difficult discrete optimization problem. For example, MDS algorithms
  used for a single dimension tend to end up in local optima (see Maier
  and De Leeuw, 2015). However, ordering along a single component of MDS
  generally provides results that are good enough for applications like
  visualization.

  Properties:

  - optimizes: `MDS_stress` (Euclidean distances)

  - randomized: FALSE

  - time complexity: \\O(n^3)\\

  Control parameters:

  - `add` (default: `FALSE`): make the distances Euclidean using an
    additive constant (see ? cmdscale)

- **`"MDS_angle"`**: Order by the angular order in the 2D MDS projection
  space split by the largest gap

  Finds a 2D configuration using MDS
  ([`stats::cmdscale()`](https://rdrr.io/r/stats/cmdscale.html)) to
  approximate the eigenvectors of the covariance matrix in the original
  data matrix. Orders by the angle in this space and splits the order by
  the largest gap between adjacent angles. A similar method was used by
  Friendly (2002) to order variables in correlation matrices by angles
  of the first two eigenvectors.

  Properties:

  - optimizes: N/A

  - randomized: FALSE

  - time complexity: \\O(n^3)\\

  Control parameters:

  - `add` (default: `FALSE`): make the distances Euclidean using an
    additive constant (see ? cmdscale)

- **`"isoMDS"`**: Order along the 1D Kruskal's non-metric
  multidimensional scaling

  Orders along the 1D Kruskal's non-metric multidimensional scaling
  (Kruskal, 1964). Package `vegan` provides optional methods. Call
  [`register_vegan()`](https://michael.hahsler.net/seriation/reference/register_vegan.md)
  to register `"monoMDS"` and `"metaMDS"`. `"monoMDS"` is an alternative
  implementation, and `"metaMDS"` is a version that uses random restarts
  for stability. `control` parameters are passed on to
  [`MASS::isoMDS()`](https://rdrr.io/pkg/MASS/man/isoMDS.html),
  [`vegan::monoMDS()`](https://vegandevs.github.io/vegan/reference/monoMDS.html)
  or
  [`vegan::metaMDS()`](https://vegandevs.github.io/vegan/reference/metaMDS.html).

  Properties:

  - optimizes: `MDS_stress` (with monotonic transformation)

  - randomized: FALSE

  - time complexity: \\O(n^3 + n^2 \cdot maxit)\\

  Control parameters:

  - `add` (default: `1e-09`): small constant to avoid 0 distances

  - `maxit` (default: `50`): maximum number of iterations

  - `trace` (default: `FALSE`): trace optimization

  - `tol` (default: `0.001`): convergence tolerance

  - `p` (default: `2`): power for Minkowski distance in the
    configuration space

- **`"isomap"`**: Isometric feature mapping ordination (Tenenbaum, 2000)

  Orders along the 1D isometric feature mapping (Tenenbaum, 2000). This
  method is available after calling
  [`register_vegan()`](https://michael.hahsler.net/seriation/reference/register_vegan.md).
  `control` parameters are passed on to
  [`vegan::isomap()`](https://vegandevs.github.io/vegan/reference/isomap.html).

  Properties:

  - optimizes: N/A

  - randomized: FALSE

  - time complexity: \\O(n^3)\\

  - registered by:
    [`register_vegan()`](https://michael.hahsler.net/seriation/reference/register_vegan.md)

  Control parameters:

  - `k` (default: `30`): number of shortest dissimilarities retained for
    a point

  - `path` (default: `"shortest"`): method used to estimate the shortest
    path ("shortest"/"extended")

- **`"monoMDS"`**: Kruskal's (1964a,b) non-metric multidimensional
  scaling (NMDS) using monotone regression.

  Properties:

  - optimizes: `MDS_stress` (Kruskal's monotone regression stress)

  - randomized: TRUE

  - time complexity: \\O(n^2 \cdot maxit)\\

  - registered by:
    [`register_vegan()`](https://michael.hahsler.net/seriation/reference/register_vegan.md)

  Control parameters:

  - `y` (default: “): See ? monoMDS for help

  - `model` (default: `"global"`)

  - `threshold` (default: `0.8`)

  - `maxit` (default: `200`)

  - `weakties` (default: `TRUE`)

  - `stress` (default: `1`)

  - `scaling` (default: `TRUE`)

  - `pc` (default: `TRUE`)

  - `smin` (default: `1e-04`)

  - `sfgrmin` (default: `1e-07`)

  - `sratmax` (default: `0.999999`)

- **`"metaMDS"`**: Nonmetric Multidimensional Scaling with Stable
  Solution from Random Starts.

  Properties:

  - optimizes: `MDS_stress` (Kruskal's monotone regression stress)

  - randomized: FALSE

  - time complexity: \\O(trymax \cdot n^2 \cdot maxit)\\

  - registered by:
    [`register_vegan()`](https://michael.hahsler.net/seriation/reference/register_vegan.md)

  Control parameters:

  - `distance` (default: `"bray"`): see ? metaMDS for help

  - `try` (default: `20`)

  - `trymax` (default: `20`)

  - `engine` (default: `"monoMDS"`)

  - `autotransform` (default: `TRUE`)

  - `noshare` (default: `FALSE`)

  - `wascores` (default: `TRUE`)

  - `expand` (default: `TRUE`)

  - `trace` (default: `0`)

  - `plot` (default: `FALSE`)

  - `previous.best` (default: “)

  - `verbose` (default: `FALSE`)

- **`"Sammon_mapping"`**: Order along the 1D Sammon's non-linear mapping

  Orders along the 1D Sammon's non-linear mapping (Sammon, 1969).
  `control` parameters are passed on to
  [`MASS::sammon()`](https://rdrr.io/pkg/MASS/man/sammon.html).

  Properties:

  - optimizes: `MDS_stress` (scale free, weighted stress called Sammon's
    error)

  - randomized: FALSE

  - time complexity: \\O(n^3 + n^2 \cdot niter)\\

  Control parameters:

  - `add` (default: `1e-09`): small constant to avoid 0 distances

  - `niter` (default: `100`): maximum number of iterations

  - `trace` (default: `FALSE`): trace optimization

  - `magic` (default: `0.2`): initial value of the step size constant in
    diagonal Newton method

  - `tol` (default: `1e-04`): tolerance for stopping in units of stress

- **`"MDS_smacof"`**: Seriation based on multidimensional scaling using
  stress majorization (de Leeuw & Mair, 2009).

  Performs seriation using stress majorization with several
  transformation functions (de Leeuw and Mair, 2009). This method has to
  be registered first using
  [`register_smacof()`](https://michael.hahsler.net/seriation/reference/register_smacof.md).

  Properties:

  - optimizes: `smacof_stress0` (MDS stress)

  - randomized: FALSE

  - time complexity: \\O(n^3 + n^2 \cdot itmax)\\

  - registered by:
    [`register_smacof()`](https://michael.hahsler.net/seriation/reference/register_smacof.md)

  Control parameters:

  - `type` (default: `"ratio"`): MDS type: "interval", "ratio",
    "ordinal" (nonmetric MDS)

  - `init` (default: `"torgerson"`): start configuration method
    ("torgerson"/"random")

  - `relax` (default: `FALSE`): use block relaxation for majorization?

  - `modulus` (default: `1`): number of smacof iterations per monotone
    regression call

  - `itmax` (default: `1000`): maximum number of iterations

  - `eps` (default: `1e-06`): convergence criterion

  - `verbose` (default: `FALSE`)

- **`"tsne"`**: Use 1D t-distributed stochastic neighbor embedding
  (t-SNE) of a distance matrix to create an order (van der Maaten and
  Hinton, 2008).

  Properties:

  - optimizes: N/A

  - randomized: TRUE

  - time complexity: \\O(n^3 + n log n \cdot max\\iter)\\

  - registered by:
    [`register_tsne()`](https://michael.hahsler.net/seriation/reference/register_tsne.md)

  Control parameters:

  - `max_iter` (default: `1000`): number of iterations

  - `theta` (default: `0.5`): speed/accuracy trade-off (increase for
    less accuracy)

  - `perplexity` (default: `NULL`): perplexity parameter (calculated as
    n - 1 / 3)

  - `eta` (default: `100`): learning rate

  - `mds` (default: `TRUE`): start from a classical MDS solution

  - `verbose` (default: `FALSE`)

- **`"umap"`**: Use 1D Uniform manifold approximation and projection
  (UMAP) embedding of the distances to create an order (McInnes and
  Healy, 2018)

  Properties:

  - optimizes: N/A

  - randomized: TRUE

  - time complexity: \\O(n^2 log n + n \cdot n\\neighbors \cdot
    n\\epochs)\\

  - registered by:
    [`register_umap()`](https://michael.hahsler.net/seriation/reference/register_umap.md)

  Control parameters:

  - `n_neighbors` (default: `NA`): see ? umap::umap for help

  - `n_components` (default: `1`)

  - `metric` (default: `"euclidean"`)

  - `n_epochs` (default: `1000`)

  - `input` (default: `NA`)

  - `init` (default: `"spectral"`)

  - `min_dist` (default: `0.1`)

  - `set_op_mix_ratio` (default: `1`)

  - `local_connectivity` (default: `1`)

  - `bandwidth` (default: `1`)

  - `alpha` (default: `0.001`)

  - `gamma` (default: `1`)

  - `negative_sample_rate` (default: `5`)

  - `a` (default: `NA`)

  - `b` (default: `NA`)

  - `spread` (default: `1`)

  - `random_state` (default: `NA`)

  - `transform_state` (default: `NA`)

  - `knn` (default: `NA`)

  - `knn_repeats` (default: `1`)

  - `verbose` (default: `FALSE`)

  - `umap_learn_args` (default: `NA`)

### Exact methods and Heuristics for different Criteria

These methods try to optimize a seriation criterion directly using an
exhaustive search (`"Enumerate"`) or a heuristic approach.

- **`"Enumerate"`**: Enumerate all permutations

  Finds the optimal permutation given a seriation criterion by complete
  enumeration of all permutations.

  Note: The number of permutations for \\n\\ objects is \\n!\\. Complete
  enumeration is only possible for tiny problems (\< 10 objects) and is
  limited on most systems to a problem size of up to 12 objects.

  Properties:

  - optimizes: N/A

  - randomized: FALSE

  - time complexity: \\O(n! \cdot n^3)\\

  Control parameters:

  - `criterion` (default: `"Gradient_weighted"`): Criterion measure to
    optimize

  - `verbose` (default: `FALSE`)

- **`"GA"`**: Use a genetic algorithm to optimize for various criteria.

  The GA code has to be first registered with
  [`register_GA()`](https://michael.hahsler.net/seriation/reference/register_GA.md).
  A detailed description can be found on the manual page for
  [`register_GA()`](https://michael.hahsler.net/seriation/reference/register_GA.md).

  Properties:

  - optimizes: N/A

  - randomized: TRUE

  - time complexity: \\O(maxiter \cdot popSize \cdot n^2)\\

  - registered by:
    [`register_GA()`](https://michael.hahsler.net/seriation/reference/register_GA.md)

  Control parameters:

  - `criterion` (default: `"BAR"`): criterion to be optimized

  - `suggestions` (default: `c("TSP", "QAP_LS", "Spectral")`): seed the
    population with these seriation methods

  - `selection` (default: a function): selection operator function

  - `crossover` (default: a function): crossover operator function

  - `mutation` (default: a function): mutation operator function

  - `pcrossover` (default: `0.8`): probability for crossover

  - `pmutation` (default: `0.1`): probability of mutations

  - `popSize` (default: `100`): population size

  - `maxiter` (default: `1000`): maximum number of generations

  - `run` (default: `50`): stop after run generations without
    improvement

  - `parallel` (default: `FALSE`): use multiple cores?

  - `verbose` (default: `FALSE`)

- **`"GSA"`**: Minimize a specified seriation measure (criterion) using
  simulated annealing. (Hahsler, Buchta, and Hornik, 2023)

  General simulated annealing (Hahsler, Buchta, and Hornik, 2023)
  implements simulated annealing similar to the ARSA method (Brusco et
  al., 2008), which can optimize for any criterion measure defined in
  `seriation`. By default, the algorithm optimizes for the raw gradient
  measure, and is warm started with the result of spectral seriation
  (2-Sum problem) since Hahsler (2017) shows that 2-Sum solutions are
  similar to solutions for the gradient measure. This method was first
  introduced in version 1.5.0 of the R package `seriation`.

  Use `warmstart = "random"` for no warm start.

  The initial temperature `t0` and minimum temperature `tmin` can be
  set. If `t0` is not set, then it is estimated by sampling uphill moves
  and setting `t0` such that the median uphill move has a probability of
  `tinitialaccept`. Using the cooling rate `cool`, the number of
  iterations (cooling steps) `nloop` to go from `t0` to `tmin` is
  calculated. The time complexity is given for the default criterion
  (the raw gradient measure).

  Several popular local neighborhood functions are provided, and new
  ones can be defined (see
  [`?LS`](https://michael.hahsler.net/seriation/reference/LS.md)). Local
  moves are tried in each iteration `nlocal` times the number of
  objects.

  Note that this is an R implementation repeatedly calling the criterion
  function, which is very slow.

  Properties:

  - optimizes: N/A

  - randomized: TRUE

  - time complexity: \\O(nloop \cdot n^4)\\

  Control parameters:

  - `criterion` (default: `"Gradient_raw"`): Criterion measure to
    optimize

  - `cool` (default: `0.5`): cooling factor (smaller means faster
    cooling)

  - `t_min` (default: `1e-07`): stopping temperature

  - `localsearch` (default: `"LS_insert"`): used local search move
    function

  - `try_multiplier` (default: `5`): number of local move tries per
    object

  - `t0` (default: `NA`): initial temperature (if NA then it is
    estimated)

  - `p_initial_accept` (default: `0.01`): Probability to accept a bad
    move at time 0 (used for t0 estimation)

  - `warmstart` (default: `"Random"`): permutation or seriation method
    for warmstart

  - `verbose` (default: `FALSE`)

- **`"SGLS"`**: Improve an existing solution using stochastic greedy
  local search. (Hahsler, Buchta, and Hornik, 2023)

  Stochastic greedy local search (Hahsler, Buchta, and Hornik, 2023)
  starts with a solution and repeatedly applies a randomly selected
  local move, accepting only moves that improve the specified criterion.
  This is stochastic greedy local search over permutations. This method
  was first introduced in version 1.5.0 of the R package `seriation`.

  Important `control` parameters:

  - `"criterion"`: the criterion to optimize

  - `"init"`: initial seriation (an order or the name of a seriation
    method)

  - `"max_iter"`: number of trials

  Properties:

  - optimizes: N/A

  - randomized: TRUE

  - time complexity: \\O(max\\iter \cdot n^3)\\

  Control parameters:

  - `criterion` (default: `"Gradient_raw"`): Criterion measure to
    optimize

  - `init` (default: `"Spectral"`): Start permutation or name of a
    seriation method

  - `max_iter` (default: `NULL`): number of iterations

  - `localsearch` (default: `"LS_insert"`): used local search move
    function

  - `verbose` (default: `FALSE`)

### Other methods

- **`"R2E"`**: Rank-two ellipse seriation (Chen 2002)

  Rank-two ellipse seriation (Chen, 2002) starts with generating a
  sequence of correlation matrices \\R^1, R^2, \ldots\\. \\R^1\\ is the
  correlation matrix of the original distance matrix \\D\\ (supplied to
  the function as `x`), and \$\$R^{n+1} = \phi R^n,\$\$ where \\\phi\\
  calculates the correlation matrix.

  The rank of the matrix \\R^n\\ falls with increasing \\n\\. The first
  \\R^n\\ in the sequence, which has a rank of 2, is found. Projecting
  all points in this matrix on the first two eigenvectors, all points
  fall on an ellipse. The order of the points on this ellipse is the
  resulting order.

  The ellipse can be cut at the two interception points (top or bottom)
  of the vertical axis with the ellipse. In this implementation, the
  topmost cutting point is used.

  The time complexity is given in terms of \\k\\, the number of
  correlation matrices that need to be calculated until the rank is 2.

  Properties:

  - optimizes: N/A

  - randomized: FALSE

  - time complexity: \\O(k \cdot n^3)\\

  Control parameters: none

- **`"SPIN_NH"`**: Sorting Points Into Neighborhoods (SPIN) (Tsafrir
  2005). Neighborhood algorithm to concentrate low distance values
  around the diagonal.

  Sorting points into neighborhoods (SPIN; Tsafrir et al., 2005).
  `"SPIN_NH"` implements the neighborhood algorithm (concentrate low
  distance values around the diagonal) with a Gaussian weight matrix
  \\W\_{ij} = exp(-(i-j)^2/n\sigma)\\, where \\n\\ is the size of the
  dissimilarity matrix and \\\sigma\\ is the variance around the
  diagonal that controls the influence of global (large \\\sigma\\) or
  local (small \\\sigma\\) structure.

  We use the heuristic suggested in the paper for the linear assignment
  problem. We do not terminate as indicated in the algorithm but run all
  the iterations since the heuristic does not guarantee that the energy
  is strictly decreasing. We also implement the heuristic "annealing"
  scheme where \\\sigma\\ is successively reduced. The parameters in
  `control` are `sigma`, which can be a single value or a decreasing
  sequence (default: 20 to 1 in 10 steps), and `step`, which defines how
  many update steps are performed for each value of `alpha`. Via
  `W_function` a custom function to create \\W\\ with the function
  signature `function(n, sigma, verbose)` can be specified.

  Properties:

  - optimizes: N/A

  - randomized: FALSE

  - time complexity: \\O(length(sigma) \cdot step \cdot n^3)\\

  Control parameters:

  - `sigma` (default: `c(20, 17, 15, 13, 11, 9, 7, 5, 3, 1)`): emphasize
    local (small alpha) or global (large alpha) structure.

  - `step` (default: `5`): iterations to run for each sigma value.

  - `W_function` (default: `NULL`): custom function to create the weight
    matrix W

  - `verbose` (default: `FALSE`)

- **`"SPIN_STS"`**: Sorting Points Into Neighborhoods (SPIN) (Tsafrir
  2005). Side-to-Side algorithm which tries to push out large distance
  values.

  Sorting points into neighborhoods (SPIN; Tsafrir et al., 2005). Given
  a weight matrix \\W\\, the SPIN algorithms try to minimize the energy
  for a permutation (matrix \\P\\) given by \$\$F(P) = tr(PDP^TW),\$\$
  where \\tr\\ denotes the matrix trace.

  `"SPIN_STS"` implements the Side-to-Side algorithm, which tries to
  push out large distance values. The default weight matrix suggested in
  the paper with \\W=XX^T\\ and \\X_i=i-(n+1)/2\\ is used. We run the
  algorithm for `step` (25) iterations and restart the algorithm
  `nstart` (10) times with random initial permutations (default values
  in parentheses).

  Properties:

  - optimizes: N/A

  - randomized: FALSE

  - time complexity: \\O(nstart \cdot step \cdot n^2)\\

  Control parameters:

  - `step` (default: `25L`): iterations to run

  - `nstart` (default: `10L`): number of random restarts

  - `X` (default: a function): matrix to calculate the W matrix

  - `verbose` (default: `FALSE`)

### Identity, Reverse and Random

- **`"Identity"`**: Identity permutation

  Properties:

  - optimizes: N/A

  - randomized: FALSE

  - time complexity: \\O(n)\\

  Control parameters: none

- **`"Random"`**: Random permutation

  Properties:

  - optimizes: N/A

  - randomized: TRUE

  - time complexity: \\O(n)\\

  Control parameters: none

- **`"Reverse"`**: Reversed identity permutation

  Properties:

  - optimizes: N/A

  - randomized: FALSE

  - time complexity: \\O(n)\\

  Control parameters: none

## Seriation methods for matrices (matrix)

Two-mode two-way data are general matrices. Some methods also require
that the matrix is positive. Data frames and contingency tables
([base::table](https://rdrr.io/r/base/table.html)) are converted into a
matrix. However, the default methods are different. Some methods find
the row and column order simultaneously, while others calculate them
independently. A list with all methods and the available parameters is
available
[here](https://michael.hahsler.net/seriation/articles/seriation_methods_array.html).
The time complexity of a method is given for the default settings, where
\\n\\ is the larger of the number of rows and the number of columns.

### Seriating rows and columns simultaneously

Row and column order influence each other.

- **`"BEA"`**: Bond Energy Algorithm (BEA; McCormick 1972) to maximize
  the Measure of Effectiveness of a non-negative matrix.

  The bond energy algorithm (McCormick et al., 1972) tries to maximize a
  non-negative matrix's Measure of Effectiveness (ME). Due to the
  definition of this measure, the tasks of ordering rows and columns are
  separable and can be solved independently.

  BEA consists of the following three steps:

  1.  Place one randomly chosen column.

  2.  Try to place each remaining column at each possible position left,
      right and between the already placed columns and calculate every
      time the increase in ME. Choose the column and position which
      gives the largest increase in ME and place the column. Repeat till
      all columns are placed.

  3.  Repeat the procedure with rows.

  The overall procedure amounts to two approximate traveling salesperson
  problems (TSP) where the distance is the -1 times the ME increase. The
  BEA algorithm is equivalent to a simple suboptimal TSP heuristic
  called 'cheapest insertion'. Several consecutive runs of the algorithm
  might improve the energy if a better initial column/row is chosen.

  Arabie and Hubert (1990) question its use with non-binary data if the
  objective is to find a seriation or one-dimensional orderings of rows
  and columns.

  Properties:

  - optimizes: `ME` (Measure of effectiveness)

  - randomized: TRUE

  - time complexity: \\O(n^3)\\

  Control parameters: none

- **`"BEA_TSP"`**: Use a TSP to optimize the Measure of Effectiveness
  (Lenstra 1974).

  Since BEA is equivalent to a simple TSP heuristic, we can use better
  TSP solvers to get better results (Lenstra, 1974). Distances between
  rows are calculated for a \\M \times N\\ data matrix as \$\$d\_{jk}
  = - \sum\_{i=1}^{i=M} x\_{ij}x\_{ik}\\ (j,k=0,1,...,N).\$\$

  Distances between columns are calculated the same way from the
  transposed data matrix.

  Solving the two TSPs using these distances optimizes the measure of
  effectiveness. With an exact TSP solver, the optimal solution can be
  found.

  `control` parameter: `"method"` is a TSP solver method (see
  [`TSP::solve_TSP()`](https://michael.hahsler.net/TSP/reference/solve_TSP.html)).

  Properties:

  - optimizes: `ME` (Measure of effectiveness)

  - randomized: TRUE

  - time complexity: \\O(n^3 + rep \cdot n^2)\\

  Control parameters:

  - `method` (default: `"arbitrary insertion"`): used TSP method (see ?
    solve_TSP)

  - `rep` (default: `10`): number of random restarts

  - `two_opt` (default: `TRUE`): use the 2-opt improvement heuristic?

- **`"BK_unconstrained"`**: Implements the method for binary matrices
  described in Brower and Kile (1988). Reorders using the mean row and
  column position of presences (1s).

  Unconstrained Brower and Kile seriation (Brower and Kile, 1988)
  reorders 0-1 matrices to create a block structure along the diagonal.
  It iteratively reorders by the mean row indices of 1s and mean column
  indices of 1s until the orders become stable. The time complexity is
  given in terms of \\T\\, the number of reordering passes needed until
  the orders are stable.

  `control` parameter: None

  Properties:

  - optimizes: N/A

  - randomized: FALSE

  - time complexity: \\O(T \cdot n^2)\\

  Control parameters: none

- **`"CA"`**: This method calculates a correspondence analysis of the
  matrix and computes an order according to the scores on a
  correspondence analysis dimension (Friendly 2023).

  Correspondence analysis (Friendly, 2023) is designed to help simplify
  a mosaic plot or other displays of a matrix of frequencies. It
  calculates a correspondence analysis of the matrix and an order for
  rows and columns according to the scores on a correspondence analysis
  dimension.

  This is the default method for contingency tables.

  `control` parameters:

  - `"dim"`: CA dimension used for reordering.

  - `"ca_param"`: List with parameters for the call to
    [`ca::ca()`](https://rdrr.io/pkg/ca/man/ca.html).

  Properties:

  - optimizes: N/A

  - randomized: FALSE

  - time complexity: \\O(n^3)\\

  Control parameters:

  - `dim` (default: `1L`): CA dimension used for reordering

  - `ca_param` (default: `NULL`): List with parameters for the call to
    ca::ca()

### Seriating rows and columns separately using dissimilarities

The method `"Heatmap"` calculates distances between rows and between
columns and applies a seriation method for dissimilarities to each. It
is used by `seriate()` if the argument `method` is the name of a method
for dissimilarities (same method for rows and columns) or a vector with
two such methods (rows, columns), e.g., `method = c("OLO", "GW")`. Use
`"Heatmap"` directly for more control options (see the control
parameters of the method).

- **`"Heatmap"`**: Calculates distances for rows and columns and then
  independently applies the specified seriation method for distances.

  Calculates distances between rows and between columns and then applies
  seriation to each. This is the default method for data frames.

  For the common case, the methods can be specified directly with the
  `method` argument of `seriate()`: a seriation method for distances
  (e.g., `method = "OLO"`) is used for rows and columns, and a vector
  with two methods (e.g., `method = c("OLO", "GW")`) uses the first for
  the rows and the second for the columns. This uses the `"Heatmap"`
  method internally. Use `"Heatmap"` directly if you need the following
  `control` parameters.

  `control` parameters:

  - `"seriation_method"`: a list with row and column seriation methods
    (or a single method used for both). The special method `"HC_Mean"`
    is available to use hierarchical clustering with reordering the
    leaves by the row/column means (see
    [`stats::heatmap()`](https://rdrr.io/r/stats/heatmap.html)).
    Defaults to optimal leaf ordering `"OLO_complete"`.

  - `"seriation_control"`: a list with control parameters for row and
    column seriation methods.

  - `"dist_fun"`: specify the distance calculation as a function (or a
    list with functions for rows and columns).

  - `"scale"`: `"none"`, `"rows"`, or `"cols"`.

  Properties:

  - optimizes: N/A

  - randomized: FALSE

  - time complexity: \\O(n^3)\\

  Control parameters:

  - `dist_fun` (default:
    `list(row = function (x, method = "euclidean", diag = FALSE, upper = FALSE, p = 2) { if (!is.n`):
    A named list with functions to calculate row and column distances

  - `seriation_method` (default:
    `list(row = "OLO_complete", col = "OLO_complete")`): A named list
    with row and column seriation methods

  - `seriation_control` (default: `list(row = NULL, col = NULL)`): named
    list with control parameters for the seriation methods

  - `scale` (default: `"none"`): Scale "rows", "cols", or "none"

  - `verbose` (default: `FALSE`)

### Seriate rows using the data matrix

These methods need access to the data matrix instead of dissimilarities
to reorder objects (rows). The same approach can be applied to columns.

- **`"LLE"`**: Find an order using 1D locally linear embedding.

  Performs 1D the non-linear dimensionality reduction method locally
  linear embedding (see
  [`?lle`](https://michael.hahsler.net/seriation/reference/lle.md)).

  Properties:

  - optimizes: N/A

  - randomized: FALSE

  - time complexity: \\O(n^3)\\

  Control parameters:

  - `k` (default: `30`): used number of neighbors

  - `reg` (default: `2`): regularization method (see ? lle)

- **`"PCA"`**: Uses the projection of the data on its first principal
  component to determine the order.

  Uses the projection of the data on its first principal component
  (using [`stats::princomp()`](https://rdrr.io/r/stats/princomp.html))
  to determine the order of rows. Performs the same procedure on the
  transposed matrix to obtain the column order.

  Note that for a distance matrix calculated from `x` with Euclidean
  distance, this method minimizes the least square criterion.

  Properties:

  - optimizes: N/A

  - randomized: FALSE

  - time complexity: \\O(n^3)\\

  Control parameters:

  - `center` (default: `TRUE`): center the data (mean = 0)?

  - `scale` (default: `FALSE`): scale to unit variance?

  - `verbose` (default: `FALSE`): FALSE

- **`"PCA_angle"`**: Uses the angular order in the 2D PCA projection
  space split by the largest gap.

  For rows, projects the data on the first two principal components and
  then orders by the angle in this space. The order is split by the
  largest gap between adjacent angles. A similar method was suggested by
  Friendly (2002) to order variables in correlation matrices by angles
  of the first two eigenvectors. PCA also computes the eigenvectors of
  the covariance matrix of the data.

  Performs the same process on the transposed matrix for the column
  order.

  Properties:

  - optimizes: N/A

  - randomized: FALSE

  - time complexity: \\O(n^3)\\

  Control parameters:

  - `center` (default: `TRUE`): center the data (mean = 0)?

  - `scale` (default: `FALSE`): scale to unit variance?

  - `verbose` (default: `FALSE`): FALSE

- **`"AOE"`**: Order by the angle of the first two eigenvectors for
  correlation matrices (Friendly, 2002)

  Angular order of the first two eigenvectors (Friendly, 2002). This
  method reorders correlation matrices by the angle in the space spanned
  by the two largest eigenvectors of the matrix. The order is split by
  the largest angle gap. This is the original method proposed by
  Friendly (2002).

  Properties:

  - optimizes: N/A

  - randomized: FALSE

  - time complexity: \\O(n^3)\\

  Control parameters: none

- **`"Mean"`**: Reorders rows and columns by row and column means.

  Orders by the row/column mean. A transformation can be applied before
  calculating the means. The function is specified as control parameter
  `"transformation"`. Any function that takes as an input a matrix and
  returns the transformed matrix can be used. Examples are `scale` or
  `\(x) x^.5`.

  Properties:

  - optimizes: N/A

  - randomized: FALSE

  - time complexity: \\O(n^2)\\

  Control parameters:

  - `transformation` (default: `NULL`): transformation function applied
    before calculating means (e.g., scale)

- **`"tsne"`**: Use 1D t-distributed stochastic neighbor embedding
  (t-SNE) of the rows of a matrix to create an order (van der Maaten and
  Hinton, 2008).

  Properties:

  - optimizes: N/A

  - randomized: TRUE

  - time complexity: \\O(n^3 + n log n \cdot max\\iter)\\

  - registered by:
    [`register_tsne()`](https://michael.hahsler.net/seriation/reference/register_tsne.md)

  Control parameters:

  - `max_iter` (default: `1000`): number of iterations

  - `theta` (default: `0.5`): speed/accuracy trade-off (increase for
    less accuracy)

  - `perplexity` (default: `NULL`): perplexity parameter (calculated as
    n - 1 / 3)

  - `eta` (default: `100`): learning rate

  - `pca` (default: `TRUE`): start the PCA solution

- **`"umap"`**: Use 1D Uniform manifold approximation and projection
  (UMAP) embedding of the data to create an order (McInnes and Healy,
  2018)

  Properties:

  - optimizes: N/A

  - randomized: TRUE

  - time complexity: \\O(n^3 + n \cdot n\\neighbors \cdot n\\epochs)\\

  - registered by:
    [`register_umap()`](https://michael.hahsler.net/seriation/reference/register_umap.md)

  Control parameters:

  - `n_neighbors` (default: `NA`): see ? umap::umap for help

  - `n_components` (default: `1`)

  - `metric` (default: `"euclidean"`)

  - `n_epochs` (default: `1000`)

  - `input` (default: `NA`)

  - `init` (default: `"spectral"`)

  - `min_dist` (default: `0.1`)

  - `set_op_mix_ratio` (default: `1`)

  - `local_connectivity` (default: `1`)

  - `bandwidth` (default: `1`)

  - `alpha` (default: `0.001`)

  - `gamma` (default: `1`)

  - `negative_sample_rate` (default: `5`)

  - `a` (default: `NA`)

  - `b` (default: `NA`)

  - `spread` (default: `1`)

  - `random_state` (default: `NA`)

  - `transform_state` (default: `NA`)

  - `knn` (default: `NA`)

  - `knn_repeats` (default: `1`)

  - `verbose` (default: `FALSE`)

  - `umap_learn_args` (default: `NA`)

### Identity, Reverse and Random

- **`"Identity"`**: Identity permutation

  Properties:

  - optimizes: N/A

  - randomized: FALSE

  - time complexity: \\O(n)\\

  Control parameters: none

- **`"Reverse"`**: Reversed identity permutation

  Properties:

  - optimizes: N/A

  - randomized: FALSE

  - time complexity: \\O(n)\\

  Control parameters: none

- **`"Random"`**: Random permutation

  Properties:

  - optimizes: N/A

  - randomized: TRUE

  - time complexity: \\O(n)\\

  Control parameters: none

## References

Arabie, P. and L.J. Hubert (1990): The bond energy algorithm revisited,
*IEEE Transactions on Systems, Man, and Cybernetics,* **20**(1),
268–274. [doi:10.1109/21.47829](https://doi.org/10.1109/21.47829)

Bar-Joseph, Z., E. D. Demaine, D. K. Gifford, and T. Jaakkola. (2001):
Fast Optimal Leaf Ordering for Hierarchical Clustering.
*Bioinformatics,* **17**(1), 22–29.
[doi:10.1093/bioinformatics/17.suppl_1.S22](https://doi.org/10.1093/bioinformatics/17.suppl_1.S22)

Barnard, S. T., A. Pothen, and H. D. Simon (1993): A Spectral Algorithm
for Envelope Reduction of Sparse Matrices. *In Proceedings of the 1993
ACM/IEEE Conference on Supercomputing,* 493–502. Supercomputing '93. New
York, NY, USA: ACM.
[doi:10.1145/169627.169790](https://doi.org/10.1145/169627.169790)

Ankerst, M., Breunig, M.M., Kriegel, H.-P., and Sander, J. (1999):
OPTICS: Ordering Points To Identify the Clustering Structure.
*Proceedings of the 1999 ACM SIGMOD International Conference on
Management of Data,* 49–60.
[doi:10.1145/304181.304187](https://doi.org/10.1145/304181.304187)

Bezdek, J.C. and Hathaway, R.J. (2002): VAT: a tool for visual
assessment of (cluster) tendency. *Proceedings of the 2002 International
Joint Conference on Neural Networks (IJCNN '02),* Volume: 3, 2225–2230.
[doi:10.1109/IJCNN.2002.1007487](https://doi.org/10.1109/IJCNN.2002.1007487)

Behrisch, M., B. Bach, N. Henry Riche, T. Schreck and J.-D. Fekete
(2016): Matrix Reordering Methods for Table and Network Visualization.
*Computer Graphics Forum,* **35**(3), 693–716.
[doi:10.1111/cgf.12935](https://doi.org/10.1111/cgf.12935)

Brower, J.C. and Kile, K.M. (1988): Seriation of an original data matrix
as applied to paleoecology. *Lethaia,* **21**, 79–93.
[doi:10.1111/j.1502-3931.1988.tb01756.x](https://doi.org/10.1111/j.1502-3931.1988.tb01756.x)

Brusco, M., Koehn, H.F., and Stahl, S. (2008): Heuristic Implementation
of Dynamic Programming for Matrix Permutation Problems in Combinatorial
Data Analysis. *Psychometrika,* **73**(3), 503–522.
[doi:10.1007/s11336-007-9049-5](https://doi.org/10.1007/s11336-007-9049-5)

Brusco, M., and Stahl, S. (2005): *Branch-and-Bound Applications in
Combinatorial Data Analysis.* New York: Springer.
[doi:10.1007/0-387-28810-4](https://doi.org/10.1007/0-387-28810-4)

Chen, C. H. (2002): Generalized Association Plots: Information
Visualization via Iteratively Generated Correlation Matrices.
*Statistica Sinica,* **12**(1), 7–29.

Chepoi, V., Fichet, B., and Seston, M. (2009): Seriation in the Presence
of Errors: NP-Hardness of \\\ell\_\infty\\-Fitting Robinson Structures
to Dissimilarity Matrices. *Journal of Classification,* **26**(3),
279–296.
[doi:10.1007/s00357-009-9041-0](https://doi.org/10.1007/s00357-009-9041-0)

Ding, C. and Xiaofeng He (2004): Linearized cluster assignment via
spectral ordering. *Proceedings of the Twenty-first International
Conference on Machine learning (ICML '04)*.
[doi:10.1145/1015330.1015407](https://doi.org/10.1145/1015330.1015407)

Climer, S. and Xiongnu Zhang (2006): Rearrangement Clustering: Pitfalls,
Remedies, and Applications, *Journal of Machine Learning Research,*
**7**(Jun), 919–943.

D. Earle, C. B. Hurley (2015): Advances in dendrogram seriation for
application to visualization. *Journal of Computational and Graphical
Statistics,* **24**(1), 1–25.

Friendly, M. (2002): Corrgrams: Exploratory Displays for Correlation
Matrices. *The American Statistician,* **56**(4), 316–324.
[doi:10.1198/000313002533](https://doi.org/10.1198/000313002533)

Friendly, M. (2023). *vcdExtra: 'vcd' Extensions and Additions*. R
package version 0.8-5, <https://CRAN.R-project.org/package=vcdExtra>.

Garey, M. R. and Johnson, D. S. (1979): *Computers and Intractability: A
Guide to the Theory of NP-Completeness.* New York: W. H. Freeman.

Gruvaeus, G. and Wainer, H. (1972): Two Additions to Hierarchical
Cluster Analysis, *British Journal of Mathematical and Statistical
Psychology,* **25**, 200–206.
[doi:10.1111/j.2044-8317.1972.tb00491.x](https://doi.org/10.1111/j.2044-8317.1972.tb00491.x)

Hahsler, M. (2017): An experimental comparison of seriation methods for
one-mode two-way data. *European Journal of Operational Research,*
**257**, 133–143.
[doi:10.1016/j.ejor.2016.08.066](https://doi.org/10.1016/j.ejor.2016.08.066)

Hahsler M, Buchta C, Hornik K (2023). *seriation: Infrastructure for
Ordering Objects Using Seriation*. R package version 1.5.0/
[doi:10.32614/CRAN.package.seriation](https://doi.org/10.32614/CRAN.package.seriation)

Hubert, Lawrence, and James Schultz (1976): Quadratic Assignment as a
General Data Analysis Strategy. *British Journal of Mathematical and
Statistical Psychology,* **29**(2). Blackwell Publishing Ltd. 190–241.
[doi:10.1111/j.2044-8317.1976.tb00714.x](https://doi.org/10.1111/j.2044-8317.1976.tb00714.x)

Hurley, Catherine B. (2004): Clustering Visualizations of
Multidimensional Data. *Journal of Computational and Graphical
Statistics,* **13**(4), 788–806.
[doi:10.1198/106186004X12425](https://doi.org/10.1198/106186004X12425)

Liiv, I. (2010): Seriation and Matrix Reordering Methods: An Historical
Overview. *Statistical Analysis and Data Mining,* **3**(2), 70–91.
[doi:10.1002/sam.10071](https://doi.org/10.1002/sam.10071)

Kruskal, J.B. (1964). Nonmetric multidimensional scaling: a numerical
method. *Psychometrika,* **29**, 115–129.

Lenstra, J.K (1974): Clustering a Data Array and the Traveling-Salesman
Problem, *Operations Research,* **22**(2) 413–414.
[doi:10.1287/opre.22.2.413](https://doi.org/10.1287/opre.22.2.413)

Mair P., De Leeuw J. (2015). Unidimensional scaling. In *Wiley StatsRef:
Statistics Reference Online,* Wiley, New York.
[doi:10.1002/9781118445112.stat06462.pub2](https://doi.org/10.1002/9781118445112.stat06462.pub2)

McCormick, W.T., P.J. Schweitzer and T.W. White (1972): Problem
decomposition and data reorganization by a clustering technique,
*Operations Research,* **20**(5), 993–1009.
[doi:10.1287/opre.20.5.993](https://doi.org/10.1287/opre.20.5.993)

Tenenbaum, J.B., de Silva, V. & Langford, J.C. (2000) A global network
framework for nonlinear dimensionality reduction. *Science* **290**,
2319-2323.

Tsafrir, D., Tsafrir, I., Ein-Dor, L., Zuk, O., Notterman, D.A. and
Domany, E. (2005): Sorting points into neighborhoods (SPIN): data
analysis and visualization by ordering distance matrices,
*Bioinformatics,* **21**(10) 2301–8.
[doi:10.1093/bioinformatics/bti329](https://doi.org/10.1093/bioinformatics/bti329)

Sahni, S. and Gonzalez, T. (1976): P-Complete Approximation Problems.
*Journal of the ACM,* **23**(3), 555–565.
[doi:10.1145/321958.321975](https://doi.org/10.1145/321958.321975)

Sammon, J. W. (1969) A non-linear mapping for data structure analysis.
*IEEE Trans. Comput.*, **C-18** 401–409.

## See also

Other seriation:
[`register_DendSer()`](https://michael.hahsler.net/seriation/reference/register_DendSer.md),
[`register_GA()`](https://michael.hahsler.net/seriation/reference/register_GA.md),
[`register_optics()`](https://michael.hahsler.net/seriation/reference/register_optics.md),
[`register_smacof()`](https://michael.hahsler.net/seriation/reference/register_smacof.md),
[`register_tsne()`](https://michael.hahsler.net/seriation/reference/register_tsne.md),
[`register_umap()`](https://michael.hahsler.net/seriation/reference/register_umap.md),
[`register_vegan()`](https://michael.hahsler.net/seriation/reference/register_vegan.md),
[`registry_for_seriation_methods`](https://michael.hahsler.net/seriation/reference/registry_for_seriation_methods.md),
[`seriate_best()`](https://michael.hahsler.net/seriation/reference/seriate_best.md)

## Author

Michael Hahsler

## Examples

``` r
# Show available seriation methods (for dist and matrix)
list_seriation_methods()
#> $array
#> [1] "Identity" "Random"   "Reverse" 
#> 
#> $dist
#>  [1] "ARSA"           "BBURCG"         "BBWRCG"         "Enumerate"     
#>  [5] "GSA"            "GW"             "GW_average"     "GW_complete"   
#>  [9] "GW_single"      "GW_ward"        "HC"             "HC_average"    
#> [13] "HC_complete"    "HC_single"      "HC_ward"        "Identity"      
#> [17] "MDS"            "MDS_angle"      "MST"            "OLO"           
#> [21] "OLO_average"    "OLO_complete"   "OLO_single"     "OLO_ward"      
#> [25] "QAP_2SUM"       "QAP_BAR"        "QAP_Inertia"    "QAP_LS"        
#> [29] "R2E"            "Random"         "Reverse"        "SGD"           
#> [33] "SGLS"           "SPIN_NH"        "SPIN_STS"       "Sammon_mapping"
#> [37] "Spectral"       "Spectral_norm"  "TSP"            "isoMDS"        
#> 
#> $matrix
#>  [1] "AOE"              "BEA"              "BEA_TSP"          "BK_unconstrained"
#>  [5] "CA"               "Heatmap"          "Identity"         "LLE"             
#>  [9] "Mean"             "PCA"              "PCA_angle"        "Random"          
#> [13] "Reverse"          "Reverse_rows"    
#> 

# show the description for ARSA
get_seriation_method("dist", name = "ARSA")
#> name:        ARSA
#> kind:        dist
#> optimizes:   LS (Linear seriation criterion)
#> randomized:  TRUE
#> complexity:  O(try_multiplier * n^2 * nloop)
#> description: Minimize the linear seriation criterion using simulated
#>              annealing (Brusco et al, 2008).
#> control:
#>   cool = 0.5
#>       cooling factor (smaller means faster cooling)
#>   tmin = 1e-04
#>       stopping temperature
#>   swap_to_inversion = 0.5
#>       probability for swap vs inversion local move
#>   try_multiplier = 100
#>       number of local move tries per object
#>   verbose = FALSE
#> 

### Seriate as distance matrix (for 50 flowers from the iris dataset)
data("iris")
x <- as.matrix(iris[sample(nrow(iris), size = 50), -5])
d <- dist(x)

o <- seriate(d)
o
#> object of class ‘ser_permutation’, ‘list’
#> contains permutation vectors for 1-mode data
#> 
#>   vector length seriation method
#> 1            50         Spectral

dissplot(d, order = "Identity", main = "Distances (Random Order)")

dissplot(d, order = o, main = "Distances (Reordered)")


# Compare seriation quality
rbind(
        random = criterion(d),
        reordered = criterion(d, o)
     )
#>               2SUM AR_deviations AR_events      BAR Gradient_raw
#> random    407543.9    33193.9801     20965 5883.512        -2750
#> reordered 240032.3      498.8361      2743 2279.242        33685
#>           Gradient_weighted Inertia        LS Lazy_path_length Least_squares
#> random             -5620.79 2240354  93831.42        2556.6139      872417.7
#> reordered          55903.77 3950519 134847.80         774.5179      790384.9
#>           MDS_stress       ME Moore_stress Neumann_stress Path_length
#> random     0.8122803 726.7831    1437.6307       762.0997   108.95963
#> reordered  0.7881982 899.5110     232.2679       111.6645    29.72868
#>                 RGAR       Rho
#> random    0.53482143 0.0589791
#> reordered 0.06997449 0.8826470

# Reorder the distance matrix
d_reordered <-  permute(d, o)
pimage(d_reordered, main = "Distances (Reordered)")



### Seriate a matrix (50 flowers from iris)

# To make the variables comparable, we scale the data
x <- scale(x, center = FALSE)

# The iris flowers are ordered by species in the data set
pimage(x, main = "Original data")

criterion(x)
#>          Cor_R        DiagSum             ME   Moore_stress Neumann_stress 
#>   7.916791e-03   3.383587e+00   3.065939e+02   2.752647e+02   1.317923e+02 

# Apply some methods
order <- seriate(x, method = "BEA_TSP")
pimage(x, order, main = "TSP to optimize ME")

criterion(x, order)
#>          Cor_R        DiagSum             ME   Moore_stress Neumann_stress 
#>      -0.242765       3.410857     334.919513      70.131874      26.119724 

order <- seriate(x, method = "PCA")
pimage(x, order, main = "First principal component")

criterion(x, order)
#>          Cor_R        DiagSum             ME   Moore_stress Neumann_stress 
#>     -0.2838146      6.2348981    330.2424475     65.4999866     25.5094953 

# Two methods: OLO for the rows and GW for the columns. This creates a
# heatmap seriation (see method "Heatmap").
order <- seriate(x, method = c("OLO", "GW"))
order
#> object of class ‘ser_permutation’, ‘list’
#> contains permutation vectors for 2-mode data
#> 
#>   vector length seriation method
#> 1            50              OLO
#> 2             4               GW
pimage(x, order, main = "Heatmap seriation (OLO, GW)")

criterion(x, order)
#>          Cor_R        DiagSum             ME   Moore_stress Neumann_stress 
#>     -0.2758385      2.4399829    331.4898548     64.6917229     23.7732305 

# One method for rows only
order <- seriate(x, method = c("OLO_single", "Identity"))
order
#> object of class ‘ser_permutation’, ‘list’
#> contains permutation vectors for 2-mode data
#> 
#>   vector length seriation method
#> 1            50       OLO_single
#> 2             4         Identity

# Method "Heatmap" gives more control (e.g., scaling and different control
# options for rows and columns)
order <- seriate(x, method = "Heatmap",
  control = list(seriation_method = list(row = "OLO_single", col = "GW_single"),
                 scale = "rows"))

# reorder the matrix
x_reordered <- permute(x, order)

# create a heatmap seriation manually by calculating
# distances between rows and between columns
order <- c(
    seriate(dist(x), method = "OLO_single"),
    seriate(dist(t(x)), method = "OLO_single")
)
order
#> object of class ‘ser_permutation’, ‘list’
#> contains permutation vectors for 2-mode data
#> 
#>   vector length seriation method
#> 1            50       OLO_single
#> 2             4       OLO_single

pimage(x, order, main = "Heatmap seriation")

criterion(x, order)
#>          Cor_R        DiagSum             ME   Moore_stress Neumann_stress 
#>     -0.2760976      2.5391916    331.2519479     66.8341502     24.7248580 

### Seriate a correlation matrix
corr <- cor(x)

# plot in original order
pimage(corr, main = "Correlation matrix")


# reorder the correlation matrix using the angle of eigenvectors
pimage(corr, order = "AOE", main = "Correlation matrix (AOE)")


# we can also define a distance (we used d = sqrt(1 - r)) and
# then reorder the matrix (rows and columns) using any seriation method.
d <- as.dist(sqrt(1 - corr))
o <- seriate(d, method = "R2E")
corr_reordered <- permute(corr, order = c(o, o))
pimage(corr_reordered, main = "Correlation matrix (R2E)")
```
