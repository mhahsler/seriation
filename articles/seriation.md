# Getting started with seriation

Seriation arranges objects in a linear order so that related objects are
close to one another. Reordering does not change the data; it changes
only how rows, columns, or objects are presented. A useful order can
expose clusters, gradients, and other structure that is difficult to see
in the original ordering.

Package `seriation` provides a common interface to many seriation
methods and tools for applying, assessing, and visualizing the resulting
orders. This vignette introduces how to use seriation for distance and
data matrices, and how to assess the quality of an resulting order.
Finally, some guidance for choosing an appropriate method are given.
Surveys of seriation and matrix reordering are given by Liiv (2010) and,
with a focus on visualization, by Behrisch et al. (2016).

## Installation

Install the released version from CRAN:

``` r

install.packages("seriation")
```

Load the package in each R session where you want to use it:

``` r

library(seriation)
```

## Seriate a dissimilarity matrix

We first use the `SupremeCourt` data. It contains pairwise disagreement
probabilities for nine U.S. Supreme Court justices. Because these values
are dissimilarities, we convert the symmetric matrix to an R `dist`
object.

``` r

data("SupremeCourt")
d <- as.dist(SupremeCourt)
d
#>            Breyer Ginsburg Kennedy OConnor Rehnquist  Scalia  Souter Stevens
#> Ginsburg  0.11966                                                           
#> Kennedy   0.25000  0.26709                                                  
#> OConnor   0.20940  0.25214 0.15598                                          
#> Rehnquist 0.29915  0.30769 0.12179 0.16239                                  
#> Scalia    0.35256  0.36966 0.18803 0.20726   0.14316                        
#> Souter    0.11752  0.09615 0.24790 0.22009   0.29274 0.33761                
#> Stevens   0.16239  0.14530 0.32692 0.32906   0.40171 0.43803 0.16880        
#> Thomas    0.35897  0.36752 0.17735 0.20513   0.13675 0.06624 0.33120 0.43590
```

The original rows and columns are alphabetical. A permutation image plot
shows the dissimilarities using color; darker cells represent smaller
dissimilarities.

``` r

pimage(d, main = "Original alphabetical order")
```

![](seriation_files/figure-html/original-distance-1.png)

[`seriate()`](https://michael.hahsler.net/seriation/reference/seriate.md)
computes an order. Methods are selected by name. Here we use spectral
seriation, which is also the default for a `dist` object.

``` r

o <- seriate(d, method = "Spectral")
o
#> object of class 'ser_permutation', 'list'
#> contains permutation vectors for 1-mode data
#> 
#>   vector length seriation method
#> 1             9         Spectral
```

The result is a `ser_permutation` object.
[`get_order()`](https://michael.hahsler.net/seriation/reference/get_order.md)
extracts the ordinary integer permutation vector, with names showing the
labels in their new order.

``` r

get_order(o)
#>    Scalia    Thomas Rehnquist   Kennedy   OConnor    Souter    Breyer  Ginsburg 
#>         6         9         5         3         4         7         1         2 
#>   Stevens 
#>         8
```

The vector can be used for standard R subsetting. More generally,
[`permute()`](https://michael.hahsler.net/seriation/reference/permute.md)
applies a seriation order while preserving the input object’s class.

``` r

d_ordered <- permute(d, o)
as.matrix(d_ordered)[1:4, 1:4]
#>            Scalia  Thomas Rehnquist Kennedy
#> Scalia    0.00000 0.06624   0.14316 0.18803
#> Thomas    0.06624 0.00000   0.13675 0.17735
#> Rehnquist 0.14316 0.13675   0.00000 0.12179
#> Kennedy   0.18803 0.17735   0.12179 0.00000
```

Most plotting functions in the package accept the order directly, so it
is usually unnecessary to create a reordered copy just for
visualization.

``` r

pimage(d, order = o, main = "Spectral seriation")
```

![](seriation_files/figure-html/reordered-distance-1.png)

The reordered plot places justices with similar voting patterns next to
one another and reveals two darker blocks along the diagonal.

## Assess the quality of a seriation order

[`criterion()`](https://michael.hahsler.net/seriation/reference/criterion.md)
calculates objective measures for an order. The spectral method targets
the 2-Sum criterion. Both 2-Sum and Hamiltonian path length are loss
functions, so smaller values are better.

``` r

rbind(
  original = criterion(d, method = c("2SUM", "Path_length")),
  seriated = criterion(d, o, method = c("2SUM", "Path_length"))
)
#>              2SUM Path_length
#> original 871.9741     1.79059
#> seriated 810.8351     1.08333
```

Different methods optimize different criteria, and a method that
performs well for one goal need not be best for another. Use
[`criterion()`](https://michael.hahsler.net/seriation/reference/criterion.md)
to compare orders using measures that match the purpose of the analysis.

An order can also be inspected visually.
[`order_plot()`](https://michael.hahsler.net/seriation/reference/order_plot.md)
projects the objects into 2D (using MDS for a `dist` object) and
connects them in the order of the permutation, and
[`profile_plot()`](https://michael.hahsler.net/seriation/reference/profile_plot.md)
shows for each object the distance to the closest object that comes
earlier in the order.

``` r

par(mfrow = c(1, 2))
order_plot(d, o)
profile_plot(d, o)
par(mfrow = c(1, 1))
```

![](seriation_files/figure-html/plot-order-1.png)

## Visualize large data sets and different notions of distance

The plots
[`VAT()`](https://michael.hahsler.net/seriation/reference/VAT.md),
[`order_plot()`](https://michael.hahsler.net/seriation/reference/order_plot.md),
[`profile_plot()`](https://michael.hahsler.net/seriation/reference/profile_plot.md)
and
[`dissplot()`](https://michael.hahsler.net/seriation/reference/dissplot.md)
need all pairwise distances, so their cost grows with the square of the
number of objects. For large data sets, the argument `sample` draws a
sample of the objects first. The default is a simple random sample,
which can miss small clusters and outliers. Other samplers
([`sample_mmrs()`](https://michael.hahsler.net/seriation/reference/sample_methods.md),
[`sample_kmeans()`](https://michael.hahsler.net/seriation/reference/sample_methods.md),
[`sample_d2()`](https://michael.hahsler.net/seriation/reference/sample_methods.md)
and
[`sample_leader()`](https://michael.hahsler.net/seriation/reference/sample_methods.md),
see
[`?sample_methods`](https://michael.hahsler.net/seriation/reference/sample_methods.md))
can be used with `sample = \(x) sample_mmrs(x, 500)`, and the sampled
objects are drawn with a size that reflects how many objects they
represent (see the vignette [How to visualize clusters in large data
sets using
sampling](https://michael.hahsler.net/seriation/articles/sampling.md)).

``` r

x <- create_mixture_data(5000, k = 3, size = c(10, 10, 1), outliers = 10)

par(mfrow = c(1, 2))
VAT(x, sample = \(x) sample_mmrs(x, 500))
#> Using a maximin random (MMRS) sample of 500 of 5000 objects. Use 'sample = NULL' to plot all objects.
profile_plot(x, order = "MST_VAT", sample = \(x) sample_mmrs(x, 500))
#> Using a maximin random (MMRS) sample of 500 of 5000 objects. Use 'sample = NULL' to plot all objects.
par(mfrow = c(1, 1))
```

![](seriation_files/figure-html/sampling-1.png)

The distance transformations
[`dist_path()`](https://michael.hahsler.net/seriation/reference/dist_transform.md),
[`dist_cophenetic()`](https://michael.hahsler.net/seriation/reference/dist_transform.md),
[`dist_gaussian_kernel()`](https://michael.hahsler.net/seriation/reference/dist_transform.md),
[`dist_isolation_kernel()`](https://michael.hahsler.net/seriation/reference/dist_transform.md)
and
[`dist_snn()`](https://michael.hahsler.net/seriation/reference/dist_transform.md)
(see
[`?dist_transform`](https://michael.hahsler.net/seriation/reference/dist_transform.md))
accept a `dist` object or a data set and return a `dist` object. They
can also be used through the argument `dist_measure` of the plots to
emphasize cluster structure. For example, the minimax path distance used
by [`iVAT()`](https://michael.hahsler.net/seriation/reference/VAT.md)
makes elongated clusters stand out.

``` r

x <- create_lines_data(250)

par(mfrow = c(1, 2))
VAT(x, main = "VAT")
VAT(x, dist_measure = dist_path, main = "VAT with the minimax path distance")
par(mfrow = c(1, 1))
```

![](seriation_files/figure-html/dist-transform-1.png)

## Seriate a data matrix

For a rectangular matrix, rows and columns can be seriated separately.
The `Wood` data contains expression measurements for 136 genes at six
locations.

``` r

data("Wood")
dim(Wood)
#> [1] 136   6

o_matrix <- seriate(Wood, method = "Heatmap")
o_matrix
#> object of class 'ser_permutation', 'list'
#> contains permutation vectors for 2-mode data
#> 
#>   vector length seriation method
#> 1           136          Heatmap
#> 2             6          Heatmap
```

This order contains one permutation for each matrix dimension. Use
`dim = 1` for rows and `dim = 2` for columns.

``` r

head(get_order(o_matrix, dim = 1))
#> AI165492 AI166057 AI162004 AI164970 AI163151 AI166086 
#>      106      128       15       88       44      130
get_order(o_matrix, dim = 2)
#> P A B C D E 
#> 1 2 3 4 5 6
```

The same object can reorder both dimensions with
[`permute()`](https://michael.hahsler.net/seriation/reference/permute.md)
or can be passed directly to
[`pimage()`](https://michael.hahsler.net/seriation/reference/pimage.md).

``` r

pimage(Wood, main = "Original order")
pimage(Wood, order = o_matrix, main = "Seriated rows and columns")
```

![](seriation_files/figure-html/matrix-images-1.png)![](seriation_files/figure-html/matrix-images-2.png)

To order only one dimension, use the `margin` argument. For example,
this orders rows using the first principal component and leaves columns
unchanged:

``` r

o_rows <- seriate(Wood, method = "PCA", margin = 1)
head(get_order(o_rows, dim = 1))
#> AI162940 AI163580 AI162710 AI162318 AI165903 AI164979 
#>       40       53       36       25      122       89
```

## Choose a method

Available methods depend on the input type. Use
[`list_seriation_methods()`](https://michael.hahsler.net/seriation/reference/registry_for_seriation_methods.md)
to discover valid method names.

``` r

list_seriation_methods("dist")
#>  [1] "ARSA"           "BBURCG"         "BBWRCG"         "Enumerate"     
#>  [5] "GSA"            "GW"             "GW_average"     "GW_complete"   
#>  [9] "GW_single"      "GW_ward"        "HC"             "HC_average"    
#> [13] "HC_complete"    "HC_single"      "HC_ward"        "Identity"      
#> [17] "isoMDS"         "MDS"            "MDS_angle"      "MST_OPTICS"    
#> [21] "MST_VAT"        "OLO"            "OLO_average"    "OLO_complete"  
#> [25] "OLO_single"     "OLO_ward"       "QAP_2SUM"       "QAP_BAR"       
#> [29] "QAP_Inertia"    "QAP_LS"         "R2E"            "Random"        
#> [33] "Reverse"        "Sammon_mapping" "SGD"            "SGLS"          
#> [37] "Spectral"       "Spectral_norm"  "SPIN_NH"        "SPIN_STS"      
#> [41] "TSP"
list_seriation_methods("matrix")
#>  [1] "AOE"              "BEA"              "BEA_TSP"          "BK_unconstrained"
#>  [5] "CA"               "Heatmap"          "Identity"         "LLE"             
#>  [9] "Mean"             "PCA"              "PCA_angle"        "Random"          
#> [13] "Reverse"
```

A comprehensive comparison of different seriation methods can be found
in the paper [An experimental comparison of seriation methods for
one-mode two-way data](http://dx.doi.org/10.1016/j.ejor.2016.08.066)
([open-access
preprint](http://michael.hahsler.net/research/paper/EJOR_seriation_2016.pdf)).
Useful starting points are:

- `"Spectral"` and `"QAP_2SUM"` for general dissimilarity data,
- `"OLO"` for a hierarchical clustering with optimal leaf ordering,
- `"TSP"` for a short path through the objects, and
- `"Heatmap"` for ordering the rows and columns of a data matrix using
  separate dissimilarities.

Detailed method descriptions, what measure is optimized, and a list with
available control parameters can be obtained with
[`get_seriation_method()`](https://michael.hahsler.net/seriation/reference/registry_for_seriation_methods.md).

``` r

get_seriation_method("dist", "Spectral")
#> name:        Spectral
#> kind:        dist
#> optimizes:   2SUM (2-sum criterion)
#> randomized:  FALSE
#> complexity:  O(n^3)
#> description: Spectral seriation (Ding and He 2004) uses a relaxation to
#>              minimize the 2-Sum Problem (Barnard, Pothen, and Simon
#>              1993). It uses the order of the Fiedler vector of the
#>              similarity matrix's Laplacian.
#> control:
#> no parameters
```

Some methods are randomized. For those methods, set a seed for
reproducibility and use the `rep` argument to keep the best result from
several restarts. Method-specific arguments can be supplied to
[`seriate()`](https://michael.hahsler.net/seriation/reference/seriate.md)
in `control` or directly through `...`.

## Where to go next

The package includes more focused guides:

- [Seriation
  methods](https://michael.hahsler.net/seriation/articles/seriation_methods.md)
  lists the available algorithms and their control parameters.
- [Seriation
  criteria](https://michael.hahsler.net/seriation/articles/seriation_criteria.md)
  describes measures for evaluating an order.
- [Heatmaps](https://michael.hahsler.net/seriation/articles/heatmaps.md)
  covers
  [`pimage()`](https://michael.hahsler.net/seriation/reference/pimage.md),
  [`hmap()`](https://michael.hahsler.net/seriation/reference/hmap.md),
  and
  [`gghmap()`](https://michael.hahsler.net/seriation/reference/hmap.md).
- [Correlation
  matrices](https://michael.hahsler.net/seriation/articles/correlation_matrix.md)
  shows methods designed for correlations.
- [Seriation and
  clustering](https://michael.hahsler.net/seriation/articles/clustering.md)
  demonstrates reordered dissimilarity plots, profile plots, and cluster
  visualization.
- [Sampling](https://michael.hahsler.net/seriation/articles/sampling.md)
  shows how to visualize clusters in large data sets with `sample_*()`
  methods and weighted plots.
- [Visual patterns in dissimilarity
  plots](https://michael.hahsler.net/seriation/articles/visual_patterns.md)
  shows how clusters, chains, and outliers look in dissimilarity,
  profile, and order plots.

The help pages
[`?seriate`](https://michael.hahsler.net/seriation/reference/seriate.md),
[`?permute`](https://michael.hahsler.net/seriation/reference/permute.md),
[`?criterion`](https://michael.hahsler.net/seriation/reference/criterion.md),
and
[`?pimage`](https://michael.hahsler.net/seriation/reference/pimage.md)
provide the complete function reference.

## References

Behrisch, M., B. Bach, N. Henry Riche, T. Schreck and J.-D. Fekete
(2016): Matrix reordering methods for table and network visualization.
*Computer Graphics Forum,* **35**(3), 693–716.
<https://doi.org/10.1111/cgf.12935>

Liiv, I. (2010): Seriation and matrix reordering methods: An historical
overview. *Statistical Analysis and Data Mining,* **3**(2), 70–91.
<https://doi.org/10.1002/sam.10071>

Hahsler M, Buchta C, Hornik K (2026): *seriation: Infrastructure for
Ordering Objects Using Seriation*. R package version 1.6.1.
<https://doi.org/10.32614/CRAN.package.seriation>
