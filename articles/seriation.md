# Getting started with seriation

Seriation arranges objects in a linear order so that related objects are
close to one another. Reordering does not change the data; it changes
only how rows, columns, or objects are presented. A useful order can
expose clusters, gradients, and other structure that is difficult to see
in the original ordering.

Package **seriation** ([Hahsler et al.
2008](#ref-seriation:Hahsler+Hornik:2008)) provides a common interface
to many seriation methods and tools for applying, assessing, and
visualizing the resulting orders. This vignette introduces how to use
seriation for distance and data matrices, and how to assess the quality
of an resulting order. Finally, some guidance for choosing an
appropriate method are given. Surveys of seriation and matrix reordering
are given by Liiv ([2010](#ref-seriation:Liiv:2010)) and, with a focus
on visualization, by Behrisch et al.
([2016](#ref-seriation:Behrisch:2016)).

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
attr(d, "method") <-  "joint probability for disagreement"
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

dissplot(d, order = "Identity")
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

dissplot(d, order = o)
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

An order can also be inspected visually with
[`pimage()`](https://michael.hahsler.net/seriation/reference/pimage.md)
and
[`dissplot()`](https://michael.hahsler.net/seriation/reference/dissplot.md).
[`order_plot()`](https://michael.hahsler.net/seriation/reference/order_plot.md)
shows the order as a path through a 2D projection of the data, and
[`profile_plot()`](https://michael.hahsler.net/seriation/reference/profile_plot.md)
shows its seriation profile in 1D.
[`VAT()`](https://michael.hahsler.net/seriation/reference/VAT.md) and
[`iVAT()`](https://michael.hahsler.net/seriation/reference/VAT.md) show
the reordered dissimilarity matrix for the visual assessment of
clustering tendency.

## Finding a suitable seriation method

Often it is not clear what heuristic method creates a good seriation.
The user can fist pick a seriation criterion and then use
[`seriate_best()`](https://michael.hahsler.net/seriation/reference/seriate_best.md)
to find a good method. Here we want a good seriation for anti-Robinson
deviations.
[`seriate_best()`](https://michael.hahsler.net/seriation/reference/seriate_best.md)
will try several promising methods and pick the best. Randomized methods
will be run several times. Replications can executed in parallel by
registering a parallel backend for `foreach`.

``` r

o <- seriate_best(d, criterion = "AR_deviations")
#> Criterion: AR_deviations 
#> Performing: 
#> spectral - Method is not randomized. Running once.
#> 
#> MDS - Method is not randomized. Running once.
#> 
#> QAP_2SUM - Replications 10  ..........
#> Found orders with 'AR_deviations' in the range 0.06412 to 0.38887 - returning best
#> 
#> QAP_BAR - Replications 10  ..........
#> Found orders with 'AR_deviations' in the range 0.06619 to 7.37192 - returning best
#> 
#> QAP_LS - Replications 10  ..........
#> Found orders with 'AR_deviations' in the range 0.06412 to 0.08761 - returning best
#> 
#> QAP_Inertia - Replications 10  ..........
#> Found orders with 'AR_deviations' in the range 0.06412 to 0.62181 - returning best
#> 
#> TSP - Replications 10  ..........
#> Found orders with 'AR_deviations' in the range 0.06619 to 1.2306 - returning best
#> 
#> OLO_average - Method is not randomized. Running once.
#> 
#> Results (first was chosen):
#>        method criterion  secs
#> 1    spectral   0.06412 0.016
#> 3    QAP_2SUM   0.06412 0.029
#> 5      QAP_LS   0.06412 0.028
#> 6 QAP_Inertia   0.06412 0.028
#> 4     QAP_BAR   0.06619 0.027
#> 7         TSP   0.06619 0.033
#> 8 OLO_average   0.06619 0.006
#> 2         MDS   0.08761 0.006
o
#> object of class 'ser_permutation', 'list'
#> contains permutation vectors for 1-mode data
#> 
#>   vector length seriation method
#> 1             9         Spectral
```

## Visualize large data sets and different notions of distance

Reordering and visualizing distance matrices requires memory that grows
with the square of the number of objects. For large data sets, the
argument `sample` for several plots including
[`dissplot()`](https://michael.hahsler.net/seriation/reference/dissplot.md)
draws a sample of the objects first. The default is a simple random
sample, which can miss small clusters and outliers. Other samplers
(e.g.,
[`sample_mmrs()`](https://michael.hahsler.net/seriation/reference/sample_methods.md))
can be used by providing a function as the `sample` argument.

``` r

x <- rbind(matrix(rnorm(4000), ncol = 2), matrix(rnorm(4000, 8), ncol = 2),
  matrix(rnorm(20, 4), ncol = 2))

dissplot(x, sample = \(x) sample_mmrs(x, 500))
#> Using a maximin random (MMRS) sample of 500 of 4010 objects. Use 'sample = NULL' to plot all objects.
#> Registered S3 method overwritten by 'gclus':
#>   method         from     
#>   reorder.hclust seriation
```

![](seriation_files/figure-html/sampling-1.png)

[`order_plot()`](https://michael.hahsler.net/seriation/reference/order_plot.md)
and
[`profile_plot()`](https://michael.hahsler.net/seriation/reference/profile_plot.md)
also have the argument `sample`, and all three plots use the argument
`dist_measure` to change the notion of distance. See the vignette
[Seriation of Large Data Sets Using
Sampling](https://michael.hahsler.net/seriation/articles/sampling.md)
for more on sampling.

## Seriate a data matrix

For a rectangular matrix, rows and columns can be seriated separately.
The `Wood` data contains expression measurements for 136 genes at six
locations.

For a matrix, a vector with two seriation methods for distance matrices
gives the method for the rows and the method for the columns. A single
method name uses the same method for both.

``` r

data("Wood")
dim(Wood)
#> [1] 136   6

o_matrix <- seriate(Wood, method = c("OLO", "GW"))
o_matrix
#> object of class 'ser_permutation', 'list'
#> contains permutation vectors for 2-mode data
#> 
#>   vector length seriation method
#> 1           136              OLO
#> 2             6               GW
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

## Choose a seriation criterion and a seriaiton method

Available criteria and methods depend on the input type. Use
[`list_criterion_methods()`](https://michael.hahsler.net/seriation/reference/registry_for_criterion_methods.md)
[`list_seriation_methods()`](https://michael.hahsler.net/seriation/reference/registry_for_seriation_methods.md)
to discover valid criterion and method names.

``` r

list_criterion_methods()
#> $dist
#>  [1] "2SUM"              "AR_deviations"     "AR_events"        
#>  [4] "BAR"               "Gradient_raw"      "Gradient_weighted"
#>  [7] "Inertia"           "Lazy_path_length"  "Least_squares"    
#> [10] "LS"                "MDS_stress"        "ME"               
#> [13] "Moore_stress"      "Neumann_stress"    "Path_length"      
#> [16] "RGAR"              "Rho"              
#> 
#> $matrix
#> [1] "Cor_R"          "ME"             "Moore_stress"   "Neumann_stress"
```

``` r

list_seriation_methods()
#> $array
#> [1] "Identity" "Random"   "Reverse" 
#> 
#> $dist
#>  [1] "ARSA"           "BBURCG"         "BBWRCG"         "Enumerate"     
#>  [5] "GSA"            "GW"             "GW_average"     "GW_complete"   
#>  [9] "GW_single"      "GW_ward"        "HC"             "HC_average"    
#> [13] "HC_complete"    "HC_single"      "HC_ward"        "Identity"      
#> [17] "isoMDS"         "MDS"            "MDS_angle"      "MST"           
#> [21] "OLO"            "OLO_average"    "OLO_complete"   "OLO_single"    
#> [25] "OLO_ward"       "QAP_2SUM"       "QAP_BAR"        "QAP_Inertia"   
#> [29] "QAP_LS"         "R2E"            "Random"         "Reverse"       
#> [33] "Sammon_mapping" "SGD"            "SGLS"           "Spectral"      
#> [37] "Spectral_norm"  "SPIN_NH"        "SPIN_STS"       "TSP"           
#> 
#> $matrix
#>  [1] "AOE"              "BEA"              "BEA_TSP"          "BK_unconstrained"
#>  [5] "CA"               "Heatmap"          "Identity"         "LLE"             
#>  [9] "Mean"             "PCA"              "PCA_angle"        "Random"          
#> [13] "Reverse"
```

Finding an optimal order is NP-hard for most seriation criteria. For
example, fitting a Robinson structure to a dissimilarity matrix is
NP-hard ([Chepoi et al. 2009](#ref-seriation:Chepoi:2009)), and many
criteria can be formulated as a traveling salesperson problem (TSP) or a
quadratic assignment problem (QAP), which are both NP-hard ([Garey and
Johnson 1979](#ref-seriation:Garey:1979); [Sahni and Gonzalez
1976](#ref-seriation:Sahni:1976)). Therefore, most methods are
heuristics that find a good, but not necessarily optimal, order, and no
single method is best for every purpose.

To choose a suitable criterion and seriation method, consult [vignettes
supplied with the seriation
package.](https://michael.hahsler.net/seriation/articles/index.html) A
comprehensive comparison of different seriation methods can also be
found in the paper [An experimental comparison of seriation methods for
one-mode two-way data](http://dx.doi.org/10.1016/j.ejor.2016.08.066)
([open-access
preprint](https://michael.hahsler.net/research/paper/EJOR_seriation_2016.pdf)).
Useful starting points are:

- `"Spectral"` and `"QAP_2SUM"` for general dissimilarity data,
- `"OLO_single"` or `"OLO_complete"` for a hierarchical clustering with
  optimal leaf ordering,
- `"TSP"` for a short path through the objects, and
- two methods (e.g., `c("OLO_single", "GW_single")`) for ordering the
  rows and columns of a data matrix using separate dissimilarities (this
  uses the `"Heatmap"` method internally, which also offers more control
  options).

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
#>   start = NULL
#>   end = NULL
```

Some methods are randomized. For those methods, set a seed for
reproducibility and use the `rep` argument to keep the best result from
several restarts. Method-specific arguments can be supplied to
[`seriate()`](https://michael.hahsler.net/seriation/reference/seriate.md)
in `control` or directly through `...`.

## Where to go next

The package includes more focused guides:

- [Seriation methods for dissimilarity
  data](https://michael.hahsler.net/seriation/articles/seriation_methods_dist.html)
  and [Seriation methods for data
  matrices](https://michael.hahsler.net/seriation/articles/seriation_methods_array.html)
  list the available algorithms and their control parameters.
- [Seriation criteria for dissimilarity
  data](https://michael.hahsler.net/seriation/articles/seriation_criteria_dist.html)
  and [Seriation criteria for data
  matrices](https://michael.hahsler.net/seriation/articles/seriation_criteria_array.html)
  describe measures for evaluating an order.
- [Heatmaps](https://michael.hahsler.net/seriation/articles/heatmaps.md)
  covers
  [`pimage()`](https://michael.hahsler.net/seriation/reference/pimage.md),
  [`hmap()`](https://michael.hahsler.net/seriation/reference/hmap.md),
  and
  [`gghmap()`](https://michael.hahsler.net/seriation/reference/hmap.md).
- [Correlation
  matrices](https://michael.hahsler.net/seriation/articles/correlation_matrix.md)
  shows methods designed for correlations.

The help pages
[`?seriate`](https://michael.hahsler.net/seriation/reference/seriate.md),
[`?permute`](https://michael.hahsler.net/seriation/reference/permute.md),
[`?criterion`](https://michael.hahsler.net/seriation/reference/criterion.md),
and
[`?pimage`](https://michael.hahsler.net/seriation/reference/pimage.md)
provide the complete function reference.

## References

Behrisch, Michael, Benjamin Bach, Nathalie Henry Riche, Tobias Schreck,
and Jean-Daniel Fekete. 2016. “Matrix Reordering Methods for Table and
Network Visualization.” *Computer Graphics Forum* 35 (3): 693–716.
<https://doi.org/10.1111/cgf.12935>.

Chepoi, Victor, Bernard Fichet, and Morgan Seston. 2009. “Seriation in
the Presence of Errors: NP-Hardness of \\\ell\_\infty\\-Fitting Robinson
Structures to Dissimilarity Matrices.” *Journal of Classification* 26
(3): 279–96. <https://doi.org/10.1007/s00357-009-9041-0>.

Garey, Michael R., and David S. Johnson. 1979. *Computers and
Intractability: A Guide to the Theory of NP-Completeness*. W. H.
Freeman.

Hahsler, Michael, Kurt Hornik, and Christian Buchta. 2008. “Getting
Things in Order: An Introduction to the R Package Seriation.” *Journal
of Statistical Software* 25 (3): 1–34.
<https://doi.org/10.18637/jss.v025.i03>.

Liiv, Innar. 2010. “Seriation and Matrix Reordering Methods: An
Historical Overview.” *Statistical Analysis and Data Mining* 3 (2):
70–91. <https://doi.org/10.1002/sam.10071>.

Sahni, Sartaj, and Teofilo Gonzalez. 1976. “P-Complete Approximation
Problems.” *Journal of the ACM* 23 (3): 555–65.
<https://doi.org/10.1145/321958.321975>.
