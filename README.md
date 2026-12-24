
# <img src="man/figures/logo.svg" align="right" height="139" /> R package seriation - Infrastructure for Ordering Objects Using Seriation

[![Package on
CRAN](https://www.r-pkg.org/badges/version/seriation)](https://CRAN.R-project.org/package=seriation)
[![CRAN RStudio mirror
downloads](https://cranlogs.r-pkg.org/badges/seriation)](https://CRAN.R-project.org/package=seriation)
![License](https://img.shields.io/cran/l/seriation)
[![Anaconda.org](https://anaconda.org/conda-forge/r-seriation/badges/version.svg)](https://anaconda.org/conda-forge/r-seriation)
[![r-universe
status](https://mhahsler.r-universe.dev/badges/seriation)](https://mhahsler.r-universe.dev/seriation)
[![StackOverflow](https://img.shields.io/badge/stackoverflow-seriation+r-orange.svg)](https://stackoverflow.com/questions/tagged/seriation+r)

**Maintainer:** [Michael Hahsler](https://michael.hahsler.net)

## Introduction

Seriation arranges a set of objects into a linear order given available
data with the goal of revealing structural information. This package
provides the infrastructure for ordering objects with an implementation
of many
[seriation](https://en.wikipedia.org/wiki/Seriation_(archaeology))/[ordination](https://en.wikipedia.org/wiki/Ordination_(statistics))
techniques to reorder data matrices, dissimilarity matrices, correlation
matrices, and dendrograms.

The package provides several visualizations (including ggplot2) to
reveal structural information, including permuted image plots, order
plots, seriation profile plots, reordered heatmaps, and Bertin plots.

A good starting point is the vignette [Getting started with
seriation](https://michael.hahsler.net/seriation/articles/seriation.html).

The following R packages use `seriation`:
[adepro](https://CRAN.R-project.org/package=adepro),
[arulesViz](https://CRAN.R-project.org/package=arulesViz),
[baizer](https://CRAN.R-project.org/package=baizer),
[cellGeometry](https://CRAN.R-project.org/package=cellGeometry),
[ChemoSpec](https://CRAN.R-project.org/package=ChemoSpec),
[ClusteredMutations](https://CRAN.R-project.org/package=ClusteredMutations),
[corrgram](https://CRAN.R-project.org/package=corrgram),
[corrplot](https://CRAN.R-project.org/package=corrplot),
[corrr](https://CRAN.R-project.org/package=corrr),
[dendextend](https://CRAN.R-project.org/package=dendextend),
[DendSer](https://CRAN.R-project.org/package=DendSer),
[dendsort](https://CRAN.R-project.org/package=dendsort),
[disclapmix](https://CRAN.R-project.org/package=disclapmix),
[elaborator](https://CRAN.R-project.org/package=elaborator),
[flexclust](https://CRAN.R-project.org/package=flexclust),
[futurize](https://CRAN.R-project.org/package=futurize),
[GAPR](https://CRAN.R-project.org/package=GAPR),
[ggraph](https://CRAN.R-project.org/package=ggraph),
[heatmaply](https://CRAN.R-project.org/package=heatmaply),
[MEDseq](https://CRAN.R-project.org/package=MEDseq),
[ockc](https://CRAN.R-project.org/package=ockc),
[PairViz](https://CRAN.R-project.org/package=PairViz),
[protti](https://CRAN.R-project.org/package=protti),
[Proximum](https://CRAN.R-project.org/package=Proximum),
[RMaCzek](https://CRAN.R-project.org/package=RMaCzek),
[tidygraph](https://CRAN.R-project.org/package=tidygraph),
[treeheatr](https://CRAN.R-project.org/package=treeheatr),
[vcdExtra](https://CRAN.R-project.org/package=vcdExtra)

## Available seriation methods to reorder dissimilarity data

Seriation methods for dissimilarity data reorder the set of objects in
the data. The methods fall into several groups based on the criteria
they try to optimize, constraints (like dendrograms), and the
algorithmic approach. A detailed list with all methods, their properties
and control parameters is available in [Seriation Methods for
Dissimilarity
Data](https://michael.hahsler.net/seriation/articles/seriation_methods_dist.html).

### Anti-Robinson Optimization

These methods try to reorder the matrix such that values increase when
moving away from the diagonal (i.e., approximate an anti-Robinson
structure).

- **ARSA** - optimize the linear seriation criterion using simulated
  annealing  
- **BBURCG** and **BBWRCG** - Branch-and-bound to minimize the
  unweighted/weighted column gradient

### Dendrogram leaf order

These methods create a dendrogram using hierarchical clustering and then
derive the seriation order from the leaf order in the dendrogram. Leaf
reordering may be applied.

- **HC** - Hierarchical clustering (single link, avg. link, complete
  link)
- **OLO** - Hierarchical clustering with optimal leaf ordering
- **GW** - Hierarchical clustering reordered by the Gruvaeus and Wainer
  heuristic
- **DendSer** - Dendrogram seriation heuristic to optimize various
  criteria
- **MST** - Order in which Prim’s algorithm adds the objects to a
  minimum spanning tree (the order used by VAT)
- **OPTICS** - Order of ordering points to identify the clustering
  structure

### Traveling Salesperson Problem Solvers

- **TSP** - Traveling salesperson solver to minimize the Hamiltonian
  path length

### Quadratic Assignment Heuristics

- **QAP** - Quadratic assignment problem heuristic (optimizes 2-SUM,
  linear seriation, inertia, banded anti-Robinson form)

### Spectral Methods

- **Spectral** seriation to optimize the 2-SUM criterion (unnormalized,
  normalized)

### Dimensionality reduction

Find a seriation order by reducing the dimensionality to 1 dimension.
This is typically done by minimizing a stress measure or the
reconstruction error.

- **MDS** - classical metric multidimensional scaling
- **MDS_angle** - order by the angular order in the 2D MDS projection
  space split by the largest gap
- **isoMDS** - 1D Kruskal’s non-metric multidimensional scaling
- **isomap** - 1D isometric feature mapping ordination
- **monoMDS** - order along 1D global and local non-metric
  multidimensional scaling using monotone regression (NMDS)
- **metaMDS** - 1D non-metric multidimensional scaling (NMDS) with
  stable solution from random starts
- **Sammon** - Order along the 1D Sammon’s non-linear mapping
- **smacof** - 1D MDS using majorization (ratio MDS, interval MDS,
  ordinal MDS)
- **TSNE** - Order along the 1D t-distributed stochastic neighbor
  embedding (t-SNE)
- **UMAP** - Order along the 1D embedding produced by uniform manifold
  approximation and projection

### Exact methods and heuristics for different criteria

These methods try to optimize a seriation criterion directly using an
exhaustive search or a heuristic approach.

- **Enumerate** - Enumerate all permutations
- **GA** - Genetic algorithm with warm start to optimize any seriation
  criteria
- **GSA** - General simulated annealing to optimize any seriation
  criteria
- **SGLS** - stochastic greedy local search to improve an initial order
  for a specified seriation criterion.

### Other methods

- **R2E** - Rank-two ellipse seriation
- **SPIN** - Sorting points into neighborhoods (neighborhood algorithm,
  side-to-side algorithm)

### Identity, Reverse and Random

- **Identity** permutation
- **Random** permutation
- **Reverse** order

A detailed comparison of the most popular methods is available in the
paper [An experimental comparison of seriation methods for one-mode
two-way data.](http://dx.doi.org/10.1016/j.ejor.2016.08.066) (read the
[preprint](https://michael.hahsler.net/research/paper/EJOR_seriation_2016.pdf)).

## Available seriation methods to reorder data matrices, count tables, and data.frames

For matrices, rows and columns are reordered. A detailed list with all
methods is available in [Seriation Methods for Data
Matrices](https://michael.hahsler.net/seriation/articles/seriation_methods_array.html).

### Seriating rows and columns simultaneously

Row and column order influence each other.

- **BEA** - Bond Energy Algorithm to maximize the measure of
  effectiveness (ME)
- **BEA_TSP** - TSP to optimize the measure of effectiveness
- **BK_unconstrained** - Algorithm by Brower and Kyle (1988) to arrange
  binary matrices.
- **CA** - calculates a correspondence analysis of a matrix of
  frequencies (count table) and reorders according to the scores on a
  correspondence analysis dimension

### Seriating rows and columns separately using dissimilarities

- **Heatmap** - reorders rows and columns independently by calculating
  row/column distances and then applying a seriation method for
  dissimilarities (see above). It is used by `seriate()` for a method
  for dissimilarities or a vector with two methods (rows, columns),
  e.g., `seriate(x, method = c("OLO", "GW"))`.

### Seriate rows using the data matrix

These methods need access to the data matrix instead of dissimilarities
to reorder objects (rows). The same approach can be applied to columns.

- **LLE** reorder along a 1D locally linear embedding
- **PCA** - orders along the first principal component
- **PCA_angle** - order by the angular order in the 2D PCA projection
  space split by the largest gap
- **AOE** - order by the angular order of the first two eigenvectors for
  correlation matrices.
- **Mean** - reorders using row and column means
- **TSNE** - Order along the 1D t-distributed stochastic neighbor
  embedding (t-SNE)
- **UMAP** - Order along the 1D embedding produced by uniform manifold
  approximation and projection

### Identity, Reverse and Random

- **Identity** permutation
- **Reverse** order
- **Random** permutation

## Seriation criteria

Criteria judge the quality of an order (see `criterion()`). They are
grouped into anti-Robinson structure, value differences weighted by rank
differences, and graph-based criteria. See [Seriation Criteria for
Dissimilarity
Data](https://michael.hahsler.net/seriation/articles/seriation_criteria_dist.html)
and [Seriation Criteria for Data
Matrices](https://michael.hahsler.net/seriation/articles/seriation_criteria_array.html)
for the list of implemented criteria.

## Installation

**Stable CRAN version:** Install from within R with

``` r
install.packages("seriation")
```

**Current development version:** Install from
[r-universe](https://mhahsler.r-universe.dev/seriation) with

``` r
install.packages("seriation",
    repos = c("https://mhahsler.r-universe.dev",
              "https://cloud.r-project.org/"))
```

## Usage

The used example dataset contains the joint probability of disagreement
between Supreme Court Judges from 1995 to 2002. The goal is to reveal
structural information in this data. We load the library, read the data,
convert the data to a distance matrix, and then use the default
seriation method to reorder the objects.

``` r
library(seriation)
data("SupremeCourt")

SupremeCourt_dist
```

    ##           Breyer Ginsburg Kennedy OConnor Rehnquist Scalia Souter Stevens
    ## Ginsburg   0.120                                                         
    ## Kennedy    0.250    0.267                                                
    ## OConnor    0.209    0.252   0.156                                        
    ## Rehnquist  0.299    0.308   0.122   0.162                                
    ## Scalia     0.353    0.370   0.188   0.207     0.143                      
    ## Souter     0.118    0.096   0.248   0.220     0.293  0.338               
    ## Stevens    0.162    0.145   0.327   0.329     0.402  0.438  0.169        
    ## Thomas     0.359    0.368   0.177   0.205     0.137  0.066  0.331   0.436

``` r
order <- seriate(SupremeCourt_dist)
order
```

    ## object of class 'ser_permutation', 'list'
    ## contains permutation vectors for 1-mode data
    ## 
    ##   vector length seriation method
    ## 1             9         Spectral

Here is the resulting permutation vector.

``` r
get_order(order)
```

    ##    Scalia    Thomas Rehnquist   Kennedy   OConnor    Souter    Breyer  Ginsburg 
    ##         6         9         5         3         4         7         1         2 
    ##   Stevens 
    ##         8

Next, we visualize the original and permuted distance matrix.

``` r
dissplot(SupremeCourt_dist, order = "Identity", main = "Judges (original alphabetical order)")
dissplot(SupremeCourt_dist, order = order, main = "Judges (reordered by seriation)")
```

<img src="man/figures/README-seriation-1.png" alt="" width="50%" /><img src="man/figures/README-seriation-2.png" alt="" width="50%" />

Darker squares around the main diagonal indicate groups of similar
objects. After seriation, two groups are visible.

We can compare the available seriation criteria. Seriation improves all
measures. Note that some measures are merit measures while others
represent cost. See the manual page for details.

``` r
cbind(alphabetical = criterion(SupremeCourt_dist), seriated = criterion(SupremeCourt_dist,
    order))
```

    ##                   alphabetical seriated
    ## 2SUM                   871.974  810.835
    ## AR_deviations           10.304    0.064
    ## AR_events               80.000    5.000
    ## BAR                      1.791    1.083
    ## Gradient_raw             8.000  158.000
    ## Gradient_weighted        0.545   19.756
    ## Inertia                266.654  364.401
    ## Lazy_path_length         6.934    4.615
    ## Least_squares          967.355  941.740
    ## LS                      58.825   71.632
    ## MDS_stress               0.624    0.174
    ## ME                      99.435  100.612
    ## Moore_stress             6.995    2.457
    ## Neumann_stress           3.914    1.299
    ## Path_length              1.791    1.083
    ## RGAR                     0.476    0.030
    ## Rho                      0.028    0.913

Some seriation methods also return a linear configuration where more
similar objects are located closer to each other.

``` r
get_config(order)
```

    ##    Breyer  Ginsburg   Kennedy   OConnor Rehnquist    Scalia    Souter   Stevens 
    ##      0.24      0.28     -0.15     -0.11     -0.27     -0.42      0.21      0.61 
    ##    Thomas 
    ##     -0.41

``` r
plot_config(order)
```

<img src="man/figures/README-configuration-1.png" alt="" style="display: block; margin: auto;" />

## Citation request

To cite package ‘seriation’ in publications use:

> Hahsler M, Hornik K, Buchta C (2008). “Getting things in order: An
> introduction to the R package seriation.” *Journal of Statistical
> Software*, *25*(3), 1-34. ISSN 1548-7660. <doi:10.18637/jss.v025.i03>
> <https://doi.org/10.18637/jss.v025.i03>.

    @Article{,
      title = {Getting things in order:  An introduction to the R package seriation},
      author = {Michael Hahsler and Kurt Hornik and Christian Buchta},
      year = {2008},
      journal = {Journal of Statistical Software},
      volume = {25},
      number = {3},
      pages = {1--34},
      doi = {10.18637/jss.v025.i03},
      month = {March},
      issn = {1548-7660},
    }

## References

- Michael Hahsler, Kurt Hornik and Christian Buchta, [Getting Things in
  Order: An Introduction to the R Package
  seriation,](http://dx.doi.org/10.18637/jss.v025.i03) *Journal of
  Statistical Software,* 25(3), 2008. DOI: 10.18637/jss.v025.i03
- Michael Hahsler. [An experimental comparison of seriation methods for
  one-mode two-way data.](http://dx.doi.org/10.1016/j.ejor.2016.08.066)
  *European Journal of Operational Research,* 257:133-143, 2017. DOI:
  10.1016/j.ejor.2016.08.066 (read the
  [preprint](https://michael.hahsler.net/research/paper/EJOR_seriation_2016.pdf))
- Hahsler, M. and Hornik, K. (2011): [Dissimilarity plots: A visual
  exploration tool for partitional
  clustering.](http://dx.doi.org/10.1198/jcgs.2010.09139) *Journal of
  Computational and Graphical Statistics,* **10**(2):335–354. DOI:
  10.1198/jcgs.2010.09139 (read the
  [preprint](https://michael.hahsler.net/research/paper/dissplot_JCGS2011_preprint.pdf))
