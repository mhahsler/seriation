# seriation: Infrastructure for Ordering Objects Using Seriation

Infrastructure for ordering objects with an implementation of several
seriation/sequencing/ordination techniques to reorder matrices,
dissimilarity matrices, and dendrograms. Also provides (optimally)
reordered heatmaps, color images and clustering visualizations like
dissimilarity plots, and visual assessment of cluster tendency plots
(VAT and iVAT). Hahsler et al (2008)
[doi:10.18637/jss.v025.i03](https://doi.org/10.18637/jss.v025.i03) .

## Key functions

- Seriation:
  [`seriate()`](https://michael.hahsler.net/seriation/reference/seriate.md),
  [`criterion()`](https://michael.hahsler.net/seriation/reference/criterion.md),
  [`get_order()`](https://michael.hahsler.net/seriation/reference/get_order.md),
  [`permute()`](https://michael.hahsler.net/seriation/reference/permute.md)

- Visualization:
  [`pimage()`](https://michael.hahsler.net/seriation/reference/pimage.md),
  [`bertinplot()`](https://michael.hahsler.net/seriation/reference/bertinplot.md),
  [`hmap()`](https://michael.hahsler.net/seriation/reference/hmap.md),
  [`dissplot()`](https://michael.hahsler.net/seriation/reference/dissplot.md),
  [`VAT()`](https://michael.hahsler.net/seriation/reference/VAT.md)

- Visualizing an order:
  [`order_plot()`](https://michael.hahsler.net/seriation/reference/order_plot.md)
  shows the objects in a 2D projection connected in the seriation order,
  and
  [`profile_plot()`](https://michael.hahsler.net/seriation/reference/profile_plot.md)
  shows the distance of each object to the closest object earlier in the
  order.

- Large data sets: the plots use a sample of the objects (argument
  `sample`). The sampling methods are in
  [sample_methods](https://michael.hahsler.net/seriation/reference/sample_methods.md)
  ([`sample_random()`](https://michael.hahsler.net/seriation/reference/sample_methods.md),
  [`sample_mmrs()`](https://michael.hahsler.net/seriation/reference/sample_methods.md),
  [`sample_kmeans()`](https://michael.hahsler.net/seriation/reference/sample_methods.md),
  [`sample_d2()`](https://michael.hahsler.net/seriation/reference/sample_methods.md),
  [`sample_leader()`](https://michael.hahsler.net/seriation/reference/sample_methods.md)).
  [`sVAT()`](https://michael.hahsler.net/seriation/reference/VAT.md) and
  [`siVAT()`](https://michael.hahsler.net/seriation/reference/VAT.md)
  are VAT for samples.

- Distance transformations that make clusters easier to see:
  [`dist_path()`](https://michael.hahsler.net/seriation/reference/dist_transform.md),
  [`dist_cophenetic()`](https://michael.hahsler.net/seriation/reference/dist_transform.md),
  [`dist_gaussian_kernel()`](https://michael.hahsler.net/seriation/reference/dist_transform.md),
  [`dist_isolation_kernel()`](https://michael.hahsler.net/seriation/reference/dist_transform.md)
  and
  [`dist_snn()`](https://michael.hahsler.net/seriation/reference/dist_transform.md)
  (see
  [dist_transform](https://michael.hahsler.net/seriation/reference/dist_transform.md)).
  They can be used as the argument `dist_measure` of the plots.

## Available seriation methods and criteria

- [A list with the implemented seriation
  methods](https://michael.hahsler.net/seriation/articles/seriation_methods.html)

- [A visual comparison between seriation
  methods](https://michael.hahsler.net/seriation/articles/comparison.html)

- [A list with the implemented seriation
  criteria](https://michael.hahsler.net/seriation/articles/seriation_criteria.html)

## Quickstart guides

- [How to reorder
  heatmaps](https://michael.hahsler.net/seriation/articles/heatmaps.html)

- [How to reorder correlation
  matrices](https://michael.hahsler.net/seriation/articles/correlation_matrix.html)

- [How to evaluate clusters using dissimilarity
  plots](https://michael.hahsler.net/seriation/articles/clustering.html)

- [How to interpret visual patterns in dissimilarity
  plots](https://michael.hahsler.net/seriation/articles/visual_patterns.html)

- [How to visualize clusters in large data sets using
  sampling](https://michael.hahsler.net/seriation/articles/sampling.html)

## References

Michael Hahsler, Kurt Hornik, and Christian Buchta. Getting things in
order: An introduction to the R package seriation. Journal of
Statistical Software, 25(3):1–34, March 2008.
[doi:10.18637/jss.v025.i03](https://doi.org/10.18637/jss.v025.i03)

## See also

Useful links:

- <https://github.com/mhahsler/seriation>

- <https://michael.hahsler.net/seriation/>

- Report bugs at <https://github.com/mhahsler/seriation/issues>

## Author

**Maintainer**: Michael Hahsler <mhahsler@lyle.smu.edu>
([ORCID](https://orcid.org/0000-0003-2716-1405)) \[copyright holder\]

Authors:

- Michael Hahsler <mhahsler@lyle.smu.edu>
  ([ORCID](https://orcid.org/0000-0003-2716-1405)) \[copyright holder\]

- Christian Buchta \[copyright holder\]

- Kurt Hornik ([ORCID](https://orcid.org/0000-0003-4198-9911))
  \[copyright holder\]

Other contributors:

- David Barnett \[contributor\]

- Michael Brusco \[contributor, copyright holder\]

- Michael Friendly \[contributor\]

- Hans-Friedrich Koehn \[contributor, copyright holder\]

- Fionn Murtagh \[contributor, copyright holder\]

- Stephanie Stahl \[contributor, copyright holder\]
