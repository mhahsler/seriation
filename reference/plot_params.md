# Shared Arguments of the Plotting Functions

Arguments that are used by several plotting functions (e.g.,
[`VAT()`](https://michael.hahsler.net/seriation/reference/VAT.md),
[`dissplot()`](https://michael.hahsler.net/seriation/reference/dissplot.md),
[`order_plot()`](https://michael.hahsler.net/seriation/reference/order_plot.md),
[`profile_plot()`](https://michael.hahsler.net/seriation/reference/profile_plot.md)
and
[`copheneticVAT()`](https://michael.hahsler.net/seriation/reference/copheneticVAT.md)).
They are documented here once and are inherited by the help pages of
these functions.

## Arguments

- x:

  a `dist` object or a data set (a data matrix or a data.frame with
  objects as rows). For a data set, the distances between objects are
  calculated internally using `dist_measure` (after sampling, see
  `sample`). Note that only objects of class
  [dist](https://rdrr.io/r/stats/dist.html) are interpreted as
  distances. For data with mixed numeric and categorical columns,
  calculate a [dist](https://rdrr.io/r/stats/dist.html) object first
  (e.g., with
  [`cluster::daisy()`](https://rdrr.io/pkg/cluster/man/daisy.html); see
  Foss et al., 2019, for an overview of distances for mixed-type data).

- sample:

  `NULL`, a single integer, a vector of object indices or a function. If
  `x` contains more than `sample` objects (rows for data), then a random
  sample of `sample` objects is drawn using
  [`sample_random()`](https://michael.hahsler.net/seriation/reference/sample_methods.md)
  and used instead of all objects. This keeps the runtime and the size
  of the plot manageable for large data sets. A message is shown when a
  sample is used. Use [`set.seed()`](https://rdrr.io/r/base/Random.html)
  for reproducible samples or `NULL` to always use all objects. For
  other sampling methods, use a function that is called with `x` and
  returns a take vector, e.g., `\(x) sample_kmeans(x, size = 1000)`, or
  a vector of at least 2 object indices (a take vector, e.g., the result
  of `sample_mmrs(x, 500)`). See
  [sample_methods](https://michael.hahsler.net/seriation/reference/sample_methods.md)
  for the available sampling methods. If the sample has different
  weights (attribute `weight` of the sample, e.g., the sizes of the
  k-means clusters or the MMRS partitions), then the sampled objects are
  drawn with a size proportional to their weight (see
  `use_sample_weights`), so the sizes of the clusters in the plot
  reflect the data.

- dist_measure:

  used only if `x` is a data matrix or a data.frame. Either the name of
  a distance measure supported by
  [`stats::dist()`](https://rdrr.io/r/stats/dist.html) (`"euclidean"`,
  `"maximum"`, `"manhattan"`, `"canberra"`, `"binary"` or `"minkowski"`;
  the data needs to be numeric) or a function that takes the (sampled)
  data (matrix or data.frame, objects are rows) and returns a
  [dist](https://rdrr.io/r/stats/dist.html) object, or a
  [dist](https://rdrr.io/r/stats/dist.html) object for all rows of `x`
  (e.g., `dist_snn(x, k = 5)`). The sample is always taken from the data
  first (see `sample`) and a given
  [dist](https://rdrr.io/r/stats/dist.html) object is subsetted to the
  sample. Use a function (e.g., `function(x) dist_snn(x, k = 5)`) to
  calculate the dissimilarities only for the sample. Default is
  `"euclidean"`. See
  [`dissplot()`](https://michael.hahsler.net/seriation/reference/dissplot.md)
  for examples.

- use_sample_weights:

  if the sample has weights (see
  [sample_methods](https://michael.hahsler.net/seriation/reference/sample_methods.md)),
  draw sampled objects with a size proportional to their weight (the
  size of the cells in
  [`VAT()`](https://michael.hahsler.net/seriation/reference/VAT.md),
  [`dissplot()`](https://michael.hahsler.net/seriation/reference/dissplot.md)
  and
  [`copheneticVAT()`](https://michael.hahsler.net/seriation/reference/copheneticVAT.md),
  the symbol area in
  [`order_plot()`](https://michael.hahsler.net/seriation/reference/order_plot.md)
  and the bar width in
  [`profile_plot()`](https://michael.hahsler.net/seriation/reference/profile_plot.md))?
  `TRUE`, `FALSE` (equal sizes) or, for the plots with an image
  ([`VAT()`](https://michael.hahsler.net/seriation/reference/VAT.md),
  [`dissplot()`](https://michael.hahsler.net/seriation/reference/dissplot.md)
  and
  [`copheneticVAT()`](https://michael.hahsler.net/seriation/reference/copheneticVAT.md)),
  a number (default 500) that is the maximal number of objects for which
  weights are used. Drawing cells of different sizes is slow for many
  objects and the sizes make little visible difference for large
  samples, so above the number the fast image with equal sizes is drawn
  and a message is shown. The default for
  [`order_plot()`](https://michael.hahsler.net/seriation/reference/order_plot.md)
  and
  [`profile_plot()`](https://michael.hahsler.net/seriation/reference/profile_plot.md)
  is `TRUE`. The ggplot2 versions do not use weights.

- main:

  title of the plot. The ggplot2 versions have no `main` argument: add a
  title with
  [`ggplot2::labs()`](https://ggplot2.tidyverse.org/reference/labs.html).

- sub:

  subtitle of the plot shown below the title. The default `NULL` shows
  the distance measure and the seriation method (e.g., "Euclidean
  distance · GW_single order"). Use `""` to show no subtitle.
