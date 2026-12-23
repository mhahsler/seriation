# Shared Arguments of the Plotting Functions

Arguments that are used by several plotting functions
([`dissplot()`](https://michael.hahsler.net/seriation/reference/dissplot.md),
[`order_plot()`](https://michael.hahsler.net/seriation/reference/order_plot.md),
[`profile_plot()`](https://michael.hahsler.net/seriation/reference/profile_plot.md)).
They are documented here once and are inherited by the help pages of
these functions.

## Arguments

- x:

  a `dist` object or a data set (a data matrix or a data.frame with
  objects as rows). For a data set, the distances between objects are
  calculated using `dist_measure` after sampling).

- sample:

  a single integer for the random sample size (default: 1000), a vector
  of object indices, a sampling function or `NULL` (no sampling). For
  other sampling methods, use a function that is called with `x` and
  returns a take vector, e.g., `\(x) sample_mmrs(x, size = 1000)`. See
  [sample_methods](https://michael.hahsler.net/seriation/reference/sample_methods.md)
  for the available sampling methods.

- dist_measure:

  used only if `x` is a data matrix or a data.frame. Either the name of
  a distance measure supported by
  [`stats::dist()`](https://rdrr.io/r/stats/dist.html) or a distance
  function that returns a [dist](https://rdrr.io/r/stats/dist.html)
  object. Default is `"euclidean"`.

- use_sample_weights:

  if the sample has weights (see
  [sample_methods](https://michael.hahsler.net/seriation/reference/sample_methods.md)),
  draw sampled objects with a size proportional to their weight. Since
  this is only fast and useful for small plots, a number (default: 500)
  can be specified for the maximal number of objects for which weights
  are used for drawing. The ggplot2 versions do not use weights.

- main:

  title of the plot. The ggplot2 versions have no `main` argument, add a
  title with
  [`ggplot2::labs()`](https://ggplot2.tidyverse.org/reference/labs.html).

- sub:

  subtitle of the plot shown below the title. The default `NULL` shows
  the distance measure and the seriation method. Use `""` to show no
  subtitle.
