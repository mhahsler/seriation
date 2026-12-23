# Visual Analysis for Cluster Tendency Assessment (VAT/iVAT)

Implements Visual Analysis for Cluster Tendency Assessment (VAT; Bezdek
and Hathaway, 2002) and Improved Visual Analysis for Cluster Tendency
Assessment (iVAT; Wang et al, 2010).

## Usage

``` r
VAT(x, ...)

iVAT(x, ...)

path_dist(x)

ggVAT(x, ...)

ggiVAT(x, ...)
```

## Arguments

- x:

  a `dist` object.

- ...:

  further arguments are passed on to
  [`pimage`](https://michael.hahsler.net/seriation/reference/pimage.md)
  for the regular plots and
  [`ggpimage`](https://michael.hahsler.net/seriation/reference/pimage.md)
  for the ggplot2 plots.

## Value

Invisibly returns the order as a `set_permutation` object.

## Details

VAT uses the original distances. iVAT uses `path_dist()` to redefine the
distance between two objects as the minimum over the largest distances
in all possible paths between the objects leading to a more visible
cluster structure.

## References

Bezdek, J.C. and Hathaway, R.J. (2002): VAT: a tool for visual
assessment of (cluster) tendency. *Proceedings of the 2002 International
Joint Conference on Neural Networks (IJCNN '02)*, Volume: 3, 2225–2230.

Havens, T.C. and Bezdek, J.C. (2012): An Efficient Formulation of the
Improved Visual Assessment of Cluster Tendency (iVAT) Algorithm, *IEEE
Transactions on Knowledge and Data Engineering,* **24**(5), 813–822.

Wang L., U.T.V. Nguyen, J.C. Bezdek, C.A. Leckie and K. Ramamohanarao
(2010): iVAT and aVAT: Enhanced Visual Analysis for Cluster Tendency
Assessment, *Proceedings of the PAKDD 2010, Part I, LNAI 6118,* 16–27.

## See also

Other plots:
[`bertinplot()`](https://michael.hahsler.net/seriation/reference/bertinplot.md),
[`dissplot()`](https://michael.hahsler.net/seriation/reference/dissplot.md),
[`hmap_dist()`](https://michael.hahsler.net/seriation/reference/hmap.md),
[`order_plot()`](https://michael.hahsler.net/seriation/reference/order_plot.md),
[`palette`](https://michael.hahsler.net/seriation/reference/palette.md),
[`pimage()`](https://michael.hahsler.net/seriation/reference/pimage.md),
[`plot_order`](https://michael.hahsler.net/seriation/reference/plot_order.md),
[`profile_plot()`](https://michael.hahsler.net/seriation/reference/profile_plot.md)

## Author

Michael Hahsler

## Examples

``` r
## lines data set from Havens and Bezdek (2011)
set.seed(1234) 
x <- create_lines_data(100)
plot(x, xlim=c(-5,5), ylim=c(-3,3), cex=.2, col = attr(x, "id"))

d <- dist(x)

## create regular VAT
VAT(d, main = "VAT for Lines")

## same with pimage (the seed is used to choose the same starting object)
pimage(d, order = "VAT", main = "VAT for Lines")

## ggplot2 version
if (require("ggplot2")) {
library("ggplot2")
ggVAT(d) + labs(title = "VAT")
}
#> Loading required package: ggplot2


## create iVAT which shows visually the three lines
iVAT(d, main = "iVAT for Lines")


## ggplot2 version
if (require("ggplot2")) {
ggiVAT(d) + labs(title = "iVAT for Lines")
}
```
