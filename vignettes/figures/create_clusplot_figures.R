## Precompute the cluster plots (clusplot() takes about 20 seconds for each of
## the two plots) that are included as images in vignettes/clustering.Rmd.
##
## Run from the package directory after installing the package:
##   source("vignettes/figures/create_clusplot_figures.R")
##
## The images are included in the vignette. They are not rebuilt automatically.

library("seriation")
library("cluster")

data(Votes, package = "cba")
x <- cba::as.dummy(Votes[-17])
d_votes <- dist(x, method = "binary")

for (k in c(2, 12)) {
  labels <- pam(d_votes, k = k, cluster.only = TRUE)
  png(file.path("vignettes", "figures", paste0("clusplot_votes", k, ".png")),
    width = 1000, height = 1000, res = 150)
  clusplot(d_votes, diss = TRUE, labels, labels = 4)
  dev.off()
}
