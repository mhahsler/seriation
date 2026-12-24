## unknown arguments are ignored with a warning that names the function

test_that("unknown arguments produce a warning that names the function", {
  set.seed(1)
  x <- as.matrix(iris[1:40, 1:4])
  d <- dist(x)
  o <- seriate(d, "OLO")
  w <- as.matrix(small_wood(30))
  pdf(NULL)
  on.exit(dev.off(), add = TRUE)

  expect_unknown <- function(expr, fun, arg = "zzz") {
    expr <- substitute(expr)
    msg <- tryCatch({
      suppressMessages(eval(expr, parent.frame()))
      NA_character_
    }, warning = function(w) conditionMessage(w))
    expect_match(msg, paste0("^", fun, "\\(\\): unknown argument '", arg, "' is ignored\\.$"))
  }

  # seriation
  expect_unknown(seriate(d, "OLO", zzz = 1), "seriate")
  expect_unknown(seriate(w, "PCA", zzz = 1), "seriate")
  expect_unknown(seriate(d, "OLO", control = list(zzz = 1)), "seriate")
  expect_unknown(find_order(d, "OLO", zzz = 1), "find_order")
  expect_unknown(find_order(d, o, zzz = 1), "find_order")
  expect_unknown(permute(d, o, zzz = 1), "permute")

  # image plots (also if the order is given or created)
  expect_unknown(pimage(d, zzz = 1), "pimage")
  expect_unknown(pimage(d, o, zzz = 1), "pimage")
  expect_unknown(pimage(d, "OLO", zzz = 1), "pimage")
  expect_unknown(pimage_grid(d, o, zzz = 1), "pimage_grid")
  expect_unknown(ggpimage(d, o, zzz = 1), "ggpimage")
  expect_unknown(VAT(d, zzz = 1), "VAT")
  expect_unknown(iVAT(d, zzz = 1), "iVAT")
  expect_unknown(ggVAT(d, zzz = 1), "ggVAT")
  expect_unknown(hmap_dist(w, zzz = 1), "hmap_dist")
  expect_unknown(hmap_dendrogram(w, zzz = 1), "hmap_dendrogram")
  expect_unknown(gghmap(w, zzz = 1), "gghmap")
  expect_unknown(bertinplot(w[1:10, ], zzz = 1), "bertinplot")
  expect_unknown(ggbertinplot(w[1:10, ], zzz = 1), "ggbertinplot")

  # dissplot: options and arguments in ...
  expect_unknown(dissplot(d, zzz = 1), "dissplot")
  expect_unknown(dissplot(d, options = list(zzz = 1)), "dissplot")
  expect_unknown(ggdissplot(d, zzz = 1), "ggdissplot")
  expect_unknown(ggdissplot(d, options = list(zzz = 1)), "ggdissplot")

  # order, profile and configuration plots
  expect_unknown(order_plot(d, zzz = 1), "order_plot")
  expect_unknown(ggorder_plot(d, zzz = 1), "ggorder_plot")
  expect_unknown(profile_plot(d, zzz = 1), "profile_plot")
  expect_unknown(ggprofile_plot(d, zzz = 1), "ggprofile_plot")
  expect_unknown(plot_config(seriate(d, "MDS"), zzz = 1), "plot_config")

  # criteria
  expect_unknown(criterion(d, o, "Path_length", zzz = 1), "criterion")
  expect_unknown(criterion(w, seriate(w, "PCA"), "R", zzz = 1), "criterion")

  # several arguments are named
  msg <- tryCatch(order_plot(d, zzz = 1, yyy = 2), warning = function(w) conditionMessage(w))
  expect_identical(msg, "order_plot(): unknown arguments 'zzz', 'yyy' are ignored.")

  # known arguments do not warn
  expect_no_warning(pimage(d, o, main = "x", key = FALSE))
  expect_no_warning(order_plot(d, col = "red", pch = 3, cex.main = 2))
  expect_no_warning(ggorder_plot(d, color = "red", size = 3, alpha = .5))
  expect_no_warning(profile_plot(d, col = "red", lwd = 2))
  expect_no_warning(ggprofile_plot(d, color = "red", linewidth = 1))
  expect_no_warning(plot_config(seriate(d, "MDS"), col = "red", cex.lab = 1.2))
  expect_no_warning(hmap_dendrogram(w, keep.dendro = FALSE, margins = c(5, 5)))
  expect_no_warning(criterion(d, o, "BAR", b = 10))
  expect_no_warning(seriate(d, "OLO", control = list(verbose = FALSE)))
})
