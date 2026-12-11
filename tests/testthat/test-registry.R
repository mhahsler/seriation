
test_that("all seriation methods have a time complexity in big O notation", {
  for (kind in c("dist", "matrix", "array")) {
    for (m in list_seriation_methods(kind, names_only = FALSE)) {
      info <- paste(kind, m$name)
      expect_false(is.null(m$complexity) || is.na(m$complexity), info = info)
      expect_match(m$complexity, "^O\\(.+\\)$", info = info)
    }
  }

  # the complexity is shown by print and in the registry
  expect_output(print(get_seriation_method("dist", "MST_VAT")), "complexity:  O\\(n\\^2\\)")
  expect_equal(get_seriation_method("dist", "OLO")$complexity, "O(n^3)")

  # complexity is optional for new methods
  set_seriation_method("dist", "test_complexity", function(x, control) seq_len(attr(x, "Size")),
    description = "test")
  expect_true(is.na(get_seriation_method("dist", "test_complexity")$complexity))
  expect_output(print(get_seriation_method("dist", "test_complexity")), "complexity:  N/A")
  registry_seriate$delete_entry(kind = "dist", name = "test_complexity")
})
