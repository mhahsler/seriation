# TSP uses foreach for some solvers. Register a sequential backend so the tests
# do not warn about a missing parallel backend.
foreach::registerDoSEQ()

# Do not print the informational messages of the package (e.g., about sampling)
# during the tests. Use expect_msg() to test for them.
options(seriation.quiet = TRUE)

# Load optional packages quietly: vegan prints a message about S3 methods it
# overwrites (e.g., reorder.hclust) when it is loaded.
for (pkg in c("vegan", "dendextend", "gclus")) {
  suppressMessages(requireNamespace(pkg, quietly = TRUE))
}
