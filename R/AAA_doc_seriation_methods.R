# Helper to create the documentation of the seriation methods for the manual
# page of seriate() from the method registry. It is called via @eval by
# roxygen2 (so it is only used when the documentation is built).

# methods that are intentionally not documented (deprecated)
.doc_excluded_methods <- "SGD"

# groups of methods shown on the manual page (same groups and order as in the
# vignettes seriation_methods_dist and seriation_methods_array)
.doc_method_groups <- function(kind, available) {
  if (kind == "dist") {
    list(
      list(
        title = "Anti-Robinson Optimization",
        desc = paste(
          "These methods try to reorder the matrix such that values increase",
          "when moving away from the diagonal (i.e., approximate an",
          "anti-Robinson structure)."
        ),
        methods = c("ARSA", "BBURCG", "BBWRCG")
      ),
      list(
        title = "Dendrogram leaf order",
        desc = paste(
          "These methods create a dendrogram using hierarchical clustering and",
          "then derive the seriation order from the leaf order in the",
          "dendrogram. Leaf reordering may be applied."
        ),
        methods = c(
          "HC", grep("^HC_", available, value = TRUE),
          "OLO", grep("^OLO_", available, value = TRUE),
          "GW", grep("^GW_", available, value = TRUE),
          "DendSer", grep("^DendSer_", available, value = TRUE),
          "MST", "optics"
        )
      ),
      list(
        title = "Traveling Salesperson Problem Solvers",
        desc = paste(
          "These methods minimize the Hamiltonian path length to place similar",
          "points close to each other."
        ),
        methods = "TSP"
      ),
      list(
        title = "Quadratic Assignment Heuristics",
        desc = paste(
          "These methods formulate the optimization problem for several",
          "criteria as a QAP and use a heuristic solver."
        ),
        methods = c("QAP_LS", "QAP_2SUM", "QAP_BAR", "QAP_Inertia")
      ),
      list(
        title = "Spectral Methods",
        desc = paste(
          "These methods minimize the 2-Sum criterion using the Fiedler vector",
          "of the similarity matrix's Laplacian."
        ),
        methods = c("Spectral", "Spectral_norm")
      ),
      list(
        title = "Dimensionality reduction",
        desc = paste(
          "Find a seriation order by reducing the dimensionality to 1 dimension.",
          "This is typically done by minimizing a stress measure or the",
          "reconstruction error."
        ),
        methods = c("MDS", "MDS_angle", "isoMDS", "isomap", "monoMDS", "metaMDS",
                    "Sammon_mapping", "MDS_smacof", "tsne", "umap")
      ),
      list(
        title = "Exact methods and Heuristics for different Criteria",
        desc = paste(
          "These methods try to optimize a seriation criterion directly using",
          "an exhaustive search (`\"Enumerate\"`) or a heuristic approach."
        ),
        methods = c("Enumerate", "GA", "GSA", "SGLS")
      ),
      list(
        title = "Other methods",
        desc = "",
        methods = c("R2E", "SPIN_NH", "SPIN_STS")
      ),
      list(
        title = "Identity, Reverse and Random",
        desc = "",
        methods = c("Identity", "Random", "Reverse")
      )
    )
  } else {
    list(
      list(
        title = "Seriating rows and columns simultaneously",
        desc = "Row and column order influence each other.",
        methods = c("BEA", "BEA_TSP", "BK_unconstrained", "CA")
      ),
      list(
        title = "Seriating rows and columns separately using dissimilarities",
        desc = paste(
          "The method `\"Heatmap\"` calculates distances between rows and between",
          "columns and applies a seriation method for dissimilarities to each. It",
          "is used by `seriate()` if the argument `method` is the name of a",
          "method for dissimilarities (same method for rows and columns) or a",
          "vector with two such methods (rows, columns), e.g.,",
          "`method = c(\"OLO\", \"GW\")`. Use `\"Heatmap\"` directly for more",
          "control options (see the control parameters of the method)."
        ),
        methods = "Heatmap"
      ),
      list(
        title = "Seriate rows using the data matrix",
        desc = paste(
          "These methods need access to the data matrix instead of",
          "dissimilarities to reorder objects (rows). The same approach can be",
          "applied to columns."
        ),
        methods = c("LLE", "PCA", "PCA_angle", "AOE", "Mean", "tsne", "umap")
      ),
      list(
        title = "Identity, Reverse and Random",
        desc = "",
        methods = c("Identity", "Reverse", "Random")
      )
    )
  }
}

# convert the Markdown/LaTeX math used in method details to Rd macros
.doc_math_to_rd <- function(x) {
  x <- gsub("\\$\\$(.+?)\\$\\$", "\\\\deqn{\\1}", x, perl = TRUE)
  gsub("\\$([^$]+?)\\$", "\\\\eqn{\\1}", x, perl = TRUE)
}

# control parameters as a Markdown list
.doc_control <- function(control) {
  if (length(control) < 1L)
    return("Control parameters: none")

  help <- attr(control, "help")
  items <- vapply(names(control), function(n) {
    if (is.function(control[[n]]))
      val <- "a function"
    else {
      val <- strtrim(paste(deparse(control[[n]]), collapse = ""), 100L)
      val <- paste0("`", gsub("`", "'", val, fixed = TRUE), "`")
    }
    txt <- paste0("`", n, "` (default: ", val, ")")
    if (!is.null(help[[n]])) txt <- paste0(txt, ": ", help[[n]])
    paste0("  - ", txt)
  }, character(1))

  c("Control parameters:", "", items)
}

# complexity (e.g., "O(n^2 * iter)") as an equation for the manual page
.doc_complexity <- function(x) {
  x <- gsub("_", "\\\\_", x)
  x <- gsub(" * ", " \\cdot ", x, fixed = TRUE)
  paste0("\\eqn{", x, "}")
}

# one method as a list item (all continuation lines are indented)
.doc_seriation_method <- function(x, printed) {
  body <- x$description

  if (!is.na(x$details) && !(x$details %in% printed$details)) {
    body <- c(body, "", trimws(.doc_math_to_rd(x$details)))
    printed$details <- c(printed$details, x$details)
  }

  ## properties
  opt <- if (is.na(x$optimizes)) "N/A" else paste0("`", x$optimizes, "`")
  if (!is.na(x$optimizes) && !is.null(attr(x$optimizes, "description")))
    opt <- paste0(opt, " (", attr(x$optimizes, "description"), ")")
  props <- c(paste0("  - optimizes: ", opt),
             paste0("  - randomized: ", x$randomized))
  props <- c(props, paste0("  - time complexity: ",
    if (!is.null(x$complexity) && !is.na(x$complexity))
      .doc_complexity(x$complexity)
    else
      "N/A"))
  if (!is.na(x$registered_by))
    props <- c(props, paste0("  - registered by: `", x$registered_by, "`"))
  body <- c(body, "", "Properties:", "", props)

  body <- c(body, "", .doc_control(x$control))

  body <- unlist(lapply(body, function(b)
    if (nzchar(b)) strsplit(b, "\n", fixed = TRUE)[[1L]] else ""))
  body <- ifelse(nzchar(body), paste0("  ", body), "")
  body[1L] <- paste0("- **`\"", x$name, "\"`**: ", trimws(body[1L]))
  c(body, "")
}

.doc_seriation_methods <- function(kind) {
  ## methods from optional packages need to be registered first
  for (r in c("register_DendSer", "register_GA", "register_smacof",
              "register_vegan", "register_optics", "register_tsne",
              "register_umap"))
    tryCatch(
      suppressMessages(suppressWarnings(do.call(r, list()))),
      error = function(e) warning("Documentation: ", r, "() failed: ",
                                  conditionMessage(e), call. = FALSE)
    )

  l <- list_seriation_methods(kind = kind, names_only = FALSE)
  available <- vapply(l, function(x) x$name, character(1))
  printed <- new.env()
  printed$details <- character()

  if (kind == "dist") {
    out <- c(
      "@section Seriation methods for distance matrices (dist):",
      "",
      paste(
        "One-mode two-way data must be provided as a dist object (not a",
        "symmetric matrix). Similarities have to be transformed into",
        "dissimilarities. Seriation algorithms fall into different groups based",
        "on the approach. A list with all methods and the available parameters",
        "is available",
        "[here](https://michael.hahsler.net/seriation/articles/seriation_methods_dist.html).",
        "[Hahsler (2017)](https://michael.hahsler.net/research/paper/EJOR_seriation_2016.pdf)",
        "gives a more detailed description and an experimental comparison of the",
        "most popular methods. The time complexity of a method is given for the",
        "default settings, where \\eqn{n} is the number of objects."
      ), ""
    )
  } else {
    out <- c(
      "@section Seriation methods for matrices (matrix):",
      "",
      paste(
        "Two-mode two-way data are general matrices. Some methods also require",
        "that the matrix is positive. Data frames and contingency tables",
        "([base::table]) are converted into a matrix. However, the default",
        "methods are different. Some methods find the row and column order",
        "simultaneously, while others calculate them independently. A list with",
        "all methods and the available parameters is available",
        "[here](https://michael.hahsler.net/seriation/articles/seriation_methods_array.html).",
        "The time complexity of a method is given for the default settings, where",
        "\\eqn{n} is the larger of the number of rows and the number of columns."
      ), ""
    )
  }

  groups <- .doc_method_groups(kind, available)

  ## warn about methods that would be missing from the manual page
  listed <- unique(unlist(lapply(groups, function(g) g$methods)))
  if (length(missing <- setdiff(listed, available)))
    warning("Documentation (", kind, "): the following methods are listed in ",
            "the groups but are not registered, so they are missing from ",
            "the manual page: ", paste(missing, collapse = ", "),
            call. = FALSE)
  if (length(unlisted <- setdiff(available, c(listed, .doc_excluded_methods))))
    warning("Documentation (", kind, "): the following registered methods ",
            "are not in any group, so they are missing from the manual page: ",
            paste(unlisted, collapse = ", "), call. = FALSE)

  for (g in groups) {
    methods <- intersect(g$methods, available)
    if (!length(methods)) next
    out <- c(out, paste("##", g$title), "")
    if (nzchar(g$desc)) out <- c(out, g$desc, "")
    for (m in methods)
      out <- c(out, .doc_seriation_method(l[[which(available == m)[1L]]], printed))
  }

  out
}
