# Helper to create the documentation of the criteria for the manual page of
# criterion() from the criterion registry. It is called via @eval by roxygen2
# (so it is only used when the documentation is built). It uses .doc_control()
# and .doc_math_to_rd() from AAA_doc_seriation_methods.R.

# groups of criteria shown on the manual page (same groups and order as in the
# vignettes seriation_criteria_dist and seriation_criteria_array)
.doc_criterion_groups <- function(kind) {
  if (kind == "dist")
    list(
      list(
        title = "Anti-Robinson Structure",
        desc = paste(
          "These criteria measure how close the reordered dissimilarity matrix",
          "is to an anti-Robinson form, i.e., values increase when moving away",
          "from the diagonal."
        ),
        criteria = c("AR_events", "AR_deviations", "RGAR", "BAR", "ARc",
                     "Gradient_raw", "Gradient_weighted")
      ),
      list(
        title = "Value differences weighted by rank differences",
        desc = paste(
          "These criteria weight the dissimilarities (or their differences) by",
          "the rank differences of the objects in the order. Similar objects",
          "should be close to each other in the order."
        ),
        criteria = c("LS", "2SUM", "Inertia", "Least_squares", "Rho")
      ),
      list(
        title = "Graph-based",
        desc = paste(
          "These criteria evaluate the path through the objects given by the",
          "order or the neighbors of a value in the reordered matrix."
        ),
        criteria = c("Path_length", "Lazy_path_length", "ME", "Moore_stress",
                     "Neumann_stress")
      ),
      list(
        title = "Other criteria",
        desc = "",
        criteria = c("MDS_stress", "smacof_stress0")
      )
    )
  else
    list(
      list(
        title = "Value differences weighted by rank differences",
        desc = paste(
          "These criteria weight the values by the positions of the rows and",
          "columns in the order."
        ),
        criteria = "Cor_R"
      ),
      list(
        title = "Graph-based",
        desc = paste(
          "These criteria evaluate the neighbors of each value in the reordered",
          "matrix (a grid graph)."
        ),
        criteria = c("ME", "Moore_stress", "Neumann_stress")
      )
    )
}

# criteria in the order used on the manual page and in the vignettes: the
# criteria in the groups followed by all other criteria (sorted by name).
.doc_criterion_order <- function(kind)
  unlist(lapply(.doc_criterion_groups(kind), function(g) g$criteria))

.doc_criterion_method <- function(x, printed) {
  body <- x$description

  if (!is.na(x$details) && !(x$details %in% printed$details)) {
    body <- c(body, "", trimws(.doc_math_to_rd(x$details)))
    printed$details <- c(printed$details, x$details)
  }

  if (isTRUE(x$merit))
    body <- c(body, "", "This is a merit measure (higher is better).")
  else if (isFALSE(x$merit))
    body <- c(body, "", "This is a loss measure (lower is better).")

  opt <- optimized_by_methods(x$name)
  if (length(opt))
    body <- c(body, "",
              paste0("Optimized by seriation method(s): ",
                     paste0("`\"", opt, "\"`", collapse = ", "), "."))

  body <- c(body, "", .doc_control(x$control))

  body <- unlist(lapply(body, function(b)
    if (nzchar(b)) strsplit(b, "\n", fixed = TRUE)[[1L]] else ""))
  body <- ifelse(nzchar(body), paste0("  ", body), "")
  body[1L] <- paste0("- **`\"", x$name, "\"`**: ", trimws(body[1L]))
  c(body, "")
}

# names of seriation methods that optimize a criterion
optimized_by_methods <- function(criterion) {
  l <- registry_seriate$get_entries()
  names <- vapply(l, function(m) m$name, character(1))
  ops <- vapply(l, function(m) as.character(m$optimizes), character(1))
  sort(unique(names[!is.na(ops) & ops == criterion]))
}

.doc_criterion_methods <- function(kind) {
  ## criteria and seriation methods from optional packages need registering
  for (r in c("register_DendSer", "register_smacof", "register_GA",
              "register_vegan", "register_optics", "register_tsne",
              "register_umap"))
    tryCatch(
      suppressMessages(suppressWarnings(do.call(r, list()))),
      error = function(e) warning("Documentation: ", r, "() failed: ",
                                  conditionMessage(e), call. = FALSE)
    )

  l <- list_criterion_methods(kind = kind, names_only = FALSE)
  available <- vapply(l, function(x) x$name, character(1))

  ## warn about criteria that would be missing from the manual page
  if (length(missing <- setdiff(.doc_criterion_order(kind), available)))
    warning("Documentation (", kind, "): the following criteria are in the ",
            "list for the manual page but are not registered, so they are ",
            "missing from the manual page: ", paste(missing, collapse = ", "),
            call. = FALSE)

  printed <- new.env()
  printed$details <- character()

  if (kind == "dist") {
    out <- c(
      "@section Criteria for distance matrices (dist):",
      "",
      paste(
        "For a symmetric dissimilarity matrix $D$ with elements $d(i,j)$",
        "where $i, j = 1 \\ldots n$, the aim is generally to place low distance",
        "values close to the diagonal. The following criteria to judge the",
        "quality of a certain permutation of the objects in a dissimilarity",
        "matrix are currently implemented (for a more detailed description and",
        "an experimental comparison see Hahsler (2017)):"
      ), ""
    )
  } else {
    out <- c(
      "@section Criteria for matrices (matrix):",
      "",
      paste(
        "For a general matrix $X = x_{ij}$, $i = 1 \\ldots n$ and",
        "$j = 1 \\ldots m$, currently the following loss/merit functions are",
        "implemented. The measures reward different patterns: `\"ME\"` and",
        "`\"Cor_R\"` are merit measures that reward large values being",
        "concentrated (anywhere for ME, along the diagonal for Cor_R). The stress",
        "measures are loss measures that reward neighboring values being similar,",
        "whatever their size."
      ), ""
    )
  }
  out <- .doc_math_to_rd(out)

  for (g in .doc_criterion_groups(kind)) {
    criteria <- intersect(g$criteria, available)
    if (!length(criteria)) next
    out <- c(out, paste("##", g$title), "")
    if (nzchar(g$desc)) out <- c(out, g$desc, "")
    for (m in criteria)
      out <- c(out, .doc_criterion_method(l[[which(available == m)[1L]]], printed))
  }

  ## criteria that are not in a group
  others <- sort(setdiff(available, .doc_criterion_order(kind)))
  if (length(others)) {
    warning("Documentation (", kind, "): the following registered criteria ",
            "are not in any group: ", paste(others, collapse = ", "),
            call. = FALSE)
    out <- c(out, "## Other criteria", "")
    for (m in others)
      out <- c(out, .doc_criterion_method(l[[which(available == m)[1L]]], printed))
  }

  out
}
