# Helper to create the documentation of the criteria for the manual page of
# criterion() from the criterion registry. It is called via @eval by roxygen2
# (so it is only used when the documentation is built). It uses .doc_control()
# and .doc_math_to_rd() from AAA_doc_seriation_methods.R.

# order in which the criteria are shown
.doc_criterion_order <- function(kind) {
  if (kind == "dist")
    c("Gradient_raw", "Gradient_weighted", "AR_events", "AR_deviations", "RGAR",
      "BAR", "Path_length", "Lazy_path_length", "Inertia", "Least_squares",
      "LS", "2SUM", "Rho", "ME", "Moore_stress", "Neumann_stress",
      "ARc", "smacof_stress0", "MDS_stress")
  else
    c("ME", "Cor_R", "Moore_stress", "Neumann_stress")
}

# criteria in the order used on the manual page and in the vignette: first
# the criteria in .doc_criterion_order() and then all other criteria
# (sorted by name).
.doc_criterion_sort <- function(kind, available) {
  c(intersect(.doc_criterion_order(kind), available),
    sort(setdiff(available, .doc_criterion_order(kind))))
}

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

  names <- .doc_criterion_sort(kind, available)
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

  for (m in names)
    out <- c(out, .doc_criterion_method(l[[which(available == m)[1L]]], printed))

  out
}
