## Helper functions for the vignettes seriation_criteria_dist and
## seriation_criteria_array that print the descriptions of the criteria.

.print_control <- function(control,
                           help = TRUE,
                           trim_values = 30L) {
  if (length(control) < 1L) {
    writeLines("no parameters")
  } else{
    contr <- lapply(
      control,
      FUN = function(x)
        strtrim(paste(deparse(x), collapse = ""), trim_values)
    )

    contr <- as.data.frame(t(as.data.frame(contr)))
    colnames(contr) <- "default"

    contr <- cbind(contr, help = "N/A")
    if (!is.null(attr(control, "help")))
      for (i in seq(nrow(contr))) {
        hlp <- attr(control, "help")[[rownames(contr)[i]]]
        if (!is.null(hlp))
        contr[["help"]][i] <- hlp
      }

    print(knitr::kable(contr))
  }

}

optimized_by <- function(criterion, add_link = TRUE) {
  l <- registry_seriate$get_entries()
  names <- sapply(l, "[[", "name")
  kinds <- sapply(l, "[[", "kind")
  ops <- sapply(l, "[[", "optimizes")
  match <- ops == criterion
  match[is.na(match)] <- FALSE
  res <- unname(names[match])
  # methods for dist objects and for matrices are documented in separate vignettes
  pages <- ifelse(kinds[match] == "dist", "seriation_methods_dist", "seriation_methods_array")
  if (length(res) == 0) 
    return("N/A")
  
  .make_anchor <- function(x) {
    # remove leading numbers
    x <- gsub("^\\d+", "", x)
    # lower case
    tolower(x)
  }
  
  # add links 
  if (add_link)
    res <- mapply(function(m, p) paste0("[", m , "]", "(", p, ".html#", .make_anchor(m), ")"),
      res, pages, USE.NAMES = FALSE)
  
  res
}

print_criterion_method_md <- function(x, heading = 3L, ...) {
    cat("\n\n", strrep("#", heading), " ", x$name, "\n", sep = "")
    cat("\n", x$description, "\n\n")

    if (!is.null(x$details) && !is.na(x$details)) {
      cat("\n__Details__\n\n", trimws(x$details), "\n\n")
    }
  
    cat("\n__Properties__\n\n")
#    cat("* kind:", x$kind, "\n")
    cat("* merit:", x$merit, "\n")
    cat("* optimized by: ", paste(optimized_by(x$name), collapse = ", "), "\n")
    if (!is.na(x$registered_by)) {
      cat("* registered by: ", x$registered_by, "\n")
    }
    
    #    cat("* randomized:", x$randomized, "\n\n")
    

  writeLines("\n__Additional parameters__\n\n")
  .print_control(x$control, trim_values = 100)

  cat("\n---\n\n")
  
  invisible(x)
}

## print a group of criteria (criteria that are not registered are skipped)
print_criterion_group <- function(title, desc, criteria, l) {
  available <- vapply(l, function(x) x$name, character(1))
  criteria <- intersect(criteria, available)
  if (length(criteria) < 1L)
    return(invisible(NULL))
  cat("\n\n##", title, "\n")
  cat(desc, "\n\n")
  for (name in criteria)
    print_criterion_method_md(l[[which(available == name)[1L]]])
}
