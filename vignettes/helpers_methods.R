## Helper functions for the vignettes seriation_methods_dist and
## seriation_methods_array that print the descriptions of the seriation methods.

# detailed descriptions that were already printed
.printed_details <- character()

print_seriation_method_md <- function(x, add_link = TRUE, heading = 3L, ...) {
    cat("\n\n", paste0(strrep("#", heading), collapse = ""), " ", x$name, "\n", sep = "")
  
    cat(x$description, "\n\n")

    # Methods in a family share the same detailed description. It is only
    # printed with the first method of the family.
    if (!is.null(x$details) && !is.na(x$details) &&
        !(x$details %in% .printed_details)) {
      cat("\n__Details__\n\n", trimws(x$details), "\n\n")
      .printed_details <<- c(.printed_details, x$details)
    }
    
#    cat("* kind:", x$kind, "\n")
    
    optimizes <- x$optimizes
    
    .make_anchor <- function(x) {
      # remove leading numbers
      x <- gsub("^\\d+", "", x)
      # lower case
      tolower(x)
    }
    
    opt_info <- attr(optimizes, "description")
    if(is.na(optimizes)) {
      optimizes <- "N/A"
    } else {
      
      if (add_link) {
        # criteria for dist objects and for matrices are in separate vignettes
        page <- if (optimizes %in% list_criterion_methods("dist"))
          "seriation_criteria_dist" else "seriation_criteria_array"
        optimizes <- paste0("[", optimizes, "]", "(", page, ".html#", .make_anchor(optimizes) ,")")
      }
   
    }
      
    if(!is.null(opt_info)) {
        optimizes <- paste0(optimizes, " (", opt_info, ")")
    }
     
    cat("\n__Properties__\n\n")
    cat("* optimizes:", optimizes, "\n")
    cat("* randomized:", x$randomized, "\n")
    if (!is.null(x$complexity) && !is.na(x$complexity))
      cat("* time complexity: `", x$complexity, "`\n", sep = "")
    else
      cat("* time complexity: N/A\n")
    
    if (!is.na(x$registered_by)) {
      cat("* registered by: ", x$registered_by, "\n")
    }

  writeLines("\n__Control parameters__\n\n")
  .print_control(x$control, trim_values = 100)

  cat("\n---\n\n") 
  
  invisible(x)
}

print_method_group <- function(title, desc, methods, l) {
  cat("\n\n##", title, "\n")
  cat(desc, "\n\n")
  available <- vapply(l, function(x) x$name, character(1))
  methods <- intersect(methods, available)
  for (name in methods)
    print_seriation_method_md(l[[which(available == name)[1L]]])
}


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
    colnames(contr) <- c("default")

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
