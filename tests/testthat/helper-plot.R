## texts drawn with mtext() (e.g., subtitles of base graphics plots) while
## evaluating the expression
mtext_texts <- function(...) {
  options(seriation_test_mtext = NULL)
  suppressMessages(trace("mtext",
    quote(options(seriation_test_mtext =
        c(getOption("seriation_test_mtext"), text))),
    where = asNamespace("graphics"), print = FALSE))
  on.exit({
    suppressMessages(untrace("mtext", where = asNamespace("graphics")))
    options(seriation_test_mtext = NULL)
  })
  force(...)
  getOption("seriation_test_mtext")
}

## user coordinates of the plot region (usr) after plot.window()
image_usr <- function(...) {
  options(seriation_test_usr = NULL)
  suppressMessages(trace("plot.window", exit = quote(options(seriation_test_usr = par("usr"))),
    where = asNamespace("graphics"), print = FALSE))
  on.exit({
    suppressMessages(untrace("plot.window", where = asNamespace("graphics")))
    options(seriation_test_usr = NULL)
  })
  force(...)
  getOption("seriation_test_usr")
}

## A subset of the Wood data (a smaller matrix makes the hmap tests faster)
small_wood <- function(n = 50) {
  e <- new.env()
  data("Wood", package = "seriation", envir = e)
  e$Wood[seq_len(n), ]
}

## expect_message() for the informational messages of the package that are
## silenced during the tests (option seriation.quiet)
expect_msg <- function(object, ...) {
  old <- options(seriation.quiet = FALSE)
  on.exit(options(old))
  testthat::expect_message(object, ...)
}

expect_no_msg <- function(object, ...) {
  old <- options(seriation.quiet = FALSE)
  on.exit(options(old))
  testthat::expect_no_message(object, ...)
}
