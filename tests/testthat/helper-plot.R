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
