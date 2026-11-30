# Plots of the operations results: each draws and returns what it drew.

drawn <- function(expr) {
  f <- tempfile(fileext = ".pdf")
  grDevices::pdf(f)
  on.exit({
    grDevices::dev.off()
    unlink(f)
  })
  force(expr)
}

