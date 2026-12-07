# Plot methods of the regression-discontinuity results (R/rdloc.R), and
# the pieces they draw: rdloc() and rddens() keep them in the attribute
# "plt" of their result, computed in R from the data of the fit, so that
# the plot draws without refitting and the elements of the result stay
# as they are.

#' @rdname rdloc
#' @inheritParams plotlrnz
#' @return The attribute `"plt"` of the result holds what `plot()` draws:
#'   `bins`, the outcome's means in 20 equal bins of the running variable
#'   on each side (`x` the midpoint, `y`, `n`, `side`), and `fit`, the
#'   ends of the local-linear line of each side over the rows within the
#'   bandwidth, with the kernel's weights (`x`, `y`, `side`).
#' @details `plot()` draws the binned means and the local-linear line of
#'   each side, whose gap at the cutoff is the conventional estimate of a
#'   sharp design (for a fuzzy one, the jump in the outcome, the numerator
#'   of the ratio), and with `plac` the jump at each placebo cutoff with
#'   its normal interval; it returns a list of what it drew (`bins`,
#'   `fit`, `placebo`).
#' @export
plot.rdloc <- function(x, ..., main = NULL, col = NULL, pal = NULL) {
  .pck(x, "rdloc", c("coef", "cut"))
  p <- .rdpget(x, "rdloc")
  pl <- x$placebo
  op <- .ppanels(1L + !is.null(pl))
  on.exit(graphics::par(op), add = TRUE)
  out <- .rddraw(p, x$cut, .pmain(main, "Regression discontinuity"),
                 "Running variable", "Outcome: bin means and fits", col, pal,
                 ...)
  if (!is.null(pl)) {
    ci <- .axci(pl$est, pl$se, x$level)
    out$placebo <- .pdots(paste("cutoff", signif(pl$cut, 4)), pl$est, ci$lo,
                          ci$hi, "Jumps at placebo cutoffs", "Jump", col,
                          pal, ref = 0, ...)
  }
  invisible(out)
}

#' @rdname rddens
#' @inheritParams plotlrnz
#' @return The attribute `"plt"` of the result holds what `plot()` draws:
#'   `bins`, the first-step histogram (`x` the bin midpoint, `y` the
#'   height, `side`), and `fit`, the local-linear smooth of the heights on
#'   each side at 40 points up to the cutoff (`x`, `y`, `side`), whose
#'   values at the cutoff are `fl` and `fr`.
#' @details `plot()` draws the bin heights and the smooth of each side,
#'   the log jump and its p-value in the axis title, and returns a list of
#'   what it drew (`bins`, `fit`).
#' @export
plot.rddens <- function(x, ..., main = NULL, col = NULL, pal = NULL) {
  .pck(x, "rddens", c("tab", "cut"))
  p <- .rdpget(x, "rddens")
  t <- x$tab
  xl <- paste0("Running variable (log jump ", signif(t$theta, 3), ", p ",
               signif(t$p, 2), ")")
  invisible(.rddraw(p, x$cut, .pmain(main, "Density at the cutoff"), xl,
                    "Density: bin heights and fits", col, pal, ...))
}

#' what plot.rdloc() draws: the outcome's means in nb bins on each side,
#' and the local-linear line of each side over the rows the kernel weighs
#' (its intercepts differ by the conventional sharp estimate); the kernel
#' rdplt (src/rdd.cpp)
#' @noRd
.rdplt <- function(yv, rv, cut, h, kern, nb = 20L) {
  k <- .Call(C_clab_r_svk, "rdplt",
             list(y = as.double(yv), r = as.double(rv), cut = cut, h = h,
                  kern = match(kern, c("tri", "uni", "epa")) - 1L,
                  nb = nb))
  sd <- c("left", "right")
  list(bins = data.frame(x = k$bx, y = k$by, n = k$bn, side = sd[k$bs + 1L]),
       fit = data.frame(x = k$fx, y = k$fy, side = rep(sd, each = 2L)))
}

#' what plot.rddens() draws: McCrary's first-step histogram (the share of
#' the rows in each bin of width b, over b, at the bins' midpoints) and
#' the local-linear smooth of the heights on each side, triangle kernel of
#' bandwidth h, at ng points from the side's last bin to the cutoff; the
#' kernel rddplt (src/rdd.cpp)
#' @noRd
.rddplt <- function(r, cut, b, h, ng = 40L) {
  k <- .Call(C_clab_r_svk, "rddplt",
             list(r = as.double(r), cut = cut, b = b, h = h, ng = ng))
  sd <- c("left", "right")
  list(bins = data.frame(x = k$bx, y = k$by, side = sd[k$bs + 1L]),
       fit = data.frame(x = k$fx, y = k$fy, side = sd[k$fs + 1L]))
}

#' the pieces kept by the fit, or a refusal for a result without them
#' @noRd
.rdpget <- function(x, cls) {
  p <- attr(x, "plt")
  if (!is.list(p) || is.null(p$bins) || is.null(p$fit)) {
    .ckstop("plot", "`x` lacks the binned data of the plot: refit it with %s()",
            cls)
  }
  p
}

#' the bins as points (open below the cutoff, filled from it on) and the
#' fitted lines of the two sides, the cutoff dashed; returns both
#' @noRd
.rddraw <- function(p, cut, main, xlab, ylab, col = NULL, pal = NULL, ...) {
  cl <- .pcols(2L, col, pal)
  b <- p$bins
  f <- p$fit
  op <- .ppar()
  on.exit(graphics::par(op), add = TRUE)
  .pfrm(.prange(b$x, f$x), .prange(b$y, f$y), main, xlab, ylab, ...)
  graphics::abline(v = cut, lty = 2, col = "#636363")
  s <- (b$side == "right") + 1L
  graphics::points(b$x, b$y, pch = c(1, 19)[s], col = cl[s])
  for (k in 1:2) {
    w <- f$side == c("left", "right")[k]
    graphics::lines(f$x[w], f$y[w], col = cl[k], lty = k, lwd = 2)
  }
  .pkey("topleft", c("below the cutoff", "from the cutoff on"), cl,
        lty = 1:2, pch = c(1, 19))
  invisible(list(bins = b, fit = f))
}
