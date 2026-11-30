# The mosaic display of a two-way table, shaded by Pearson residuals
# (Friendly 1994; Friendly and Meyer 2016, ch. 5): drawn by
# plot.ctabx(type = "mosaic") in R/plotm.R.

#' The tiles of a mosaic display: the table without empty rows and
#' columns, its Pearson residuals, and each tile's rectangle in \[0, 1\]^2.
#' Rows split the width in proportion to their totals; within a row's
#' strip the columns split the height by the row's conditional
#' proportions, the first column at the top; `gap` between strips and
#' between tiles.
#' @noRd
.pmtile <- function(tab, gap = 0.02) {
  tab <- as.matrix(tab)
  tab <- tab[rowSums(tab) > 0, colSums(tab) > 0, drop = FALSE]
  n <- sum(tab)
  r <- nrow(tab)
  k <- ncol(tab)
  ex <- outer(rowSums(tab), colSums(tab)) / n
  res <- (tab - ex) / sqrt(ex)
  wd <- (1 - (r - 1) * gap) * rowSums(tab) / n
  x0 <- c(0, cumsum(wd + gap))[seq_len(r)]
  rl <- if (is.null(rownames(tab))) seq_len(r) else rownames(tab)
  cn <- if (is.null(colnames(tab))) seq_len(k) else colnames(tab)
  out <- lapply(seq_len(r), function(i) {
    ht <- (1 - (k - 1) * gap) * tab[i, ] / sum(tab[i, ])
    y1 <- 1 - c(0, cumsum(ht + gap))[seq_len(k)]
    data.frame(row = rl[i], col = cn, n = tab[i, ], res = res[i, ],
               x0 = x0[i], x1 = x0[i] + wd[i], y0 = y1 - ht, y1 = y1,
               stringsAsFactors = FALSE, row.names = NULL)
  })
  do.call(rbind, out)
}

#' The mosaic display of a ctabx result: tiles shaded by the Pearson
#' residual in the bins (-Inf, -4], (-4, -2], (-2, 2), [2, 4), [4, Inf)
#' of a diverging palette, borders solid for a positive residual and
#' dashed for a negative one, so the sign reads without colour.
#' @noRd
.pmosaic <- function(x, main, pal, ...) {
  tab <- x$tab
  if (!is.numeric(tab) || any(!is.finite(tab)) || any(tab < 0) ||
        sum(tab) <= 0) {
    stop("plot: a mosaic needs counts: finite, from 0, not all 0.",
         call. = FALSE)
  }
  d <- .pmtile(tab)
  sh <- blpal(.palnm(if (is.null(pal)) "diverging" else pal, "plot"), 5L)
  # bins: <= -4, (-4, -2], (-2, 2), [2, 4), >= 4
  b <- ifelse(d$res <= -4, 1L, ifelse(d$res <= -2, 2L,
                                      ifelse(d$res < 2, 3L,
                                             ifelse(d$res < 4, 4L, 5L))))
  op <- .ppar(mar = c(4.2, 4.6, 3, 1))
  on.exit(graphics::par(op), add = TRUE)
  graphics::plot(c(0, 1), c(0, 1), type = "n", axes = FALSE, xlab = "",
                 ylab = "", main = "", ...)
  keep <- d$n > 0
  graphics::rect(d$x0[keep], d$y0[keep], d$x1[keep], d$y1[keep],
                 col = sh[b[keep]], border = "#252525",
                 lty = ifelse(d$res[keep] < 0, 2, 1))
  if (any(!keep)) {
    graphics::segments(d$x0[!keep], d$y1[!keep], d$x1[!keep], d$y1[!keep],
                       lty = 3)
  }
  rs <- unique(d[, c("row", "x0", "x1")])
  graphics::axis(1, at = (rs$x0 + rs$x1) / 2, labels = rs$row, tick = FALSE)
  f <- d[d$row == d$row[1L], ]
  graphics::axis(2, at = (f$y0 + f$y1) / 2, labels = f$col, tick = FALSE)
  nm <- names(dimnames(tab))
  graphics::title(main = main, xlab = if (length(nm)) nm[1L] else "",
                  ylab = if (length(nm)) nm[2L] else "", font.main = 2,
                  cex.main = 1.05)
  graphics::mtext(paste("Shading: Pearson residual beyond 2 and 4;",
                        "dashed border: negative"), side = 1, line = 3,
                  cex = 0.75)
  invisible(d)
}
