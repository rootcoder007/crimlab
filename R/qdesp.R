# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)

#' Plots of the queue simulations
#'
#' `plot()` methods for [qdes()] and [qdesv()], drawn with the package's
#' own plotting layer (the command line and Python draw the same through
#' `plotsvg`).
#' \describe{
#'   \item{qdes}{The estimated delay probability \eqn{P(N(t_j) \ge
#'     s(t_j))}{P(N(t_j) >= s(t_j))} over the cycle with its pointwise
#'     band (the t intervals of [qdes()] at each record point, not a
#'     simultaneous band), the target `tgt` as a dashed line, and, when
#'     service and patience are exponential, the exact curve of the Markov
#'     chain overlaid.}
#'   \item{qdesv}{The mean wait (or with `what = "pd"` the delay
#'     probability) over the cycle against the squared coefficient of
#'     variation of service, with its band, and the exact
#'     Pollaczek-Khinchine line where it applies: at the same mean, more
#'     variable calls make longer waits.}
#' }
#'
#' @param x A result of [qdes()] or [qdesv()].
#' @param tgt `NULL` or the target delay probability drawn as a line.
#' @param what `"wq"` (mean wait, the default) or `"pd"` (delay probability).
#' @inheritParams plot.grvty
#' @param main `NULL` or the title.
#' @param pal `NULL` or a palette name.
#' @return The plotted data, invisibly.
#' @seealso [qdes()], [qdesv()].
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' q <- qdes(lbar = 20, ra = 0.6, mu = 2, s = c(rep(17, 12), rep(10, 12)),
#'           nrep = 5, nrec = 96, rel = "pre")
#' plot(q, tgt = 0.2)
#' @name qdesp
NULL

#' @rdname qdesp
#' @export
plot.qdes <- function(x, tgt = NULL, ..., main = NULL, pal = NULL) {
  .pck(x, "qdes", "curve")
  d <- x$curve
  n <- nrow(d)
  ex <- !is.null(d$px)
  g <- rep(c("simulated", "exact (Markov)"), c(n, if (ex) n else 0L))
  na <- rep(NA_real_, if (ex) n else 0L)
  .opslines(c(d$t, if (ex) d$t), c(d$pd, d$px), g,
            .pmain(main, "Probability of delay over the cycle"), "Time",
            "P(N(t) >= s(t))", pal = pal, type = "l", ref = tgt,
            lo = c(d$pdlo, na), hi = c(d$pdhi, na), ...)
}

#' @rdname qdesp
#' @export
plot.qdesv <- function(x, what = c("wq", "pd"), ..., main = NULL,
                       pal = NULL) {
  .pck(x, "qdesv", "tab")
  what <- .ckmarg("what", "plot")
  d <- x$tab
  n <- nrow(d)
  pk <- what == "wq" && !all(is.na(d$pk))
  g <- rep(c("simulated", "Pollaczek-Khinchine"), c(n, if (pk) n else 0L))
  na <- rep(NA_real_, if (pk) n else 0L)
  yl <- if (what == "wq") "Mean wait" else "Probability of delay"
  .opslines(c(d$cv2, if (pk) d$cv2), c(d[[what]], if (pk) d$pk), g,
            .pmain(main, paste(yl, "against service variability")),
            "Squared coefficient of variation of service", yl, pal = pal,
            type = "o", lo = c(d[[paste0(what, "lo")]], na),
            hi = c(d[[paste0(what, "hi")]], na), ...)
}
