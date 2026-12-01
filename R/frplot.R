#' Plots of glass, entomology, decision and Bayesian-network results
#'
#' Plot methods for the results of [glsmch()], [adhpmi()], [lrdec()] and
#' [bnet()], drawing the figure types of the Handbook of Forensic
#' Statistics with the package's plotting layer. Their print methods print
#' the result without its class, as a plain list, and return it invisibly.
#'
#' \describe{
#'   \item{`plot.glsmch`}{The simulated match rate against the relative
#'     change of the means \eqn{\delta}{delta}, with a band of \eqn{\pm 2}{+/-
#'     2}
#'     simulation standard errors (`rate`, `se` of `glsmch(sim = )`): the
#'     type of Figures 18.6-18.10 (Pan et al. 2020). The rate at
#'     \eqn{\delta = 0}{delta = 0} is the true match rate, elsewhere the
#'     false match rate.}
#'   \item{`plot.adhpmi`}{For `method = "adh"`, the accumulated degree
#'     hours against the hours before collection, with the hours at which
#'     each required sum `req` is reached as dotted lines (the
#'     thermal-summation reading of Figure 19.1); for `"curve"`, the
#'     criterion \eqn{Q} against the candidate hatching time, the estimate
#'     as a dotted line (the right panel of Figure 19.2; Pigoli et al. 2020).}
#'   \item{`plot.lrdec`}{The expected utilities of identification,
#'     inconclusive and exclusion as straight lines in the posterior
#'     probability of the first proposition, \eqn{\bar u_1(p) = p}{u1(p) =
#'     p}, \eqn{\bar u_2(p) = 1 - \alpha}{u2(p) = 1 - alpha},
#'     \eqn{\bar u_3(p) = 1 - \alpha^* p}{u3(p) = 1 - astar p}, with the
#'     posteriors of the result marked by dotted lines: Figures 5.1-5.2
#'     (Taroni et al. 2020). \eqn{\alpha}{alpha} and \eqn{\alpha^*}{astar}
#'     are recovered from the result (`eu2` and `eu3` at a posterior above 0).}
#'   \item{`plot.bnet`}{The marginal of every node as horizontal bars, one
#'     bar per node and state ("node: state"), the probabilities given the
#'     evidence; the numbers of the node boxes of Figures 8.3-8.8 (Dawid
#'     and Mortera 2020). The graph of the network is not drawn.}
#' }
#'
#' @param x The result.
#' @param ... Further graphical arguments (print: passed to [print()]).
#' @inheritParams plot.cjpost
#' @return The plot methods return the drawn data invisibly: a data frame.
#' @references
#'   Banks, D., Kafadar, K., Kaye, D. H. and Tackett, M. (eds.) (2020).
#'   *Handbook of Forensic Statistics*. Chapman and Hall/CRC, Boca Raton.
#'   ISBN 978-1-138-29540-7. Chapters 5 (Taroni, Bozza and Biedermann), 8
#'   (Dawid and Mortera), 18 (Pan, Chen and Kafadar) and 19 (Pigoli, Hall
#'   and Aston). \doi{10.1201/9780367527709}
#' @seealso [glsmch()], [adhpmi()], [lrdec()], [bnet()].
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' op <- par(no.readonly = TRUE)
#' plot(lrdec(c(10, 1000, 1e5), prior = 0.01))
#' plot(adhpmi(rep(c(12, 18), 60), ldt = 6, req = c(500, 900)))
#' st <- c("white", "blue")
#' wit <- array(c(0.8, 0.2, 0.3, 0.7), c(2, 2),
#'              list(witness = st, cab = st))
#' cpt <- list(cab = c(white = 0.62, blue = 0.38), witness = wit)
#' plot(bnet(cpt, ev = c(witness = "blue")))
#' par(op)
#' @name frplot
NULL

#' @rdname frplot
#' @export
plot.glsmch <- function(x, ..., main = NULL, col = NULL, pal = NULL) {
  .pck(x, "glsmch", "rate")
  r <- x$rate
  d <- .pgrp(r$delta, r$rate, rep("match rate", nrow(r)),
             .pmain(main, "Match rate against the change of the means"),
             "Relative change of the means (delta)", "Match rate", col, pal,
             lo = pmax(0, r$rate - 2 * r$se), hi = pmin(1, r$rate + 2 * r$se),
             ...)
  invisible(d)
}

#' @rdname frplot
#' @export
plot.adhpmi <- function(x, ..., main = NULL, col = NULL, pal = NULL) {
  if (!is.null(x$adh)) {
    .pck(x, "adhpmi", "adh")
    a <- x$adh
    d <- .pgrp(a$before, a$adh, rep("ADH", nrow(a)),
               .pmain(main, "Accumulated degree hours"),
               "Hours before collection", "Degree hours", col, pal,
               type = "l", vref = x$start[is.finite(x$start)], ...)
    return(invisible(d))
  }
  .pck(x, "adhpmi", "prof")
  p <- x$prof
  d <- .pgrp(p$before, p$crit, rep("criterion", nrow(p)),
             .pmain(main, "Criterion against the hatching time"),
             "Hatching time (hours before collection)", "Criterion Q", col,
             pal, type = "l", vref = x$start[is.finite(x$start)], ...)
  invisible(d)
}

#' @rdname frplot
#' @export
plot.lrdec <- function(x, ..., main = NULL, col = NULL, pal = NULL) {
  .pck(x, "lrdec", "tab")
  tb <- x$tab
  al <- 1 - tb$eu2[1L]
  k <- which(tb$post > 0)[1L]
  ast <- if (is.na(k)) NA_real_ else (1 - tb$eu3[k]) / tb$post[k]
  p <- seq(0, 1, length.out = 201L)
  ys <- list(identification = p, inconclusive = rep(1 - al, length(p)),
             exclusion = 1 - ast * p)
  d <- .plines(p, ys, .pmain(main, "Expected utility of each decision"),
               "Posterior probability of the first proposition",
               "Expected utility", col, pal, type = "l", vref = tb$post,
               where = "bottomleft", ...)
  invisible(d)
}

#' @rdname frplot
#' @export
plot.bnet <- function(x, ..., main = NULL, col = NULL, pal = NULL) {
  .pck(x, "bnet", "marg")
  m <- x$marg
  lab <- unlist(lapply(names(m), function(n) paste0(n, ": ", names(m[[n]]))))
  v <- unlist(m, use.names = FALSE)
  d <- .pbars(v, lab, .pmain(main, "Marginal probabilities"), "Probability",
              col, pal, ...)
  invisible(d)
}

#' @rdname frplot
#' @export
print.glsmch <- function(x, ...) {
  print(unclass(x), ...)
  invisible(x)
}

#' @rdname frplot
#' @export
print.adhpmi <- function(x, ...) {
  print(unclass(x), ...)
  invisible(x)
}

#' @rdname frplot
#' @export
print.lrdec <- function(x, ...) {
  print(unclass(x), ...)
  invisible(x)
}

#' @rdname frplot
#' @export
print.bnet <- function(x, ...) {
  print(unclass(x), ...)
  invisible(x)
}
