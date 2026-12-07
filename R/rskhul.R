# Risk-assessment family (rsk): the ROC points of a group and their
# convex hull; the hull rules of eqthr() and fairfr() run in the kernel.

#' The ROC points of a group's path p (vertex j flags the j highest
#' distinct scores): cut, fp, tp (counts) and the indices of the upper
#' and lower hull, left to right, by the monotone chain on the counts.
#' @noRd
.rkroc <- function(p) {
  m <- length(p$u)
  h <- .Call(C_clab_r_svk, "rkroc",
             list(fp = as.double(p$fp), tp = as.double(p$tp)))
  list(cut = c(p$u, -Inf)[seq_len(m + 1L)], fp = p$fp, tp = p$tp,
       up = h$up, lo = h$lo, nn = p$nn, np = p$np)
}

#' The least false positive count on a group's upper hull at true
#' positive count t: the rules and weights.
#' @noRd
.rkhinv <- function(r, t) {
  .Call(C_clab_r_svk, "rkhinv",
        list(fp = as.double(r$fp), tp = as.double(r$tp),
             up = as.double(r$up), t = as.double(t)))
}
