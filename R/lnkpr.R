#' Crime linkage: which crimes belong to one series
#'
#' Asks whether two crimes were committed by the same offender, from how
#' far apart they are in space and time and how alike the offender behaved
#' (the modus operandi: entry method, property taken, a weapon shown). For
#' every pair of crimes it gives the distance, the time between them and
#' the Jaccard similarity of their behaviours (the behaviours present in
#' both over those present in either; 0 when neither shows any). On the
#' pairs of solved crimes, linked when they belong to the same series, a
#' logistic regression of being linked on the three measures is fitted and
#' each measure's power to tell linked from unlinked pairs is the area under
#' its ROC curve (AUC: the chance that a linked pair is closer, sooner or
#' more alike than an unlinked one; 0.5 is no better than chance), as
#' Bennell and Canter (2002) did for commercial burglaries. The fitted
#' model then scores every pair, including those with an unsolved crime:
#' `prob` is the estimated chance that the two are linked.
#'
#' For crimes \eqn{i} and \eqn{j} with behaviour sets \eqn{M_i} and
#' \eqn{M_j}, the measures and the model are \deqn{\begin{aligned} d_{ij} &=
#'   \|p_i - p_j\|, \\ \Delta_{ij} &= |t_i - t_j|, \\ J_{ij} &= \frac{|M_i \cap
#'   M_j|}{|M_i \cup M_j|}, \\ \mathrm{logit} \Pr(\mathrm{linked}) &= \beta_0 +
#'   \beta_1 d_{ij} + \beta_2 \Delta_{ij} + \beta_3 J_{ij}, \end{aligned}}{
#' d_ij = |p_i - p_j|, dt_ij = |t_i - t_j|,
#' J_ij = |M_i and M_j| / |M_i or M_j|,
#' logit Pr(linked) = b0 + b1 d_ij + b2 dt_ij + b3 J_ij,}
#' with \eqn{p_i} the place (Euclidean distance, in the units of `x`) and
#' the model fitted as [lgtreg()] fits it (no \eqn{J} term without `mo`). Each
#' AUC is the Mann-Whitney statistic \deqn{\mathrm{AUC} = \frac{R_1 - n_1
#' (n_1 + 1) / 2}{n_1 n_0},}{AUC = (R_1 - n_1 (n_1 + 1) / 2) / (n_1 n_0),}
#' with \eqn{n_1} and \eqn{n_0} the linked and unlinked pairs and
#' \eqn{R_1} the sum of the linked pairs' midranks, ranking by
#' \eqn{-d}, \eqn{-\Delta}{-dt}, \eqn{J} or the linear predictor (ties
#' count one half).
#'
#' The probabilities are those of the pairs in the data: series with many
#' crimes give many linked pairs, and the share linked among pairs depends
#' on how many series there are. The AUC of the model is in-sample and so
#' optimistic. Pairs from the same series are not independent, so the
#' standard errors of `coef` are too small. A high `prob` is a lead for an
#' analyst to check, not evidence that one person committed both crimes.
#'
#' Errors: fewer than two crimes or more than 3000, places or times not
#' finite, `series` or `mo` not one per crime, `mo` not 0/1, solved
#' crimes without both linked and unlinked pairs, or with pairs the
#' measures separate perfectly (no finite logistic fit).
#'
#' @inheritParams kdsurf
#' @section Setting and notation:
#' Crimes \eqn{i = 1, \dots, n}{i = 1, ..., n} at places \eqn{p_i}, times
#' \eqn{t_i}, behaviour sets \eqn{M_i}; pairs \eqn{(i, j)}, \eqn{i < j},
#' with \eqn{d_{ij}}{d_ij}, \eqn{\Delta_{ij}}{dt_ij}, \eqn{J_{ij}}{J_ij};
#' linked pairs (same series) \eqn{n_1}, unlinked \eqn{n_0}, among the
#' pairs of solved crimes.
#'
#' @section Algorithm:
#' The three measures for all \eqn{n (n - 1) / 2}{n (n - 1) / 2} pairs; the
#' logistic fit of [lgtreg()] on the solved pairs; midranks for the AUCs;
#' the fitted model applied to every pair.
#'
#' @section Assumptions:
#' The logistic model with the three measures; independence of the pairs
#' is assumed by the standard errors and fails (see above). The
#' probabilities assume the unsolved crimes come from the same mix of
#' series as the solved ones.
#'
#' @param t The time of each crime (days, say): finite numbers.
#' @param series The series of each solved crime: labels, `NA` for an
#'   unsolved crime.
#' @param mo `NULL` (the default) for no behaviours (no \eqn{J} term), or
#'   the behaviours: a 0/1 or logical matrix, or a data
#'   frame or list of 0/1 columns, one row per crime.
#' @return An object of class `lnkpr`, a list: `coef`, the logistic
#'   regression (`term`, `est`, `se`, `z`, `p`); `auc`, a named vector
#'   (`dist`, `dt`, `jac`, `model`); `pairs`, one row per pair of crimes
#'   (`i`, `j`, their rows, `dist`, `dt`, `jac`, `linked`, `NA` when either
#'   is unsolved, and `prob`); `dev`, the model's deviance; and `nmo`, the
#'   number of behaviours.
#' @seealso [lgtreg()], [lnroc()].
#' @references Bennell, C. and Canter, D. V. (2002). Linking commercial
#'   burglaries by modus operandi: tests using regression and ROC analysis.
#'   *Science & Justice*, 42(3), 153-164.
#'   \doi{10.1016/S1355-0306(02)71820-0}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(9)
#' s <- rep(1:6, each = 5)
#' cx <- runif(6, 0, 5000)[s] + rnorm(30, 0, 1500)
#' cy <- runif(6, 0, 5000)[s] + rnorm(30, 0, 1500)
#' day <- runif(6, 0, 300)[s] + rnorm(30, 0, 60)
#' mo <- matrix(rbinom(30 * 5, 1, 0.3), 30)
#' sr <- ifelse(runif(30) < 0.2, NA, s)
#' r <- lnkpr(cbind(x = cx, y = cy), t = day, series = sr, mo = mo)
#' r$coef
#' r$auc
#' @export
lnkpr <- function(x, y = NULL, t, series, mo = NULL) {
  .Call(C_clab_r_lnkpr, x, y, t, series, mo)
}

#' @export
print.lnkpr <- function(x, ...) {
  p <- x[["pairs"]]
  cat(
    "lnkpr: ",
    nrow(p),
    " pairs, ",
    sum(p[["linked"]], na.rm = TRUE),
    " linked, ",
    sum(!p[["linked"]], na.rm = TRUE),
    " unlinked\n",
    sep = ""
  )
  print(x[["coef"]], row.names = FALSE)
  cat("AUC:\n")
  print(x[["auc"]])
  invisible(x)
}
