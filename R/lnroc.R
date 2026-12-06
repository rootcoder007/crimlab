#' Eyewitness lineups: ROC curves, partial areas and confidence-accuracy
#'
#' Asks how well a lineup procedure lets witnesses tell the culprit from an
#' innocent suspect, and how much a witness's confidence is worth. Each
#' witness saw a lineup that held the culprit (target present, `tp`) or did
#' not (target absent), picked the suspect, a filler or nobody (`pick`),
#' and stated a confidence (`conf`, higher is surer). Counting only the
#' identifications made at confidence `c` or above gives, at each cut `c`
#' from the highest down, the hit rate (suspect identifications in
#' target-present lineups over those lineups) and the false alarm rate
#' (innocent-suspect identifications in target-absent lineups over those
#' lineups). The points trace the receiver operating characteristic (ROC)
#' of Mickes, Flowe and Wixted (2012); a procedure whose curve lies higher
#' discriminates better. When target-absent lineups have no designated
#' innocent suspect, give the lineup `size`: every identification in a
#' target-absent lineup then counts, divided by `size` (the rate at which
#' an innocent suspect would be picked in a fair lineup).
#'
#' With \eqn{N_{TP}}{N_TP} and \eqn{N_{TA}}{N_TA} the target-present and
#' target-absent lineups of a procedure, \eqn{S_{TP}(c)}{S_TP(c)} the
#' suspect identifications at confidence \eqn{c} or above in the first and
#' \eqn{S_{TA}(c)}{S_TA(c)} those of the innocent suspect in the second (or
#' every identification over `size`), \deqn{\mathrm{hr}(c) =
#' \frac{S_{TP}(c)}{N_{TP}}, \quad \mathrm{far}(c) =
#' \frac{S_{TA}(c)}{N_{TA}}, \quad \mathrm{dr}(c) =
#' \frac{\mathrm{hr}(c)}{\mathrm{far}(c)},}{
#' hr(c) = S_TP(c) / N_TP, far(c) = S_TA(c) / N_TA, dr(c) = hr(c) / far(c),}
#' and with the points
#' \eqn{(f_0, h_0) = (0, 0), (f_1, h_1), \dots}{(f_0, h_0) = (0, 0), (f_1,
#' h_1), ...} in order of falling cut, cut at \eqn{F} = `far`,
#' \deqn{\mathrm{pauc} = \sum_r \tfrac12 (f_r - f_{r-1}) (h_r +
#' h_{r-1}).}{pauc = sum_r (f_r - f_(r-1)) (h_r + h_(r-1)) / 2.}
#'
#' * `roc`: the hit rate `hr`, false alarm rate `far` and diagnosticity
#'   ratio `dr = hr / far` at each cut.
#' * `pauc`: the partial area under the curve from a false alarm rate of 0
#'   to `far` (by default the smallest of the procedures' largest false
#'   alarm rates, so all are compared over the same range), by the
#'   trapezoid rule. A curve that ends before `far` is continued by the
#'   straight line from its last point to the point where every lineup
#'   counts as an identification (false alarm rate 1, or `1 / size` with
#'   `size`, and hit rate 1), as the package pROC that Mickes, Flowe and
#'   Wixted (2012) used joins a curve to (1, 1). With `nboot` the standard
#'   errors come from resampling the target-present and target-absent
#'   witnesses of each procedure, and each procedure is compared with the
#'   first by `z = diff / dse`, their `D` statistic, as
#'   `pROC::roc.test(method =` `"bootstrap")` compares partial areas.
#'   Their partial areas (0.13 and 0.09 in Experiment 1a, p. 371) are on
#'   the scale of all identifications in target-absent lineups, not
#'   divided by the lineup's size as the false alarm rates of their Table
#'   3 are: with `size`, `size * pauc` is on their scale.
#' * `cac`: the confidence-accuracy characteristic (Mickes 2015): at each
#'   confidence level alone, the share of suspect identifications that are
#'   correct, \eqn{\mathrm{acc} = h_c / (h_c + f_c)}{acc = h_c / (h_c +
#'   f_c)}, with \eqn{h_c} and \eqn{f_c} the hit and false alarm rates of
#'   that level alone, which assumes guilty and innocent suspects equally
#'   common.
#'
#' @section Discriminability, DPP and predictive values:
#' Liu, Kafadar, Garrett and Yaffe (2020, ch. 21) add three summaries of
#' each point of the curve, given here as columns of `roc`:
#' * `dprime`, the discriminability \eqn{d' = z(\mathrm{hr}) -
#'   z(\mathrm{far})}{d' = z(hr) - z(far)} (their eq. 21.2), \eqn{z} the
#'   standard normal quantile; infinite when a rate is 0 or 1. Under the
#'   equal-variance normal model it equals \eqn{\sqrt 2\, z(\mathrm{AUC})}{
#'   sqrt(2) z(AUC)}; that model is not checked here.
#' * `dpp`, the deviation from perfect performance of Smith et al. (2019)
#'   as their eq. 21.6 gives it, \eqn{\mathrm{DPP}(c) = [1 -
#'   \mathrm{hr}(c)] + \mathrm{far}(c)}{DPP(c) = (1 - hr(c)) + far(c)}, 0
#'   for a perfect procedure; the column `dpp` of `pauc` is its mean over
#'   the procedure's cuts, the index of the whole curve.
#' * With `prev`, the chance \eqn{p} that the suspect is the culprit, the
#'   positive and negative predictive values of an identification at the
#'   cut (their eqs. 21.20 to 21.23),
#'   \deqn{\mathrm{ppv} = \frac{\mathrm{hr}\, p}{\mathrm{hr}\, p +
#'   \mathrm{far}\, (1 - p)}, \quad \mathrm{npv} = \frac{(1 -
#'   \mathrm{far}) (1 - p)}{(1 - \mathrm{hr})\, p + (1 - \mathrm{far})
#'   (1 - p)},}{ppv = hr p / (hr p + far (1 - p)), npv = (1 - far) (1 - p)
#'   / ((1 - hr) p + (1 - far) (1 - p)),}
#'   that is \eqn{1 / (1 + 1 / (O \cdot \mathrm{dr}))}{1 / (1 + 1 / (O
#'   dr))} and \eqn{1 / (1 + O \cdot \mathrm{LR}^-)}{1 / (1 + O LR-)}
#'   with \eqn{O = p / (1 - p)} and \eqn{\mathrm{LR}^- = (1 -
#'   \mathrm{hr}) / (1 - \mathrm{far})}{LR- = (1 - hr) / (1 - far)}.
#'   The value of \eqn{p} is an assumption about how often the police
#'   put the culprit in a lineup, which the experiment does not show.
#'
#' No intervals are given for these columns, and the simultaneous
#' confidence bands and the over/underconfidence statistic that chapter
#' reviews are not computed, because the chapter does not print their formulas.
#'
#' The curves compare procedures over many witnesses; they do not say
#' whether one witness's identification is correct, and the accuracy of
#' a confidence level depends on how often the police put an innocent
#' suspect in a lineup, which the data do not show.
#'
#' The ROC points and the partial areas reproduce the rates of Table 3 of
#' Mickes, Flowe and Wixted (2012) and, on their scale, its partial areas
#' (see the tests).
#'
#' Liu, Kafadar, Garrett and Yaffe (2020, ch. 21, secs. 21.3.1 to 21.3.3) review
#' diagnosticity ratios, ROC curves and partial areas for lineups.
#'
#' @section Setting and notation:
#' Witnesses \eqn{i} with \eqn{tp_i}, pick and confidence; per procedure,
#' \eqn{N_{TP}}{N_TP}, \eqn{N_{TA}}{N_TA}, cuts \eqn{c} (the distinct
#' confidences, highest first), \eqn{S_{TP}(c)}{S_TP(c)},
#' \eqn{S_{TA}(c)}{S_TA(c)}, the ROC points \eqn{(f_r, h_r)}, \eqn{F} the
#' false alarm limit, \eqn{p} the prior of `prev`.
#'
#' @section Algorithm:
#' Cumulative counts over the sorted confidences (closed forms); the
#' partial area by the trapezoid rule, the last segment interpolated as
#' said; with `nboot`, resamples of the target-present and target-absent
#' witnesses within each procedure from `seed`, the standard error the
#' standard deviation of the replicate areas.
#'
#' @section Assumptions:
#' Independent witnesses; the bootstrap is a large-sample approximation;
#' `cac` and the predictive values assume the stated base rates.
#'
#' @param tp Whether each witness's lineup held the culprit: 0 or 1 (or
#'   `FALSE` or `TRUE`).
#' @param pick What each witness picked: `"suspect"`, `"filler"` or
#'   `"none"`.
#' @param conf The confidence of each witness: numbers, higher for surer;
#'   `NA` is allowed where `pick` is `"none"`.
#' @param proc `NULL` (the default) for one procedure, or the procedure
#'   of each witness (simultaneous, sequential): labels.
#' @param size `NULL` (the default) when target-absent lineups hold a
#'   designated innocent suspect, or the number of people in a lineup:
#'   one whole number from 2.
#' @param far `NULL` (the default) for the smallest of the procedures'
#'   largest false alarm rates, or the false alarm rate up to which the
#'   partial area runs: one number above 0, at most 1.
#' @param nboot The bootstrap samples: one whole number from 0 (none).
#'   Default `0`.
#' @param seed The seed of the bootstrap: `NULL` (the default) to draw it
#'   from R's generator, or one whole number from 0.
#' @inheritParams cntreg
#' @param prev `NULL` (the default) for no predictive values, or the
#'   prior chance that the suspect is the culprit,
#'   for the predictive values: one number strictly between 0 and 1.
#' @return An object of class `lnroc`, a list: `roc`, one row per
#'   procedure (`proc`, when given) and cut (`conf`, `hr`, `far`, `dr`,
#'   `dprime`, `dpp`, and with `prev` `ppv` and `npv`);
#'   `cac`, one row per procedure and confidence level (`conf`, `hr`,
#'   `far`, `acc`); `pauc`, one row per procedure (`pauc`, `se`, `lo` and
#'   `hi`, the normal interval `pauc` \eqn{\pm z}{+/- z} `se` at `level`;
#'   `diff`, `dse` and `p`, the two-sided normal p-value of
#'   `diff / dse`, against the first procedure; the standard errors `NA`
#'   without the bootstrap; `dpp`, the mean deviation from perfect
#'   performance); `far`, the false alarm rate used; `size`;
#'   and `nboot`.
#' @references
#'   Mickes, L., Flowe, H. D. and Wixted, J. T. (2012). Receiver operating
#'   characteristic analysis of eyewitness memory: comparing the diagnostic
#'   accuracy of simultaneous versus sequential lineups. *Journal of
#'   Experimental Psychology: Applied*, 18(4), 361-376.
#'   \doi{10.1037/a0030609}
#'
#'   Mickes, L. (2015). Receiver operating characteristic analysis and
#'   confidence-accuracy characteristic analysis in investigations of system
#'   variables and estimator variables that affect eyewitness memory.
#'   *Journal of Applied Research in Memory and Cognition*, 4(2), 93-102.
#'   \doi{10.1016/j.jarmac.2015.01.003}
#'
#'   Smith, A. M., Lampinen, J. M., Wells, G. L., Smalarz, L. and
#'   Mackovichova, S. (2019). Deviation from perfect performance measures
#'   the diagnostic utility of eyewitness lineups but partial area under
#'   the ROC curve does not. *Journal of Applied Research in Memory and
#'   Cognition*, 8(1), 50-59. \doi{10.1016/j.jarmac.2018.09.003}
#'
#'   Liu, A. J., Kafadar, K., Garrett, B. L. and Yaffe, J. (2020). Bringing
#'   new statistical approaches to eyewitness evidence. In Banks, D.,
#'   Kafadar, K., Kaye, D. H. and Tackett, M. (eds.), *Handbook of
#'   Forensic Statistics*, ch. 21. Chapman and Hall/CRC, Boca Raton.
#'   ISBN 978-1-138-29540-7. \doi{10.1201/9780367527709-21}
#' @seealso [lnsize()] for the fairness of a lineup.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(3)
#' n <- 400
#' tp <- rep(0:1, each = n / 2)
#' proc <- rep(c("sim", "seq"), n / 2)
#' ch <- c("suspect", "filler", "none")
#' pick <- ifelse(tp == 1, sample(ch, n, TRUE, c(0.5, 0.15, 0.35)),
#'                sample(ch, n, TRUE, c(0.1, 0.3, 0.6)))
#' conf <- ifelse(pick == "none", NA, sample(1:5, n, TRUE))
#' r <- lnroc(tp, pick, conf, proc = proc, nboot = 200, seed = 1)
#' r$pauc
#' plot(r$roc$far, r$roc$hr, col = factor(r$roc$proc))
#' # predictive values if one lineup in three holds the culprit
#' lnroc(tp, pick, conf, proc = proc, prev = 1 / 3)$roc
#' @export
lnroc <- function(
  tp,
  pick,
  conf,
  proc = NULL,
  size = NULL,
  far = NULL,
  nboot = 0,
  seed = NULL,
  level = 0.95,
  prev = NULL
) {
  r <- .Call(C_clab_r_lnroc, tp, pick, conf, proc, size, far, nboot, seed,
             level)
  ok <- is.null(prev) || (is.numeric(prev) && length(prev) == 1L &&
                            !is.na(prev) && prev > 0 && prev < 1)
  if (!ok) {
    .ckstop("lnroc", "`prev` must be one number strictly between 0 and 1")
  }
  .lnext(r, prev)
}

#' @export
print.lnroc <- function(x, ...) {
  cat(
    "lnroc: partial area up to a false alarm rate of ",
    format(signif(x[["far"]], 4)),
    "\n",
    sep = ""
  )
  print(x[["pauc"]], row.names = FALSE)
  cat("ROC points:\n")
  print(x[["roc"]], row.names = FALSE)
  invisible(x)
}

#' Fairness of a lineup from mock witnesses
#'
#' Asks whether a lineup singles out its suspect. People who never saw the
#' crime (mock witnesses) read the witness's description and pick the
#' lineup member who fits it best; in a fair lineup of `k` they pick each
#' member about equally often. A choice of 0 records a mock witness who
#' chose no one. With `n` mock witnesses, `m` of whom chose a member, and
#' `o_i` the choices of member `i`:
#'
#' * `psusp`, the share of the `n` who picked the suspect, and `pbin`, the
#'   binomial chance of that many or more among the `m` if each member were
#'   picked with chance `1 / k`, \eqn{\Pr(X \ge o_s)}{Pr(X >= o_s)} for
#'   \eqn{X} binomial with size \eqn{m} and chance \eqn{1/k}, \eqn{o_s}
#'   the suspect's choices (a small `pbin` is bias against the suspect);
#' * `fsize`, the functional size of Wells, Leippe and Ostrom (1979), `n`
#'   over the number who picked the suspect (`k` for a fair lineup);
#' * `esize`, the effective size of Malpass (1981), \eqn{k_a - \sum_i |o_i
#'   - e_a| / (2 e_a)}{ka - sum |o_i - ea| / (2 ea)}: the members nobody
#'   chose (null foils) are left out, `ka` is
#'   the number of members chosen at least once, `ea = m / ka`, and the sum
#'   runs over those `ka` members; it reduces the size by how far members
#'   are chosen below chance. `esizeb` is the same without the adjustment
#'   (`k` and `e = m / k`, the sum over all members), the form Tredoux
#'   (1996, Chapter 6, equation 5; 1999, p. S13) prefers because a member
#'   can go unchosen by chance;
#' * `etr`, the effective size of Tredoux (1998), with \eqn{p_i = o_i /
#'   m}, \deqn{E' = \frac{1}{1 - I} = \frac{1}{\sum_i p_i^2}, \quad
#'   \widehat{\mathrm{Var}}(I) = \frac{4}{m}\Big[\sum_i p_i^3 - \Big(\sum_i
#'   p_i^2\Big)^2\Big],}{
#'   E' = 1 / (1 - I) = 1 / sum_i p_i^2,
#'   Var(I) = 4 (sum_i p_i^3 - (sum_i p_i^2)^2) / m,}
#'   with its interval: the
#'   large-sample interval \eqn{I \pm z \sqrt{\mathrm{Var}(I)}}{I +/- z
#'   sqrt(Var(I))} (Agresti and Agresti 1978), \eqn{z} the normal quantile
#'   at `level`, with both ends taken to \eqn{1 / (1 - I)} (Tredoux 1996,
#'   Chapter 6, equations 8, 9 and 11). `etrhi` is
#'   `Inf` when the upper end of `I` reaches 1.
#'
#' The tests reproduce Tables 4.1 (p. 67), 4.2 (p. 70) and 6.6 (p. 144) of
#' Tredoux (1996) and Table 1 (p. S10) of Tredoux (1999). Two printed
#' values there do not follow from their own counts and formulas: lineup i
#' of Table 4.2 (1, 0, 12, 12, 0, 11) has an adjusted effective size of
#' 3.11, printed 3.17 (the unadjusted value), and the lower end of `E'` in
#' Table 6.6 is 1 / (1 - 0.7015) = 3.350, printed 3.503.
#'
#' The measures describe how the lineup looks to people who know only
#' the description; a fair score does not show that an identification by
#' the real witness is correct.
#'
#' @section Setting and notation:
#' Mock witnesses \eqn{n}, of whom \eqn{m} chose a member; \eqn{k} members,
#' \eqn{o_i} the choices of member \eqn{i}, \eqn{o_s} those of the
#' suspect, \eqn{k_a}{ka} the members chosen at least once, \eqn{e_a =
#' m / k_a}{ea = m / ka}, \eqn{p_i = o_i / m}{p_i = o_i / m}, \eqn{I = 1 -
#' \sum_i p_i^2}{I = 1 - sum_i p_i^2}.
#'
#' @section Algorithm:
#' Counts and the closed forms above; the binomial tail by `pbinom`.
#'
#' @section Assumptions:
#' Independent mock witnesses who know only the description; the
#' binomial test and the interval of \eqn{E'}{E'} are large-sample or
#' assume equal chances \eqn{1 / k} under fairness.
#'
#' @param choice The lineup position each mock witness picked: whole
#'   numbers from 0, 0 for a mock witness who chose no one; one member at
#'   least must be chosen.
#' @param k `NULL` for the largest position picked, or the lineup's size:
#'   one whole number from 2 to 67108864 (2^26).
#' @param susp The suspect's position: one whole number from 1 to `k`.
#'   Default `1`.
#' @inheritParams lnroc
#' @return An object of class `lnsize`, a list: `count`, the choices of each
#'   position; `stat`, a named vector (`n`, `k`, `nm` (the mock witnesses
#'   who chose a member), `psusp`, `pbin`, `fsize`, `esize`, `esizeb`,
#'   `etr`, `etrlo`, `etrhi`); and `susp`.
#' @references
#'   Malpass, R. S. (1981). Effective size and defendant bias in eyewitness
#'   identification lineups. *Law and Human Behavior*, 5(4), 299-309.
#'   \doi{10.1007/BF01044945}
#'
#'   Tredoux, C. G. (1996). *Evaluating the Fairness of Identification
#'   Parades with Measures of Facial Similarity*. PhD thesis, Department of
#'   Psychology, University of Cape Town.
#'   \url{https://open.uct.ac.za/handle/11427/21840}
#'
#'   Tredoux, C. G. (1998). Statistical inference on measures of lineup
#'   fairness. *Law and Human Behavior*, 22(2), 217-237.
#'   \doi{10.1023/A:1025746220886}
#'
#'   Tredoux, C. (1999). Statistical considerations when determining
#'   measures of lineup size and lineup bias. *Applied Cognitive
#'   Psychology*, 13(S1), S9-S26.
#'   \doi{10.1002/(SICI)1099-0720(199911)13:1+<S9::AID-ACP634>3.0.CO;2-1}
#'
#'   Agresti, A. and Agresti, B. F. (1978). Statistical analysis of
#'   qualitative variation. *Sociological Methodology*, 9, 204-237.
#'   \doi{10.2307/270810}
#'
#'   Wells, G. L., Leippe, M. R. and Ostrom, T. M. (1979). Guidelines for
#'   empirically assessing the fairness of a lineup. *Law and Human
#'   Behavior*, 3(4), 285-293. \doi{10.1007/BF01039807}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' # 40 mock witnesses, a lineup of six, the suspect in position 3
#' ch <- c(rep(3, 15), rep(1, 5), rep(2, 6), rep(4, 4), rep(5, 7), rep(6, 3))
#' lnsize(ch, k = 6, susp = 3)
#' @export
lnsize <- function(choice, k = NULL, susp = 1, level = 0.95) {
  .Call(C_clab_r_lnsize, choice, k, susp, level)
}

#' @export
print.lnsize <- function(x, ...) {
  s <- x[["stat"]]
  cat(
    "lnsize: ",
    s[["n"]],
    " mock witnesses, lineup of ",
    s[["k"]],
    ", suspect in position ",
    x[["susp"]],
    "\n",
    sep = ""
  )
  print(s)
  invisible(x)
}

#' The columns of Liu, Kafadar, Garrett and Yaffe (2020): d', DPP and, with
#' prev, the predictive values of each ROC point; the mean DPP per procedure.
#' @noRd
.lnext <- function(r, prev) {
  d <- r[["roc"]]
  hr <- d[["hr"]]
  fa <- d[["far"]]
  d[["dprime"]] <- stats::qnorm(hr) - stats::qnorm(fa)
  d[["dpp"]] <- 1 - hr + fa
  if (!is.null(prev)) {
    d[["ppv"]] <- hr * prev / (hr * prev + fa * (1 - prev))
    d[["npv"]] <- (1 - fa) * (1 - prev) /
      ((1 - hr) * prev + (1 - fa) * (1 - prev))
  }
  s <- r[["pauc"]]
  pr <- if (is.null(d[["proc"]])) rep(1L, nrow(d)) else d[["proc"]]
  up <- if (is.null(s[["proc"]])) 1L else s[["proc"]]
  s[["dpp"]] <- vapply(up, function(u) mean(d[["dpp"]][pr == u]), 0)
  r[["roc"]] <- d
  r[["pauc"]] <- s
  r
}
