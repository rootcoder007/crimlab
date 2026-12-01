#' Repeat victimisation: how often the same targets are victimised again
#'
#' Asks how much crime falls on targets (people, households, addresses,
#' businesses) already victimised, and how soon a repeat follows. From one
#' record per incident with the target's identifier (and its date):
#'
#' * incidence, prevalence and concentration (Trickett, Osborn, Seymour
#'   and Pease 1992): incidents per target at risk, victims per target at
#'   risk, and incidents per victim; and the repeats, the incidents beyond
#'   each victim's first, with their share of all incidents;
#' * the victims by number of victimisations, against the numbers a Poisson
#'   count with the same mean over the `pop` targets at risk would give:
#'   more victims with two or more than the Poisson expects (`ratio`
#'   above 1) is victimisation concentrated beyond chance, the classic finding
#'   for burglary;
#' * the time between a target's successive incidents: their number, mean
#'   and median, and with `brk` the share of repeats falling in each
#'   interval since the previous incident, which for burglary is highest
#'   soon after (Johnson 2008).
#'
#' A count of victims misses the targets never victimised: `pop` supplies
#' them. The Poisson comparison assumes every target has the same risk, so
#' it measures how far risk varies, and does not by itself tell a target's
#' lasting attractiveness ("flag") from a first incident raising the risk of
#' the next ("boost").
#'
#' With \eqn{I} the incidents, \eqn{V} the victims (targets with one
#' incident or more), \eqn{N} the targets at risk (`pop`) and \eqn{V_k} the
#' victims with exactly \eqn{k} incidents:
#' \deqn{\mathrm{incid} = I / N, \quad \mathrm{prev} = V / N, \quad
#'   \mathrm{conc} = I / V, \quad \mathrm{repeats} = I - V, \quad
#'   \mathrm{rshare} = (I - V) / I.}{incid = I / N, prev = V / N, conc =
#'   I / V, repeats = I - V, rshare = (I - V) / I.}
#' The Poisson comparison uses \eqn{\lambda = I / N}{lambda = I / N}: the
#' expected victims with \eqn{k} incidents are
#' \eqn{N e^{-\lambda} \lambda^k / k!}{N exp(-lambda) lambda^k / k!}, the
#' expected repeat victims
#' \eqn{\mathrm{erep} = N (1 - e^{-\lambda} - \lambda e^{-\lambda})}{erep
#' = N (1 - exp(-lambda) - lambda exp(-lambda))}, and
#' \eqn{\mathrm{ratio} = \mathrm{rvict} / \mathrm{erep}}{ratio = rvict /
#' erep}, with \eqn{\mathrm{rvict} = \sum_{k \ge 2} V_k}{rvict = sum of V_k
#' over k >= 2}. Notation for the times: for a target with incidents at
#' \eqn{t_{(1)} \le \dots \le t_{(m)}}{t_(1) <= ... <= t_(m)} the gaps
#' are \eqn{t_{(k)} - t_{(k-1)}}{t_(k) - t_(k-1)}, \eqn{k = 2, \dots,
#' m}{k = 2, ..., m}, pooled over targets for their number, mean and
#' median; with `brk` \eqn{= (b_0 < \dots < b_J)}{= (b_0 < ... < b_J)}
#' each gap is counted in the half-open interval \eqn{[b_{j-1}, b_j)}{[b_(j-1),
#' b_j)} that holds it, and the shares are over all gaps (a gap outside
#' every interval is in none). Algorithm: one sort of the gaps and two
#' binary searches per interval; closed forms, no iteration and no
#' sampling error. The figures describe how recorded crime is spread over
#' targets; a high count for one target is a reason for prevention there,
#' not a judgement of the people at it.
#'
#' @param id The target of each incident: labels.
#' @param t `NULL` or the time of each incident: numbers (days, say).
#' @param pop `NULL` or the number of targets at risk: one number, at least
#'   the number of victims.
#' @param brk `NULL` or the edges of the intervals of time since the
#'   previous incident: increasing numbers, two at least (needs `t`).
#' @param w `NULL`, or the number of incidents each row stands for: whole
#'   numbers from 1, one per row. The result is exactly that of the rows
#'   repeated `w` times (with `t`, the copies of a row are incidents at one
#'   time, so their gaps are 0).
#' @return An object of class `rptvic`, a list: `tab`, one row per number
#'   of victimisations `k` (from 0 with `pop`): `victims`, `incidents` and,
#'   with `pop`, `expected`, the Poisson's victims; `stat`, a named vector:
#'   `incidents`, `victims`, `repeats`, `rshare`, `conc`, `incid` and `prev`
#'   (`NA` without `pop`), `rvict` (victims with two or more), `erep` (the
#'   Poisson's number of them) and `ratio`; `gap`, `NULL` without `t`,
#'   otherwise `n`, `mean` and `median` of the times between successive
#'   incidents; and `lag`, `NULL` without `brk`, otherwise one row per
#'   interval (`lo`, `hi`, `n`, `share`, `cum`).
#' @references
#'   Trickett, A., Osborn, D. R., Seymour, J. and Pease, K. (1992). What is
#'   different about high crime areas? *The British Journal of
#'   Criminology*, 32(1), 81-89. \doi{10.1093/oxfordjournals.bjc.a048181}
#'
#'   Johnson, S. D. (2008). Repeat burglary victimisation: a tale of two
#'   theories. *Journal of Experimental Criminology*, 4(3), 215-240.
#'   \doi{10.1007/s11292-008-9055-3}
#'
#'   Farrell, G. and Pease, K. (1993). *Once Bitten, Twice Bitten: Repeat
#'   Victimisation and its Implications for Crime Prevention*. Crime
#'   Prevention Unit Series Paper 46. Home Office, London.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(8)
#' hh <- sample(1:400, 300, TRUE, prob = rgamma(400, 0.5))
#' day <- sort(sample(1:365, 300, TRUE))
#' rptvic(hh, t = day, pop = 1000, brk = c(0, 7, 30, 90, 365))
#' # one row per victim with its number of incidents
#' rptvic(c("a", "b", "c"), pop = 50, w = c(3, 1, 1))$stat
#' @export
rptvic <- function(id, t = NULL, pop = NULL, brk = NULL, w = NULL) {
  if (!is.null(w)) {
    n <- length(id)
    if (!is.null(t) && length(t) != n) {
      .ckstop("rptvic", "`t` must have one value per row of `id`")
    }
    i <- .kmw(w, n, "rptvic")
    id <- id[i]
    if (!is.null(t)) t <- t[i]
  }
  .Call(C_clab_r_rptvic, id, t, pop, brk)
}

#' @export
print.rptvic <- function(x, ...) {
  s <- x[["stat"]]
  cat(
    "rptvic: ",
    s[["incidents"]],
    " incidents, ",
    s[["victims"]],
    " victims, ",
    s[["repeats"]],
    " repeats (",
    format(signif(100 * s[["rshare"]], 3)),
    "%)\n",
    sep = ""
  )
  print(x[["tab"]], row.names = FALSE)
  if (!is.null(x[["lag"]])) {
    print(x[["lag"]], row.names = FALSE)
  }
  invisible(x)
}
