# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)

#' Queue measures of call-taking and dispatch: Erlang B, C and A
#'
#' How long callers wait, and how many are answered within a target time,
#' when calls arrive at random at a rate `lam` and `c` call-takers (or
#' patrol units) each serve them at a rate `mu`: the measures of the
#' M/M/c queue (Erlang C), of the loss system with no queue (Erlang B),
#' and with `pat` of the queue whose callers hang up after an exponential
#' patience (Erlang A, M/M/c+M). Every argument may be a vector, one
#' value per period (the 168 hours of a week, say), recycled to a common
#' length; each period is computed as a queue in steady state.
#'
#' @section Setting and notation:
#' In period \eqn{i} calls arrive as a Poisson process of rate
#' \eqn{\lambda_i}{lam_i} (calls per unit of time), service times are
#' exponential with mean \eqn{1/\mu_i}{1/mu_i} in the same unit, \eqn{c_i}
#' servers work in parallel, callers wait in one queue served first come,
#' first served. The offered load is \eqn{a = \lambda/\mu}{a = lam/mu}
#' (Erlangs, the mean number of busy servers without a limit) and the
#' occupancy \eqn{\rho = a/c}{rho = a/c}. With `pat` a waiting caller
#' abandons after an exponential time of mean \eqn{1/\theta}{1/theta},
#' independent of everything else; served callers do not abandon. Units:
#' with `lam` in calls per hour and a mean handling time of 4 minutes,
#' `mu = 15`; `t` and `pat` are then in hours (20 seconds = 20/3600).
#'
#' @section Erlang B and C:
#' The blocking probability of a loss system with \eqn{c} servers,
#' \deqn{B(c, a) = \frac{a^c / c!}{\sum_{k=0}^{c} a^k / k!},}{B(c, a) =
#'   (a^c / c!) / sum_{k=0}^c a^k / k!,}
#' is computed by the recursion \eqn{B(0, a) = 1}, \eqn{B(k, a) = a B(k-1,
#' a) / (k + a B(k-1, a))}{B(k, a) = a B(k-1, a) / (k + a B(k-1, a))},
#' whose terms stay in \eqn{[0, 1]} so no factorial or power overflows for
#' any \eqn{c}. For \eqn{a < c} the probability that an arrival waits
#' (Erlang C) is
#' \deqn{C(c, a) = \frac{c B(c, a)}{c - a (1 - B(c, a))},}{C(c, a) = c
#'   B / (c - a (1 - B)),}
#' the mean wait in queue \eqn{W_q = C / (c\mu - \lambda)}{Wq = C / (c mu
#' - lam)}, the mean queue length \eqn{L_q = \lambda W_q}{Lq = lam Wq}, the
#' tail of the wait \eqn{P(W > t) = C e^{-(c\mu - \lambda) t}}{P(W > t) = C
#' exp(-(c mu - lam) t)} and the service level \eqn{SL(t) = 1 - P(W >
#' t)}{SL(t) = 1 - P(W > t)}, the share of calls answered within \eqn{t}.
#'
#' @section Erlang A:
#' The number in system is a birth-death process with birth rate
#' \eqn{\lambda}{lambda} and death rate \eqn{\mu_k = \min(k, c)\mu + \max(k - c,
#' 0)\theta}{mu_k = min(k, c) mu + max(k - c, 0) theta}; its stationary
#' law is \eqn{\pi_k \propto \prod_{j=1}^{k} \lambda / \mu_j}{pi_k
#' proportional to prod_{j<=k} lam / mu_j}, which exists for every load
#' (\eqn{\theta > 0}{theta > 0}). The terms are summed in logarithms from
#' \eqn{k = 0}
#' up to the first \eqn{k > c} with \eqn{\mu_k > \lambda}{mu_k > lambda} whose
#' log term
#' lies 40 below the largest (a relative tail below \eqn{10^{-17}}). Then
#' \eqn{P(\mathrm{wait}) = \sum_{k \ge c} \pi_k}{P(wait) = sum_{k >= c}
#' pi_k}, \eqn{L_q = \sum_{k > c} (k - c)\pi_k}{Lq = sum (k - c) pi_k},
#' \eqn{W_q = L_q / \lambda}{Wq = Lq / lam} (all arrivals, by Little's
#' law) and \eqn{P(\mathrm{ab}) = \theta L_q / \lambda}{P(ab) = theta Lq /
#' lam} (the abandonment rate over the arrival rate). An arrival that finds
#' \eqn{k = c + j} in the system (PASTA) moves to the head of the queue and
#' into service after \eqn{j + 1} steps whose rates are \eqn{r_i = c\mu +
#' i\theta}{r_i = c mu + i theta}, \eqn{i = j, \dots, 0}{i = j, ..., 0}, while
#' its own
#' patience \eqn{\tau \sim \mathrm{Exp}(\theta)}{tau ~ Exp(theta)} runs;
#' with \eqn{T} the sum of those steps, \eqn{P(T \le t, T < \tau) =
#' E[e^{-\theta T} 1\{T \le t\}]}{P(T <= t, T < tau) = E[exp(-theta T)
#' 1(T <= t)]}, and from the Laplace transform of \eqn{T},
#' \deqn{P(T \le t, T < \tau) = \prod_{i=0}^{j} \frac{r_i}{r_i + \theta}
#'   \; P\Big(\sum_{i=0}^{j} E_i \le t\Big), \quad E_i \sim
#'   \mathrm{Exp}(r_i + \theta),}{P(T <= t, T < tau) = prod_{i<=j} r_i /
#'   (r_i + theta) * P(sum_{i<=j} E_i <= t), E_i ~ Exp(r_i + theta),}
#' independent. The service level \eqn{SL(t) = \sum_{k < c} \pi_k +
#' \sum_{j \ge 0} \pi_{c+j} P(T_j \le t, T_j < \tau)}{SL(t) = sum_{k<c}
#' pi_k + sum_j pi_{c+j} P(T_j <= t, T_j < tau)} is the share of all
#' arrivals answered within \eqn{t}; callers who abandon count as not
#' answered. The distribution functions of the sums, for every \eqn{j} at
#' once, come from one uniformisation of the pure-birth chain with rates
#' \eqn{r_i + \theta}{r_i + theta}: with \eqn{\Lambda}{L} the largest
#' rate, \eqn{P(\cdot) = \sum_n \mathrm{Pois}(n; \Lambda t) P_n(\cdot)}{
#' P(.) = sum_n Pois(n; L t) P_n(.)}, the Poisson weights in logarithms,
#' summed until their total exceeds \eqn{1 - 10^{-15}}. The work is of
#' order \eqn{(\Lambda t + 40\sqrt{\Lambda t}) J}{(L t) J} per period.
#'
#' @section Assumptions:
#' Poisson arrivals, exponential service (and patience) times, one queue
#' served in order of arrival, servers that are all alike, and a steady
#' state within each period. Real dispatch breaks the last two: calls that
#' need two units, travel times that depend on distance, and loads that
#' change faster than calls are served; [erlstf()] states what the
#' period-by-period method then misses. Erlang C overstates waiting when
#' callers do hang up (it lets no one leave), and B is the loss share only
#' of a system that turns calls away. A period with \eqn{a \ge c}{a >= c}
#' has no steady state for Erlang C and is refused (give `pat`).
#'
#' @section Relation to other software:
#' The Erlang C measures are those of the M/M/c model of the `queueing`
#' package (`QueueingModel(NewInput.MMC(lambda, mu, c))`: `Wq`, `Lq` and
#' its waiting-time distribution); with \eqn{\theta = \mu}{theta = mu} the
#' Erlang A chain is that of the infinite-server queue, \eqn{\pi_k}{pi_k} the
#' Poisson law of mean \eqn{a}, which the tests use. The Police Allocation
#' Manual's "probability of saturation" (Stenzel 1991, appendix D.3,
#' equations D.3.2 and D.3.3) is this Erlang C probability of waiting with
#' the busy officers \eqn{N_b = \lambda/\mu}{Nb = lam / mu} as the load and
#' the officers on duty as \eqn{c}; its immediate-response objective
#' \eqn{P_{avail} = 1 - P_{sat}}{Pavail = 1 - Psat} is [erlstf()] with `by =
#' "pw"` and `tgt` = 1 minus the objective. The targets of call
#' answering in North America are of this form: NENA-STA-020.2-2026 takes
#' over NFPA 1225's 90 per cent of 9-1-1 calls answered within 15 seconds
#' and 95 per cent within 20 seconds, measured monthly.
#'
#' Errors: an argument not numeric or not finite, `lam` below 0, `mu` or
#' `pat` not positive, `c` not a whole number from 1, `t` not one number
#' from 0, lengths that do not recycle to a common length, and (without
#' `pat`) a period whose load is not below its servers, named by its number.
#'
#' @param lam The arrival rate of each period: numbers from 0 (calls per
#'   unit of time).
#' @param mu The service rate: positive numbers (1 over the mean handling
#'   time, in the unit of `lam`). Default `1`.
#' @param c The servers of each period: whole numbers from 1.
#' @param t The answer-time target of the service level: one number from 0,
#'   in the unit of time of `lam`. Default `0`.
#' @param pat `NULL` (no abandonment: Erlang C), or the mean patience of a
#'   waiting caller: positive numbers (Erlang A).
#' @return A list of class `erlq`: `tab`, a data frame with a row per
#'   period: `per` (the names of `lam`, or the period numbers), `lam`, `mu`,
#'   `c`, `load` (\eqn{a}), `occ` (\eqn{\rho}{rho}), `pb` (Erlang B), `pw`
#'   (probability of waiting), `wq` (mean wait in queue), `lq` (mean queue
#'   length), `sl` (share answered within `t`) and `pab` (share abandoning,
#'   0 without `pat`); `t`, `pat` and `model` (`"C"` or `"A"`).
#' @references
#'   Shortle, J. F., Thompson, J. M., Gross, D. and Harris, C. M. (2018).
#'   *Fundamentals of Queueing Theory*, 5th edition. Wiley, Hoboken, NJ.
#'   \doi{10.1002/9781119453765}
#'   (section 3.3, equation 3.40, Erlang C, p. 93; section 3.6, equations
#'   3.55 and 3.56, Erlang B and its recursion, pp. 105-106; section 3.10,
#'   queues with impatience, pp. 119-121).
#'
#'   Garnett, O., Mandelbaum, A. and Reiman, M. (2002). Designing a call
#'   center with impatient customers. *Manufacturing & Service Operations
#'   Management*, 4(3), 208-227. \doi{10.1287/msom.4.3.208.7753}
#'
#'   Stenzel, W. W. (1991). *Police Personnel Allocation Manual: User's
#'   Guide*, version 4.0 (state agencies). National Highway Traffic Safety
#'   Administration, U.S. Department of Transportation; the Traffic
#'   Institute, Northwestern University.
#'
#'   National Emergency Number Association (2026). *NENA Standard for 9-1-1
#'   Call Processing*, NENA-STA-020.2-2026.
#' @seealso [erlstf()] for the servers each period needs to meet a target.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' # calls per hour over a day, 4-minute calls (15 per hour per call-taker)
#' lam <- c(20, 15, 12, 10, 12, 20, 40, 60, 70, 75, 80, 80,
#'          85, 80, 80, 85, 90, 95, 90, 80, 70, 55, 40, 30)
#' q <- erlq(lam, mu = 15, c = ceiling(lam / 15) + 2, t = 15 / 3600)
#' q
#' # with callers who hang up after 2 minutes on average
#' erlq(80, mu = 15, c = 6, t = 15 / 3600, pat = 2 / 60)$tab
#' @export
erlq <- function(lam, mu = 1, c, t = 0, pat = NULL) {
  fn <- "erlq"
  a <- .erlin(lam, mu, c, t, pat, fn)
  n <- length(a$lam)
  r <- matrix(NA_real_, n, 7L)
  for (i in seq_len(n)) {
    th <- if (is.null(pat)) 0 else 1 / a$pat[i]
    if (th == 0 && a$lam[i] / a$mu[i] >= a$c[i]) {
      .ckstop(fn, paste("in period %d the load `lam / mu` = %s is not below",
                        "`c` = %s: the queue grows without bound (give",
                        "`pat` for callers who hang up)"),
              i, format(a$lam[i] / a$mu[i], digits = 15),
              format(a$c[i], digits = 15))
    }
    r[i, ] <- .erl1(a$lam[i], a$mu[i], a$c[i], a$t, th)
  }
  ld <- a$lam / a$mu
  tab <- data.frame(per = a$per, lam = a$lam, mu = a$mu, c = a$c,
                    load = ld, occ = ld / a$c, pb = r[, 1L], pw = r[, 2L],
                    wq = r[, 3L], lq = r[, 4L], sl = r[, 5L], pab = r[, 6L],
                    stringsAsFactors = FALSE)
  structure(list(tab = tab, t = a$t, pat = pat,
                 model = if (is.null(pat)) "C" else "A"),
            class = "erlq")
}

#' @export
print.erlq <- function(x, ...) {
  d <- x[["tab"]]
  cat("erlq: Erlang ", x[["model"]], ", ", nrow(d), " period",
      if (nrow(d) != 1L) "s", "; service level within t = ",
      format(x[["t"]]), "\n", sep = "")
  print(format(d, digits = 4), row.names = FALSE)
  invisible(x)
}

#' The arguments of erlq() and erlstf() checked and recycled; `c` may be
#' left out (NULL) by erlstf().
#' @noRd
.erlin <- function(lam, mu, c, t, pat, fn) {
  nm <- names(lam)
  lam <- .cknum(lam, "lam", fn, scalar = FALSE, min = 0)
  mu <- .cknum(mu, "mu", fn, scalar = FALSE, positive = TRUE)
  if (!is.null(c)) c <- .cknum(c, "c", fn, scalar = FALSE, min = 1,
                               whole = TRUE)
  t <- .cknum(t, "t", fn, min = 0)
  if (!is.null(pat)) pat <- .cknum(pat, "pat", fn, scalar = FALSE,
                                   positive = TRUE)
  l <- list(lam = as.vector(lam), mu = as.vector(mu))
  if (!is.null(c)) l$c <- as.vector(c)
  if (!is.null(pat)) l$pat <- as.vector(pat)
  k <- lengths(l)
  n <- max(k)
  if (any(n %% k != 0)) {
    .ckstop(fn, paste("`lam`, `mu`, `c` and `pat` must have lengths that",
                      "recycle to a common length (%s)"),
            toString(k))
  }
  l <- lapply(l, rep_len, n)
  l$per <- if (!is.null(nm) && length(nm) == n) nm else as.character(seq_len(n))
  l$t <- t
  l
}

#' One period: Erlang B, P(wait), Wq, Lq, SL(t), P(abandon) and the
#' truncation point; theta = 0 for Erlang C.
#' @noRd
.erl1 <- function(lam, mu, c, t, th) {
  a <- lam / mu
  b <- 1
  for (k in seq_len(c)) b <- a * b / (k + a * b)
  if (lam == 0) return(c(b, 0, 0, 0, 1, 0, 0))
  if (th == 0) {
    pw <- c * b / (c - a * (1 - b))
    g <- c * mu - lam
    wq <- pw / g
    return(c(b, pw, wq, lam * wq, 1 - pw * exp(-g * t), 0, 0))
  }
  p <- .erlpi(lam, mu, c, th)
  k <- seq_along(p) - 1L
  pw <- sum(p[k >= c])
  lq <- sum(((k - c) * p)[k > c])
  sl <- sum(p[k < c]) + sum(p[k >= c] * .erlsla(c, mu, th, t,
                                                 length(p) - c - 1L))
  c(b, pw, lq / lam, lq, sl, th * lq / lam, length(p) - 1L)
}

#' The stationary law pi_0..pi_K of the Erlang A chain, normalised; K the
#' first state past c whose log term is 40 below the largest while the
#' terms fall.
#' @noRd
.erlpi <- function(lam, mu, c, th) {
  lt <- 0
  l <- 0
  mx <- 0
  k <- 0
  repeat {
    k <- k + 1
    d <- min(k, c) * mu + max(k - c, 0) * th
    l <- l + log(lam) - log(d)
    lt[k + 1] <- l
    mx <- max(mx, l)
    if (k > c && d > lam && l < mx - 40) break
  }
  p <- exp(lt - mx)
  p / sum(p)
}

#' For j = 0..J, P(T_j <= t, T_j < tau): the prefactors times the
#' distribution functions of sums of Exp(c mu + (i + 1) theta), i = 0..j,
#' from one uniformisation.
#' @noRd
.erlsla <- function(c, mu, th, t, J) {
  i <- 0:J
  r <- c * mu + i * th
  q <- r + th
  pre <- exp(cumsum(log(r) - log(q)))
  if (t == 0) return(0 * pre)
  lb <- q[J + 1L] * t
  # stage probabilities 0..J+1 (J+1 absorbing), Poisson-weighted sums
  v <- c(1, rep(0, J + 1L))
  f <- 0 * v
  mv <- c(q / q[J + 1L], 0)
  tot <- 0
  n <- 0
  repeat {
    w <- exp(-lb + n * log(lb) - lgamma(n + 1))
    f <- f + w * v
    tot <- tot + w
    if (tot >= 1 - 1e-15 || (n > lb && w < 1e-300)) break
    mvv <- mv * v
    v <- v - mvv + c(0, mvv[-(J + 2L)])
    n <- n + 1
  }
  # P(stage >= j + 1) for j = 0..J
  g <- rev(cumsum(rev(f)))[-1L]
  pre * pmin(g, 1)
}
