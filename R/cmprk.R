#' Competing risks: cumulative incidence and Gray's test
#'
#' When a spell can end in several ways (a case by plea, verdict or
#' withdrawal; a release by rearrest, failure to appear or disposition; a
#' placement by return, transfer or discharge), the share that has ended
#' in one way by time \eqn{t} is that cause's cumulative incidence. One
#' minus a Kaplan-Meier curve that treats the other endings as censoring
#' overstates it, because it describes a world in which the other endings
#' cannot happen. `cmprk()` gives the Aalen-Johansen estimate for every
#' cause, by group, with its standard error and interval, and Gray's
#' (1988) test that a cause's cumulative incidence is the same in every
#' group.
#'
#' @section Setting and notation:
#' Record \eqn{i} has the time \eqn{t_i} (`time`), the way it ended
#' \eqn{k_i} (`cause`; the label `cens` when observation stopped first),
#' a count \eqn{w_i > 0} (`w`, 1 when not given: the number of identical
#' records the row stands for) and a group. With \eqn{T} the time of
#' the ending and \eqn{K} its cause, the estimand is the cumulative
#' incidence function of cause \eqn{k} in a group,
#' \deqn{F_k(t) = P(T \le t,\ K = k),}{F_k(t) = P(T <= t, K = k),}
#' so that \eqn{\sum_k F_k(t) = 1 - S(t)}{sum_k F_k(t) = 1 - S(t)} with
#' \eqn{S(t) = P(T > t)}. Within a group let \eqn{t_{(1)} < t_{(2)} <
#' \dots}{t_(1) < t_(2) < ...} be the distinct times, \eqn{n_j = \sum_i
#' w_i 1\{t_i \ge t_{(j)}\}}{n_j = sum_i w_i 1(t_i >= t_(j))} the number
#' at risk just before \eqn{t_{(j)}}{t_(j)}, \eqn{d_{kj}}{d_kj} the
#' (weighted) number of endings of cause \eqn{k} at it and \eqn{d_j =
#' \sum_k d_{kj}}{d_j = sum_k d_kj}.
#'
#' @section Estimator:
#' The Aalen-Johansen estimator (Aalen and Johansen 1978) of the
#' competing-risks model is
#' \deqn{\hat S(t_{(j)}) = \prod_{l \le j} \Big(1 - \frac{d_l}{n_l}\Big),
#'   \qquad \hat F_k(t) = \sum_{t_{(j)} \le t} \hat S(t_{(j-1)})\,
#'   \frac{d_{kj}}{n_j},}{S(t_(j)) = prod_(l <= j) (1 - d_l / n_l),
#'   F_k(t) = sum_(t_(j) <= t) S(t_(j-1)) d_kj / n_j,}
#' with \eqn{\hat S(t_{(0)}) = 1}{S(t_(0)) = 1}: the all-cause
#' Kaplan-Meier estimate just before each time, times the share ending
#' by cause \eqn{k} there. `cif` has one row per distinct time of the
#' group (times at which only censoring happened too) and cause.
#'
#' @section Variance and interval:
#' Taking the endings at each time as multinomial given the number at
#' risk and applying the delta method to \eqn{\hat F_k(t)}{F_k(t)} as a
#' function of the shares \eqn{d_{kj} / n_j}{d_kj / n_j} gives the
#' Greenwood-type estimate
#' \deqn{\widehat{\mathrm{var}}\,\hat F_k(t) = \sum_{t_{(j)} \le t} \Big[
#'   \{\hat F_k(t) - \hat F_k(t_{(j)})\}^2 \frac{d_j}{n_j (n_j - d_j)} +
#'   \hat S(t_{(j-1)})^2 \frac{d_{kj} (n_j - d_{kj})}{n_j^3} - 2 \{\hat
#'   F_k(t) - \hat F_k(t_{(j)})\}\, \hat S(t_{(j-1)}) \frac{d_{kj}}{n_j^2}
#'   \Big],}{var F_k(t) = sum_(t_(j) <= t) [(F_k(t) - F_k(t_(j)))^2 d_j /
#'   (n_j (n_j - d_j)) + S(t_(j-1))^2 d_kj (n_j - d_kj) / n_j^3 - 2
#'   (F_k(t) - F_k(t_(j))) S(t_(j-1)) d_kj / n_j^2],}
#' the first term taken as 0 where \eqn{n_j = d_j}. `se` is its square
#' root. It is the variance `survival::survfit()` reports for its
#' multi-state estimate on unweighted data; `cmprsk::cuminc()` gives the
#' same estimate with another variance estimator (Aalen's), which
#' differs a little in small samples. With one cause it is Greenwood's
#' variance of the Kaplan-Meier estimate. The interval is symmetric on
#' the scale \eqn{\log(-\log F)}{log(-log F)},
#' \deqn{\hat F^{\exp(\pm z_{(1 + level)/2}\, \mathrm{se} / (\hat F
#'   \log \hat F))},}{F^exp(+/- z se / (F log F)),}
#' and is `NA` where the estimate is 0 or 1.
#'
#' @section Gray's test:
#' For cause \eqn{k} and groups \eqn{g = 1, \dots, G}{g = 1, ..., G},
#' the null hypothesis is that \eqn{F_{kg}}{F_kg} is the same function
#' in every group, tested through the hazard of the subdistribution
#' \eqn{dF_k / (1 - F_k)} (Gray 1988, with weight 1: his \eqn{\rho =
#' 0}{rho = 0}). At each distinct time \eqn{t} of all groups, with
#' \eqn{n_g}, \eqn{d_{kg}}{d_kg}, the endings of other causes
#' \eqn{o_g}, \eqn{\hat S_g}{S_g} and \eqn{\hat F_{kg}}{F_kg} of group
#' \eqn{g} as above,
#' \deqn{h_g = \frac{n_g}{\hat S_g(t-)}, \quad R_g = h_g \{1 - \hat
#'   F_{kg}(t-)\}, \quad D = \sum_g d_{kg}, \quad d\hat F^0 =
#'   \frac{D}{\sum_g h_g}, \quad d\hat\Gamma = \frac{d\hat F^0}{1 - \hat
#'   F^0(t-)},}{h_g = n_g / S_g(t-), R_g = h_g (1 - F_kg(t-)), D = sum_g
#'   d_kg, dF0 = D / sum_g h_g, dGamma = dF0 / (1 - F0(t-)),}
#' \eqn{\hat F^0}{F0} the running sum of \eqn{d\hat F^0}{dF0}, the
#' pooled estimate under the null hypothesis (\eqn{h_g = 0} once a
#' group has nobody at risk). The score of group \eqn{g} is the
#' endings of cause \eqn{k} observed less those expected were the
#' subdistribution hazard common,
#' \deqn{z_g = \sum_t \Big\{d_{kg}(t) - R_g(t) \frac{D(t)}{\sum_l
#'   R_l(t)}\Big\}.}{z_g = sum_t (d_kg(t) - R_g(t) D(t) / sum_l R_l(t)).}
#' Its covariance follows Gray's representation of the scores as
#' integrals against the martingales of the two kinds of ending in each
#' group \eqn{l}; with
#' \deqn{e_{gl}(t) = h_g \Big(1\{g = l\} - \frac{h_l}{\sum_m h_m}\Big),
#'   \qquad c_{gl}(t) = \sum_{u > t} e_{gl}(u)\, d\hat\Gamma(u), \qquad
#'   b_l(t) = 1 - \frac{1 - \hat F^0(t)}{\hat S_l(t)},}{e_gl(t) = h_g
#'   (1(g = l) - h_l / sum_m h_m), c_gl(t) = sum_(u > t) e_gl(u)
#'   dGamma(u), b_l(t) = 1 - (1 - F0(t)) / S_l(t),}
#' (\eqn{b_l = 0} where \eqn{\hat S_l(t) = 0}{S_l(t) = 0}) and the
#' variances of the increments
#' \deqn{v_{1l}(t) = \frac{d\hat F^0}{h_l}\, \tau_l, \qquad v_{2l}(t) =
#'   \frac{\{1 - \hat F^0(t)\}^2\, o_l}{(n_l - d_l)^2} \cdot \frac{n_l -
#'   o_l}{\max(n_l - 1, 1)},}{v_1l(t) = (dF0 / h_l) tau_l, v_2l(t) = (1 -
#'   F0(t))^2 o_l / (n_l - d_l)^2 * (n_l - o_l) / max(n_l - 1, 1),}
#' where \eqn{d_l = d_{kl} + o_l}{d_l = d_kl + o_l}, \eqn{v_{2l} =
#' 0}{v_2l = 0} when \eqn{n_l = d_l}, and the correction for tied
#' endings of cause \eqn{k} is \eqn{\tau_l = 1}{tau_l = 1} when \eqn{D
#' \le 1}{D <= 1} and otherwise \eqn{\tau_l = \max(m_l - D, 0) / (m_l -
#' 1)}{tau_l = max(m_l - D, 0) / (m_l - 1)} with \eqn{m_l = \hat
#' S_l(t-) \sum_g h_g}{m_l = S_l(t-) sum_g h_g} (0 when \eqn{m_l \le
#' 1}{m_l <= 1}), the covariance is
#' \deqn{V_{gg'} = \sum_l \sum_t \big[(e_{gl} + c_{gl} b_l)(e_{g'l} +
#'   c_{g'l} b_l)\, v_{1l} + c_{gl}\, c_{g'l}\, v_{2l}\big].}{V_gg' =
#'   sum_l sum_t [(e_gl + c_gl b_l)(e_g'l + c_g'l b_l) v_1l + c_gl c_g'l
#'   v_2l].}
#' The statistic is \eqn{z^\top V^{-1} z}{z' V^-1 z} over the first
#' \eqn{G - 1} groups (it does not depend on which group is left out),
#' referred to the chi-square distribution on \eqn{G - 1} degrees of
#' freedom (asymptotic); `stat` is `NA` when \eqn{V} is not positive
#' definite. The second term is how the endings from other causes
#' enter: they change who is still counted at risk in the
#' subdistribution. The finite-sample forms of \eqn{b_l},
#' \eqn{v_{1l}}{v_1l}, \eqn{v_{2l}}{v_2l} and \eqn{\tau_l}{tau_l} are
#' those of `cmprsk::cuminc()`, whose statistic this reproduces with
#' and without tied times; Gray (1988) gives the asymptotic form.
#' Without competing endings or censoring the score is that of the
#' log-rank test. A stratified test and other weights \eqn{\rho}{rho}
#' are not offered.
#'
#' @section Algorithm:
#' Closed form: one sort of the times per group, then cumulative sums;
#' the variance of the incidence uses the expansion of the squares
#' into running sums, of the order of the number of distinct times per
#' cause. Gray's test takes of the order of \eqn{M G^2} operations per
#' cause for \eqn{M} distinct times.
#'
#' @section Assumptions:
#' Censoring is unrelated to the time and the cause of the ending
#' within a group; the records are independent. `w` are counts, not
#' sampling weights. The cumulative incidence describes what happened,
#' the cause-specific hazard how fast: a group may have a lower
#' incidence of one ending only because another ending removes its
#' members sooner. For cause-specific hazards fit [coxphr()] with the
#' other causes as censored. Regression on the subdistribution hazard
#' (Fine and Gray 1999) is not offered.
#'
#' @section Edge cases:
#' Missing values are refused. Causes and groups are ordered by their
#' labels sorted in the C locale. Tied times are handled by the
#' formulas above (endings before censorings at a time). A cause with
#' no ending in a group has incidence 0 with standard error 0 there.
#' Every time censored is refused.
#'
#' @section Relation to other software:
#' `cif` and `se` are `survival::survfit(Surv(time, factor(cause)) ~
#' grp)` (`pstate`, `std.err`); the estimate is also
#' `cmprsk::cuminc()`'s, and `test` is its `Tests`.
#'
#' @param time The time to the ending or to the end of observation:
#'   finite numbers from 0, none missing.
#' @param cause How each time ended: labels (numbers, text or a factor),
#'   `cens` where observation stopped before any ending; at least one
#'   ending.
#' @param grp `NULL` (one group, `all`, and no test), or the group of
#'   each time: labels.
#' @param cens The label of a censored time in `cause` (`"Pending"`,
#'   `"open"`): one value. Default `0`.
#' @param w `NULL` (each row one record) or the number of records each
#'   row stands for: positive numbers.
#' @param level The confidence level: one number strictly between 0 and
#'   1. Default `0.95`.
#' @return An object of class `cmprk`, a list: `cif`, one row per group,
#'   cause and distinct time of the group (`grp`, `cause`, `time`,
#'   `nrisk`, `nevent`, `cif`, `se`, `lo`, `hi`); `tot`, one row per
#'   group and cause (`grp`, `cause`, `n`, `events`, `cif`, the incidence
#'   at the group's last time); `test`, `NULL` for one group, otherwise
#'   one row per cause (`cause`, `stat`, `df`, `p`); `n`, the records;
#'   and `level`. `plot()` of the result draws the curve of each cause,
#'   one line type per group; with `stack = TRUE` the causes are stacked
#'   in one panel per group.
#' @references
#'   Aalen, O. O. and Johansen, S. (1978). An empirical transition matrix
#'   for non-homogeneous Markov chains based on censored observations.
#'   *Scandinavian Journal of Statistics*, 5(3), 141-150.
#'
#'   Gray, R. J. (1988). A class of K-sample tests for comparing the
#'   cumulative incidence of a competing risk. *The Annals of
#'   Statistics*, 16(3), 1141-1154. \doi{10.1214/aos/1176350951}
#'
#'   Kalbfleisch, J. D. and Prentice, R. L. (2002). *The Statistical
#'   Analysis of Failure Time Data*, 2nd ed. Wiley, Hoboken, NJ.
#'   \doi{10.1002/9781118032985}
#'
#'   Fine, J. P. and Gray, R. J. (1999). A proportional hazards model for
#'   the subdistribution of a competing risk. *Journal of the American
#'   Statistical Association*, 94(446), 496-509.
#'   \doi{10.1080/01621459.1999.10474144}
#' @seealso [kmrec()] for one kind of ending, [coxphr()] for
#'   cause-specific hazards.
#' @examples
#' set.seed(2)
#' n <- 300
#' bail <- rep(c("held", "released"), each = n / 2)
#' plea <- rexp(n, ifelse(bail == "held", 0.02, 0.01))
#' trial <- rexp(n, 0.004)
#' drop <- rexp(n, 0.006)
#' seen <- runif(n, 30, 365)
#' t <- pmin(plea, trial, drop, seen)
#' how <- c("plea", "trial", "withdrawn", "open")[
#'   apply(cbind(plea, trial, drop, seen), 1, which.min)
#' ]
#' r <- cmprk(t, how, grp = bail, cens = "open")
#' r
#' op <- par(no.readonly = TRUE)
#' plot(r)
#' par(op)
#' try(cmprk(c(1, 2), c("open", "open"), cens = "open"))
#' @export
cmprk <- function(time, cause, grp = NULL, cens = 0, w = NULL,
                  level = 0.95) {
  fn <- "cmprk"
  d <- .crin(time, cause, grp, cens, w, fn)
  level <- .evlev(level, fn)
  z <- stats::qnorm(1 - (1 - level) / 2)
  nc <- length(d[["clev"]])
  cif <- tot <- vector("list", length(d[["glev"]]))
  for (g in seq_along(d[["glev"]])) {
    i <- d[["g"]] == g
    a <- .crone(d[["t"]][i], d[["k"]][i], nc, d[["w"]][i])
    cif[[g]] <- .crcif(a, d[["glev"]][g], d[["clev"]], z)
    tot[[g]] <- data.frame(
      grp = d[["glev"]][g], cause = d[["clev"]], n = sum(d[["w"]][i]),
      events = colSums(a[["dk"]]), cif = a[["F"]][nrow(a[["F"]]), ]
    )
  }
  test <- NULL
  if (length(d[["glev"]]) > 1L) {
    test <- do.call(rbind, lapply(seq_len(nc), function(k) {
      .crgray(d, k)
    }))
    test <- data.frame(cause = d[["clev"]], test)
  }
  tot <- do.call(rbind, tot)
  row.names(tot) <- NULL
  structure(
    list(cif = do.call(rbind, cif), tot = tot, test = test,
         n = sum(d[["w"]]), level = level),
    class = "cmprk"
  )
}

#' @export
print.cmprk <- function(x, ...) {
  cat("cmprk: ", format(x[["n"]]), " times, ",
      length(unique(x[["tot"]][["cause"]])), " causes\n", sep = "")
  print(x[["tot"]], row.names = FALSE)
  t <- x[["test"]]
  if (!is.null(t)) {
    cat("Gray's test between groups:\n")
    print(t, row.names = FALSE)
  }
  invisible(x)
}

#' @rdname cmprk
#' @param x A result of [cmprk()].
#' @param stack `FALSE` (the default: one panel, the curve of each cause
#'   and one line type per group) or `TRUE` (the causes stacked as bands,
#'   one panel per group).
#' @param ... Passed to [graphics::plot()].
#' @param main `NULL` (a default title) or one string.
#' @param col `NULL` (the palette) or colours, one per cause.
#' @param pal `NULL` (the session palette, see [plotopt()]) or a palette
#'   name for [blpal()].
#' @export
plot.cmprk <- function(x, stack = FALSE, ..., main = NULL, col = NULL,
                       pal = NULL) {
  .pck(x, "cmprk", "cif")
  fn <- "cmprk"
  stack <- .ckflag(stack, "stack", fn)
  d <- x[["cif"]]
  cs <- unique(d[["cause"]])
  gs <- unique(d[["grp"]])
  cl <- .pcols(length(cs), col, pal, fn)
  op <- .ppar()
  on.exit(graphics::par(op), add = TRUE)
  if (stack) graphics::par(mfrow = grDevices::n2mfrow(length(gs)))
  top <- if (stack) 1 else max(d[["cif"]])
  for (g in seq_along(gs)) {
    if (stack || g == 1L) {
      graphics::plot(
        range(0, d[["time"]]), c(0, top), type = "n", xlab = "Time",
        ylab = "Cumulative incidence", ...
      )
      ttl <- if (stack && length(gs) > 1L) gs[g] else "Cumulative incidence"
      graphics::title(main = .pmain(main, ttl, fn), font.main = 2,
                      cex.main = 1.05)
    }
    .crdraw(d[d[["grp"]] == gs[g], ], cs, cl, g, stack)
  }
  graphics::legend("topleft", legend = cs, col = cl, lwd = 2, bty = "n")
  if (!stack && length(gs) > 1L) {
    graphics::legend("bottomright", legend = gs, lty = seq_along(gs),
                     bty = "n")
  }
  invisible(d)
}

#' The curves of one group: steps, or stacked bands.
#' @noRd
.crdraw <- function(d, cs, cl, lty, stack) {
  base <- 0
  for (k in seq_along(cs)) {
    s <- d[d[["cause"]] == cs[k], ]
    tx <- c(0, s[["time"]])
    y <- c(0, s[["cif"]])
    if (!stack) {
      graphics::lines(tx, y, type = "s", col = cl[k], lwd = 2, lty = lty)
      next
    }
    n <- length(tx)
    xs <- c(rep(tx, each = 2L)[-1L], tx[n])
    lo <- rep(base + 0 * y, each = 2L)
    hi <- rep(base + y, each = 2L)
    graphics::polygon(c(xs, rev(xs)), c(hi, rev(lo)), col = cl[k],
                      border = NA)
    base <- base + y
  }
}

#' The arguments of cmprk(), checked: times, the cause of each as a
#' code (0 censored), the group codes and the labels.
#' @noRd
.crin <- function(time, cause, grp, cens, w, fn) {
  t <- .cknum(time, "time", fn, scalar = FALSE, min = 0)
  n <- length(t)
  wt <- if (is.null(w)) rep(1, n) else .evnum(w, "w", n, fn, positive = TRUE)
  cs <- .eblab(cause, "cause", fn, n)
  ok <- length(cens) == 1L && !is.na(cens) &&
    (is.character(cens) || is.numeric(cens) || is.logical(cens) ||
       is.factor(cens))
  if (!ok) {
    .ckstop(fn, "`cens` must be one label")
  }
  cl <- setdiff(cs[["lev"]], as.character(cens))
  if (!length(cl)) {
    .ckstop(fn, "`cause` has no endings: every time is censored (%s)",
            as.character(cens))
  }
  gr <- list(code = rep(1L, n), lev = "all")
  if (!is.null(grp)) gr <- .eblab(grp, "grp", fn, n)
  k <- match(cs[["lev"]][cs[["code"]]], cl, nomatch = 0L)
  list(t = as.numeric(t), k = k, clev = cl, g = gr[["code"]],
       glev = gr[["lev"]], w = wt)
}

#' The sums of the counts w at each of the positions 1 to J given by j.
#' @noRd
.evtab <- function(j, w, J) {
  r <- numeric(J)
  if (length(j)) {
    a <- rowsum(w, j)
    r[as.integer(rownames(a))] <- a[, 1L]
  }
  r
}

#' One group: at each distinct time the number at risk, the endings by
#' cause, the Kaplan-Meier estimate before it, the incidences and their
#' variances.
#' @noRd
.crone <- function(t, k, nc, w) {
  tm <- sort(unique(t))
  J <- length(tm)
  j <- match(t, tm)
  nr <- sum(w) - c(0, cumsum(.evtab(j, w, J))[-J])
  dk <- matrix(0, J, nc)
  for (c in seq_len(nc)) dk[, c] <- .evtab(j[k == c], w[k == c], J)
  dj <- rowSums(dk)
  S <- cumprod(1 - dj / nr)
  Sm <- c(1, S[-J])
  ci <- apply(Sm * dk / nr, 2L, cumsum)
  dim(ci) <- c(J, nc)
  a <- ifelse(nr > dj, dj / (nr * (nr - dj)), 0)
  V <- ci
  for (c in seq_len(nc)) {
    f <- ci[, c]
    b <- Sm * dk[, c] / nr^2
    cc <- Sm^2 * dk[, c] * (nr - dk[, c]) / nr^3
    V[, c] <- f^2 * cumsum(a) - 2 * f * cumsum(f * a) + cumsum(f^2 * a) -
      2 * f * cumsum(b) + 2 * cumsum(f * b) + cumsum(cc)
  }
  list(time = tm, nr = nr, dk = dk, F = ci, V = pmax(V, 0))
}

#' The rows of `cif` of one group.
#' @noRd
.crcif <- function(a, g, clev, z) {
  J <- length(a[["time"]])
  f <- as.numeric(a[["F"]])
  se <- sqrt(as.numeric(a[["V"]]))
  ok <- f > 0 & f < 1
  th <- log(-log(f[ok]))
  w <- z * se[ok] / (f[ok] * abs(log(f[ok])))
  lo <- hi <- rep(NA_real_, length(f))
  lo[ok] <- exp(-exp(th + w))
  hi[ok] <- exp(-exp(th - w))
  data.frame(
    grp = g, cause = rep(clev, each = J), time = a[["time"]],
    nrisk = a[["nr"]], nevent = as.numeric(a[["dk"]]), cif = f, se = se,
    lo = lo, hi = hi
  )
}

#' At each distinct time of all groups, per group (columns): the number
#' at risk Y, the endings of cause k (d1) and of the other causes (d2),
#' the Kaplan-Meier estimate before (Sm) and after (Sp) the time and
#' the incidence of cause k before it (Fm).
#' @noRd
.crgrid <- function(d, k) {
  tm <- sort(unique(d[["t"]]))
  M <- length(tm)
  K <- length(d[["glev"]])
  Y <- d1 <- d2 <- Sm <- Sp <- Fm <- matrix(0, M, K)
  for (g in seq_len(K)) {
    i <- d[["g"]] == g
    j <- match(d[["t"]][i], tm)
    kk <- d[["k"]][i]
    w <- d[["w"]][i]
    Y[, g] <- sum(w) - c(0, cumsum(.evtab(j, w, M))[-M])
    d1[, g] <- .evtab(j[kk == k], w[kk == k], M)
    oth <- kk != k & kk > 0L
    d2[, g] <- .evtab(j[oth], w[oth], M)
    q <- ifelse(Y[, g] > 0, (d1[, g] + d2[, g]) / Y[, g], 0)
    S <- cumprod(1 - q)
    Sm[, g] <- c(1, S[-M])
    Sp[, g] <- S
    f <- cumsum(Sm[, g] * ifelse(Y[, g] > 0, d1[, g] / Y[, g], 0))
    Fm[, g] <- c(0, f[-M])
  }
  list(Y = Y, d1 = d1, d2 = d2, Sm = Sm, Sp = Sp, Fm = Fm, M = M, K = K)
}

#' Gray's test of cause k between the groups: stat, df, p.
#' @noRd
.crgray <- function(d, k) {
  a <- .crgrid(d, k)
  K <- a[["K"]]
  Y <- a[["Y"]]
  Sm <- a[["Sm"]]
  ok <- Y > 0 & Sm > 0
  h <- ifelse(ok, Y / Sm, 0)
  tr <- rowSums(h)
  R <- h * (1 - a[["Fm"]])
  tq <- rowSums(R)
  D1 <- rowSums(a[["d1"]])
  dF <- ifelse(tr > 0, D1 / tr, 0)
  F0 <- cumsum(dF)
  dG <- dF / (1 - c(0, F0[-a[["M"]]]))
  z <- colSums(a[["d1"]] - R * ifelse(tq > 0, D1 / tq, 0))
  V <- matrix(0, K, K)
  for (l in seq_len(K)) {
    dl <- -h * h[, l] / ifelse(tr > 0, tr, 1)
    dl[, l] <- dl[, l] + h[, l]
    # the sum over later times of d dGamma
    cl <- apply(dl * dG, 2L, function(v) rev(cumsum(rev(v))) - v)
    dim(cl) <- dim(dl)
    w <- .crgw(a, l, tr, D1, dF, F0, ok[, l], h[, l])
    c1 <- dl + cl * w[["b1"]]
    V <- V + crossprod(c1 * w[["w1"]], c1) + crossprod(cl * w[["w2"]], cl)
  }
  i <- seq_len(K - 1L)
  vi <- .evinv(V[i, i, drop = FALSE])
  st <- if (is.null(vi)) NA_real_ else sum(z[i] * (vi %*% z[i]))
  data.frame(stat = st, df = K - 1,
             p = stats::pchisq(st, K - 1, lower.tail = FALSE))
}

#' The weights of group l in the variance of Gray's test: b1, the share
#' of the later weights carried by an ending of cause k; w1 and w2, the
#' variances of the increments of cause k and of the other causes, with
#' their corrections for ties.
#' @noRd
.crgw <- function(a, l, tr, D1, dF, F0, ok, h) {
  Sp <- a[["Sp"]][, l]
  y <- a[["Y"]][, l]
  d2 <- a[["d2"]][, l]
  dd <- a[["d1"]][, l] + d2
  m <- tr * a[["Sm"]][, l]
  tie <- ifelse(m > 1, pmax(m - D1, 0) / (m - 1), 0)
  tie <- ifelse(D1 > 1, tie, 1)
  list(
    b1 = ifelse(Sp > 0, 1 - (1 - F0) / Sp, 0),
    w1 = ifelse(ok, dF / h, 0) * tie,
    w2 = ifelse(ok & y > dd, (1 - F0)^2 * d2 / pmax(y - dd, 1)^2, 0) *
      (y - d2) / pmax(y - 1, 1)
  )
}
