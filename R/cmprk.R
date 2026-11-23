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
#' With \eqn{n_j} at risk just before the distinct time \eqn{t_j} of a
#' group, \eqn{d_{kj}}{d_kj} endings of cause \eqn{k} and \eqn{d_j} of
#' any cause there, and \eqn{\hat S}{S} the Kaplan-Meier estimate of no
#' ending yet,
#' \deqn{\hat F_k(t) = \sum_{t_j \le t} \hat S(t_{j-1})
#'   \frac{d_{kj}}{n_j}, \qquad \hat S(t_j) = \hat S(t_{j-1})
#'   \Big(1 - \frac{d_j}{n_j}\Big),}{F_k(t) = sum_(t_j <= t) S(t_(j-1))
#'   d_kj / n_j, S(t_j) = S(t_(j-1)) (1 - d_j / n_j),}
#' so the incidences of all causes and \eqn{\hat S}{S} sum to 1. The
#' variance is the delta-method (Greenwood-type) estimate that takes the
#' endings at each time as multinomial,
#' \deqn{\widehat{\mathrm{var}}\,\hat F_k(t) = \sum_{t_j \le t} \Big[
#'   \{\hat F_k(t) - \hat F_k(t_j)\}^2 \frac{d_j}{n_j (n_j - d_j)} +
#'   \hat S(t_{j-1})^2 \frac{d_{kj} (n_j - d_{kj})}{n_j^3} - 2 \{\hat
#'   F_k(t) - \hat F_k(t_j)\} \hat S(t_{j-1}) \frac{d_{kj}}{n_j^2}
#'   \Big],}{var F_k(t) = sum_(t_j <= t) [(F_k(t) - F_k(t_j))^2 d_j /
#'   (n_j (n_j - d_j)) + S(t_(j-1))^2 d_kj (n_j - d_kj) / n_j^3 - 2
#'   (F_k(t) - F_k(t_j)) S(t_(j-1)) d_kj / n_j^2],}
#' which is the variance `survival::survfit()` reports for its
#' multi-state estimate (the first term is 0 where \eqn{n_j = d_j}).
#' `cmprsk::cuminc()` gives the same estimate with another variance
#' estimator (Aalen's), which differs a little in small samples. The
#' interval is on the log(-log) scale, \eqn{\hat F^{\exp(\pm z\,
#' \mathrm{se} / (\hat F \log \hat F))}}{F^exp(+/- z se / (F log F))},
#' and is `NA` where the estimate is 0 or 1.
#'
#' Gray's test of cause \eqn{k} between groups compares the hazards of
#' the subdistribution, \eqn{d\hat F_k / (1 - \hat F_k)}{dF_k / (1 -
#' F_k)}. With, in group \eqn{g} at time \eqn{t},
#' \eqn{h_g = n_g / \hat S_g(t-)}{h_g = n_g / S_g(t-)} and
#' \eqn{R_g = h_g \{1 - \hat F_{kg}(t-)\}}{R_g = h_g (1 - F_kg(t-))},
#' the score of group \eqn{g} is
#' \deqn{z_g = \sum_t \Big(d_{kg}(t) - R_g(t) \frac{\sum_l d_{kl}(t)}{
#'   \sum_l R_l(t)}\Big),}{z_g = sum_t (d_kg(t) - R_g(t) sum_l d_kl(t) /
#'   sum_l R_l(t)),}
#' the observed endings of cause \eqn{k} less those expected were the
#' subdistribution hazard common (weight 1, Gray's \eqn{\rho = 0}). Its
#' variance follows Gray's martingale representation, in which the
#' endings from the other causes enter because they change who is still
#' counted at risk; it is computed as `cmprsk::cuminc()` computes it,
#' corrections for tied times included, and the statistic \eqn{z^\top
#' V^{-1} z}{z' V^-1 z} over all groups but one is referred to the
#' chi-square distribution on the number of groups less one degrees of
#' freedom. Without competing endings or censoring the score is that of
#' the log-rank test.
#'
#' The cumulative incidence describes what happened, the cause-specific
#' hazard how fast: a group may have a lower incidence of one ending
#' only because another ending removes its members sooner. For the
#' cause-specific hazards fit [coxreg()] with the other causes as
#' censored. Regression on the subdistribution hazard (Fine and Gray
#' 1999) is not offered. Censoring is taken as unrelated to every
#' ending. `w` are counts: a row of weight 3 stands for three identical
#' records, and the result is that of the repeated rows. Missing values
#' are refused.
#'
#' @param time The time to the ending or to the end of observation:
#'   finite numbers from 0, none missing.
#' @param cause How each time ended: labels (numbers, text or a factor),
#'   `cens` where observation stopped before any ending; at least one
#'   ending.
#' @param grp `NULL`, or the group of each time: labels.
#' @param cens The label of a censored time in `cause` (`"Pending"`,
#'   `"open"`): one value.
#' @param w `NULL` or the number of records each row stands for:
#'   positive numbers.
#' @param level The confidence level: one number strictly between 0 and
#'   1.
#' @return An object of class `cmprk`, a list: `cif`, one row per group,
#'   cause and distinct time of the group (`grp`, `cause`, `time`,
#'   `nrisk`, `nevent`, `cif`, `se`, `lo`, `hi`); `tot`, one row per
#'   group and cause (`grp`, `cause`, `n`, `events`, `cif`, the incidence
#'   at the group's last time); `test`, `NULL` for one group, otherwise
#'   one row per cause (`cause`, `stat`, `df`, `p`; `stat` is `NA` when
#'   the variance is singular); `n`, the times; and `level`.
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
#' @seealso [kmrec()] for one kind of ending, [coxreg()] for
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

#' @export
plot.cmprk <- function(x, stack = FALSE, ..., main = NULL, col = NULL,
                       pal = NULL) {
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
  tie <- ifelse(D1 > 1, ifelse(m > 1, pmax(m - D1, 0) / (m - 1), 0), 1)
  list(
    b1 = ifelse(Sp > 0, 1 - (1 - F0) / Sp, 0),
    w1 = ifelse(ok, dF / h, 0) * tie,
    w2 = ifelse(ok & y > dd, (1 - F0)^2 * d2 / pmax(y - dd, 1)^2, 0) *
      (y - d2) / pmax(y - 1, 1)
  )
}
