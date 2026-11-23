# Risk-assessment family (rsk): the ROC points of each group, their
# convex hull, and the cost-optimal randomised rules under equal
# opportunity and equalised odds (Hardt, Price and Srebro 2016), used by
# eqthr() and fairfr().

#' The ROC points of a group's path p (vertex j flags the j highest
#' distinct scores): cut, fp, tp (counts) and the indices of the upper
#' and lower hull, left to right, by the monotone chain on the counts.
#' @noRd
.rkroc <- function(p) {
  m <- length(p$u)
  cut <- c(p$u, -Inf)
  x <- p$fp
  y <- p$tp
  ch <- function(sgn) {
    h <- integer(0)
    for (k in seq_along(x)) {
      while (length(h) >= 2L) {
        a <- h[length(h) - 1L]
        b <- h[length(h)]
        cr <- (x[b] - x[a]) * (y[k] - y[a]) - (y[b] - y[a]) * (x[k] - x[a])
        if (sgn * cr >= 0) h <- h[-length(h)] else break
      }
      h <- c(h, k)
    }
    h
  }
  list(cut = cut[seq_len(m + 1L)], fp = x, tp = y, up = ch(1), lo = ch(-1),
       nn = p$nn, np = p$np)
}

#' The point of a hull chain (indices h, upper when up) at false positive
#' count f: the rules used and their weights. At a vertex abscissa, the
#' vertex of largest (upper) or least (lower) true positive count.
#' @noRd
.rkhat <- function(r, h, f, up) {
  x <- r$fp[h]
  y <- r$tp[h]
  at <- which(x == f)
  if (length(at)) {
    k <- at[if (up) which.max(y[at]) else which.min(y[at])]
    return(list(i = h[k], w = 1, t = y[k]))
  }
  k <- max(which(x < f))
  a <- (f - x[k]) / (x[k + 1L] - x[k])
  list(i = h[c(k, k + 1L)], w = c(1 - a, a),
       t = y[k] + a * (y[k + 1L] - y[k]))
}

#' The least false positive count on a group's upper hull at true
#' positive count t: the rules and weights.
#' @noRd
.rkhinv <- function(r, t) {
  h <- r$up
  x <- r$fp[h]
  y <- r$tp[h]
  k <- which(y >= t)[1L]
  if (y[k] == t || k == 1L) {
    return(list(i = h[k], w = 1, f = x[k]))
  }
  a <- (t - y[k - 1L]) / (y[k] - y[k - 1L])
  list(i = h[c(k - 1L, k)], w = c(1 - a, a),
       f = x[k - 1L] + a * (x[k] - x[k - 1L]))
}

#' Cost-optimal rules under equal opportunity ("opp": a common true
#' positive rate) or equalised odds ("odds": common true and false
#' positive rates) over the convex hulls of the groups' ROC points, with
#' cost FP + ratio FN. Returns the common rates and, by group, the rules
#' (indices into the group's points) and their weights.
#' @noRd
.rkhpp <- function(rs, crit, ratio) {
  nn <- vapply(rs, `[[`, 0, "nn")
  np <- vapply(rs, `[[`, 0, "np")
  if (crit == "opp") {
    cand <- sort(unique(unlist(lapply(rs, function(r) r$tp[r$up] / r$np))))
    cst <- vapply(cand, function(t) {
      sum(vapply(rs, function(r) .rkhinv(r, .rkrk(t * r$np, r$np))$f, 0)) +
        ratio * sum(np) * (1 - t)
    }, 0)
    t <- cand[.rkfirst(cst)]
    mix <- lapply(rs, function(r) .rkhinv(r, .rkrk(t * r$np, r$np)))
    return(list(f = NaN, t = t, mix = mix))
  }
  # equalised odds: U(f) = min over groups of the upper hulls; the cost
  # N f - ratio P U(f) is convex in f with breaks at the vertices and the
  # crossings of two groups' hulls
  seg <- lapply(rs, function(r) {
    list(x = r$fp[r$up] / r$nn, y = r$tp[r$up] / r$np)
  })
  cand <- c(0, 1, unlist(lapply(seg, `[[`, "x")), .rkcross(seg))
  cand <- sort(unique(cand[cand >= 0 & cand <= 1]))
  uf <- function(f) {
    min(vapply(rs, function(r) {
      .rkhat(r, r$up, .rkrk(f * r$nn, r$nn), TRUE)$t / r$np
    }, 0))
  }
  u <- vapply(cand, uf, 0)
  f <- cand[.rkfirst(sum(nn) * cand - ratio * sum(np) * u)]
  t <- uf(f)
  mix <- lapply(rs, function(r) {
    a <- .rkhat(r, r$up, .rkrk(f * r$nn, r$nn), TRUE)
    if (abs(a$t - t * r$np) <= 1e-9 * max(1, r$np)) {
      return(a)
    }
    b <- .rkhat(r, r$lo, .rkrk(f * r$nn, r$nn), FALSE)
    al <- (t * r$np - b$t) / (a$t - b$t)
    list(i = c(a$i, b$i), w = c(al * a$w, (1 - al) * b$w))
  })
  list(f = f, t = t, mix = mix)
}

#' The first index of the least value, ties within 1e-12 relative.
#' @noRd
.rkfirst <- function(v) {
  which(v <= min(v) + 1e-12 * max(1, abs(min(v))))[1L]
}

#' The abscissae where segments of two different groups' upper hulls
#' cross.
#' @noRd
.rkcross <- function(seg) {
  out <- numeric(0)
  g <- length(seg)
  for (a in seq_len(g - 1L)) {
    for (b in seq.int(a + 1L, length.out = g - a)) {
      s1 <- seg[[a]]
      s2 <- seg[[b]]
      for (i in seq_len(length(s1$x) - 1L)) {
        for (j in seq_len(length(s2$x) - 1L)) {
          out <- c(out, .rkx2(s1$x[i + 0:1], s1$y[i + 0:1], s2$x[j + 0:1],
                              s2$y[j + 0:1]))
        }
      }
    }
  }
  out
}

#' The abscissa where two segments (non-vertical) cross, if inside both.
#' @noRd
.rkx2 <- function(x1, y1, x2, y2) {
  if (x1[2L] == x1[1L] || x2[2L] == x2[1L]) {
    return(numeric(0))
  }
  m1 <- (y1[2L] - y1[1L]) / (x1[2L] - x1[1L])
  m2 <- (y2[2L] - y2[1L]) / (x2[2L] - x2[1L])
  if (m1 == m2) {
    return(numeric(0))
  }
  x <- ((y2[1L] - m2 * x2[1L]) - (y1[1L] - m1 * x1[1L])) / (m1 - m2)
  lo <- max(x1[1L], x2[1L])
  hi <- min(x1[2L], x2[2L])
  if (x >= lo && x <= hi) x else numeric(0)
}

#' The mixed rules of each group as a data frame (duplicates merged,
#' zero weights dropped) and each case's probability of being flagged.
#' @noRd
.rkmix <- function(rs, mix, ix, s, lev) {
  p <- numeric(length(s))
  rows <- vector("list", length(rs))
  for (k in seq_along(rs)) {
    r <- rs[[k]]
    w <- tapply(mix[[k]]$w, mix[[k]]$i, sum)
    i <- as.integer(names(w))
    keep <- w > 0
    i <- i[keep]
    w <- as.vector(w[keep])
    p[ix[[k]]] <- vapply(s[ix[[k]]], function(v) sum(w * (v > r$cut[i])), 0)
    rows[[k]] <- data.frame(group = lev[k], cut = r$cut[i], w = w,
                            fpr = r$fp[i] / r$nn, tpr = r$tp[i] / r$np,
                            stringsAsFactors = FALSE)
  }
  list(mix = do.call(rbind, rows), p = p)
}

#' The ROC points of every group as a data frame, with their hull flags.
#' @noRd
.rkrocdf <- function(rs, lev) {
  do.call(rbind, lapply(seq_along(rs), function(k) {
    r <- rs[[k]]
    j <- seq_along(r$fp)
    data.frame(group = lev[k], cut = r$cut, fpr = r$fp / r$nn,
               tpr = r$tp / r$np, up = j %in% r$up, low = j %in% r$lo,
               stringsAsFactors = FALSE)
  }))
}

#' The least cost FP + ratio FN of each group on its own (a vertex of its
#' path), summed.
#' @noRd
.rkunc <- function(rs, ratio) {
  sum(vapply(rs, function(r) min(r$fp + ratio * (r$np - r$tp)), 0))
}
