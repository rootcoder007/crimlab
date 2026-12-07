# Unequal-probability samples without replacement: systematic, ordered
# pivotal, local pivotal (spatially balanced) and cube (balanced) designs
# (Brus 2022, ch. 8-9). The command line and the other languages compute
# the same in C++ (cli/jw6b.inc), from the same uniforms.

#' Probability-proportional-to-size, balanced and spread samples
#'
#' Draws a sample of fixed size `n` without replacement from a frame of
#' \eqn{N} units (addresses, street segments, grid cells, police beats)
#' with inclusion probabilities proportional to a measure of size, from a
#' seed, so that the same seed gives the same rows in R and on the
#' command line. `"sys"` is systematic sampling in frame order,
#' `"pivot"` the ordered pivotal method, `"lpm"` the local pivotal method,
#' which spreads the sample over the space of `x` (coordinates), and
#' `"cube"` the cube method, which balances the sample on the totals of
#' the columns of `x`. The weights \eqn{1/\pi_k}{1 / pi_k} go to
#' [svymx()] or [svyrat()].
#'
#' @section Inclusion probabilities:
#' With sizes \eqn{a_k \ge 0}{a_k >= 0}, \eqn{\pi_k = n a_k / \sum_j
#' a_j}{pi_k = n a_k / sum a}; a unit with \eqn{\pi_k \ge 1}{pi_k >= 1} is
#' taken with certainty (\eqn{\pi_k = 1}{pi_k = 1}) and the rest recomputed as
#' \eqn{\pi_k = (n - n_c) a_k / \sum_{j \notin C} a_j}{pi_k = (n - n_c) a_k
#' / sum over the others of a}, until no \eqn{\pi_k}{pi_k} exceeds 1 (as
#' `sampling::inclusionprobabilities()`); \eqn{\sum_k \pi_k = n}{sum pi =
#' n}. Units of size 0 are never drawn.
#'
#' @section Designs:
#' Uniforms \eqn{u_1, u_2, \dots}{u_1, u_2, ...} come from the package's
#' generator ([cunif()], from `seed`), \eqn{2N + 1} of them, used in order.
#' \describe{
#'   \item{`"sys"`}{\eqn{C_k = \sum_{j \le k} \pi_j}{C_k = sum_{j <= k}
#'     pi_j}; unit \eqn{k} is drawn when an integer \eqn{i} has \eqn{C_{k-1}
#'     \le u_1 + i < C_k}{C_{k-1} <= u_1 + i < C_k}, i.e. \eqn{\lceil C_k -
#'     u_1 \rceil - \lceil C_{k-1} - u_1 \rceil = 1}{ceiling(C_k - u_1) -
#'     ceiling(C_{k-1} - u_1) = 1} (Madow 1949). Its joint inclusion
#'     probabilities depend on the frame order; many are 0, so no unbiased
#'     variance estimator exists.}
#'   \item{`"pivot"`}{the ordered pivotal method (Deville and Tillé 1998;
#'     Chauvet 2012): units with \eqn{0 < \pi < 1}{0 < pi < 1} in frame
#'     order; the current unit \eqn{a} meets the next \eqn{b} in a duel,
#'     with \eqn{s = \pi_a + \pi_b}{s = pi_a + pi_b} and the next uniform
#'     \eqn{u}: if \eqn{s < 1}, \eqn{(\pi_a, \pi_b) \to (s, 0)}{(pi_a,
#'     pi_b) -> (s, 0)} when \eqn{u < \pi_a / s}{u < pi_a / s}, else
#'     \eqn{(0, s)}; if \eqn{s \ge 1}{s >= 1}, \eqn{(1, s - 1)} when \eqn{u <
#'     (1 - \pi_b)/(2 - s)}{u < (1 - pi_b) / (2 - s)}, else \eqn{(s - 1, 1)}.
#'     The unit left fractional meets the next. Each duel keeps
#'     \eqn{E[\pi]}{E[pi]} and the sum, so the inclusion probabilities are kept
#'     and the size is \eqn{n}.}
#'   \item{`"lpm"`}{the local pivotal method 2 (Grafström, Lundström and
#'     Schelin 2012): while two or more units are undecided, \eqn{a} is the
#'     undecided unit at position \eqn{\lfloor u m \rfloor + 1}{floor(u m)
#'     + 1} among the \eqn{m} undecided in frame order, \eqn{b} its nearest
#'     undecided neighbour in squared Euclidean distance on the rows of `x`
#'     (the first in frame order on a tie), and they duel as above with the
#'     next uniform. Neighbours compete for inclusion, so the sample is
#'     spread over `x`. `x` is used as given: put coordinates on one scale
#'     first. \eqn{O(N^2)} distance evaluations in all.}
#'   \item{`"cube"`}{the cube method (Deville and Tillé 2004), flight and
#'     landing by suppression of variables. With \eqn{z_k = (\pi_k, x_k) /
#'     \pi_k^{(0)}}{z_k = (pi_k, x_k) / pi_k(0)} (\eqn{p} constraints, the
#'     first the sample size), each step takes the first \eqn{q + 1}
#'     undecided units \eqn{S} in frame order (\eqn{q = p}, or the number
#'     undecided less one when that is smaller, the last columns of `x`
#'     dropped first), a vector \eqn{v \ne 0}{v != 0} with \eqn{\sum_{k \in S}
#'     v_k
#'     z_{kl} = 0}{sum_S v_k z_kl = 0} for the \eqn{q} constraints kept (the
#'     null space by Gaussian elimination with partial pivoting; the first
#'     free column set to 1), \eqn{\lambda_1 = \max\{\lambda: 0 \le \pi +
#'     \lambda v \le 1\}}{lambda1 = max lambda keeping 0 <= pi + lambda v <=
#'     1} and \eqn{\lambda_2}{lambda2} the same for \eqn{-v}, and moves
#'     \eqn{\pi \to \pi + \lambda_1 v}{pi -> pi + lambda1 v} with
#'     probability \eqn{\lambda_2 / (\lambda_1 + \lambda_2)}{lambda2 /
#'     (lambda1 + lambda2)} (when \eqn{u <} that), else \eqn{\pi - \lambda_2
#'     v}{pi - lambda2 v}: a martingale, so \eqn{E[I_k] = \pi_k}{E I_k =
#'     pi_k}; every step makes at least one unit 0 or 1. The
#'     Horvitz-Thompson estimates of the totals of `x` equal the true
#'     totals exactly while all constraints are kept and nearly after
#'     landing (`bal`).}
#' }
#' Values within \eqn{10^{-9}}{1e-9} of 0 or 1 are set to 0 or 1 after
#' each move; a unit still fractional at the end (from rounding) is drawn
#' when the next uniform is below its value.
#'
#' @section Assumptions:
#' Each design is a probability sample with the \eqn{\pi_k}{pi_k} above, so the
#' Horvitz-Thompson estimator \eqn{\sum_{k \in s} y_k / \pi_k}{sum over the
#' sample of y / pi} is unbiased for the total of any variable. Variance
#' estimation for these designs needs joint inclusion probabilities, which
#' are not given here; [svymx()] with the weights and no `psu` treats the
#' sample as drawn with replacement (conservative for these designs;
#' Brus 2022, sections 8.2 and 9.1, discusses local-mean estimators for
#' spread samples, which are not computed).
#'
#' Errors: `size` not finite numbers from 0 with at least `n` positive;
#' `n` not a whole number from 1; `method` not one of the four; `x`
#' missing for `"lpm"` or `"cube"`, given for `"sys"` or `"pivot"`, or not
#' a finite numeric matrix with one row per unit; `seed` not a whole number
#' from 0 to 2147483647.
#'
#' @param size The measure of size of each unit of the frame: numbers from
#'   0 (all equal for equal probabilities).
#' @param n The sample size: one whole number from 1.
#' @param method `"sys"` (the default), `"pivot"`, `"lpm"` or `"cube"`.
#' @param x `NULL`, or for `"lpm"` the coordinates and for `"cube"` the
#'   balancing variables: a numeric matrix (or data frame, or vector) with
#'   one row per unit.
#' @inheritParams strsmp
#' @return An object of class `ppssmp`, a list: `pik`, a data frame with a
#'   row per unit of the frame (`row`, `size`, `pik`); `draw`, a data frame
#'   with a row per drawn unit in frame order (`row`, `pik`, `w` = 1 /
#'   `pik`); `bal`, for `"lpm"` and `"cube"`, a data frame (`var`, `tot`
#'   the population total, `ht` its Horvitz-Thompson estimate from the
#'   sample, `rel` = `ht / tot - 1`) whose first row is the sample size
#'   (`pik` itself), else `NULL`; `x`, as given (a matrix, or `NULL`);
#'   `n`, `method` and `seed`.
#' @references
#'   Brus, D. J. (2022). *Spatial Sampling with R*. Chapman and Hall/CRC,
#'   Boca Raton. Chapter 8, Sampling with probabilities proportional to
#'   size; chapter 9, Balanced and well-spread sampling.
#'
#'   Madow, W. G. (1949). On the theory of systematic sampling, II. *The
#'   Annals of Mathematical Statistics*, 20(3), 333-354.
#'   \doi{10.1214/aoms/1177729988}
#'
#'   Deville, J.-C. and Tillé, Y. (1998). Unequal probability sampling
#'   without replacement through a splitting method. *Biometrika*, 85(1),
#'   89-101. \doi{10.1093/biomet/85.1.89}
#'
#'   Deville, J.-C. and Tillé, Y. (2004). Efficient balanced sampling: the
#'   cube method. *Biometrika*, 91(4), 893-912.
#'   \doi{10.1093/biomet/91.4.893}
#'
#'   Grafström, A., Lundström, N. L. P. and Schelin, L. (2012). Spatially
#'   balanced sampling through the pivotal method. *Biometrics*, 68(2),
#'   514-520. \doi{10.1111/j.1541-0420.2011.01699.x}
#'
#'   Chauvet, G. (2012). On a characterization of ordered pivotal sampling.
#'   *Bernoulli*, 18(4), 1320-1340. \doi{10.3150/11-BEJ380}
#'
#'   Lohr, S. L. (2010). *Sampling: Design and Analysis*, 2nd ed.
#'   Brooks/Cole, Boston. Chapter 6.
#' @seealso [strsmp()], [clssmp()] (systematic pps of clusters), [svymx()]
#'   and [svyrat()] for the estimates.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(1)
#' fr <- data.frame(e = runif(200), n = runif(200), calls = rpois(200, 20) + 1)
#' s <- ppssmp(fr$calls, 20, seed = 3)
#' head(s$draw)
#' # spread over the map, and balanced on the calls and the coordinates
#' ppssmp(fr$calls, 20, "lpm", x = fr[, c("e", "n")], seed = 3)$bal
#' ppssmp(fr$calls, 20, "cube", x = fr[, c("calls", "e")], seed = 3)$bal
#' try(ppssmp(fr$calls, 20, "lpm", seed = 3))
#' @export
ppssmp <- function(size, n, method = c("sys", "pivot", "lpm", "cube"),
                   x = NULL, seed = NULL) {
  fn <- "ppssmp"
  method <- .ckmarg("method", fn)
  size <- .cknum(size, "size", fn, scalar = FALSE, min = 0)
  n <- .cknum(n, "n", fn, min = 1, whole = TRUE)
  big <- length(size)
  if (sum(size > 0) < n) {
    .ckstop(fn, "`size` must have at least %g positive values, `n`", n)
  }
  sp <- method %in% c("lpm", "cube")
  if (sp && is.null(x)) .ckstop(fn, "`x` is needed for method \"%s\"", method)
  if (!sp && !is.null(x)) .ckstop(fn, "`x` is only for \"lpm\" and \"cube\"")
  if (sp) x <- .ppx(x, big, fn)
  seed <- .xpseed(seed, fn)
  pik <- .pppik(size, n)
  u <- cunif(2 * big + 1, seed)
  s <- switch(method,
    sys = .ppsys(pik, u[1L]),
    pivot = .pppiv(pik, u),
    lpm = .pplpm(pik, x, u),
    cube = .ppcube(pik, x, u)
  )
  row <- which(s)
  bal <- NULL
  if (sp) {
    z <- cbind(pik = pik, x)
    tot <- colSums(z)
    ht <- colSums(z[row, , drop = FALSE] / pik[row])
    bal <- data.frame(var = colnames(z), tot = tot, ht = ht,
                      rel = ht / tot - 1, row.names = NULL,
                      stringsAsFactors = FALSE)
  }
  structure(list(pik = data.frame(row = seq_len(big), size = size, pik = pik),
                 draw = data.frame(row = row, pik = pik[row],
                                   w = 1 / pik[row]),
                 bal = bal, x = x, n = n, method = method, seed = seed),
            class = "ppssmp")
}

#' @export
print.ppssmp <- function(x, ...) {
  cat("ppssmp: ", nrow(x$draw), " of ", nrow(x$pik), " units, method ",
      x$method, ", seed ", x$seed, "\n", sep = "")
  print(utils::head(x$draw, 10L), row.names = FALSE)
  if (!is.null(x$bal)) print(x$bal, row.names = FALSE)
  invisible(x)
}

#' @export
plot.ppssmp <- function(x, ..., main = NULL, col = NULL, pal = NULL) {
  .pck(x, "ppssmp", c("pik", "draw"))
  cl <- .pcols(2L, col, pal)
  op <- .ppar()
  on.exit(graphics::par(op), add = TRUE)
  k <- x$draw$row
  if (!is.null(x$x) && ncol(x$x) >= 2L) {
    a <- x$x[, 1L]
    b <- x$x[, 2L]
    .pfrm(range(a), range(b), "", colnames(x$x)[1L], colnames(x$x)[2L], ...)
    graphics::points(a, b, pch = 1, col = "#969696")
    graphics::points(a[k], b[k], pch = 19, col = cl[1L])
    mn <- "Frame (circles) and the sample (dots)"
  } else {
    p <- x$pik
    .pfrm(range(p$row), c(0, 1), "", "Unit (frame order)",
          "Inclusion probability", ...)
    graphics::segments(p$row, 0, p$row, p$pik, col = "#969696")
    graphics::points(p$row[k], p$pik[k], pch = 19, col = cl[1L])
    mn <- "Inclusion probabilities; drawn units marked"
  }
  graphics::title(main = .pmain(main, mn), font.main = 2, cex.main = 1.05)
  invisible(x$draw)
}

#' x as a finite numeric matrix with N rows and column names
#' @noRd
.ppx <- function(x, big, fn) {
  if (is.data.frame(x)) x <- as.matrix(x)
  if (is.null(dim(x)) && is.numeric(x)) x <- matrix(x, ncol = 1L)
  if (!is.matrix(x) || !is.numeric(x) || nrow(x) != big || !ncol(x) ||
        !all(is.finite(x))) {
    .ckstop(fn, paste("`x` must be a finite numeric matrix with one row per",
                      "unit, %d"), big)
  }
  storage.mode(x) <- "double"
  nm <- colnames(x)
  if (is.null(nm)) nm <- rep("", ncol(x))
  nm[!nzchar(nm)] <- paste0("x", which(!nzchar(nm)))
  colnames(x) <- nm
  x
}

#' inclusion probabilities proportional to size, certainties capped at 1
#' @noRd
.pppik <- function(a, n) {
  ct <- rep(FALSE, length(a))
  repeat {
    r <- !ct & a > 0
    p <- (n - sum(ct)) * a[r] / sum(a[r])
    if (!any(p >= 1)) break
    ct[which(r)[p >= 1]] <- TRUE
  }
  pik <- numeric(length(a))
  pik[ct] <- 1
  pik[r] <- p
  pik
}

#' systematic pps in frame order
#' @noRd
.ppsys <- function(pik, u) {
  diff(ceiling(c(0, cumsum(pik)) - u)) == 1
}

#' snap values near 0 or 1
#' @noRd
.ppsnap <- function(p) {
  p[p < 1e-9] <- 0
  p[p > 1 - 1e-9] <- 1
  p
}

#' one duel of the pivotal method: the new values of a and b
#' @noRd
.ppduel <- function(a, b, u) {
  s <- a + b
  if (s < 1) {
    if (u < a / s) c(s, 0) else c(0, s)
  } else {
    if (u < (1 - b) / (2 - s)) c(1, s - 1) else c(s - 1, 1)
  }
}

#' the selection indicator at the end: fractional units by a uniform
#' @noRd
.ppend <- function(p, u, k) {
  f <- which(p > 0 & p < 1)
  for (i in f) {
    p[i] <- if (u[k] < p[i]) 1 else 0
    k <- k + 1L
  }
  p == 1
}

#' the ordered pivotal method
#' @noRd
.pppiv <- function(pik, u) {
  p <- pik
  k <- 1L
  a <- 0L
  for (b in which(p > 0 & p < 1)) {
    if (a == 0L) {
      a <- b
      next
    }
    v <- .ppsnap(.ppduel(p[a], p[b], u[k]))
    k <- k + 1L
    p[c(a, b)] <- v
    a <- if (v[1L] > 0 && v[1L] < 1) {
      a
    } else if (v[2L] > 0 && v[2L] < 1) {
      b
    } else {
      0L
    }
  }
  .ppend(p, u, k)
}

#' the local pivotal method 2
#' @noRd
.pplpm <- function(pik, x, u) {
  p <- pik
  k <- 1L
  repeat {
    d <- which(p > 0 & p < 1)
    m <- length(d)
    if (m < 2L) break
    a <- d[floor(u[k] * m) + 1L]
    k <- k + 1L
    o <- d[d != a]
    dd <- colSums((t(x[o, , drop = FALSE]) - x[a, ])^2)
    b <- o[which.min(dd)]
    v <- .ppsnap(.ppduel(p[a], p[b], u[k]))
    k <- k + 1L
    p[c(a, b)] <- v
  }
  .ppend(p, u, k)
}

#' a non-zero vector v with b v = 0 (b: q by q + 1), Gaussian elimination
#' with partial pivoting, the first free column set to 1
#' @noRd
.ppnull <- function(b) {
  q <- nrow(b)
  m <- ncol(b)
  if (q == 0L) return(c(1, rep(0, m - 1L)))
  tol <- 1e-12 * max(1, max(abs(b)))
  piv <- integer()
  r <- 1L
  for (j in seq_len(m)) {
    if (r > q) break
    i <- r - 1L + which.max(abs(b[r:q, j]))
    if (abs(b[i, j]) <= tol) next
    if (i != r) b[c(i, r), ] <- b[c(r, i), ]
    b[r, ] <- b[r, ] / b[r, j]
    for (l in seq_len(q)) {
      if (l != r && b[l, j] != 0) b[l, ] <- b[l, ] - b[l, j] * b[r, ]
    }
    piv <- c(piv, j)
    r <- r + 1L
  }
  fr <- setdiff(seq_len(m), piv)[1L]
  v <- numeric(m)
  v[fr] <- 1
  for (t in seq_along(piv)) v[piv[t]] <- -b[t, fr]
  v
}

#' the cube method: flight, then landing by dropping the last constraints
#' @noRd
.ppcube <- function(pik, x, u) {
  z <- cbind(1, x / pik)
  z[pik == 0, ] <- 0
  p <- pik
  k <- 1L
  nc <- ncol(z)
  repeat {
    d <- which(p > 0 & p < 1)
    if (!length(d)) break
    q <- min(nc, length(d) - 1L)
    s <- d[seq_len(q + 1L)]
    v <- .ppnull(t(z[s, seq_len(q), drop = FALSE]))
    ps <- p[s]
    l1 <- min(((1 - ps) / v)[v > 0], (ps / -v)[v < 0], Inf)
    l2 <- min((ps / v)[v > 0], ((1 - ps) / -v)[v < 0], Inf)
    p[s] <- .ppsnap(if (u[k] < l2 / (l1 + l2)) ps + l1 * v else ps - l2 * v)
    k <- k + 1L
  }
  p == 1
}
