#' A lock-box hold-out by decision-maker and time, and a random split
#'
#' Kleinberg et al. (2018, II.B, Figure I) kept a "lock-box" of cases that
#' no analysis touched until the final draft: every case of a random set
#' of judges, a random set of the other cases, and every case of the last
#' six months; the rest was split at random into training (40%),
#' imputation (40%) and test (20%) sets. `lckbox()` gives each case its
#' part by the same scheme, reproducibly from a seed; the clusters can be
#' any decision-makers, courts or areas.
#'
#' @section Definition:
#' Cases \eqn{i = 1, \dots, n}{i = 1..n}, clusters \eqn{c_i} (`clus`, \eqn{G}
#' distinct labels), times \eqn{t_i}. With \eqn{h_c} and \eqn{h_k} the
#' shares `hold["clus"]` and `hold["case"]` and \eqn{[z] = \lfloor z +
#' 1/2 \rfloor}{[z] = floor(z + 1/2)}:
#' 1. \eqn{[h_c G]} clusters are drawn at random without replacement; all
#'    their cases go to the lock-box;
#' 2. every case with \eqn{t_i >} `after` goes to the lock-box;
#' 3. of the \eqn{m} cases left, \eqn{[h_k m]} drawn at random without
#'    replacement go to the lock-box (the share is of the cases left, not
#'    of all);
#' 4. the \eqn{r} cases left are dealt in random order into the parts:
#'    part \eqn{j} with share \eqn{\pi_j}{p_j} (the shares scaled to sum
#'    to 1) gets \eqn{\lfloor \pi_j r \rfloor}{floor(p_j r)} cases, and the
#'    \eqn{r - \sum_j \lfloor \pi_j r \rfloor}{r - sum_j floor(p_j r)} left
#'    over go one each to the parts with the largest fractional parts
#'    \eqn{\pi_j r - \lfloor \pi_j r \rfloor}{p_j r - floor(p_j r)} (ties
#'    to the earlier part), so every size is within one case of
#'    \eqn{\pi_j r}{p_j r}.
#'
#' @section Randomness:
#' One draw `u = cunif(G + 2 n, seed)`: the clusters, in sorted label
#' order, take `u[1:G]` and those with the smallest values are held; case
#' \eqn{i} takes `u[G + i]` for step 3 (the smallest held) and
#' `u[G + n + i]` for step 4 (dealt in ascending order). The command
#' line and Python give the same parts for the same seed.
#'
#' @section What is not done:
#' No stratification of the random parts (see [strsmp()]); the split
#' guards against fitting to the data that judge a model, not against a
#' model that does not transfer to other times or places.
#'
#' @section Edge cases:
#' A missing cluster label puts a case in no cluster (it can still be held
#' by time or at random); a missing time is never after `after`. With no
#' `clus`, no `time` or a zero share, that step is skipped; `time` and
#' `after` are given together or not at all.
#'
#' @section Algorithm:
#' The four steps of the definition, in order, with the uniforms of the
#' randomness section; \eqn{O(n \log n)}{O(n log n)} for the sorts.
#'
#' @section Assumptions:
#' None: the split is a design. The lock-box guards the evaluation only if
#' no one looks at it before the final analysis.
#'
#' @param n `NULL` (the default: the length of `clus` or `time`), or the number
#'   of
#'   cases: a whole number from 1.
#' @param clus `NULL` (the default) for no clusters, or the cluster of
#'   each case: labels.
#' @param time `NULL` (the default) for no times, or the time of each
#'   case: numbers or dates.
#' @param after `NULL` (the default, only without `time`), or one time of
#'   the class of `time`: cases after it are held.
#' @param hold The shares held: a named vector with `clus` and `case`
#'   (either may be left out, 0), each from 0 to 1.
#'   Default `c(clus = 0.1, case = 0.1)`.
#' @param parts The parts of the rest and their shares: a named vector of
#'   positive numbers, distinct names other than `"lock"`.
#'   Default `c(train = 0.4, imp = 0.4, test = 0.2)`.
#' @param seed The seed: a whole number from 0 to 2147483647. Default
#'   `1`.
#' @return A list of class `lckbox`: `part`, the part of each case
#'   (`"lock"` or a name of `parts`); `tab`, a data frame (`part`, `n`);
#'   `held`, the clusters held; `seed`.
#' @references Kleinberg, J., Lakkaraju, H., Leskovec, J., Ludwig, J. and
#'   Mullainathan, S. (2018). Human decisions and machine predictions.
#'   *The Quarterly Journal of Economics*, 133(1), 237-293.
#'   \doi{10.1093/qje/qjx032}
#' @seealso [strsmp()], [suplrn()], [rernkr()].
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' j <- rep(paste0("j", 1:20), each = 25)
#' day <- rep(1:25, 20)
#' r <- lckbox(clus = j, time = day, after = 22, seed = 4)
#' r$tab
#' r$held
#' @export
lckbox <- function(n = NULL, clus = NULL, time = NULL, after = NULL,
                   hold = c(clus = 0.1, case = 0.1),
                   parts = c(train = 0.4, imp = 0.4, test = 0.2), seed = 1) {
  fn <- "lckbox"
  n <- .j2nn(n, clus, time, fn)
  cl <- if (!is.null(clus)) .j2l(clus, "clus", fn, n)
  tt <- .j2time(time, after, fn, n)
  h <- .j2hold(hold, fn)
  parts <- .j2parts(parts, fn)
  seed <- .cknum(seed, "seed", fn, min = 0, max = .Machine$integer.max,
                 whole = TRUE)
  lev <- if (!is.null(cl)) sort(unique(cl[!is.na(cl)]), method = "radix") else
    character(0)
  ng <- length(lev)
  u <- cunif(ng + 2 * n, seed)
  lock <- tt
  held <- lev[order(u[seq_len(ng)])][seq_len(floor(h[["clus"]] * ng + 0.5))]
  if (length(held)) lock <- lock | (!is.na(cl) & cl %in% held)
  left <- which(!lock)
  kc <- floor(h[["case"]] * length(left) + 0.5)
  lock[left[order(u[ng + left])][seq_len(kc)]] <- TRUE
  rest <- which(!lock)
  sz <- .j2size(parts, length(rest))
  part <- rep("lock", n)
  part[rest[order(u[ng + n + rest])]] <- rep(names(parts), sz)
  tab <- data.frame(part = c("lock", names(parts)),
                    n = c(sum(lock), sz), row.names = NULL)
  structure(list(part = part, tab = tab, held = sort(held, method = "radix"),
                 seed = seed), class = "lckbox")
}

#' @export
print.lckbox <- function(x, ...) {
  cat("lckbox:", length(x[["part"]]), "cases;", length(x[["held"]]),
      "clusters held\n")
  print(x[["tab"]], row.names = FALSE)
  invisible(x)
}

#' The number of cases from n, clus or time.
#' @noRd
.j2nn <- function(n, clus, time, fn) {
  m <- c(if (!is.null(clus)) length(clus), if (!is.null(time)) length(time))
  if (is.null(n)) {
    if (!length(m)) .ckstop(fn, "`n`, `clus` or `time` must be given")
    n <- m[[1L]]
  }
  n <- .cknum(n, "n", fn, min = 1, max = 2^31 - 1, whole = TRUE)
  if (any(m != n)) {
    .ckstop(fn, "`clus` and `time` must have one value per case, %d", n)
  }
  n
}

#' Whether each case is after `after` (FALSE without time or after).
#' @noRd
.j2time <- function(time, after, fn, n) {
  if (is.null(time) || is.null(after)) {
    if (xor(is.null(time), is.null(after))) {
      .ckstop(fn, "`time` and `after` must be given together")
    }
    return(rep(FALSE, n))
  }
  dt <- inherits(time, c("Date", "POSIXct"))
  ok <- (is.numeric(time) || dt) && is.null(dim(time)) &&
    length(after) == 1L && !is.na(after) &&
    (if (dt) identical(class(time), class(after)) else is.numeric(after))
  if (!ok) {
    .ckstop(fn, "`time` must be numbers or dates and `after` one of the same")
  }
  !is.na(time) & as.numeric(time) > as.numeric(after)
}

#' The shares held, clus and case, each from 0 to 1.
#' @noRd
.j2hold <- function(hold, fn) {
  nm <- names(hold)
  ok <- is.numeric(hold) && !is.null(nm) && all(nm %in% c("clus", "case")) &&
    !anyDuplicated(nm) && !anyNA(hold) && all(hold >= 0 & hold <= 1)
  if (!ok) {
    .ckstop(fn, "`hold` must be shares from 0 to 1 named `clus` and `case`")
  }
  h <- c(clus = 0, case = 0)
  h[nm] <- hold
  h
}

#' The parts and their shares scaled to 1.
#' @noRd
.j2parts <- function(parts, fn) {
  nm <- names(parts)
  ok <- is.numeric(parts) && length(parts) >= 1L && !is.null(nm) &&
    !anyNA(nm) && all(nzchar(nm)) && !anyDuplicated(nm) &&
    !("lock" %in% nm) && all(is.finite(parts)) && all(parts > 0)
  if (!ok) {
    .ckstop(fn, paste("`parts` must be positive shares with distinct names",
                      "other than \"lock\""))
  }
  .cktxt(nm, "parts", fn)
  parts / sum(parts)
}

#' Sizes by largest remainder: floor(p r), the rest one each to the
#' largest fractional parts (ties to the earlier).
#' @noRd
.j2size <- function(p, r) {
  e <- p * r
  s <- floor(e + 1e-9)
  k <- r - sum(s)
  if (k > 0) {
    o <- order(-(e - s), seq_along(e))
    s[o[seq_len(k)]] <- s[o[seq_len(k)]] + 1
  }
  as.numeric(s)
}
