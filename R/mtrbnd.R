#' Bounds on sentence effects under monotone response and selection
#'
#' Asks what can be said about the effect of a harsher sentence (a longer
#' term, custody against probation) on an outcome such as reconviction
#' when who received which sentence was not random. With no assumption the
#' mean outcome everyone would have under sentence `t` is known only to an
#' interval (see [sntbnd()] for two sentences). Manski and Pepper (2000)
#' narrow it with two assumptions about ordered treatments:
#'
#' * monotone treatment response (MTR): each person's outcome does not fall
#'   as the sentence gets harsher (code `y` so that this holds); then
#'   those who got a milder sentence `u < t` would have at least their
#'   observed outcome under `t`, and those who got a harsher one at most theirs;
#' * monotone treatment selection (MTS): those who received harsher
#'   sentences would, on average, have had outcomes at least as high under
#'   any one sentence (the courts sentence higher-risk people more harshly).
#'
#' With \eqn{P(u)} the (weighted) share and \eqn{m(u)} the mean outcome of
#' those who received sentence \eqn{u}, \eqn{z} the sentence received,
#' and outcomes between \eqn{y_{lo}}{ylo} (`ylo`) and \eqn{y_{hi}}{yhi}
#' (`yhi`), the
#' bound on the mean \eqn{E[y(t)]} under sentence \eqn{t} is, with no
#' assumption, \deqn{m(t) P(t) + y_{lo} (1 - P(t)) \le E[y(t)] \le m(t)
#' P(t) + y_{hi} (1 - P(t));}{m(t) P(t) + ylo (1 - P(t)) <= E[y(t)] <=
#' m(t) P(t) + yhi (1 - P(t));} under MTR, \deqn{\sum_{u \le t} m(u) P(u)
#' + y_{lo} P(z > t) \le E[y(t)] \le y_{hi} P(z < t) + \sum_{u \ge t} m(u)
#' P(u);}{sum_(u <= t) m(u) P(u) + ylo P(z > t) <= E[y(t)] <= yhi P(z <
#' t) + sum_(u >= t) m(u) P(u);} under MTS, \deqn{y_{lo} P(z < t) + m(t)
#' P(z \ge t) \le E[y(t)] \le m(t) P(z \le t) + y_{hi} P(z > t);}{ylo P(z
#' < t) + m(t) P(z >= t) <= E[y(t)] <= m(t) P(z <= t) + yhi P(z > t);}
#' and under both, \deqn{\sum_{u < t} m(u) P(u) + m(t) P(z \ge t) \le
#' E[y(t)] \le m(t) P(z \le t) + \sum_{u > t} m(u) P(u)}{sum_(u < t)
#' m(u) P(u) + m(t) P(z >= t) <= E[y(t)] <= m(t) P(z <= t) + sum_(u > t)
#' m(u) P(u)} (their Proposition 2). With \eqn{[L(t), H(t)]} the bound
#' under \eqn{t} and \eqn{t_1} the first (mildest) sentence, the effect
#' \eqn{E[y(t)] - E[y(t_1)]} is bounded by `atelo` \eqn{= L(t) -
#' H(t_1)}{= L(t) - H(t1)} and `atehi` \eqn{= H(t) - L(t_1)}{= H(t) -
#' L(t1)}, `atelo` raised to 0 under MTR (and both); these differences
#' contain the effect but need not be its sharpest bounds.
#'
#' \strong{Setting and notation.} People \eqn{i = 1, \dots, n}{i = 1,
#' ..., n} with outcome \eqn{y_i}, sentence \eqn{z_i} among the ordered
#' sentences \eqn{t_1 < \dots < t_K}{t_1 < ... < t_K} (the levels of a
#' factor `z`, else its sorted distinct values) and weight \eqn{w_i} (1
#' without `w`); \eqn{y(t)} is the potential outcome under sentence
#' \eqn{t}, and the estimands are \eqn{E[y(t)]} and \eqn{E[y(t)] -
#' E[y(t_1)]}{E[y(t)] - E[y(t_1)]}. The plug-in quantities are
#' \deqn{\hat P(u) = \frac{\sum_{i: z_i = u} w_i}{\sum_i w_i}, \qquad
#' \hat m(u) = \frac{\sum_{i: z_i = u} w_i y_i}{\sum_{i: z_i = u}
#' w_i},}{P(u) = sum_(z_i = u) w_i / sum_i w_i, m(u) = sum_(z_i = u) w_i
#' y_i / sum_(z_i = u) w_i,}
#' and \eqn{P(z < t) = \sum_{u < t} \hat P(u)}{P(z < t) = sum_(u < t)
#' P(u)} (likewise for the other inequalities); the returned `lower`
#' and `upper` are the formulas above with these plugged in.
#'
#' \strong{Algorithm.} One pass over the people gives \eqn{\hat P}{P} and
#' \eqn{\hat m}{m}; for each \eqn{t} the sums over \eqn{u < t} and
#' \eqn{u > t} follow in \eqn{O(K)}, \eqn{O(n + K^2)}{O(n + K^2)} in all.
#' Nothing is iterated or optimised, and the bounds are not intersected
#' with the no-assumption bound (under each assumption they already lie
#' inside it).
#'
#' The bounds are sample estimates with no sampling error attached: with
#' few people under a sentence its mean \eqn{m(u)} is noisy, and the
#' bounds move with it. They are only as good as the assumptions: if
#' harsher sentences can lower the outcome for some people (MTR fails),
#' or the courts send lower-risk people to harsher sentences (MTS
#' fails), the narrowed interval can miss the truth. An interval that
#' contains 0 says the data and the assumptions cannot sign the effect.
#'
#' Errors: an outcome outside `[ylo, yhi]` or missing, `ylo` not below
#' `yhi`, fewer than two sentences, a sentence with no weight, a negative
#' weight, an unknown `assume`.
#'
#' @param y The outcome of each person: numbers between `ylo` and `yhi`
#'   (0 or 1 for reconviction).
#' @param z The sentence of each person: labels in their order of severity
#'   (a factor's levels, or the sorted values), two at least.
#' @param ylo,yhi The least and the greatest possible outcome: one number
#'   each, `ylo` below `yhi`; 0 and 1 by default.
#' @param assume `"none"`, `"mtr"`, `"mts"` or `"both"` (the default).
#' @param w `NULL` for equal weights, or one weight from 0 per person.
#' @return An object of class `mtrbnd`, a list: `bnd`, one row per sentence
#'   (`z`, `share`, `mean`, `lower` and `upper` of the mean outcome under
#'   it, and `atelo`, `atehi`, the bounds on its effect against the first
#'   sentence, `NA` for that one); `assume`; and `range`.
#' @references
#'   Manski, C. F. and Pepper, J. V. (2000). Monotone instrumental
#'   variables: with an application to the returns to
#'   schooling. *Econometrica*, 68(4), 997-1010.
#'   \doi{10.1111/1468-0262.00144}
#' @seealso [sntbnd()] for two sentences.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(13)
#' z <- factor(sample(c("fine", "probation", "custody"), 800, TRUE),
#'             levels = c("fine", "probation", "custody"))
#' y <- rbinom(800, 1, c(0.2, 0.35, 0.5)[as.integer(z)])
#' mtrbnd(y, z, assume = "both")
#' mtrbnd(y, z, assume = "none")
#' @export
mtrbnd <- function(y, z, ylo = 0, yhi = 1, assume = "both", w = NULL) {
  .Call(C_clab_r_mtrbnd, y, z, ylo, yhi, assume, w)
}

#' @export
print.mtrbnd <- function(x, ...) {
  cat("mtrbnd: bounds under ", x[["assume"]], "\n", sep = "")
  print(x[["bnd"]], row.names = FALSE)
  invisible(x)
}
