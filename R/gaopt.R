# gaopt(), gasel(): the genetic algorithm (src/gastep.cpp, src/gasel.cpp).

#' Genetic algorithm: a general maximiser and predictor selection
#'
#' A generational genetic algorithm (Holland 1975; Goldberg 1989), which
#' Berk (2016, ch. 8, pp. 311-323) describes as
#' a search over a large discrete space. `gasel()` uses it for its
#' criminal-justice use there: choosing the predictors of a forecasting
#' model by cross-validated loss, the whole search in the compiled code.
#' `gaopt()` maximises any function `f` of a binary or real-coded
#' chromosome, `f` evaluated in R between the compiled steps.
#'
#' @section Algorithm:
#' A population of \eqn{N} = `popsize` chromosomes \eqn{c \in \{0,
#' 1\}^q}{c in {0, 1}^q} (binary) or \eqn{c \in \prod_j [lo_j,
#' hi_j]}{c in prod_j [lo_j, hi_j]} (real-coded) is drawn uniformly. Each
#' generation: the fitness \eqn{F(c)} of every member is computed (larger
#' is better; `NaN` counts as \eqn{-\infty}{-Inf}); the `elite` fittest
#' are copied unchanged (ties: the earlier row); the rest are children of
#' pairs, each parent the fittest of `tour` members drawn with
#' replacement (tournament selection; ties: the first drawn), crossed with
#' probability `pc` (`"uniform"`: each gene swapped with probability 1/2;
#' `"onepoint"`: the genes from a cut drawn in \eqn{2, \dots, q}{2..q}
#' swapped) and mutated gene by gene with probability `pm` (default
#' \eqn{1/q}): a flip, or for real-coded genes \eqn{c_j + \sigma (hi_j -
#' lo_j) Z}{c_j + sigma (hi_j - lo_j) Z}, \eqn{Z \sim N(0, 1)}{Z ~ N(0,
#' 1)}, clipped to the bounds. The run stops after `maxgen` generations
#' or when the best fitness has not strictly risen for `stall`
#' generations; the best chromosome met (the first of equals) is
#' returned. Every draw is from the compiled generator (R's
#' Mersenne-Twister, Inversion and Rejection, seeded): the first
#' population from `seed`, the step after generation \eqn{g = 1, 2,
#' \dots}{g = 1, 2, ...} from `seed` \eqn{+ g}; R's own random state is not
#' used, so a
#' seed gives the same run here and from the command line and every
#' binding. `gaopt()` calls the step kernel `gastep`, which the other
#' bindings call the same way.
#'
#' @section Predictor selection (gasel):
#' Gene \eqn{j} switches predictor \eqn{j} on. The fitness is minus the
#' \eqn{K}-fold cross-validated loss of the learner fitted to an intercept
#' and the chosen columns: `"ols"`, least squares, loss \eqn{(y -
#' \hat y)^2}{(y - yhat)^2}; `"logit"`, logistic regression by Newton's
#' method (at most 50 steps, relative tolerance \eqn{10^{-10}}), loss the
#' deviance \eqn{-2[y \log \hat p + (1 - y) \log(1 - \hat p)]}{-2 (y log
#' p + (1 - y) log(1 - p))}, \eqn{\hat p}{p} kept in \eqn{[10^{-10}, 1 -
#' 10^{-10}]}; summed over the held-out rows of all folds and divided by
#' \eqn{n}. A failed fit (singular, or no convergence, as under
#' separation) has loss \eqn{+\infty}{+Inf}. Folds: the row at position
#' \eqn{q} of `sample.int(n)` after `set.seed(seed)` goes to fold \eqn{q
#' \bmod K}{q mod K} (as [adlas()]). Each distinct subset is fitted once.
#'
#' @section Assumptions and what is not done:
#' A genetic algorithm is a heuristic: it is not guaranteed to find the
#' maximum (tests check that it finds the one brute force finds on small
#' problems, \eqn{2^6} subsets). The loss of the chosen subset is
#' optimistic, being the minimum over the subsets visited: estimate the
#' error of the chosen model on test data ([tvtspl()]); inference on it
#' needs [ssinf()]. Reinforcement learning, which Berk (2016, ch. 8)
#' discusses only conceptually, is not implemented.
#'
#' @param f For `gaopt()`: the fitness, a function of one chromosome (a
#'   numeric vector) returning one number, larger better.
#' @param nv The genes of a chromosome: one whole number from 1.
#' @param type `"binary"` or `"real"`. Default `"binary"`.
#' @param lo,hi For `"real"`: the bounds of each gene, `nv` numbers each,
#'   `lo` below `hi`; required there. `NULL` (the default) suits
#'   `"binary"`, which does not read them.
#' @param x,y For `gasel()`: the predictors (a numeric matrix, no missing
#'   values) and the response (0/1 for `"logit"`).
#' @param lrn For `gasel()`: `"ols"` or `"logit"`.
#' @param fold For `gasel()`: the folds \eqn{K}, from 2 to \eqn{n}.
#' @param popsize,maxgen,stall The population size (from 2), the most
#'   generations and the generations without improvement that stop it.
#'   Defaults `popsize = 50`, `maxgen = 100`, `stall = 20`.
#' @param pc,pm The crossover and mutation probabilities (`pm` `NULL`:
#'   \eqn{1/q}). Default `0.8`.
#' @param elite,tour The members kept unchanged (below `popsize`) and the
#'   tournament size. Defaults `elite = 2`, `tour = 3`.
#' @param xover `"uniform"` or `"onepoint"`. Default `"uniform"`.
#' @param sigma The sd of a real-coded mutation, as a share of the range.
#'   Default `0.1`.
#' @param seed The seed: one whole number from 0, with `seed + maxgen` at
#'   most 2147483647. Default `1`.
#' @param ... For `gaopt()`, further arguments of `f`; otherwise not used.
#' @return `gaopt()`: a list of class `gaopt`: `par`, the best
#'   chromosome; `value`, its fitness; `hist`, the best fitness after
#'   each generation; `ngen`; `pop`, the last population. `gasel()`: a
#'   list of class `gasel`: `sel`, the chosen columns (names when `x` has
#'   them); `loss`, their cross-validated loss; `hist`, the best loss
#'   after each generation; `ngen`; `nfit`, the distinct subsets fitted;
#'   `pop`; `fold`, the fold of each row (from 0). `print()` returns its
#'   argument invisibly.
#' @references
#'   Berk, R. A. (2016). *Statistical Learning from a Regression
#'   Perspective*, 2nd ed. Springer, Cham, ch. 8, pp. 311-323.
#'   \doi{10.1007/978-3-319-44048-4}
#'
#'   Holland, J. H. (1975). *Adaptation in Natural and Artificial
#'   Systems*. University of Michigan Press, Ann Arbor.
#'
#'   Goldberg, D. E. (1989). *Genetic Algorithms in Search, Optimization,
#'   and Machine Learning*. Addison-Wesley, Reading, MA.
#' @seealso [ssinf()], [adlas()], [tvtspl()].
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(8)
#' x <- matrix(rnorm(360), 60, dimnames = list(NULL, paste0("v", 1:6)))
#' y <- 1 + x[, 2] - 0.7 * x[, 5] + rnorm(60)
#' s <- gasel(x, y, popsize = 20, maxgen = 20, seed = 4)
#' s
#' g <- gaopt(function(c) -sum((c - 0.3)^2), 2, "real", lo = c(0, 0),
#'            hi = c(1, 1), maxgen = 30, seed = 1)
#' g$par
#' @export
gaopt <- function(f, nv, type = c("binary", "real"), lo = NULL, hi = NULL,
                  popsize = 50, maxgen = 100, stall = 20, pc = 0.8,
                  pm = NULL, elite = 2, tour = 3,
                  xover = c("uniform", "onepoint"), sigma = 0.1, seed = 1,
                  ...) {
  fn <- "gaopt"
  if (!is.function(f)) .ckstop(fn, "`f` must be a function")
  type <- .ckmarg("type", fn)
  xover <- .ckmarg("xover", fn)
  maxgen <- .cknum(maxgen, "maxgen", fn, min = 1, whole = TRUE)
  stall <- .cknum(stall, "stall", fn, min = 1, whole = TRUE)
  a <- list(nv = nv, seed = seed, gen = 0, type = type, lo = lo, hi = hi,
            popsize = popsize, pc = pc, pm = pm, elite = elite, tour = tour,
            xover = xover, sigma = sigma)
  pop <- .sv("gastep", a)$pop
  best <- -Inf
  par <- NULL
  hist <- numeric(0)
  g <- 0L
  st <- 0L
  repeat {
    fit <- apply(pop, 1L, function(c) {
      v <- f(c, ...)
      if (!is.numeric(v) || length(v) != 1L) {
        .ckstop(fn, "`f` must return one number")
      }
      v
    })
    g <- g + 1L
    v <- ifelse(is.na(fit), -Inf, fit)
    if (max(v) > best) {
      best <- max(v)
      par <- pop[which.max(v), ]
      st <- 0L
    } else {
      st <- st + 1L
    }
    hist <- c(hist, best)
    if (g >= maxgen || st >= stall) break
    pop <- .sv("gastep", utils::modifyList(a, list(pop = pop, fit = fit,
                                                   gen = g - 1L)))$pop
  }
  o <- list(par = par, value = best, hist = hist, ngen = g, pop = pop)
  class(o) <- fn
  o
}

#' @rdname gaopt
#' @export
gasel <- function(x, y, lrn = c("ols", "logit"), fold = 5, popsize = 50,
                  maxgen = 100, stall = 20, pc = 0.8, pm = NULL, elite = 2,
                  tour = 3, xover = c("uniform", "onepoint"), seed = 1) {
  fn <- "gasel"
  x <- as.matrix(if (is.data.frame(x)) as.matrix(x) else x)
  if (!is.numeric(x)) .ckstop(fn, "`x` must be numeric")
  lrn <- .ckmarg("lrn", fn)
  xover <- .ckmarg("xover", fn)
  r <- .sv(fn, list(x = x, y = y, lrn = lrn, fold = fold, popsize = popsize,
                    maxgen = maxgen, stall = stall, pc = pc, pm = pm,
                    elite = elite, tour = tour, xover = xover, sigma = 0.1,
                    type = "binary", seed = seed))
  nm <- colnames(x)
  if (is.null(nm)) nm <- paste0("x", seq_len(ncol(x)))
  r$sel <- stats::setNames(as.integer(r$sel), nm[r$sel])
  class(r) <- fn
  r
}

#' @rdname gaopt
#' @export
print.gasel <- function(x, ...) {
  cat("Genetic selection: ", length(x$sel), " predictors (",
      if (length(x$sel)) toString(names(x$sel)) else "none",
      "), cross-validated loss ", format(x$loss, digits = 4), " after ",
      x$ngen, " generations, ", x$nfit, " subsets fitted\n", sep = "")
  invisible(x)
}

#' @rdname gaopt
#' @export
print.gaopt <- function(x, ...) {
  cat("Genetic algorithm: best ", format(x$value, digits = 6), " after ",
      x$ngen, " generations\n", sep = "")
  invisible(x)
}
