# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)

#' Forecasts from a kept learner, in R and outside it
#'
#' `lrprd()` forecasts new rows from the model a learner keeps: the `mdl`
#' of a [cartr()], [sgbst()], [svmfit()], [mlpfit()], [poltr()] or
#' [ctrhon()] result (or the result itself), or that model as JSON text or
#' a JSON file. The command line, Python and the other bindings have the
#' same function on the same model (`crimlab lrprd`), and the forecasts
#' are those of [predict()] on the fitted object, to the last bit. A kept
#' forest of [rfor()] or [rfcls()] is passed on to [rfprd()]. The `port`
#' of an [rsfor()], [xgbst()], [dnnfit()] or [svmkr()] result (kinds of
#' the same name) is read and forecast by the compiled core alone, the
#' path their [predict()] methods take. `lrmdl()`
#' writes the model as JSON (to `file`, when given) and reads JSON back
#' into a result that [predict()] and `lrprd()` take.
#'
#' @section Setting and notation:
#' The model of a learner fitted to \eqn{n} rows of \eqn{p} predictors
#' \eqn{x = (x_1, \dots, x_p)}{x = (x_1, ..., x_p)} is a function
#' \eqn{\hat f}{f^} of a new row alone; nothing of the training rows other
#' than what \eqn{\hat f}{f^} needs is kept. The six forms, with the
#' quantities of the learners' help pages:
#' \itemize{
#' \item [cartr()]: a binary tree, node \eqn{k} (from 0, depth-first, the
#'   left child of a split at \eqn{k + 1}) a split on column \eqn{j_k}
#'   (\eqn{j_k = -1}{j_k = -1}: a leaf) with cut point \eqn{c_k}, or for a
#'   column of \eqn{L} categories the set of levels sent left (the
#'   entry `cs[cat_k + l + 1]` is 1 for level \eqn{l} from 0, and
#'   \eqn{l = -1}{l = -1} for a level the tree did not see). A row stops
#'   at the first node \eqn{t}
#'   on its path that is a leaf or whose complexity is
#'   \eqn{g(t) / R(\mathrm{root}) \le \mathrm{cp}}{g(t) / R(root) <= cp}
#'   (`cmpl`), so the subtree pruned at the `cp` chosen by the fit is
#'   walked. The forecast is \eqn{\bar y_t}{ybar_t} (`yval`), for classes
#'   the class of largest loss-weighted share; `type = "prob"` gives
#'   \eqn{p(k \mid t)}{p(k | t)} (`prob`), `type = "node"` the node
#'   number (`id`).
#' \item [sgbst()]: \eqn{F_M(x) = F_0 + \sum_{m = 1}^{M} \nu\, h_m(x)}{F_M(x)
#'   = F_0 + sum_(m = 1..M) nu h_m(x)}, the shrinkage \eqn{\nu}{nu} already
#'   in the leaf values `val` of the \eqn{M} = `ntree` trees (laid out as
#'   in [rfprd()], `lft` and `rgt` explicit); the response is
#'   \eqn{F}, \eqn{\mathrm{logit}^{-1}(F)}{plogis(F)} (binomial),
#'   \eqn{e^F}{exp(F)} (poisson) or \eqn{\mathrm{logit}^{-1}(2F)}{plogis(2
#'   F)} (adaboost); `type = "link"` gives \eqn{F}, `type = "class"` the
#'   second class where \eqn{F > 0}{F > 0}.
#' \item [svmfit()]: \eqn{f(x) = \sum_{s} \beta_s K(x_s, x) - \rho}{f(x)
#'   = sum_s beta_s K(x_s, x) - rho} with \eqn{K(u, v) = \exp(-\gamma
#'   \lVert u - v \rVert^2)}{K(u, v) = exp(-gamma |u - v|^2)}, over the
#'   support vectors \eqn{x_s} (rows of `x`) and \eqn{\beta_s = y_s
#'   \alpha_s}{beta_s = y_s alpha_s} (`coef`); the class is the second
#'   where \eqn{f(x) > 0}{f(x) > 0}; `type = "dec"` gives \eqn{f(x)}.
#' \item [mlpfit()]: one hidden layer of \eqn{H} = `size` logistic units,
#'   the weights `wts` in the order of [mlpfit()]'s help
#'   (\eqn{H (p + 2) + 1}{H (p + 2) + 1} values); the output is linear
#'   (gaussian) or
#'   logistic (binomial, the second class where it exceeds 0.5 with
#'   `type = "class"`).
#' \item [poltr()], [ctrhon()]: a tree, node \eqn{k} (from 0) sending a
#'   row left when \eqn{x_{j_k} \le c_k}{x_(j_k) <= c_k}, its children
#'   `lft` and `rgt` (-1 at a leaf); the forecast is the action of the
#'   leaf (`act`, from 1) or its estimated effect (`est`, `NA` for a leaf
#'   without estimation rows).
#' }
#' The kept models of [ldafit()], [knnfit()], [nbfit()], [qrfor()] and
#' [gamfit()] (their `mdl`, the fit itself, or JSON of either from
#' [lrmdl()]) are forecast by their own kernels: classes and
#' probabilities (`pred`, `prob`, `lev`), quantiles (`pred`, `mean`), or
#' responses (`pred`); their fields are listed on their help pages.
#' The forecasts are computed by the kernels [predict()] calls, on the
#' same numbers, so they agree to the last bit with `predict()` on the
#' fitted object, in R and in every other language.
#'
#' @section The portable form (format "crimlab model", version 1):
#' One JSON object (in R a list, the `mdl` of the result), with the fields
#' in this order: `fmt`, the text "crimlab model"; `ver`, 1; `kind`, the
#' learner; `p`, the number of columns; `nm`, their names; then by kind
#' \describe{
#' \item{cartr}{`ncat` (the categories of each column, 0 for a numeric
#'   one), `xlev` (their labels), `lev` (the classes; empty for a
#'   regression tree), `cp`, and per node `id`, `var` (\eqn{j_k}), `cut`,
#'   `cat` (-1 or the start of the node's block in `cs`), `cs`, `rgt`
#'   (the right child, -1 at a leaf), `cmpl`, `yval` (the class from 0,
#'   or the mean), `n`, `wt`, `risk`, `gain` and, for classes, `prob` (a
#'   matrix, a row per node and a column per class).}
#' \item{sgbst}{`ncat`, `xlev`, `fam`, `lev` (the two classes of
#'   "binomial" and "adaboost", else empty), `f0`, `ntree`, then `off`
#'   (\eqn{M + 1} offsets), `var`, `cut`, `cat`, `cs`, `lft`, `rgt`,
#'   `val`.}
#' \item{svmfit}{`lev`, `gamma`, `rho`, `coef`, `x` (the support vectors,
#'   a matrix of one row each).}
#' \item{mlpfit}{`fam`, `size`, `lev` (two classes for "binomial", else
#'   empty), `wts`.}
#' \item{poltr, ctrhon}{per node `var`, `cut` (0 at a leaf), `lft`,
#'   `rgt`, and `act` (0 at a split) or `est` (0 at a split).}
#' }
#' A matrix is an array of its rows; a one-value vector may be written as
#' that value; `NA` is `null`. Doubles are written with the shortest
#' digits that read back the same, in R as on the command line, and read
#' as the nearest double, without the C library, so a model reads back
#' exactly on every system. Every field is checked when a
#' model is read, in the same words in R and on the command line: types,
#' lengths and ranges; each child lies after its node and inside the tree
#' (so a walk ends); a category block lies inside `cs`; every leaf has a
#' class, an action or a value as its kind needs. A model that fails a
#' check is refused, not walked; a later version of the form is refused
#' with its number.
#'
#' @section What it does not do:
#' Nothing is refitted and nothing about the training rows is kept beyond
#' what the forecasts need: [sgbst()]'s cross-validation table, the
#' support vector machine's dual objective, the honest tree's standard
#' errors and the policy tree's score totals are not in the model. A
#' [cartr()] model forecasts from the subtree at its `cp` only (refit or
#' use [predict()] with `cp =` for another), an [sgbst()] model from all
#' its trees. The command line fits [cartr()] and [sgbst()] on numeric
#' columns only, but forecasts from a model with categories that R wrote
#' (`newx` as an object of columns, text in the columns of categories).
#'
#' @param mdl A kept model: a result of one of the learners above, its
#'   `mdl`, or that model as JSON text or the path of a JSON file (or a
#'   kept forest, for [rfprd()]).
#' @param newx The rows to forecast: a numeric matrix with the columns of
#'   `x` (for a model with categories, a data frame, as `x` was).
#' @param type `NULL` (the learner's default) or the `type` of the
#'   learner's [predict()] method: for [cartr()] `"class"`, `"prob"` or
#'   `"node"`; for [sgbst()] `"response"`, `"link"` or `"class"`; for
#'   [svmfit()] `"class"` or `"dec"`; for [mlpfit()] `"response"` or
#'   `"class"`; none for [poltr()] and [ctrhon()]; for a forest as in
#'   [rfprd()]; for [rsfor()] `"surv"`, `"chf"` or `"mort"`; for [xgbst()]
#'   `"response"` or `"link"`; for [dnnfit()] `"response"` or
#'   `"class"`; for [svmkr()] `"class"` or `"dec"`.
#' @param x For `lrmdl()`: a kept model (a result or its `mdl`) to write,
#'   or JSON text or a file path to read.
#' @param file For `lrmdl()` writing: `NULL` (return the text) or a file
#'   to write it to.
#' @return `lrprd()`: a list with `pred`, the forecasts (one value per
#'   row, or for `type = "prob"` a matrix with one column per class), and
#'   for a model with classes `lev`, the classes; for a forest, the result
#'   of [rfprd()]. `lrmdl()` writing: the
#'   JSON text (invisibly the file, with `file`); reading: for [cartr()],
#'   [sgbst()], [svmfit()], [mlpfit()], [poltr()] and [ctrhon()] a result
#'   of the learner's class holding `mdl` and what its [predict()] method
#'   reads; for a forest of [rfor()] or [rfcls()] the forest, as
#'   [frmdl()] reads it; for the other kinds ([rsfor()], [xgbst()],
#'   [dnnfit()], [svmkr()], [ldafit()], [knnfit()], [nbfit()], [qrfor()],
#'   [gamfit()]) the model itself, a list with `fmt` (`"crimlab model"`),
#'   `kind` and the fitted values that `lrprd()` reads.
#' @references Breiman, L., Friedman, J. H., Olshen, R. A. and Stone, C.
#'   J. (1984). *Classification and Regression Trees*. Wadsworth,
#'   Belmont, CA.
#'
#'   Friedman, J. H. (2001). Greedy function approximation: a gradient
#'   boosting machine. *The Annals of Statistics*, 29(5), 1189-1232.
#'   \doi{10.1214/aos/1013203451}
#' @seealso [cartr()], [sgbst()], [svmfit()], [mlpfit()], [poltr()],
#'   [ctrhon()], [rfprd()] for forests.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(1)
#' x <- matrix(rnorm(300), 100)
#' y <- ifelse(x[, 1] + rnorm(100) > 0, "yes", "no")
#' f <- cartr(x, y)
#' j <- lrmdl(f)
#' identical(lrprd(j, x[1:3, ])$pred, predict(f, x[1:3, ]))
#' @export
lrprd <- function(mdl, newx, type = NULL) {
  fn <- "lrprd"
  m2 <- .lr2get(mdl)
  if (!is.null(m2)) {
    return(.lr2prd(m2, newx, type, fn))
  }
  if (.lrisfr(mdl)) {
    return(if (is.null(type)) rfprd(mdl, newx) else rfprd(mdl, newx, type))
  }
  m2 <- .l2is(mdl)
  if (!is.null(m2)) {
    return(.l2prd(m2, newx))
  }
  o <- .lrobj(mdl, fn)
  m <- o$mdl
  type <- .lrtype(type, m, fn)
  z <- .lrnnew(newx, .lrxi(m), fn, na = !is.null(m$soff))
  out <- list(pred = .lrpred(o, m, z, type))
  if (length(m$lev)) out$lev <- m$lev
  out
}

#' @rdname lrprd
#' @export
lrmdl <- function(x, file = NULL) {
  fn <- "lrmdl"
  if (.lrisfr(x)) {
    return(frmdl(x, file))
  }
  m <- .lr2get(x)
  if (is.null(m)) m <- .l2is(x)
  if (is.character(x) && is.null(m)) {
    return(.lrobj(x, fn))
  }
  if (is.character(x)) {
    return(m)
  }
  if (is.null(m)) {
    m <- if (inherits(x, names(.lrtys))) x$mdl else x
    .lrobj(m, fn)
  }
  txt <- .frjs(m)
  if (is.null(file)) {
    return(txt)
  }
  writeLines(txt, file, useBytes = TRUE)
  invisible(file)
}

#' The types of predict() of each learner, the default first (NULL: none).
#' @noRd
.lrtys <- list(cartr = c("class", "prob", "node"),
               sgbst = c("response", "link", "class"),
               svmfit = c("class", "dec"), mlpfit = c("response", "class"),
               poltr = NULL, ctrhon = NULL)
.lrtys["poltr"] <- list(NULL)
.lrtys["ctrhon"] <- list(NULL)

#' The head of the portable form of a learner's model.
#' @noRd
.lrhead <- function(kind, nm) {
  list(fmt = "crimlab model", ver = 1L, kind = kind,
       p = as.integer(length(nm)), nm = as.character(nm))
}

#' The columns of a model as .lrnnew() reads them.
#' @noRd
.lrxi <- function(m) {
  nc <- if (is.null(m$ncat)) integer(m$p) else m$ncat
  lv <- if (is.null(m$xlev)) vector("list", m$p) else m$xlev
  list(ncat = nc, lev = lapply(lv, function(l) if (length(l)) l), nm = m$nm)
}

#' A forest (a result, its model or JSON of it) for rfprd().
#' @noRd
.lrisfr <- function(x) {
  if (inherits(x, c("rfor", "rfcls"))) {
    return(TRUE)
  }
  if (is.list(x)) {
    return(identical(.frv(x$fmt), "crimlab forest"))
  }
  is.character(x) && length(x) == 1L && !is.na(x) &&
    grepl("\"crimlab forest\"", if (!grepl("^\\s*\\{", x) &&
                                      file.exists(x)) {
      paste(readLines(x, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
    } else {
      x
    }, fixed = TRUE)
}

#' The checked `type` of lrprd() for a model `m`: NULL for kinds without
#' types, else the first type when NULL; "class" refused for one class.
#' @keywords internal
#' @noRd
.lrtype <- function(type, m, fn) {
  k <- m$kind
  ch <- .lrtys[[k]]
  if (is.null(ch)) {
    if (!is.null(type)) .ckstop(fn, "`type` is not used for a %s() model", k)
  } else {
    type <- if (is.null(type)) ch[1L] else .ckarg(type, ch, "type", fn)
  }
  if (!is.null(ch) && type == "class" && !length(m$lev) && k != "cartr") {
    .ckstop(fn, "`type = \"class\"` is for two classes")
  }
  type
}

#' The forecasts of lrprd() for the rows `z` from a model `o` of kind
#' `m$kind`.
#' @keywords internal
#' @noRd
.lrpred <- function(o, m, z, type) {
  cl <- function(f, at) factor(m$lev[(f > at) + 1L], levels = m$lev)
  switch(
    m$kind,
    cartr = .cartprd(o, z, type, m$cp),
    sgbst = .bstprd(o, z, type, m$ntree),
    svmfit = {
      d <- .svmdec(o, z)
      if (type == "dec") d else cl(d, 0)
    },
    mlpfit = {
      f <- .Call(C_clab_r_mlpp, m$p, m$size, as.integer(m$fam == "binomial"),
                 m$wts, z)
      if (type == "class") cl(f, 0.5) else f
    },
    poltr = m$act[.lrwalk(m, z)],
    m$est[.lrwalk(m, z)]
  )
}

#' The leaf (from 1) each row of z reaches in the tree of a poltr() or
#' ctrhon() model.
#' @noRd
.lrwalk <- function(m, z) {
  nd <- rep(0L, nrow(z))
  repeat {
    sp <- m$var[nd + 1L] >= 0L
    if (!any(sp)) break
    i <- which(sp)
    a <- nd[i] + 1L
    lf <- z[cbind(i, m$var[a] + 1L)] <= m$cut[a]
    nd[i] <- ifelse(lf, m$lft[a], m$rgt[a])
  }
  nd + 1L
}

#' The model of a poltr() or ctrhon() tree (a data frame of nodes from 1,
#' NA at the leaves): indices from 0, -1 and 0 at the leaves.
#' @noRd
.lrpqm <- function(kind, t, nm, v) {
  sp <- !is.na(t$col)
  z <- function(e) ifelse(sp, as.integer(e) - 1L, -1L)
  c(.lrhead(kind, nm),
    list(var = z(t$col), cut = ifelse(sp, as.double(t$cut), 0),
         lft = z(t$left), rgt = z(t$right)),
    stats::setNames(list(v), if (kind == "poltr") "act" else "est"))
}

#' A kept model as a result predict() takes: from a result, its model,
#' JSON text or a JSON file; the model checked as lrprd() on the command
#' line checks it, in the same words.
#' @noRd
.lrobj <- function(mdl, fn) {
  if (inherits(mdl, names(.lrtys))) {
    return(mdl)
  }
  if (is.character(mdl) && length(mdl) == 1L && !is.na(mdl)) {
    if (!grepl("^\\s*\\{", mdl) && file.exists(mdl)) {
      mdl <- paste(readLines(mdl, warn = FALSE, encoding = "UTF-8"),
                   collapse = "\n")
    }
    mdl <- tryCatch(.odjson(mdl), error = function(e) NULL)
  }
  if (!is.list(mdl) || !identical(.frv(mdl$fmt), "crimlab model")) {
    .ckstop(fn, paste("`mdl` must be a kept model: the `mdl` of cartr(),",
                      "sgbst(), svmfit(), mlpfit(), poltr() or ctrhon()"))
  }
  ver <- .frv(mdl$ver)
  if (!is.numeric(ver) || length(ver) != 1L || ver != 1) {
    .ckstop(fn, "`mdl` is a model of format version %s; %s", format(ver),
            "this crimlab reads version 1")
  }
  kd <- .frv(mdl$kind)
  if (!is.character(kd) || length(kd) != 1L || !kd %in% names(.lrtys)) {
    .ckstop(fn, paste("`mdl$kind` must be \"cartr\", \"sgbst\", \"svmfit\",",
                      "\"mlpfit\", \"poltr\" or \"ctrhon\""))
  }
  p <- .frint(mdl, "p", 1, .Machine$integer.max, fn)
  if (length(p) != 1L) .ckstop(fn, "`mdl$p` must be one whole number")
  nm <- .frtxt(mdl$nm)
  if (length(nm) != p) .ckstop(fn, "`mdl$nm` must name the %d columns", p)
  m <- .lrhead(kd, nm)
  m <- switch(kd, cartr = .lrcart(mdl, m, fn), sgbst = .lrbst(mdl, m, fn),
              svmfit = .lrsvm(mdl, m, fn), mlpfit = .lrmlp(mdl, m, fn),
              .lrpq(mdl, m, fn))
  .lrres(m)
}

#' The result of a learner around a checked model: what its predict()
#' and lrprd() read.
#' @noRd
.lrres <- function(m) {
  xi <- .lrxi(m)
  o <- switch(m$kind,
              cartr = list(cp = m$cp, type = if (length(m$lev)) "class" else
                "reg"),
              sgbst = list(f0 = m$f0, ntree = m$ntree, fam = m$fam,
                           lev = if (length(m$lev)) m$lev, xi = xi),
              svmfit = list(gamma = m$gamma, lev = m$lev, xi = xi),
              mlpfit = list(wts = m$wts, size = m$size, fam = m$fam,
                            lev = if (length(m$lev)) m$lev, xi = xi),
              poltr = list(tree = .lrtree(m, m$act), names = m$nm),
              ctrhon = list(tree = .lrtree(m, m$est), names = m$nm))
  o$mdl <- m
  structure(o, class = m$kind)
}

#' The data frame of nodes that predict.poltr() and predict.ctrhon() walk.
#' @noRd
.lrtree <- function(m, v) {
  sp <- m$var >= 0L
  u <- function(e) ifelse(sp, e + 1L, NA_integer_)
  t <- data.frame(node = seq_along(m$var), var = ifelse(sp, m$nm[m$var + 1L],
                                                        NA_character_),
                  col = u(m$var), cut = ifelse(sp, m$cut, NA_real_),
                  left = u(m$lft), right = u(m$rgt),
                  stringsAsFactors = FALSE)
  t[[if (m$kind == "poltr") "action" else "est"]] <- ifelse(sp, NA, v)
  t
}

#' A field of finite numbers (`na`: NA allowed) of length n (NULL: any).
#' @noRd
.lrdbl <- function(m, k, n, fn, na = FALSE) {
  v <- m[[k]]
  if (is.list(v)) {
    v <- unlist(lapply(v, function(e) if (is.null(e)) NA_real_ else e))
  }
  ok <- (is.numeric(v) || (na && is.logical(v) && all(is.na(v)))) &&
    (is.null(n) || length(v) == n) && all(is.finite(v) | (na & is.na(v)))
  if (!ok) {
    .ckstop(fn, "`mdl$%s` must be %s%s", k,
            if (is.null(n)) "" else paste0(n, " "),
            if (na) "numbers (null for none)" else "finite numbers")
  }
  as.double(v)
}

#' A field of whole numbers in \[lo, hi\] of length n.
#' @noRd
.lrint <- function(m, k, lo, hi, n, fn) {
  v <- .frint(m, k, lo, hi, fn)
  if (length(v) != n) .ckstop(fn, "`mdl$%s` must have %d values", k, n)
  v
}

#' A matrix of r rows of q finite numbers (an array of rows in JSON).
#' @noRd
.lrmat <- function(m, k, r, q, fn) {
  v <- m[[k]]
  if (is.list(v) && length(v) == r &&
        all(vapply(v, function(e) length(e) == q, NA))) {
    v <- suppressWarnings(matrix(as.numeric(unlist(v)), r, q, byrow = TRUE))
  }
  if (!is.matrix(v) || !is.numeric(v) || nrow(v) != r || ncol(v) != q ||
        !all(is.finite(v))) {
    .ckstop(fn, "`mdl$%s` must be a matrix of %d rows of %d finite numbers",
            k, r, q)
  }
  storage.mode(v) <- "double"
  dimnames(v) <- NULL
  v
}

#' The classes: `want` "two", "none", "two or none" (by `two`) or "some".
#' @noRd
.lrlev <- function(m, fn, two) {
  lev <- .frtxt(m$lev)
  if (is.null(lev)) .ckstop(fn, "`mdl$lev` must be texts")
  ok <- switch(two, two = length(lev) == 2L, none = !length(lev),
               some = length(lev) != 1L)
  if (!ok) {
    .ckstop(fn, "`mdl$lev` must name %s", switch(
      two, two = "two classes", none = "no class",
      some = "no class (a regression tree) or at least two"
    ))
  }
  as.character(lev)
}

#' The columns' categories: ncat and xlev.
#' @noRd
.lrcat <- function(mdl, m, fn) {
  p <- m$p
  nc <- .lrint(mdl, "ncat", 0, .Machine$integer.max, p, fn)
  xl <- mdl$xlev
  if (!is.list(xl) || length(xl) != p) {
    .ckstop(fn, "`mdl$xlev` must hold the levels of each of the %d columns",
            p)
  }
  xl <- lapply(xl, function(l) as.character(.frtxt(l)))
  for (j in seq_len(p)) {
    if (length(xl[[j]]) != nc[j]) {
      .ckstop(fn, "`mdl$xlev` must hold `mdl$ncat` levels for column %d", j)
    }
  }
  c(m, list(ncat = nc, xlev = xl))
}

#' The nodes of a forest of trees laid out by `off` (one tree: off = c(0,
#' nn)), with explicit (lft) or implicit (k + 1) left children: each
#' child after its node and inside its tree, each category block inside cs.
#' @noRd
.lrnodes <- function(off, var, lft, rgt, cat, cs, ncat, fn) {
  nn <- length(var)
  k <- seq_len(nn) - 1L
  end <- off[findInterval(k, off) + 1L]
  sp <- var >= 0L
  out <- sp & (lft <= k | lft >= end | rgt <= k | rgt >= end)
  if (any(out)) {
    .ckstop(fn, "`mdl`: node %d has a child outside its tree", k[out][1L])
  }
  if (!is.null(cat)) {
    hi <- as.double(cat) + ncat[pmax(var, 0L) + 1L] + 1
    cb <- sp & cat >= 0L & hi > length(cs)
    if (any(cb)) {
      .ckstop(fn, "`mdl`: node %d has a category split outside `mdl$cs`",
              k[cb][1L])
    }
  }
  invisible(TRUE)
}

#' The model of cartr(), checked.
#' @noRd
.lrcart <- function(mdl, m, fn) {
  m <- .lrcat(mdl, m, fn)
  m$lev <- .lrlev(mdl, fn, "some")
  K <- length(m$lev)
  m$cp <- .lrdbl(mdl, "cp", 1L, fn)
  if (m$cp < 0) .ckstop(fn, "`mdl$cp` must not be negative")
  im <- .Machine$integer.max
  var <- .frint(mdl, "var", -1, m$p - 1, fn)
  nn <- length(var)
  if (!nn) .ckstop(fn, "`mdl$var` must have a value per node")
  m$id <- .lrdbl(mdl, "id", nn, fn)
  m$var <- var
  m$cut <- .lrdbl(mdl, "cut", nn, fn)
  m$cat <- .lrint(mdl, "cat", -1, im, nn, fn)
  m$cs <- .frint(mdl, "cs", 0, 1, fn)
  m$rgt <- .lrint(mdl, "rgt", -1, im, nn, fn)
  m$cmpl <- .lrdbl(mdl, "cmpl", nn, fn)
  m$yval <- if (K) {
    as.double(.lrint(mdl, "yval", 0, K - 1, nn, fn))
  } else {
    .lrdbl(mdl, "yval", nn, fn)
  }
  m$n <- .lrint(mdl, "n", 0, im, nn, fn)
  for (f in c("wt", "risk", "gain")) m[[f]] <- .lrdbl(mdl, f, nn, fn)
  if (!is.null(mdl$soff)) m <- .lrsur(mdl, m, nn, fn)
  if (K) m$prob <- .lrmat(mdl, "prob", nn, K, fn)
  .lrnodes(c(0L, nn), var, seq_len(nn), m$rgt, m$cat, m$cs, m$ncat, fn)
  if (K) dimnames(m$prob) <- list(NULL, m$lev)
  m
}

#' The model of sgbst(), checked.
#' @noRd
.lrbst <- function(mdl, m, fn) {
  m <- .lrcat(mdl, m, fn)
  fm <- .frv(mdl$fam)
  fs <- c("binomial", "gaussian", "poisson", "laplace", "quantile",
          "adaboost", "multinom")
  if (!is.character(fm) || length(fm) != 1L || !fm %in% fs) {
    .ckstop(fn, "`mdl$fam` must be one of %s",
            paste0("\"", fs, "\"", collapse = ", "))
  }
  m$fam <- fm
  mn <- fm == "multinom"
  m$lev <- .lrlev(mdl, fn, if (fm %in% fs[c(1L, 6L)]) "two" else if (mn)
    "some" else "none")
  K <- if (mn) length(m$lev) else 1L
  if (mn && K < 2L) .ckstop(fn, "`mdl$lev` must name at least two classes")
  m$f0 <- .lrdbl(mdl, "f0", K, fn)
  im <- .Machine$integer.max
  off <- .frint(mdl, "off", 0, im, fn)
  B <- length(off) - 1L
  # several classes: K sequences of B / K trees, class by class
  if (B %% K != 0L) {
    .ckstop(fn, "`mdl$off` must hold %d sequences of trees, one per class", K)
  }
  nt <- .frint(mdl, "ntree", 0, max(B %/% K, 0L), fn)
  if (length(nt) != 1L) .ckstop(fn, "`mdl$ntree` must be one whole number")
  m$ntree <- nt
  var <- .frint(mdl, "var", -1, m$p - 1, fn)
  nn <- length(var)
  if (B < 1L || off[1L] != 0L || off[B + 1L] != nn) {
    .ckstop(fn, "`mdl$off` must start at 0 and end at the number of %s, %d",
            "nodes", nn)
  }
  if (any(diff(off) <= 0L)) .ckstop(fn, "`mdl$off` must rise: every tree %s",
                                    "has a node")
  m$off <- off
  m$var <- var
  m$cut <- .lrdbl(mdl, "cut", nn, fn)
  m$cat <- .lrint(mdl, "cat", -1, im, nn, fn)
  m$cs <- .frint(mdl, "cs", 0, 1, fn)
  m$lft <- .lrint(mdl, "lft", -1, im, nn, fn)
  m$rgt <- .lrint(mdl, "rgt", -1, im, nn, fn)
  m$val <- .lrdbl(mdl, "val", nn, fn)
  .lrnodes(off, var, m$lft, m$rgt, m$cat, m$cs, m$ncat, fn)
  m
}

#' The model of svmfit(), checked.
#' @noRd
.lrsvm <- function(mdl, m, fn) {
  m$lev <- .lrlev(mdl, fn, "two")
  m$gamma <- .lrdbl(mdl, "gamma", 1L, fn)
  if (m$gamma <= 0) .ckstop(fn, "`mdl$gamma` must be positive")
  m$rho <- .lrdbl(mdl, "rho", 1L, fn)
  m$coef <- .lrdbl(mdl, "coef", NULL, fn)
  if (!length(m$coef)) .ckstop(fn, "`mdl$coef` must have a support vector")
  m$x <- .lrmat(mdl, "x", length(m$coef), m$p, fn)
  m
}

#' The model of mlpfit(), checked.
#' @noRd
.lrmlp <- function(mdl, m, fn) {
  fm <- .frv(mdl$fam)
  if (!identical(fm, "gaussian") && !identical(fm, "binomial")) {
    .ckstop(fn, "`mdl$fam` must be \"gaussian\" or \"binomial\"")
  }
  m$fam <- fm
  m$size <- .lrint(mdl, "size", 1, 1000, 1L, fn)
  m$lev <- .lrlev(mdl, fn, if (fm == "binomial") "two" else "none")
  m$wts <- .lrdbl(mdl, "wts", m$size * (m$p + 2L) + 1L, fn)
  m
}

#' The model of poltr() or ctrhon(), checked.
#' @noRd
.lrpq <- function(mdl, m, fn) {
  im <- .Machine$integer.max
  var <- .frint(mdl, "var", -1, m$p - 1, fn)
  nn <- length(var)
  if (!nn) .ckstop(fn, "`mdl$var` must have a value per node")
  m$var <- var
  m$cut <- .lrdbl(mdl, "cut", nn, fn)
  m$lft <- .lrint(mdl, "lft", -1, im, nn, fn)
  m$rgt <- .lrint(mdl, "rgt", -1, im, nn, fn)
  lf <- var < 0L
  if (m$kind == "poltr") {
    m$act <- .lrint(mdl, "act", 0, im, nn, fn)
    if (any(lf & m$act < 1L)) {
      .ckstop(fn, "`mdl`: leaf %d has no action", which(lf & m$act < 1L)[1L] -
                1L)
    }
  } else {
    m$est <- .lrdbl(mdl, "est", nn, fn, na = TRUE)
  }
  .lrnodes(c(0L, nn), var, m$lft, m$rgt, NULL, NULL, NULL, fn)
  m
}
