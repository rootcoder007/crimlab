# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)
#
# Shared parts of the baseline learners whose computation lives in the
# portable core (src/ldafit.cpp, knnfit.cpp, nbfit.cpp, qrfor.cpp,
# gamfit.cpp on the kernel table of src/svk.h): the call of a kernel, the
# kept model ("crimlab model", version 1) with the column names and class
# labels added, and the factors and matrices of a result.

#' Calls the learner kernel `fn` on `args` (NULL arguments left out).
#' @noRd
.l2k <- function(fn, args) {
  .Call(C_clab_r_svk, fn, args[!vapply(args, is.null, NA)])
}

#' The kernel's model with R's column names `nm` and class labels `lev`
#' in place of the kernel's defaults.
#' @noRd
.l2nm <- function(m, nm, lev = NULL) {
  m$nm <- nm
  if (length(lev)) m$lev <- lev
  m
}

#' Class codes from 0 as a factor of the labels.
#' @noRd
.l2fac <- function(k, lev) factor(lev[k + 1L], lev)

#' A matrix of class probabilities with the labels as column names.
#' @noRd
.l2pm <- function(P, lev) {
  P <- matrix(P, ncol = length(lev))
  dimnames(P) <- list(NULL, lev)
  P
}

# The kinds lrprd() hands to their own kernels.
.l2kinds <- c("ldafit", "knnfit", "nbfit", "qrfor", "gamfit")

#' The kept model of one of .l2kinds in `x` (a fit, its `mdl`, or JSON
#' text or a file of it), or NULL for any other model.
#' @noRd
.l2is <- function(x) {
  if (inherits(x, .l2kinds)) {
    return(x$mdl)
  }
  if (is.character(x) && length(x) == 1L && !is.na(x)) {
    if (!grepl("^\\s*\\{", x) && file.exists(x)) {
      x <- paste(readLines(x, warn = FALSE, encoding = "UTF-8"),
                 collapse = "\n")
    }
    x <- tryCatch(.odjson(x), error = function(e) NULL)
    if (is.list(x)) x <- lapply(x, .l2mat)
  }
  kd <- if (is.list(x)) .frv(x$kind)
  if (is.character(kd) && length(kd) == 1L && kd %in% .l2kinds) x
}

#' A JSON array of rows (equal lengths, numbers or null) as a matrix.
#' @noRd
.l2mat <- function(v) {
  if (!is.list(v) || !length(v)) {
    return(if (is.list(v) && !length(v)) NULL else v)
  }
  sc <- function(e) is.null(e) || (!is.list(e) && is.numeric(e))
  # .odjson() reads a JSON array as a list: a row is a list of numbers
  rw <- vapply(v, function(e) {
    is.list(e) && length(e) > 0L && all(vapply(e, sc, NA))
  }, NA)
  if (all(rw) && length(unique(lengths(v))) == 1L) {
    return(do.call(rbind, lapply(v, function(e) {
      vapply(e, function(z) if (is.null(z)) NA_real_ else z, 0)
    })))
  }
  num <- vapply(v, sc, NA)
  if (all(num) && length(unique(lengths(v))) == 1L && lengths(v)[1L] > 1L) {
    return(do.call(rbind, lapply(v, as.numeric)))
  }
  if (all(num)) {
    return(vapply(v, function(e) if (is.null(e)) NA_real_ else e[1L], 0))
  }
  one <- function(e) is.character(e) && length(e) == 1L
  if (all(vapply(v, one, NA))) unlist(v) else v
}

#' lrprd() for the kinds of .l2kinds: forecasts at `newx` by the kernel.
#' @noRd
.l2prd <- function(m, newx) {
  nm <- as.character(unlist(m$nm))
  xl <- if (!is.null(m$xlev)) {
    lapply(m$xlev, function(l) as.character(unlist(l)))
  }
  nc <- if (!is.null(m$ncat)) as.integer(unlist(m$ncat))
  z <- .lrnnew(newx, .lrxi(list(p = length(nm), nm = nm, xlev = xl,
                                ncat = nc)),
               "lrprd")
  if (!is.null(m$ncat) && any(z[, unlist(m$ncat) > 0] < 0)) {
    .ckstop("lrprd", "`newx` holds a category not seen in `x`")
  }
  r <- .l2k(.frv(m$kind), list(mdl = m, newx = z))
  lev <- as.character(unlist(m$lev))
  if (!is.null(r$class)) {
    P <- if (is.null(r$post)) r$prob else r$post
    return(list(pred = .l2fac(r$class, lev), prob = .l2pm(P, lev),
                lev = lev))
  }
  if (!is.null(r$q)) {
    return(list(pred = .qrq(r$q, unlist(m$tau)), mean = r$mean))
  }
  list(pred = r$pred)
}
