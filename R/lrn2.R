# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)

#' The learners whose kept model ("crimlab model") the core's `lrpk`
#' kernel reads: their objects keep it in `port`.
#' @noRd
.lr2k <- c("rsfor", "xgbst", "dnnfit", "svmkr")

#' The forecasts of a kept model of .lr2k at the matrix z (classes as a
#' factor in the model's levels).
#' @noRd
.lr2p <- function(port, z, type = NULL) {
  r <- .Call(C_clab_r_svk, "lrpk", list(mdl = port, newx = z, type = type))
  if (is.character(r$pred)) factor(r$pred, r$lev) else r$pred
}

#' The kept model of .lr2k in mdl (a fitted object, a list, JSON text or a
#' JSON file), or NULL when mdl is none of them.
#' @noRd
.lr2get <- function(mdl) {
  if (inherits(mdl, .lr2k)) {
    return(mdl$port)
  }
  if (is.character(mdl) && length(mdl) == 1L && !is.na(mdl)) {
    if (!grepl("^\\s*\\{", mdl) && file.exists(mdl)) {
      mdl <- paste(readLines(mdl, warn = FALSE, encoding = "UTF-8"),
                   collapse = "\n")
    }
    mdl <- tryCatch(.odjson(mdl), error = function(e) NULL)
    if (is.list(mdl)) mdl[] <- lapply(mdl, .frv)
  }
  if (is.list(mdl) && identical(.frv(mdl$fmt), "crimlab model") &&
        isTRUE(.frv(mdl$kind) %in% .lr2k)) {
    return(mdl)
  }
  NULL
}

#' lrprd() for a kept model of .lr2k: `pred` (and `lev` for classes).
#' @noRd
.lr2prd <- function(m, newx, type, fn) {
  p <- .frv(m$p)
  nm <- .frtxt(m$nm)
  if (!is.numeric(p) || length(p) != 1L || length(nm) != p) {
    .ckstop(fn, "`mdl$nm` must name the columns")
  }
  z <- .lrnnew(newx, list(ncat = integer(p), lev = vector("list", p),
                          nm = nm), fn)
  r <- .Call(C_clab_r_svk, "lrpk", list(mdl = m, newx = z, type = type))
  if (is.character(r$pred)) r$pred <- factor(r$pred, r$lev)
  r
}

#' The surrogate splits of a kept cartr() model (lrprd), checked: soff
#' (nn + 1 offsets from 0), svar, scut, sdir (0 or 1), sagr, maj (0 or 1),
#' scat (-1, or the offset in scs of a categorical surrogate's levels) and
#' scs (-1, 0 or 1 for each level of such a column).
#' @noRd
.lrsur <- function(mdl, m, nn, fn) {
  im <- .Machine$integer.max
  so <- .lrint(mdl, "soff", 0, im, nn + 1L, fn)
  S <- so[nn + 1L]
  if (so[1L] != 0L || any(diff(so) < 0L)) {
    .ckstop(fn, "`mdl$soff` must rise from 0")
  }
  m$soff <- so
  m$svar <- if (S) .lrint(mdl, "svar", 0, m$p - 1, S, fn) else integer(0)
  m$scut <- if (S) .lrdbl(mdl, "scut", S, fn) else numeric(0)
  m$sdir <- if (S) .lrint(mdl, "sdir", 0, 1, S, fn) else integer(0)
  m$sagr <- if (S) .lrdbl(mdl, "sagr", S, fn) else numeric(0)
  m$maj <- .lrint(mdl, "maj", 0, 1, nn, fn)
  m$scs <- if (length(.frv(mdl$scs))) .frint(mdl, "scs", -1, 1, fn) else
    integer(0)
  m$scat <- if (S) .lrint(mdl, "scat", -1, length(m$scs), S, fn) else
    integer(0)
  L <- m$ncat[m$svar + 1L]
  bad <- m$scat >= 0L & (L == 0L | m$scat + L > length(m$scs))
  if (any(bad) || any(m$scat < 0L & L > 0L)) {
    .ckstop(fn, paste("`mdl$scat` must place a block of levels per",
                      "categorical surrogate"))
  }
  m
}
