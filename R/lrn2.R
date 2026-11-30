# SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception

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
