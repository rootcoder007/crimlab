#' Snap points to street segments and count them per segment
#'
#' Joins each point (an incident) to the nearest line (a street segment
#' of a centreline file), with the distance to it and the place along it,
#' and counts the points of each line: the unit at which the law of crime
#' concentration is stated (Weisburd 2015). A point further than `maxd`
#' from every line is left unassigned.
#'
#' A line is a polyline of two or more vertices; its pieces are the
#' straight stretches between consecutive vertices. For a point \eqn{p}
#' and a piece from \eqn{a} to \eqn{b},
#' \deqn{u = \min\Big(1, \max\Big(0, \frac{(p - a) \cdot (b - a)}{|b -
#'   a|^2}\Big)\Big), \qquad q = a + u (b - a), \qquad d = |p - q|,}{u =
#'   min(1, max(0, (p - a) . (b - a) / |b - a|^2)), q = a + u (b - a), d =
#'   |p - q|,}
#' (\eqn{u = 0} for a piece of no length), and the point goes to the line
#' holding the piece of least \eqn{d}; `pos` is the length of the line up
#' to the foot \eqn{q} over the length of the line. Ties: distances within
#' \eqn{10^{-9}}{1e-9} of the least, relative to it, count as equal, and
#' the point goes to the first of the tied lines in the order of `cnt`
#' (and to its first tied piece); `ties` holds the number of lines tied
#' for each point, more than 1 for a point at an intersection or
#' geocoded to one, whose segment is then arbitrary.
#'
#' The pieces are indexed on a uniform grid of about as many cells as
#' there are pieces, and each point looks through the cells around it in
#' growing squares until nothing unseen can be nearer than what it has
#' found, which is exact. For points and lines spread over the same
#' extent the work grows in proportion to the points plus the pieces
#' (50,000 points on 50,000 segments take seconds); the worst case, every
#' point far from every line or every piece spanning the whole extent, is
#' the product of the two. A point more than 32 cells from its nearest
#' line is compared with every piece.
#'
#' Coordinates are planar, in one unit (metres, say), and `dist`, `len`
#' and `maxd` are in that unit. With `lonlat = TRUE` the coordinates are
#' longitude and latitude in degrees and are projected by [eqproj()] about
#' the centre of the lines' vertices, so that lengths are in metres (right
#' to 3.1e-5 relative within 100 km of the centre); columns named `lon`
#' and `lat` without `lonlat = TRUE` are refused, as degrees are not a distance.
#'
#' `conc` reports the concentration of the snapped points: `half` (and
#' `quarter`) is the smallest share of the lines that holds at least half
#' (a quarter) of them, the measure of Weisburd (2015), and `zero` the
#' share of lines without a point. `cconc(r$cnt$n)` gives the Gini
#' coefficient, the Lorenz curve and the comparison with chance, which
#' matters when there are fewer points than lines (Bernasco and Steenbeek 2017).
#'
#' Notation: points \eqn{p_i}, lines \eqn{\ell}{l} with pieces \eqn{(a,
#' b)}, \eqn{|\cdot|}{|.|} the Euclidean norm; `rate` \eqn{= n_\ell /
#' \mathrm{len}_\ell}{= n_l / len_l}. Assumptions: a point belongs to the
#' street segment nearest to its recorded location (geocoding to the
#' segment, not to a building set back from it), and the centreline file
#' covers the area; counts per unit length assume events spread along a line.
#'
#' Missing values: a point with a missing coordinate gets `NA` in every
#' column and is counted in `miss`; a missing coordinate or label in `seg`
#' is refused.
#'
#' Errors: `x` and `y` not coordinates of one length; `seg` not a data
#' frame of `x`, `y` and `id` or a list of two-column matrices; a line
#' with fewer than two vertices; a coordinate of `seg` missing or not
#' finite; `maxd` not a number from 0; `lonlat` not `TRUE` or `FALSE`.
#'
#' @param x,y The points: `x` and `y` numeric vectors, or `x` a matrix or
#'   data frame with columns named `x` and `y` (or `lon` and `lat`; an
#'   unnamed two-column matrix is read in that order) and `y` `NULL`.
#' @param seg The lines, in one of two forms: a data frame with a row per
#'   vertex, in order along each line, and columns `x`, `y` (or `lon`,
#'   `lat`) and `id` (the line's label; the lines are then in the sorted
#'   order of their labels), the form [pinpl()] takes for polygons; or a
#'   list with one two-column matrix of vertices per line, named by the
#'   lines' labels (numbered when unnamed; the lines are then in the order
#'   of the list). Required: the default `NULL` is refused.
#' @param maxd The greatest distance at which a point is assigned: one
#'   number from 0, `Inf` (the default) for no limit.
#' @param lonlat `FALSE` (planar coordinates) or `TRUE` (longitude and
#'   latitude in degrees). Default `FALSE`.
#' @return A list of class `snapln`: `pts`, a data frame with a row per
#'   point in input order (`seg` the label of its line, `NA` beyond
#'   `maxd`; `dist`; `pos`; `ties`; `fx` and `fy`, the foot on the line,
#'   in the planar coordinates); `cnt`, a data frame with a row per line
#'   (`id`, `len` its length, `n` its points and `rate`, the points per
#'   unit of length, `NA` for a line of no length); `conc`, a named vector
#'   (`segs`, `n` the points assigned, `half`, `quarter`, `zero`); `ties`,
#'   the points with more than one nearest line; `out`, the points beyond
#'   `maxd`; and `miss`.
#' @references
#'   Weisburd, D. (2015). The law of crime concentration and the
#'   criminology of place. *Criminology*, 53(2), 133-157.
#'   \doi{10.1111/1745-9125.12070}
#'
#'   Weisburd, D., Bushway, S., Lum, C. and Yang, S.-M. (2004).
#'   Trajectories of crime at places: a longitudinal study of street
#'   segments in the city of Seattle. *Criminology*, 42(2), 283-322.
#'   \doi{10.1111/j.1745-9125.2004.tb00521.x}
#'
#'   Bernasco, W. and Steenbeek, W. (2017). More places than crimes:
#'   implications for evaluating the law of crime concentration at place.
#'   *Journal of Quantitative Criminology*, 33(3), 451-467.
#'   \doi{10.1007/s10940-016-9324-7}
#' @seealso [cconc()] for the concentration of the counts, [pinpl()] for
#'   points in polygons, [eqproj()] for the projection.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' seg <- data.frame(id = c("s1", "s1", "s2", "s2"), x = c(0, 10, 10, 10),
#'                   y = c(0, 0, 0, 8))
#' r <- snapln(c(3, 9, 12, 5), c(2, 1, 4, -1), seg = seg)
#' r$pts
#' r$cnt
#' # the same lines as a list of matrices, and a cut-off
#' ln <- list(s1 = cbind(c(0, 10), c(0, 0)), s2 = cbind(c(10, 10), c(0, 8)))
#' snapln(cbind(c(3, 30), c(2, 2)), seg = ln, maxd = 5)$pts
#' @export
snapln <- function(x, y = NULL, seg = NULL, maxd = Inf, lonlat = FALSE) {
  fn <- "snapln"
  lonlat <- .ckflag(lonlat, "lonlat", fn)
  if (!is.numeric(maxd) || length(maxd) != 1L || is.na(maxd) || maxd < 0) {
    .ckstop(fn, "`maxd` must be one number from 0")
  }
  p <- .snxy(x, y, lonlat, fn)
  if (is.null(seg)) .ckstop(fn, "`seg` is missing: give the lines")
  s <- .snseg(seg, lonlat, fn)
  ok <- !(is.na(p[["x"]]) | is.na(p[["y"]]))
  if (lonlat) {
    v <- .snprj(p, s, ok)
    p <- v$p
    s <- v$s
  }
  g <- .snpcs(s)
  n <- length(ok)
  r <- .snnear(p[["x"]][ok], p[["y"]][ok], g)
  pc <- rep(NA_integer_, n)
  pc[ok] <- r[["pc"]]
  tie <- rep(NA_integer_, n)
  tie[ok] <- r[["ties"]]
  f <- .snfoot(p[["x"]], p[["y"]], g, pc)
  far <- !is.na(f[["d"]]) & f[["d"]] > maxd
  ln <- g[["ln"]][pc]
  ln[far] <- NA_integer_
  pos <- (g[["cum"]][pc] + f[["u"]] * g[["pl"]][pc]) / g[["len"]][ln]
  pos[!is.na(ln) & g[["len"]][ln] == 0] <- 0
  f[["qx"]][far] <- NA_real_
  f[["qy"]][far] <- NA_real_
  tie[far] <- NA_integer_
  k <- tabulate(ln, length(s[["id"]]))
  cnt <- data.frame(id = s[["id"]], len = g[["len"]], n = k,
                    rate = ifelse(g[["len"]] > 0, k / g[["len"]], NA_real_),
                    stringsAsFactors = FALSE)
  structure(
    list(
      pts = data.frame(seg = s[["id"]][ln], dist = f[["d"]], pos = pos,
                       ties = tie, fx = f[["qx"]], fy = f[["qy"]],
                       stringsAsFactors = FALSE),
      cnt = cnt, conc = .snconc(k),
      ties = sum(tie > 1L, na.rm = TRUE), out = sum(far), miss = sum(!ok)
    ),
    class = "snapln"
  )
}

#' @export
print.snapln <- function(x, ...) {
  v <- x[["conc"]]
  cat("snapln: ", v[["n"]], " of ", nrow(x[["pts"]]), " points on ",
      sum(x[["cnt"]][["n"]] > 0), " of ", v[["segs"]], " lines", sep = "")
  if (x[["out"]] > 0) cat("; ", x[["out"]], " beyond `maxd`", sep = "")
  if (x[["miss"]] > 0) cat("; ", x[["miss"]], " missing", sep = "")
  cat("\n")
  if (v[["n"]] > 0) {
    cat("distance: median ",
        format(stats::median(x[["pts"]][["dist"]], na.rm = TRUE)), ", max ",
        format(max(x[["pts"]][["dist"]], na.rm = TRUE)), "; ", x[["ties"]],
        " points tied between lines\n",
        format(signif(100 * v[["half"]], 3)),
        "% of the lines hold half of the points; ",
        format(signif(100 * v[["zero"]], 3)), "% hold none\n", sep = "")
  }
  invisible(x)
}

#' Longitude and latitude of the line vertices `s` and the points `p`
#' (rows `ok`) projected by eqproj() about the centre of the vertices.
#' @keywords internal
#' @noRd
.snprj <- function(p, s, ok) {
  v <- eqproj(s[["vx"]], s[["vy"]])
  ce <- attr(v, "centre")
  s[["vx"]] <- v[["x"]]
  s[["vy"]] <- v[["y"]]
  if (any(ok)) {
    q <- eqproj(p[["x"]][ok], p[["y"]][ok], lon0 = ce[[1L]],
                lat0 = ce[[2L]])
    p[["x"]][ok] <- q[["x"]]
    p[["y"]][ok] <- q[["y"]]
  }
  list(p = p, s = s)
}

#' The points as two numeric vectors of one length (missing values kept).
#' @noRd
.snxy <- function(x, y, lonlat, fn) {
  if (is.null(y)) {
    if (length(dim(x)) != 2L) {
      .ckstop(fn, paste("`y` is missing: give `x` and `y`, or a matrix or",
                        "data frame of coordinates as `x`"))
    }
    j <- .snxyc(colnames(x), ncol(x), lonlat, "x", fn)
    y <- x[, j[2L]]
    x <- x[, j[1L]]
  }
  if (!is.numeric(x) || !is.numeric(y) || length(x) != length(y)) {
    .ckstop(fn, "`x` and `y` must be numbers, one pair per point")
  }
  x <- as.numeric(x)
  y <- as.numeric(y)
  if (any(is.infinite(x) | is.infinite(y))) {
    .ckstop(fn, "`x` and `y` must be finite or missing")
  }
  list(x = x, y = y)
}

#' The positions of the two coordinate columns among the names `nm` of
#' `nc` columns: x and y, or lon and lat (with lonlat only), or the two
#' columns of an unnamed pair.
#' @noRd
.snxyc <- function(nm, nc, lonlat, what, fn) {
  j <- match(c("x", "y"), nm)
  if (anyNA(j) && !is.null(nm)) {
    j <- match(c("lon", "lat"), nm)
    if (!anyNA(j) && !lonlat) {
      .ckstop(fn, "columns lon and lat hold degrees: set `lonlat = TRUE`")
    }
  }
  if (anyNA(j) && is.null(nm) && nc == 2L) j <- 1:2
  if (anyNA(j)) {
    .ckstop(fn, paste("`%s` must have columns named x and y, or lon and",
                      "lat, or be a matrix of two unnamed columns"), what)
  }
  j
}

#' The lines: their labels `id` in output order, the vertices `vx`, `vy`
#' sorted by line and the line `vl` of each vertex.
#' @noRd
.snseg <- function(seg, lonlat, fn) {
  if (is.data.frame(seg)) {
    if (!"id" %in% names(seg) || !nrow(seg)) {
      .ckstop(fn, paste("`seg` must be a data frame of x, y and id, or a",
                        "list of two-column matrices"))
    }
    j <- .snxyc(names(seg), 0L, lonlat, "seg", fn)
    l <- .eblab(seg[["id"]], "seg$id", fn)
    o <- order(l[["code"]])
    id <- l[["lev"]]
    vl <- l[["code"]][o]
    vx <- seg[[j[1L]]][o]
    vy <- seg[[j[2L]]][o]
  } else {
    ok <- is.list(seg) && length(seg) &&
      all(vapply(seg, function(m) {
        is.numeric(m) && length(dim(m)) == 2L && ncol(m) == 2L
      }, NA))
    if (!ok) {
      .ckstop(fn, paste("`seg` must be a data frame of x, y and id, or a",
                        "list of two-column matrices"))
    }
    id <- names(seg)
    if (is.null(id)) id <- as.character(seq_along(seg))
    if (anyNA(id) || anyDuplicated(id) || !all(nzchar(id))) {
      .ckstop(fn, "the names of `seg` must be the lines' labels, each once")
    }
    vl <- rep.int(seq_along(seg), vapply(seg, nrow, 1L))
    vx <- unlist(lapply(seg, function(m) m[, 1L]), use.names = FALSE)
    vy <- unlist(lapply(seg, function(m) m[, 2L]), use.names = FALSE)
  }
  if (!is.numeric(vx) || !is.numeric(vy) ||
        !all(is.finite(vx) & is.finite(vy))) {
    .ckstop(fn, "the coordinates of `seg` must be finite numbers")
  }
  few <- tabulate(vl, length(id)) < 2L
  if (any(few)) {
    .ckstop(fn, "each line of `seg` needs two or more vertices (line %s)",
            id[few][1L])
  }
  list(id = id, vx = as.numeric(vx), vy = as.numeric(vy), vl = vl)
}

#' The pieces of the lines: ends (ax, ay) to (bx, by), their line `ln`,
#' length `pl` and the length `cum` of the line before them; `len`, the
#' length of each line.
#' @noRd
.snpcs <- function(s) {
  nv <- length(s[["vl"]])
  a <- which(s[["vl"]][-nv] == s[["vl"]][-1L])
  ax <- s[["vx"]][a]
  ay <- s[["vy"]][a]
  bx <- s[["vx"]][a + 1L]
  by <- s[["vy"]][a + 1L]
  ln <- s[["vl"]][a]
  pl <- sqrt((bx - ax) * (bx - ax) + (by - ay) * (by - ay))
  cum <- stats::ave(pl, ln, FUN = function(v) cumsum(v) - v)
  list(ax = ax, ay = ay, bx = bx, by = by, ln = ln, pl = pl, cum = cum,
       len = as.vector(rowsum(pl, ln)))
}

#' The squared distance of points to pieces, pair by pair, the foot (qx,
#' qy) and its place u along the piece.
#' @noRd
.snd2 <- function(px, py, ax, ay, bx, by) {
  dx <- bx - ax
  dy <- by - ay
  l2 <- dx * dx + dy * dy
  u <- ((px - ax) * dx + (py - ay) * dy) / l2
  u[l2 == 0] <- 0
  u <- pmin(1, pmax(0, u))
  # the ends themselves, so that pieces meeting at a vertex tie exactly
  qx <- ifelse(u >= 1, bx, ax + u * dx)
  qx <- ifelse(u <= 0, ax, qx)
  qy <- ifelse(u >= 1, by, ay + u * dy)
  qy <- ifelse(u <= 0, ay, qy)
  list(d2 = (px - qx) * (px - qx) + (py - qy) * (py - qy), u = u, qx = qx,
       qy = qy)
}

#' The grid over the pieces: square cells of side h from (x0, y0), nx by
#' ny, and the pieces whose bounding box meets each occupied cell (`pid`
#' from `start`, `cnt` of them, for the cell keys `key`).
#' @noRd
.sngrid <- function(g) {
  np <- length(g[["ax"]])
  x0 <- min(g[["ax"]], g[["bx"]])
  y0 <- min(g[["ay"]], g[["by"]])
  w <- max(max(g[["ax"]], g[["bx"]]) - x0, max(g[["ay"]], g[["by"]]) - y0)
  h <- if (w > 0) w / ceiling(sqrt(np)) else 1
  repeat {
    i0 <- floor((pmin(g[["ax"]], g[["bx"]]) - x0) / h)
    i1 <- floor((pmax(g[["ax"]], g[["bx"]]) - x0) / h)
    j0 <- floor((pmin(g[["ay"]], g[["by"]]) - y0) / h)
    j1 <- floor((pmax(g[["ay"]], g[["by"]]) - y0) / h)
    tot <- (i1 - i0 + 1) * (j1 - j0 + 1)
    # long pieces fill many cells: coarser cells until the index is small
    if (sum(tot) <= 16 * np + 64) break
    h <- 2 * h
  }
  nx <- max(i1) + 1
  ny <- max(j1) + 1
  pid <- rep.int(seq_len(np), tot)
  k <- sequence(tot) - 1
  wx <- (i1 - i0 + 1)[pid]
  key <- i0[pid] + k %% wx + nx * (j0[pid] + k %/% wx)
  o <- order(key, pid)
  key <- key[o]
  uk <- unique(key)
  list(x0 = x0, y0 = y0, h = h, nx = nx, ny = ny, pid = pid[o], key = uk,
       start = match(uk, key), cnt = tabulate(match(key, uk)))
}

#' The nearest piece of each point (no missing coordinates) and the
#' number of lines tied for it.
#' @noRd
.snnear <- function(px, py, g) {
  n <- length(px)
  if (!n) return(list(pc = integer(0), ties = integer(0)))
  gr <- .sngrid(g)
  # note: points in blocks of 20,000 keep the candidate lists small
  b <- split(seq_len(n), (seq_len(n) - 1L) %/% 20000L)
  r <- lapply(b, function(i) .snblk(px[i], py[i], g, gr))
  list(pc = unlist(lapply(r, `[[`, "pc"), use.names = FALSE),
       ties = unlist(lapply(r, `[[`, "ties"), use.names = FALSE))
}

#' The search of .snnear() for one block of points over the grid gr.
#' @noRd
.snblk <- function(px, py, g, gr) {
  n <- length(px)
  ci <- floor((px - gr[["x0"]]) / gr[["h"]])
  cj <- floor((py - gr[["y0"]]) / gr[["h"]])
  # the rings of cells before the grid is reached
  r0 <- pmax(0, -ci, ci - (gr[["nx"]] - 1), -cj, cj - (gr[["ny"]] - 1))
  best <- rep(Inf, n)
  cp <- list()
  cq <- list()
  cd <- list()
  act <- which(r0 <= 32)
  r <- 0
  while (length(act) && r <= 32) {
    u <- act[r0[act] <= r]
    if (length(u)) {
      c1 <- .snring(u, ci, cj, r, gr, px, py, g)
      best[u] <- pmin(best[u], c1[["best"]])
      cp[[length(cp) + 1L]] <- c1[["pt"]]
      cq[[length(cq) + 1L]] <- c1[["pc"]]
      cd[[length(cd) + 1L]] <- c1[["d2"]]
    }
    # nothing outside the squares seen so far is nearer than r h
    lim <- r * gr[["h"]]
    act <- act[best[act] >= lim * lim * (1 - 1e-8)]
    r <- r + 1
  }
  far <- sort(union(act, which(r0 > 32)))
  if (length(far)) {
    c1 <- .snall(far, px, py, g)
    cp[[length(cp) + 1L]] <- c1[["pt"]]
    cq[[length(cq) + 1L]] <- c1[["pc"]]
    cd[[length(cd) + 1L]] <- c1[["d2"]]
  }
  .snpick(unlist(cp), unlist(cq), unlist(cd), g[["ln"]], n)
}

#' The pieces in the ring r of cells around each of the points u, with
#' their squared distances, and the least of them per point.
#' @noRd
.snring <- function(u, ci, cj, r, gr, px, py, g) {
  if (r == 0) {
    ox <- 0
    oy <- 0
  } else {
    s <- seq(-r, r)
    ox <- c(s, s, rep(-r, 2 * r - 1), rep(r, 2 * r - 1))
    oy <- c(rep(-r, 2 * r + 1), rep(r, 2 * r + 1), s[-c(1, 2 * r + 1)],
            s[-c(1, 2 * r + 1)])
  }
  pt <- rep(u, each = length(ox))
  cx <- ci[pt] + ox
  cy <- cj[pt] + oy
  in. <- cx >= 0 & cx < gr[["nx"]] & cy >= 0 & cy < gr[["ny"]]
  m <- match(cx[in.] + gr[["nx"]] * cy[in.], gr[["key"]])
  pt <- pt[in.][!is.na(m)]
  m <- m[!is.na(m)]
  k <- gr[["cnt"]][m]
  pc <- gr[["pid"]][rep.int(gr[["start"]][m], k) + sequence(k) - 1L]
  pt <- rep.int(pt, k)
  d2 <- .snd2(px[pt], py[pt], g[["ax"]][pc], g[["ay"]][pc], g[["bx"]][pc],
              g[["by"]][pc])[["d2"]]
  best <- rep(Inf, length(u))
  if (length(pt)) {
    b <- tapply(d2, match(pt, u), min)
    best[as.integer(names(b))] <- b
  }
  list(pt = pt, pc = pc, d2 = d2, best = best)
}

#' Every piece for each of the points u, kept where within the tie
#' tolerance of the point's least distance.
#' @noRd
.snall <- function(u, px, py, g) {
  np <- length(g[["ax"]])
  pcs <- seq_len(np)
  # note: one point at a time against all pieces; chunk the points if
  # far-off points ever become the common case
  r <- lapply(u, function(i) {
    d2 <- .snd2(px[i], py[i], g[["ax"]], g[["ay"]], g[["bx"]],
                g[["by"]])[["d2"]]
    k <- pcs[d2 <= min(d2) * (1 + 2e-9)]
    list(pt = rep(i, length(k)), pc = k, d2 = d2[k])
  })
  list(pt = unlist(lapply(r, `[[`, "pt")), pc = unlist(lapply(r, `[[`, "pc")),
       d2 = unlist(lapply(r, `[[`, "d2")))
}

#' From the candidate pairs (point, piece, squared distance): each point's
#' piece, the first by line then piece among those within the tolerance
#' of the least distance, and the number of lines so tied.
#' @noRd
.snpick <- function(pt, pc, d2, ln, n) {
  mn <- rep(Inf, n)
  o <- order(pt, d2)
  f <- o[!duplicated(pt[o])]
  mn[pt[f]] <- d2[f]
  k <- d2 <= mn[pt] * (1 + 2e-9)
  pt <- pt[k]
  pc <- pc[k]
  o <- order(pt, ln[pc], pc)
  pt <- pt[o]
  pc <- pc[o]
  f <- !duplicated(pt)
  out <- rep(NA_integer_, n)
  out[pt[f]] <- pc[f]
  list(pc = out,
       ties = tabulate(pt[!duplicated(cbind(pt, ln[pc]))], n))
}

#' The distance d, foot (qx, qy) and place u of each point on its piece
#' `pc` (NA without one).
#' @noRd
.snfoot <- function(px, py, g, pc) {
  r <- .snd2(px, py, g[["ax"]][pc], g[["ay"]][pc], g[["bx"]][pc],
             g[["by"]][pc])
  list(d = sqrt(r[["d2"]]), u = r[["u"]], qx = r[["qx"]], qy = r[["qy"]])
}

#' The concentration of the counts k over the lines.
#' @noRd
.snconc <- function(k) {
  tot <- sum(k)
  cs <- cumsum(sort(k, decreasing = TRUE))
  sh <- function(f) {
    if (tot > 0) which(cs >= f * tot)[1L] / length(k) else NA_real_
  }
  c(segs = length(k), n = tot, half = sh(0.5), quarter = sh(0.25),
    zero = mean(k == 0))
}
