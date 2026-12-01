#' Linear nearest-neighbour index along a street network
#'
#' Whether incidents along streets (thefts along a highway, robberies on
#' a corridor) lie closer together than points spread at random along the
#' same streets: the linear nearest-neighbour index of CrimeStat IV, with
#' distances along the network (shortest paths between the incidents
#' snapped to the lines) or Manhattan distances (the indirect distances
#' CrimeStat uses).
#'
#' @section Setting and notation:
#' Incidents \eqn{i = 1, \dots, N}{i = 1, ..., N}; \eqn{L}{L} the total
#' length of the street network (the sum of the segment lengths of `seg`,
#' or `len`); \eqn{d_i = \min_{j \ne i} d(i, j)}{d_i = min_(j != i) d(i,
#' j)} the distance from incident \eqn{i}{i} to its nearest neighbour,
#' along the network (`dist = "network"`) or as \eqn{|x_i - x_j| + |y_i -
#' y_j|}{|x_i - x_j| + |y_i - y_j|} (`dist = "manhattan"`). Then
#' \deqn{\bar d = \frac{1}{N}\sum_i d_i, \qquad E_{ran} = 0.5 \frac{L}{N -
#'   1}, \qquad LNNI = \frac{\bar d}{E_{ran}}}{dbar = mean(d_i), E_ran =
#'   0.5 L / (N - 1), LNNI = dbar / E_ran}
#' (Levine 2013, eq. 6.11-6.12, after Hammond and McCullagh 1978). An
#' index below 1 means incidents closer together than at random along the
#' network; above 1, more spread out.
#'
#' @section Inference:
#' CrimeStat's approximate test: with the sample standard deviation
#' \eqn{s = \sqrt{\sum_i (d_i - \bar d)^2 / (N - 1)}}{s = sqrt(sum (d_i -
#' dbar)^2 / (N - 1))} and \eqn{SE = s / \sqrt N}{SE = s / sqrt(N)},
#' \deqn{t = \frac{\bar d - E_{ran}}{SE},}{t = (dbar - E_ran) / SE,}
#' referred to Student's t with \eqn{N - 1}{N - 1} degrees of freedom:
#' `pclu` is the lower tail \eqn{P(T \le t)}{P(T <= t)} (clustering) and
#' `ptwo` twice the smaller tail. It is approximate: the nearest-neighbour
#' distances are not independent, and \eqn{E_{ran}}{E_ran} is the
#' expectation for points uniform along one line of length \eqn{L}{L}, not
#' along a branching network; a Monte Carlo test (points placed uniformly
#' along the lines) is not done here.
#'
#' @section Algorithm:
#' Each incident is snapped to the nearest point of the nearest segment
#' (perpendicular projection, clamped to the segment; of equally near
#' segments, the first); `snap` is that distance. Lines join where vertices
#' have equal
#' coordinates. The network is the graph of vertices and snapped incidents
#' with the segment pieces as edges, and \eqn{d_i}{d_i} is found by
#' Dijkstra's algorithm from each incident, stopping at the first other
#' incident reached: \eqn{O(N (V + E) \log V)}{O(N (V + E) log V)}.
#' Manhattan distances are \eqn{O(N^2)}{O(N^2)}.
#'
#' @section Assumptions and failure cases:
#' Planar coordinates (project longitude and latitude first). Incidents
#' far from every line are still snapped: check `snap`. An incident that
#' reaches no other incident along the lines is refused. Incidents at the
#' same place have distance 0. Lines crossing without a shared vertex do
#' not join (as at a bridge).
#'
#' @param x,y The incidents: `x` and `y` vectors, or a two-column matrix in
#'   `x` with `y = NULL`; at least 3.
#' @param seg `NULL` (the default) or the lines, in the forms of [snapln()]: a
#'   data frame
#'   with columns `x`, `y`, `id` (one row per vertex in order along each
#'   line), or a list of two-column vertex matrices. Needed for network
#'   distances.
#' @param len `NULL` (the default) for the length of `seg`, or the
#'   network length \eqn{L}{L} (it overrides the length of `seg`).
#' @param dist `"network"` or `"manhattan"`. Default `"network"`.
#' @return A list of class `lnnidx`: `stat`, a named vector (`n`, `mean`,
#'   `min`, `max`, `exp`, `index`, `sd`, `se`, `t`, `df`, `pclu`, `ptwo`,
#'   `len`); `nnd` and `nn` (each incident's nearest-neighbour distance and
#'   neighbour, 1-based); `snap` (0 for Manhattan); `dist`; and `x`, `y`
#'   and `seg` (the lines as a data frame of vertices `x`, `y` and line
#'   `id`; absent without lines), for the plot.
#' @references Levine, N. (2013). *CrimeStat IV: A Spatial Statistics
#'   Program for the Analysis of Crime Incident Locations*, NCJ 242960
#'   (program version 4.02), ch. 6, pp. 6.13-6.21. Ned Levine & Associates,
#'   Houston, and the National Institute of Justice, Washington, DC.
#'
#'   Hammond, R. and McCullagh, P. S. (1978). *Quantitative Techniques in
#'   Geography: An Introduction*, 2nd ed., p. 279. Clarendon Press, Oxford.
#'
#'   Dijkstra, E. W. (1(1)959). A note on two problems in connexion with
#'   graphs. *Numerische Mathematik*, 1, 269-271. \doi{10.1007/BF01386390}
#' @seealso [nnidx()] (areal index), [snapln()]
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' rd <- list(a = cbind(c(0, 10), c(0, 0)), b = cbind(c(10, 10), c(0, 6)))
#' set.seed(1)
#' p <- cbind(c(runif(12, 2, 3), 10.1 + rnorm(4, 0, 0.1)),
#'            c(rnorm(12, 0, 0.1), runif(4, 1, 5)))
#' r <- lnnidx(p, seg = rd)
#' r$stat[c("mean", "exp", "index", "t", "pclu")]
#' plot(r)
#' @export
lnnidx <- function(x, y = NULL, seg = NULL, len = NULL, dist = "network") {
  p <- .p4xy(x, y, "lnnidx")
  s <- .p4seg(seg, "lnnidx")
  r <- .sv("lnnidx", list(x = p$x, y = p$y, sx = s$x, sy = s$y, sid = s$id,
                          len = len, dist = dist), "spfit")
  r
}

#' @rdname lnnidx
#' @param ... Passed on to [ptmap()].
#' @param main,col,pal The title, colours and palette, as for [plotm].
#'   `NULL`, the defaults, give the default title, colours from `pal` and
#'   the session palette.
#' @return `plot()`: what [ptmap()] returns, invisibly.
#' @export
plot.lnnidx <- function(x, ..., main = NULL, col = NULL, pal = NULL) {
  .pck(x, "lnnidx", c("stat", "x", "y"))
  s <- x$stat
  ttl <- sprintf("Linear NNI %.3f (t %.2f, p %.3g)", s[["index"]], s[["t"]],
                 s[["pclu"]])
  d <- ptmap(x$x, x$y, ..., main = .pmain(main, ttl), col = col, pal = pal)
  if (!is.null(x$seg)) {
    g <- .p4seg(x$seg, "plot")
    for (k in unique(g$id)) {
      w <- g$id == k
      graphics::lines(g$x[w], g$y[w], col = "#636363")
    }
  }
  invisible(d)
}

#' Lines as flat vertex vectors: x, y and the line number of each vertex.
#' @noRd
.p4seg <- function(seg, fn) {
  if (is.null(seg)) {
    return(list(x = NULL, y = NULL, id = NULL))
  }
  if (is.data.frame(seg)) {
    if (!all(c("x", "y", "id") %in% names(seg))) {
      .ckstop(fn, "`seg` must have columns x, y and id.")
    }
    seg <- lapply(split(seq_len(nrow(seg)), seg$id),
                  function(i) cbind(seg$x[i], seg$y[i]))
  }
  if (!is.list(seg) || !length(seg)) {
    .ckstop(fn, "`seg` must be a data frame or a list of vertex matrices.")
  }
  m <- lapply(seg, function(v) {
    v <- as.matrix(v)
    if (!is.numeric(v) || ncol(v) != 2L) {
      .ckstop(fn, "each line of `seg` must be a two-column numeric matrix.")
    }
    v
  })
  list(x = unlist(lapply(m, function(v) v[, 1]), use.names = FALSE),
       y = unlist(lapply(m, function(v) v[, 2]), use.names = FALSE),
       id = rep(seq_along(m), vapply(m, nrow, 1L)))
}
