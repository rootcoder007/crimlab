#' Gravity model of crime trip distribution
#'
#' Trips between zones (offenders' origin zones to the zones where they
#' offend) from the trips produced by each origin, the trips attracted by
#' each destination and an impedance that falls with the cost of travel:
#' the trip distribution step of the crime travel demand model of
#' CrimeStat IV, singly or doubly constrained.
#'
#' @section Setting and notation:
#' Origins \eqn{i = 1, \dots, I}{i = 1, ..., I} with productions
#' \eqn{O_i \ge 0}{O_i >= 0}; destinations \eqn{j = 1, \dots, J}{j = 1,
#' ..., J} with attractions \eqn{D_j \ge 0}{D_j >= 0}; costs
#' \eqn{c_{ij}}{c_ij} (distance, time); impedance \eqn{f_{ij} =
#' e^{-\beta c_{ij}}}{f_ij = exp(-beta c_ij)} (`fun = "negexp"`),
#' \eqn{c_{ij}^{-\beta}}{c_ij^(-beta)} (`"power"`), with \eqn{\beta}{beta}
#' = `par`, or a given matrix `imp`. The model (Levine 2013, eq. 28.12,
#' 28.14-28.16; Wilson 1970) is \eqn{T_{ij} = a_i O_i^{\lambda} b_j
#' D_j^{\tau} f_{ij}}{T_ij = a_i O_i^lam b_j D_j^tau f_ij} with
#' \deqn{\text{origin: } a_i = \frac{1}{\sum_j D_j^{\tau} f_{ij}},\ T_{ij}
#'   = O_i a_i D_j^{\tau} f_{ij};\qquad \text{dest: } b_j =
#'   \frac{1}{\sum_i O_i^{\lambda} f_{ij}},\ T_{ij} = D_j b_j
#'   O_i^{\lambda} f_{ij};}{origin: T_ij = O_i D_j^tau f_ij / sum_j D_j^tau
#'   f_ij;  dest: T_ij = D_j O_i^lam f_ij / sum_i O_i^lam f_ij;}
#' and, doubly constrained (`cons = "both"`), \eqn{T_{ij} = a_i O_i b_j
#' D^*_j f_{ij}}{T_ij = a_i O_i b_j D*_j f_ij} with \eqn{D^*_j = D_j \sum_i
#' O_i / \sum_j D_j}{D*_j = D_j sum(O) / sum(D)} (attractions scaled to
#' the total productions, as CrimeStat balances them) and
#' \deqn{a_i = \frac{1}{\sum_j b_j D^*_j f_{ij}}, \qquad b_j =
#'   \frac{1}{\sum_i a_i O_i f_{ij}},}{a_i = 1 / sum_j b_j D*_j f_ij,  b_j =
#'   1 / sum_i a_i O_i f_ij,}
#' so that \eqn{\sum_j T_{ij} = O_i}{sum_j T_ij = O_i} and \eqn{\sum_i
#' T_{ij} = D^*_j}{sum_i T_ij = D*_j}. In the doubly constrained model the
#' exponents \eqn{\lambda, \tau}{lam, tau} are absorbed by the balancing
#' factors and have no effect. It is the maximum-entropy distribution
#' given the totals and the total travel cost (Wilson 1970).
#'
#' @section Algorithm:
#' The single constraints are closed forms. The double constraint is the
#' Furness (iterative proportional fitting) iteration from \eqn{b = 1}{b =
#' 1}: \eqn{a}{a}, then \eqn{b}{b}, until \eqn{\max_i |\sum_j T_{ij} -
#' O_i| \le}{max_i |sum_j T_ij - O_i| <=} `tol` \eqn{\sum_i O_i}{sum(O)}
#' (the column totals are exact after each step), at most `maxit`
#' rounds; `conv` says whether it converged (with a warning in R when it
#' did not). It converges whenever a table with these totals and the
#' zero pattern of \eqn{O_i D_j f_{ij}}{O_i D_j f_ij} exists. Each round is
#' \eqn{O(IJ)}{O(IJ)}.
#'
#' @section Assumptions and failure cases:
#' The impedance and its parameter are taken as given: they are not
#' calibrated here (fit \eqn{\beta}{beta} to observed trip lengths, for
#' example with [jtcal()], or try values and compare `mcost` with the
#' observed mean cost). Trip generation (the productions and attractions,
#' modelled by regression on zone attributes, e.g. [nbreg()]) and the mode
#' split ([mnlogt()]) are separate steps not done here. An origin with
#' trips but no reachable attraction (all \eqn{f_{ij} D_j = 0}{f_ij D_j =
#' 0}), or a destination never reached, is refused. Costs must be positive
#' for the power function.
#'
#' @param o The productions: one number from 0 per origin zone.
#' @param d The attractions: one number from 0 per destination zone.
#' @param cost `NULL` or the `length(o)` by `length(d)` matrix of costs
#'   (needed unless `imp` is given; also used for `mcost`).
#' @param par The decay parameter \eqn{\beta}{beta}: one number from 0.
#'   `NULL` (the default) is accepted only with `imp`, which makes it
#'   unused; without `imp` it must be given.
#' @param fun `"negexp"` or `"power"`. Default `"negexp"`.
#' @param imp `NULL`, or the impedance matrix itself (from 0); then `fun`
#'   and `par` are ignored.
#' @param cons `"both"`, `"origin"` or `"dest"`. Default `"both"`.
#' @param lam,tau The exponents of the productions and attractions in the
#'   singly constrained models. Defaults `lam = 1`, `tau = 1`.
#' @param tol,maxit The tolerance and the most rounds of the balancing.
#'   Defaults `tol = 1e-10`, `maxit = 1000`.
#' @return A list of class `grvty`: `trips` (the origin by destination
#'   matrix), `a`, `b` (the balancing factors; 1 where unused), `orig`,
#'   `dest` (the row and column totals of `trips`), `scale` (the factor
#'   applied to `d`, 1 unless `cons = "both"`), `mcost` (the mean cost of
#'   a trip, `NA` without `cost`), `iter`, `conv`, `cons`.
#' @references Levine, N. (2013). *CrimeStat IV: A Spatial Statistics
#'   Program for the Analysis of Crime Incident Locations*, NCJ 242960
#'   (program version 4.02), ch. 28 (and ch. 25-29 for the whole crime travel
#'   demand model). Ned Levine & Associates, Houston, and the National
#'   Institute of Justice, Washington, DC.
#'
#'   Wilson, A. G. (1970). *Entropy in Urban and Regional Modelling*.
#'   Pion, London.
#'
#'   Ortuzar, J. de D. and Willumsen, L. G. (2011). *Modelling Transport*,
#'   4th ed., ch. 5. Wiley, Chichester. \doi{10.1002/9781119993308}
#' @seealso [jtdecay()], [jtcal()]
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' xy <- cbind(c(0, 1, 2, 0), c(0, 0, 1, 2))
#' cst <- as.matrix(dist(xy))
#' g <- grvty(o = c(40, 10, 25, 5), d = c(20, 30, 20, 10), cost = cst,
#'            par = 0.8)
#' round(g$trips, 2)
#' plot(g)
#' @export
grvty <- function(o, d, cost = NULL, par = NULL, fun = "negexp", imp = NULL,
                  cons = "both", lam = 1, tau = 1, tol = 1e-10,
                  maxit = 1000) {
  r <- .sv("grvty", list(o = o, d = d, cost = cost, par = par, fun = fun,
                         imp = imp, cons = cons, lam = lam, tau = tau,
                         tol = tol, maxit = maxit), "spfit")
  if (!isTRUE(r$conv)) {
    warning("grvty: the balancing did not converge in ", r$iter,
            " rounds.", call. = FALSE)
  }
  r
}

#' @rdname grvty
#' @param x A `grvty` result.
#' @param ... Passed to the plotting layer.
#' @param main,pal Title and palette as in [plotm].
#'   `NULL`, the defaults, give the default title and the session palette.
#' @return `plot()`: the drawn cells, invisibly.
#' @export
plot.grvty <- function(x, ..., main = NULL, pal = NULL) {
  .pck(x, "grvty", "trips")
  m <- x$trips
  dimnames(m) <- list(seq_len(nrow(m)), seq_len(ncol(m)))
  invisible(.pmat(m, .pmain(main, "Trips by origin (rows) and destination"),
                  "Destination", "Origin", lab = round(m, 1), pal = pal,
                  ...))
}
