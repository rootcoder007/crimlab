#' Fit a circle, ellipse, square, rectangle or rhombus to points
#'
#' Finds the centre (and, optionally, dimension weights and a rotation) of
#' the \eqn{l_p}{l_p} ball that passes closest to the given points, by the
#' iterative majorisation of Van Deun and Groenen (2005): the variance of
#' the \eqn{l_p}{l_p} distances from the centre to the points is minimised.
#' `p = 2` fits a circle, `p = 1` a diamond, `p = Inf` a square; with
#' `weight = TRUE` an ellipse, rhombus or rectangle; with `rotate = TRUE`
#' rotated shapes.
#'
#' @param z An \eqn{n \times m}{n x m} matrix of points, \eqn{n \ge 3}{n >= 3}
#'   (two columns with `weight = TRUE`).
#' @param p The Minkowski exponent, \eqn{p \ge 1}{p >= 1} (`Inf` allowed).
#'   Default 2.
#' @param weight `TRUE` to estimate dimension weights \eqn{w_s}{w_s}
#'   (default `FALSE`).
#' @param rotate `TRUE` to estimate an orthonormal matrix \eqn{T}{T}
#'   (default `FALSE`).
#' @param wmin The smallest weight allowed (their \eqn{w_{\min}}{w_min}).
#'   Default 0.01.
#' @param init `NULL` (the centroid of `z`) or a starting centre.
#' @param maxit The most iterations (default 1000).
#' @param tol The convergence tolerance on the largest change of a
#'   parameter between iterations (default 1e-10).
#' @details
#' \strong{Notation.} Points \eqn{z_i}{z_i}, \eqn{i = 1, \dots, n}{i = 1,
#' ..., n}, in \eqn{m}{m} dimensions; \eqn{T}{T} orthonormal with columns
#' \eqn{t_s}{t_s}; weights \eqn{w_s}{w_s} with \eqn{\sum_s w_s^2 = m}{sum_s
#' w_s^2 = m}, \eqn{w_s \ge w_{\min}}{w_s >= w_min}; \eqn{u_{is} = x_s - w_s
#' z_i^\top t_s}{u_is = x_s - w_s z_i't_s} (their eq. 19) and \eqn{d_i =
#' (\sum_s |u_{is}|^p)^{1/p}}{d_i = (sum_s |u_is|^p)^(1/p)} (eq. 2;
#' \eqn{\max_s |u_{is}|}{max_s |u_is|} for `p = Inf`). Without `weight` and
#' `rotate`, \eqn{w = 1}{w = 1} and \eqn{T = I}{T = I}.
#'
#' \strong{Criterion.} \deqn{L(x, T, W) = \sum_{i=1}^n d_i^2 - \frac{1}{n}
#' \Big(\sum_{i=1}^n d_i\Big)^2 = \sum_i (d_i - R)^2, \quad R =
#' \frac{1}{n}\sum_i d_i}{L(x, T, W) = sum_i d_i^2 - (sum_i d_i)^2 / n =
#' sum_i (d_i - R)^2, R = mean(d)}
#' (eqs. 4 and 18; Drezner, Steiner and Wesolowsky 2002): the least-squares
#' fit of \eqn{d_i = R}{d_i = R} over \eqn{R}{R} and the shape parameters.
#' `var` is \eqn{L/n}{L / n} and `svar` the scaled variance \eqn{L/(n
#' R^2)}{L / (n R^2)}, the variance of \eqn{d_i / R}{d_i / R} (their
#' Figure 8 measure).
#'
#' \strong{Majorisation.} At the current \eqn{x_0}{x0}, with \eqn{d_{i0}}{d_i0}
#' and \eqn{R_0}{R0} its distances and mean, \eqn{-(\sum d_i)^2/n \le
#' -2 R_0 \sum_i d_i + k}{-(sum d_i)^2 / n <= -2 R0 sum_i d_i + k} (eq. 6)
#' and, per point, \eqn{d_i^2 \le \sum_s a_{is} u_{is}^2 - 2 \sum_s u_{is}
#' u_{is0} b^{(2)}_{is} + c}{d_i^2 <= sum_s a_is u_is^2 - 2 sum_s u_is
#' u_is0 b2_is + c} and \eqn{-d_i \le -\sum_s u_{is} u_{is0}
#' b^{(1)}_{is}}{-d_i <= -sum_s u_is u_is0 b1_is} (eqs. 7-12) with
#' \deqn{a_{is} = \begin{cases} |u_{is0}|^{p-2}/d_{i0}^{p-2} & 1 \le p \le 2
#' \\ 2(p-1) & 2 < p < \infty \\ |u_{i\phi_1 0}|/(|u_{i\phi_1 0}| -
#' |u_{i\phi_2 0}|) & p = \infty \end{cases}}{a_is = |u_is0|^(p-2) /
#' d_i0^(p-2) (p <= 2); 2 (p - 1) (2 < p < Inf); |u_i,phi1| / (|u_i,phi1| -
#' |u_i,phi2|) (p = Inf)}
#' \eqn{b^{(1)}_{is} = |u_{is0}|^{p-2}/d_{i0}^{p-1}}{b1_is = |u_is0|^(p-2) /
#' d_i0^(p-1)} (for `p = Inf`, \eqn{1/|u_{is0}|}{1 / |u_is0|} on the
#' dimension of the largest \eqn{|u_{is0}|}{|u_is0|}, else 0),
#' \eqn{b^{(2)}_{is} = 0}{b2_is = 0} for \eqn{p \le 2}{p <= 2},
#' \eqn{a_{is} - |u_{is0}|^{p-2}/d_{i0}^{p-2}}{a_is - |u_is0|^(p-2) /
#' d_i0^(p-2)} for \eqn{2 < p < \infty}{2 < p < Inf}, and for `p = Inf`
#' \eqn{a_{is}}{a_is} except \eqn{a_{is} |u_{i\phi_2 0}|/|u_{i\phi_1
#' 0}|}{a_is |u_i,phi2| / |u_i,phi1|} on \eqn{\phi_1}{phi1}, \eqn{\phi_1,
#' \phi_2}{phi1, phi2} the dimensions of the two largest
#' \eqn{|u_{is0}|}{|u_is0|}. With \eqn{b_{is} = (R_0 b^{(1)}_{is} +
#' b^{(2)}_{is}) u_{is0}}{b_is = (R0 b1_is + b2_is) u_is0}, \eqn{L \le
#' \sum_{is} a_{is} u_{is}^2 - 2 \sum_{is} u_{is} b_{is} + k}{L <= sum a_is
#' u_is^2 - 2 sum u_is b_is + k} (eqs. 13 and 20), minimised over the
#' centre by \deqn{x_s^+ = \frac{\sum_i (a_{is} w_s z_i^\top t_s +
#' b_{is})}{\sum_i a_{is}}}{x_s+ = sum_i (a_is w_s z_i't_s + b_is) / sum_i a_is}
#' (eq. 22; eq. 15 when \eqn{w = 1, T = I}{w = 1, T = I}). Without `weight`
#' and `rotate` the relaxed update \eqn{2x^+ - x_0}{2 x+ - x0} is taken
#' (their Step 4). With `weight`, \eqn{c_s = \sum_i a_{is} (z_i^\top
#' t_s)^2}{c_s = sum_i a_is (z_i't_s)^2}, \eqn{r_s = \sum_i z_i^\top t_s
#' (x_s a_{is} - b_{is})}{r_s = sum_i z_i't_s (x_s a_is - b_is)},
#' \eqn{q = w_0 + (r - C w_0)/\max_s c_s}{q = w0 + (r - C w0) / max_s c_s}
#' and \eqn{w = \sqrt{m}\, q/\lVert q \rVert}{w = sqrt(m) q / |q|}; a weight
#' below `wmin` is set to `wmin` and the other to \eqn{\sqrt{m -
#' w_{\min}^2}}{sqrt(m - wmin^2)} (eqs. 24-28). With `rotate`, \eqn{C_s =
#' w_s^2 \sum_i a_{is} z_i z_i^\top}{C_s = w_s^2 sum_i a_is z_i z_i'},
#' \eqn{r_s = w_s \sum_i z_i (x_s a_{is} - b_{is})}{r_s = w_s sum_i z_i (x_s
#' a_is - b_is)}, \eqn{p_s = \lambda_s t_{s0} + r_s - C_s t_{s0}}{p_s =
#' lambda_s t_s0 + r_s - C_s t_s0} (\eqn{\lambda_s}{lambda_s} the largest
#' eigenvalue of \eqn{C_s}{C_s}) and \eqn{T = K L^\top}{T = K L'} from the
#' singular value decomposition \eqn{P = K \Phi L^\top}{P = K Phi L'}
#' (eqs. 29-31). The order per iteration is centre, weights, rotation (the
#' Appendix algorithm, the coefficients taken at the start of the iteration).
#' @section Algorithm and conventions:
#' Start: the centroid of `z` (or `init`), \eqn{w = 1}{w = 1}, \eqn{T =
#' I}{T = I} (the paper writes \eqn{W^{(0)} = m^{1/2} I}{W0 = m^(1/2) I},
#' which breaks its own constraint \eqn{\sum_s w_s^2 = m}{sum_s w_s^2 = m};
#' \eqn{I}{I} is used). The iteration stops when no coordinate of the
#' centre, weight or element of \eqn{T}{T} changes by `tol` (the paper
#' checks the centre only) or after `maxit` steps. Repairs as in the paper,
#' with \eqn{\epsilon = 10^{-10} \max |z|}{e = 1e-10 max |z|}: for \eqn{p \le
#' 2}{p <= 2}, \eqn{|u_{is0}| < \epsilon}{|u_is0| < e} enters
#' \eqn{a_{is}}{a_is} as \eqn{\epsilon}{e}; for `p = Inf` a gap of the two
#' largest \eqn{|u|}{|u|} at most \eqn{\epsilon}{e} gives \eqn{a = (|u_{\phi_1
#' 0}| + \epsilon)/\epsilon}{a = (|u_phi1| + e) / e}; a point at the centre
#' has its \eqn{|u|}{|u|} set to \eqn{\epsilon}{e}. Each iteration is
#' \eqn{O(n m^2)}{O(n m^2)}. For `p = 1` a point on a corner of the diamond
#' has \eqn{u_{is} = 0}{u_is = 0} on one axis, the repair makes
#' \eqn{a_{is}}{a_is} large and the steps short: tens of thousands of
#' iterations may be needed (raise `maxit`). The criterion does not increase
#' from step to
#' step (Groenen, Mathar and Heiser 1995 for the relaxed update), but the
#' result is a stationary point from one start: \eqn{L}{L} is not convex and
#' with `weight` or `rotate` several starts (`init`) are advised; the paper
#' used 200. \eqn{T}{T} is orthonormal, so it may be a reflection: `angle`
#' (degrees, anticlockwise, \eqn{[0, 360)}{[0, 360)}) is `NA` then and for
#' \eqn{m \ne 2}{m != 2}. The centre is reported both in the transformed
#' space (`x`) and in the coordinates of `z` (`center`, \eqn{T W^{-1}
#' x}{T W^-1 x}). Reproduces Van Deun and Groenen (2005), Table 2 (the
#' nine points of their Table 1: minimum variance 0.19883320109211).
#' @return A list of class `shpfit`: `center`, `x`, `radius` (\eqn{R}{R}),
#'   `loss` (\eqn{L}{L}), `var`, `svar`, `d` (the distances), `w`, `T`,
#'   `angle`, `p`, `iter` and `conv`.
#' @references Van Deun, K. and Groenen, P. J. F. (2005). Majorization
#'   algorithms for inspecting circles, ellipses, squares, rectangles, and
#'   rhombi. *Operations Research*, 53(6), 957-967.
#'   \doi{10.1287/opre.1050.0253}
#'
#'   Drezner, Z., Steiner, S. and Wesolowsky, G. O. (2002). On the circle
#'   closest to a set of points. *Computers and Operations Research*, 29(6),
#'   637-650. \doi{10.1016/s0305-0548(99)00105-7}
#'
#'   Groenen, P. J. F., Heiser, W. J. and Meulman, J. J. (1999). Global
#'   optimization in least-squares multidimensional scaling by distance
#'   smoothing. *Journal of Classification*, 16(2), 225-254.
#'   \doi{10.1007/s003579900055}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' z <- cbind(c(-9, -11, 2, -1, 4, 9, 7, 7, 10),
#'            c(2, -1, 10, -10, 9, -5, 7, -7, 1))
#' f <- shpfit(z)
#' f$center
#' f$var
#' shpfit(z, p = Inf, rotate = TRUE)$angle
#' @family scaling
#' @export
shpfit <- function(z, p = 2, weight = FALSE, rotate = FALSE, wmin = 0.01,
                   init = NULL, maxit = 1000, tol = 1e-10) {
  .sv("shpfit", list(z = .asmat(z, "z"), p = p, weight = weight,
                     rotate = rotate, wmin = wmin, init = init,
                     maxit = maxit, tol = tol))
}
