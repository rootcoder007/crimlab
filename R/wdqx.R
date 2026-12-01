#' Weighted displacement quotient: did crime move next door?
#'
#' Asks whether an intervention in an area pushed crime into the area
#' around it (displacement) or reduced it there too (a diffusion of
#' benefits). Counts before and after the intervention are needed for the
#' treated area `a`, a buffer `b` around it and a control area `c` that
#' neither can reach (see [bufas()] for drawing them). With subscripts 0
#' before and 1 after, the measures of Bowers and Johnson (2003), as
#' Guerette (2009, Appendix B, equations 1 to 4) states them:
#'
#' \deqn{\mathrm{sm} = \frac{a_1}{c_1} - \frac{a_0}{c_0}, \qquad
#'   \mathrm{bdm} = \frac{b_1}{c_1} - \frac{b_0}{c_0}, \qquad
#'   \mathrm{wdq} = \frac{\mathrm{bdm}}{\mathrm{sm}},}{sm = a1 / c1 - a0 /
#'   c0, bdm = b1 / c1 - b0 / c0, wdq = bdm / sm,}
#' \deqn{\mathrm{ge} = a_0 - a_1, \qquad \mathrm{ne} = \frac{a_0}{c_0} -
#'   \frac{a_1}{c_1}, \qquad \mathrm{tne} = \left(\frac{a_0 c_1}{c_0} -
#'   a_1\right) + \left(\frac{b_0 c_1}{c_0} - b_1\right).}{ge = a0 - a1, ne
#'   = a0 / c0 - a1 / c1, tne = (a0 c1 / c0 - a1) + (b0 c1 / c0 - b1).}
#'
#' * `sm`, the success measure, is the change in the treated area relative
#'   to the control; negative when the intervention worked;
#' * `bdm`, the buffer displacement measure, is positive when crime rose in
#'   the buffer (displacement), negative when it fell (diffusion);
#' * `wdq`, the weighted displacement quotient: with `sm` negative, `wdq`
#'   above 0 is a diffusion of benefits, below 0 displacement, and below
#'   -1 displacement larger than the gain in the treated area;
#' * `ge`, the gross effect, is the fall in the treated area, and `ne`, the
#'   net effect (that is \eqn{-\mathrm{sm}}{-sm}), the fall relative to the
#'   control;
#' * `tne`, the total net effect, is the crimes prevented in the treated
#'   area and the buffer together (positive when crime was prevented),
#'   with \eqn{\mathrm{ea} = a_0 c_1 / c_0}{ea = a0 c1 / c0} and
#'   \eqn{\mathrm{eb} = b_0 c_1 / c_0}{eb = b0 c1 / c0} the counts expected
#'   after had both areas followed the control. `ge` and `tne` count
#'   crimes, so they need counts, not rates.
#'
#' The quotient means little when `sm` is close to 0 (`NA` at exactly 0)
#' or the counts are small; the control must be like the other two areas
#' in trend, and far enough not to be reached by either. Guerette's worked
#' example (Appendix D: the treated area 207 before and 110 after, the
#' buffer 178 and 157, the control 308 and 318) gives `ge` 97, `ne` 0.326
#' and `tne` 130.5, as printed there; the guide prints the quotient as
#' 0.411, which its own formula and counts do not give (they give 0.258).
#' The measures carry no interval or test: with small counts a change of a
#' few crimes moves them a long way.
#'
#' Errors: `a`, `b` or `c` not two finite numbers from 0; a count of 0 in
#' the control.
#'
#' @details
#' \strong{Notation.} Counts \eqn{a_0, a_1}{a0, a1} (treated), \eqn{b_0,
#' b_1}{b0, b1} (buffer) and \eqn{c_0, c_1}{c0, c1} (control) before and
#' after; \eqn{\mathrm{ea} = a_0 c_1 / c_0}{ea = a0 c1 / c0}.
#'
#' \strong{Algorithm.} Closed form.
#'
#' \strong{Assumptions.} The control's change is what the treated area
#' and buffer would have seen without the intervention, and neither is
#' reached by the other's effects except as measured; no sampling
#' variation is modelled.
#'
#' @param a,b,c The counts before and after in the treated area, the
#'   buffer and the control: two numbers from 0 each, before first; those of
#'   `c` positive.
#' @return A named numeric vector: `sm`, `bdm`, `wdq`, `ge`, `ne`, `ea`,
#'   `eb` and `tne`.
#' @references
#'   Bowers, K. J. and Johnson, S. D. (2003). Measuring the geographical
#'   displacement and diffusion of benefit effects of crime prevention
#'   activity. *Journal of Quantitative Criminology*, 19(3), 275-301.
#'   \doi{10.1023/A:1024909009240}
#'
#'   Guerette, R. T. (2009). *Analyzing Crime Displacement and Diffusion*.
#'   Problem-Oriented Guides for Police, Problem-Solving Tools Series No.
#'   10. Office of Community Oriented Policing Services, U.S. Department of
#'   Justice, Washington, DC. ISBN 1-932582-93-2.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' # burglaries: treated 100 -> 60, buffer 50 -> 40, control 200 -> 180
#' wdqx(a = c(100, 60), b = c(50, 40), c = c(200, 180))
#' # Guerette (2009), Appendix D
#' wdqx(a = c(207, 110), b = c(178, 157), c = c(308, 318))
#' @export
wdqx <- function(a, b, c) {
  .Call(C_clab_r_wdqx, a, b, c)
}
