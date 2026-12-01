#' Hypercube queue of patrol units
#'
#' Larson's hypercube model of patrol cars: calls arrive from each atom
#' (beat, reporting area) at rate `lam` and go to the first free unit in
#' the atom's order of preference; each unit serves at rate `mu`. The
#' state is the set of busy units, \eqn{2^n} states for `n` units, and
#' the stationary distribution is found exactly. From it come each unit's
#' workload (the share of time busy), the share of calls each unit answers
#' from each atom, the probability that every unit is busy (a lost call,
#' or with `queue = "wait"` a call that waits; Larson's infinite-line
#' model, the queue lumped into the all-busy state), the mean queue and
#' wait, and with travel times the mean response travel time. Whatever the
#' orders, the number of busy units follows Erlang's loss or delay system.
#' The noisy-OR chance that patrols detect an event is [nordet()].
#'
#' In symbols, with \eqn{B} a set of busy units, \eqn{\lambda_j}{lambda_j} the
#' call
#' rate of atom \eqn{j}, \eqn{\Lambda = \sum_j \lambda_j}{Lambda = sum_j
#' lambda_j} and \eqn{u_j(B)} the first unit of atom \eqn{j}'s order not
#' in \eqn{B}, the chain moves from \eqn{B} to \eqn{B \cup \{u_j(B)\}}{B
#' + u_j(B)} at rate \eqn{\lambda_j}{lambda_j} and from \eqn{B} to \eqn{B
#' \setminus
#' \{u\}}{B - u} at rate \eqn{\mu}{mu} for each busy \eqn{u}. The probabilities
#' \eqn{\pi_B}{p_B} solve the balance equations \eqn{\pi Q = 0}{p Q = 0},
#' \eqn{\sum_B \pi_B = 1}{sum p_B = 1} (\eqn{Q} the generator), by
#' elimination. Then the workload of unit \eqn{u} is \eqn{\sum_{B \ni u}
#' \pi_B}{sum of p_B over B holding u}, the share of calls from \eqn{j}
#' answered by \eqn{u} is \eqn{\sum_{B: u_j(B) = u} \lambda_j \pi_B /
#' \Lambda}{sum over B with u_j(B) = u of lambda_j p_B / Lambda}, and with
#' \eqn{\rho = \Lambda / (n\mu)}{rho = Lambda / (n mu)},
#' \deqn{L_q = \pi_{\mathrm{full}} \frac{\rho}{1 - \rho}, \quad W_q =
#' \frac{L_q}{\Lambda}}{L_q = p_full rho / (1 - rho), W_q = L_q / Lambda}
#' for `"wait"`, where the full state leaves at rate \eqn{n\mu(1 -
#' \rho)}{n mu (1 - rho)} in all. For `"loss"`,
#' \eqn{\pi_{\mathrm{full}}}{p_full} is Erlang's loss formula
#' \eqn{B(n, \Lambda/\mu)}{B(n, Lambda / mu)}. The mean travel time is
#' \eqn{\sum_{u,j} f_{uj} \tau_{uj} / \sum_{u,j} f_{uj}}{sum f_uj tt_uj /
#' sum f_uj} over the calls answered at once (\eqn{f_{uj}}{f_uj} the shares
#' `disp`, \eqn{\tau_{uj}}{tt_uj} the travel times), and by atom the same
#' within each column.
#'
#' The model assumes Poisson calls, exponential service times of one mean
#' for every unit and call, and dispatch by fixed orders; it is a planning
#' tool for comparing beat designs, not a forecast of a given shift.
#'
#' @section Setting and notation:
#' Units \eqn{u = 1, \dots, n}{u = 1, ..., n}, atoms \eqn{j}, states
#' \eqn{B \subseteq \{1, \dots, n\}}{B, a subset of the units} (the busy
#' units), \eqn{\lambda_j}{lambda_j}, \eqn{\Lambda}{Lambda}, \eqn{\mu}{mu},
#' \eqn{u_j(B)}, \eqn{\pi_B}{p_B}, \eqn{\rho}{rho}, \eqn{f_{uj}}{f_uj}
#' and \eqn{\tau_{uj}}{tt_uj} as above.
#'
#' @section Algorithm:
#' The \eqn{2^n} by \eqn{2^n}{2^n by 2^n} generator, one balance equation
#' replaced by the normalisation, solved by Gaussian elimination
#' (\eqn{O(8^n)}{O(8^n)}, hence at most 10 units); then the sums above.
#'
#' @param lam The call rate of each atom: positive numbers.
#' @param pref The dispatch orders: a matrix with one row per atom, each a
#'   permutation of the unit numbers 1 to `n` (at most 10 units), or a
#'   list of such vectors.
#' @param mu The service rate of a unit (1 / mean service time): one
#'   positive number. Default `1`.
#' @param queue `"loss"` (a call finding every unit busy is lost) or
#'   `"wait"` (it waits; the calls must be fewer than the units serve).
#'   Default `"loss"`.
#' @param tt `NULL` or the travel times: a matrix with one row per unit
#'   and one column per atom.
#' @return An object of class `hypq`, a list: `state`, each set of busy
#'   units (`busy`, one character per unit, `"1"` busy) with its
#'   probability `p`; `wl`, the workloads; `disp`, the share of all calls
#'   answered at once by each unit (rows) from each atom (columns);
#'   `queue`; `pfull`, the probability that every unit is busy; `lq` and
#'   `wq`, the mean queue and wait (0 for `"loss"`); `rho`, the calls over
#'   what the units can serve; `travel`, `NULL` or the mean travel time
#'   overall (`mean`) and by atom (`atom`). Printing shows the workloads
#'   and the summary figures.
#'
#'   Errors: a call rate not positive; an order that does not list each
#'   unit once; more than 10 units; `mu` not positive; with `"wait"`,
#'   \eqn{\rho \ge 1}{rho >= 1}; travel times not a matrix of one row per
#'   unit and one column per atom.
#' @seealso [sqrtlw()] for response distance, [nordet()].
#' @references
#'   Larson, R. C. (1974). A hypercube queuing model for facility location
#'   and redistricting in urban emergency services. *Computers and
#'   Operations Research*, 1(1), 67-95.
#'   \doi{10.1016/0305-0548(74)90076-8}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' pref <- rbind(c(1, 2, 3), c(2, 1, 3), c(3, 2, 1), c(3, 1, 2))
#' tt <- matrix(c(2, 5, 8, 6, 3, 7, 9, 6, 2, 7, 8, 3), 3)
#' hypq(c(0.4, 0.7, 0.3, 0.6), pref, mu = 1.5, tt = tt)
#' @export
hypq <- function(lam, pref, mu = 1, queue = "loss", tt = NULL) {
  .Call(C_clab_r_hypq, lam, pref, mu, queue, tt)
}

#' @export
print.hypq <- function(x, ...) {
  cat("hypq: ", length(x[["wl"]]), " units, rho ", format(x[["rho"]]),
      "; P(all busy) ", format(x[["pfull"]]),
      if (x[["queue"]] == "wait") {
        paste0(", mean queue ", format(x[["lq"]]))
      },
      "\nworkloads: ", paste(format(x[["wl"]]), collapse = " "), "\n",
      sep = "")
  if (!is.null(x[["travel"]])) {
    cat("mean travel time ", format(x[["travel"]][["mean"]]), "\n", sep = "")
  }
  invisible(x)
}

#' Square-root law of response distance
#'
#' Kolesar and Blum's square-root law: with available units spread like a
#' random (Poisson) pattern over a region of area `area`, the mean
#' distance from a call to the nearest available unit is
#' \deqn{D = c \sqrt{\frac{A}{u (1 - b)}}}{D = c sqrt(A / (u (1 - b)))}
#' for `units` \eqn{u} of which a share `busy` \eqn{b} is busy;
#' \eqn{c = 1/2} in straight lines and \eqn{\sqrt{2 \pi} / 4 \approx
#' 0.627}{sqrt(2 pi) / 4, about 0.627} on a rectangular street grid.
#' The mean travel time is \eqn{D} over `speed`. Quadrupling the units
#' halves the distance and scaling area and units together leaves it unchanged
#' (`proof("sqrtlw")`). The busy share can come from [hypq()]'s workloads.
#'
#' @section Setting and notation:
#' \eqn{A} the area, \eqn{u} the units, \eqn{b} the busy share, \eqn{c}
#' the metric's constant, \eqn{D} the mean distance to the nearest
#' available unit.
#'
#' @section Algorithm:
#' A closed form.
#'
#' @section Assumptions:
#' The available units form a homogeneous Poisson pattern over a large
#' region and the calls fall independently of it; edge effects, road
#' networks and stations are ignored.
#'
#' @param area The area served: one positive number (squared distance units).
#' @param units The units deployed: one positive number.
#' @param busy The share of units busy: one number from 0, below 1. Default `0`.
#' @param metric `"euclid"` (straight lines) or `"grid"` (right-angle
#'   streets). Default `"euclid"`.
#' @param speed `NULL` or the travel speed (distance per unit time): one
#'   positive number.
#' @return A list: `dist`, the mean distance; `const`, the constant `c`;
#'   `avail`, the units available; `time`, the mean travel time (`NA`
#'   without `speed`).
#'
#'   The law holds for a large region, away from its edges, with units
#'   spread at random; a real deployment along roads and around stations
#'   can be far from that. Errors: `area` or `units` not positive; `busy`
#'   outside \eqn{[0, 1)}; `speed` not positive.
#' @seealso [hypq()].
#' @references
#'   Kolesar, P. and Blum, E. H. (1973). Square root laws for fire engine
#'   response distances. *Management Science*, 19(12), 1368-1378.
#'   \doi{10.1287/mnsc.19.12.1368}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' sqrtlw(100, 4)
#' sqrtlw(100, 8, busy = 0.3, metric = "grid", speed = 0.5)
#' @export
sqrtlw <- function(area, units, busy = 0, metric = "euclid", speed = NULL) {
  .Call(C_clab_r_sqrtlw, area, units, busy, metric, speed)
}
