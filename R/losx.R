#' Monte Carlo design of the line-of-sight method
#'
#' The simulation of Rabinowitz (1976, pp. 361-364): ratings of `nobj`
#' objects by `nind` individuals generated from distances in the plane
#' under three distributions, scored by three ways of ordering object
#' pairs (line of sight, sums of squared differences, Pearson
#' correlations), each followed by nonmetric scaling: his Tables 2 and 3,
#' and the densities of his Figure 5. Computed in the C++ core.
#'
#' @param nind,nobj Individuals and objects (his 1000 and 12).
#'   Defaults `nind = 1000`, `nobj = 12`.
#' @param ndim The dimensionality of the nonmetric scaling ([nmdsf()]).
#'   Default `2`.
#' @inheritParams losgeo
#' @param shift,stretch The shift of the individuals' first coordinate
#'   (1.5) and the stretch factor (2) of his shifted and stretched
#'   distributions. Defaults `shift = 1.5`, `stretch = 2`.
#' @param seed The seed. Default `42`.
#' @details
#' \strong{Data.} Objects \eqn{o_j}{o_j} and individuals \eqn{v_i}{v_i}
#' with independent \eqn{N(0, 1)}{N(0, 1)} coordinates in two dimensions.
#' Overlapping: as drawn; shifted: \eqn{v_{i1}}{v_i1} plus `shift` (his
#' 1.5); stretched: \eqn{o_{j1}}{o_j1} and \eqn{v_{i2}}{v_i2} times
#' `stretch` (his 2). The values
#' \eqn{y_{ij} = \lVert v_i - o_j\rVert}{y_ij = ||v_i - o_j||} or
#' \eqn{\ln y_{ij}}{ln y_ij} ("LN"); "+ E" adds independent \eqn{N(0,
#' s^2)}{N(0, s^2)} errors, \eqn{s}{s} the standard deviation of the set
#' (half the variance unexplained, as in his design). Each set is put in
#' standard
#' scores \eqn{z}{z} and coded 1 to 9 at the cut points \eqn{-1.75, -1.25,
#' \dots, 1.75}{-1.75, -1.25, ..., 1.75} (a value on a cut point goes to
#' the higher code). Twelve conditions in his row order.
#'
#' \strong{Methods.} Line of sight: [losord()] (`rev = FALSE`: small is
#' near), its \eqn{\hat b}{bhat} matrix; sums of squared differences
#' \eqn{\sum_i (r_{ia} - r_{ib})^2}{sum_i (r_ia - r_ib)^2}; Pearson:
#' \eqn{1 - \mathrm{cor}(r_{\cdot a}, r_{\cdot b})}{1 - cor(r_.a, r_.b)}.
#' For each, `rho` is Spearman's correlation of its order of the pairs with
#' the true distances \eqn{\lVert o_a - o_b\rVert}{||o_a - o_b||} (average
#' ranks for ties), and `det` the coefficient of metric determinacy (Young
#' 1970), the squared Pearson correlation of the true distances and those
#' of the [nmdsf()] solution in `ndim` dimensions. `dsrho` (Table 3) is
#' [losord()]'s `rho`, Spearman's correlation of the orders by the largest
#' differences and by the smallest sums.
#'
#' \strong{Figure 5.} `ell` holds the ellipses with probability 1/2 of each
#' distribution: semi-axes \eqn{\sqrt{2\ln 2}}{sqrt(2 ln 2)} times the
#' standard deviations (\eqn{P(\chi^2_2 \le 2\ln 2) = 1/2}{P(chi2_2 <= 2 ln
#' 2) = 1/2}), as his caption states.
#'
#' Random numbers come from the package's generator and his nonmetric
#' scaling program is not specified, so his numbers are not reproduced;
#' the design is his. The paper does not say how values on a cut point
#' are coded.
#' @return A list of class `lossim`: `R1` (the coded ratings of the first
#'   condition), `O` (the objects as drawn), `cond` (the 12 conditions),
#'   `tab` (12 by 7: `los_rho`, `los_det`, `ssd_rho`, `ssd_det`, `cor_rho`,
#'   `cor_det`, `dsrho`) and `ell` (`x`, `y`, `panel` 1-3, `who` 0 objects,
#'   1 individuals).
#' @references
#' Rabinowitz, G. (1976). A procedure for ordering object pairs
#' consistent with the multidimensional unfolding model. Psychometrika,
#' 41(3), 349-373. \doi{10.1007/BF02293560}
#'
#' Young, F. W. (1970). Nonmetric multidimensional scaling: recovery of
#' metric information. Psychometrika, 35(4), 455-473.
#' \doi{10.1007/BF02291820}
#' @seealso [losord()], [losjnt()], [nmdsf()]
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' s <- lossim(nind = 150, nobj = 8)
#' s
#' plot(s)
#' @export
lossim <- function(nind = 1000, nobj = 12, ndim = 2, expo = 3, shift = 1.5,
                   stretch = 2, seed = 42) {
  r <- .sv("lossim", list(nind = nind, nobj = nobj, ndim = ndim,
                          expo = expo, shift = shift, stretch = stretch,
                          seed = seed), "list")
  dimnames(r$tab) <- list(r$cond, c("los_rho", "los_det", "ssd_rho",
                                    "ssd_det", "cor_rho", "cor_det",
                                    "dsrho"))
  r
}

#' @export
print.lossim <- function(x, digits = 3, ...) {
  print(round(x$tab, digits))
  invisible(x)
}

#' Plot the distributions of the line-of-sight simulation
#'
#' Rabinowitz (1976), Figure 5: one panel per distribution, the ellipses
#' holding probability 1/2 of the objects (solid) and the individuals
#' (dashed), from the core result.
#'
#' @param x A [lossim()] result.
#' @inheritParams adlas
#' @return Invisibly, `x`.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' plot(lossim(nind = 50, nobj = 6))
#' @export
plot.lossim <- function(x, ...) {
  .pck(x, "lossim", "ell")
  e <- x$ell
  op <- .ppar(mfrow = c(1L, 3L))
  on.exit(graphics::par(op), add = TRUE)
  ti <- c("OVERLAPPING", "SHIFTED", "STRETCHED")
  for (k in 1:3) {
    .pfrm(range(e$x), range(e$y), ti[k], "", "", asp = 1)
    for (w in 0:1) {
      i <- e$panel == k & e$who == w
      if (!any(i)) next
      graphics::lines(e$x[i], e$y[i], lty = w + 1, lwd = 1.4)
      t <- which(i)[which.max(e$y[i])]
      graphics::text(e$x[t], e$y[t], if (k == 1) "object and individual"
                     else c("object", "individual")[w + 1], pos = 3,
                     cex = 0.8)
    }
  }
  invisible(x)
}

#' Joint space of individuals and objects from line-of-sight ratings
#'
#' The empirical analysis of Rabinowitz (1976, pp. 364-371) for any
#' ratings: the objects' configuration from the line-of-sight order and
#' nonmetric scaling (his Figure 7), the individuals placed in it by
#' external unfolding (Figure 8), the regions of a vote with boundaries
#' parallel to the bisectors placed for the most correct predictions
#' (Figures 9-12), and the mean positions of groups with the correlation of
#' their mean ratings and distances (Table 4, Figure 13). Computed in the
#' C++ core.
#'
#' @param R An \eqn{n \times q}{n x q} matrix of ratings, individuals in
#'   rows, `NA` for a missing rating.
#' @param C `NULL` (the default) to find it as in Details, or the object
#'   configuration (\eqn{q}{q} by `ndim`).
#' @param X `NULL` (the default) to find them as in Details, or the ideal
#'   points (\eqn{n}{n} by `ndim`).
#' @param vote `NULL` (the default) for no regions of a vote, or each
#'   individual's vote: a column of `R`, `NA`
#'   for none.
#' @param grp `NULL` (the default) for no groups, or a group per
#'   individual (factor, or integers from
#'   1), `NA` for none.
#' @param ndim The dimensionality. Default `2`.
#' @param expo,rev Passed to [losord()] (`rev = TRUE`: high ratings are
#'   favourable, as a feeling thermometer). Defaults `expo = 3`,
#'   `rev = TRUE`.
#' @details
#' \strong{Objects} (unless `C` is given): \eqn{\hat b}{bhat} of [losord()]
#' scaled by [nmdsf()] (Kruskal's nonmetric scaling) in `ndim` dimensions.
#'
#' \strong{Ideal points} (unless `X` is given): with dissimilarities
#' \eqn{\delta_{ij} = \max r - r_{ij}}{delta_ij = max r - r_ij} (`rev`) or
#' \eqn{r_{ij} - \min r}{r_ij - min r}, each individual is placed in the
#' fixed configuration by [smunf()] with `xs = C`, `type = "ordinal"`,
#' `cond = "row"`: the row-conditional ordinal SMACOF unfolding (an
#' external unfolding in the sense of Carroll 1972). Rabinowitz minimised
#' Kruskal's stress formula two per individual by a negative gradient; the
#' model (a monotone function of each individual's distances) is the same,
#' the loss is not.
#'
#' \strong{Regions of the vote.} For the objects \eqn{K}{K} voted for, an
#' individual at \eqn{x}{x} is predicted to vote for \deqn{\arg\min_{j \in
#' K} \lVert x - c_j\rVert^2 - k_j}{argmin_{j in K} ||x - c_j||^2 - k_j} so
#' the boundary of \eqn{j}{j} and \eqn{l}{l} is a line perpendicular to
#' \eqn{c_l - c_j}{c_l - c_j}, parallel to their bisector and shifted by
#' \eqn{(k_l - k_j)/(2\lVert c_l - c_j\rVert)}{(k_l - k_j) / (2 ||c_l -
#' c_j||)} towards \eqn{c_j}{c_j} (Rabinowitz: "restricted to run
#' parallel to the actual bisector, but placed to allow for optimal
#' prediction"). With \eqn{k}{k} of the first object 0, the offsets are
#' chosen by coordinate ascent on the number of correct predictions: for
#' one \eqn{k_j}{k_j} the count is a step function whose maximum is found
#' exactly over the midpoints between its jumps (the current value kept on
#' ties); sweeps stop when no offset gains. This is a local optimum. His
#' three lines had three free shifts and need not meet in a point; here
#' they meet (the regions are those of a power diagram), so every point
#' has one predicted vote. `pcor` is the share of correct predictions
#' among the individuals with a vote (his 84.2 percent).
#'
#' \strong{Groups} (Table 4). For a group \eqn{G}{G} (and the population,
#' `grp` 0): the mean ideal point \eqn{\bar x_G}{xbar_G}, the mean rating
#' \eqn{\bar r_{Gj}}{rbar_Gj} of each object over the members who rated
#' it, and the Pearson correlation of \eqn{\bar r_{G\cdot}}{rbar_G.} with
#' \eqn{-\lVert \bar x_G - c_j\rVert}{-||xbar_G - c_j||} (with `rev`; plus
#' the distance otherwise), so a good fit is a positive value as in his
#' table; `r2` its square, `pct` the group's share of the individuals.
#'
#' The 1968 election study the paper analyses is not printed in it; the
#' example uses synthetic ratings.
#' @return A list of class `losjnt`: `C`, `X`, `rho` ([losord()]'s, `NA`
#'   when `C` was given), `box` (the range of all points); with `vote`:
#'   `cand` (the objects voted for), `off` (\eqn{k_j}{k_j}), `pred`,
#'   `pcor`, `seg` (the boundaries within `box`: x0, y0, x1, y1 and the two
#'   objects); with `grp`: `groups` (`grp`, `n`, `pct`, `x`, `r`, `r2`).
#' @references
#' Rabinowitz, G. (1976). A procedure for ordering object pairs
#' consistent with the multidimensional unfolding model. Psychometrika,
#' 41(3), 349-373. \doi{10.1007/BF02293560}
#'
#' Carroll, J. D. (1972). Individual differences and multidimensional
#' scaling. In R. N. Shepard, A. K. Romney and S. B. Nerlove (Eds.),
#' Multidimensional Scaling, Volume 1, Theory. Seminar Press, New York.
#' @seealso [losord()], [nmdsf()], [smunf()], [lossim()]
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(7)
#' C <- cbind(cos(1:6), sin(1:6)) * 2
#' V <- matrix(rnorm(200), 100)
#' D <- sqrt(outer(V[, 1], C[, 1], "-")^2 + outer(V[, 2], C[, 2], "-")^2)
#' R <- round(100 - 25 * D + matrix(rnorm(600, 0, 5), 100))
#' vote <- apply(D[, 1:3], 1, which.min)
#' j <- losjnt(R, vote = vote, grp = 1 + (V[, 1] > 0))
#' j$pcor
#' plot(j, which = "joint")
#' @export
losjnt <- function(R, C = NULL, X = NULL, vote = NULL, grp = NULL, ndim = 2,
                   expo = 3, rev = TRUE) {
  gl <- NULL
  if (is.factor(grp) || is.character(grp)) {
    grp <- factor(grp)
    gl <- levels(grp)
    grp <- as.integer(grp)
  }
  r <- .sv("losjnt", list(R = .asmat(R, "R"), C = C, X = X, vote = vote,
                          grp = grp, ndim = ndim, expo = expo, rev = rev),
           "list")
  if (!is.null(r$groups) && !is.null(gl)) {
    r$groups$label <- c("Population", gl[r$groups$grp[-1]])
  }
  attr(r, "vote") <- vote
  attr(r, "labels") <- colnames(R)
  r
}

#' @export
print.losjnt <- function(x, digits = 3, ...) {
  if (!is.null(x$pcor)) cat(sprintf("Correct predictions: %.1f%%\n",
                                    100 * x$pcor))
  if (!is.null(x$groups)) {
    g <- x$groups
    print(data.frame(group = g$label, r = round(g$r, digits),
                     r2 = round(g$r2, digits), pct = round(g$pct, 1)),
          row.names = FALSE)
  }
  invisible(x)
}

#' Plot a line-of-sight joint space
#'
#' `which = "config"`: the objects (Rabinowitz 1976, Figure 7);
#' `"joint"`: individuals and objects with the boundaries of the vote's
#' regions (Figures 8 and 12; `sub` one vote's individuals, Figures 9-11);
#' `"groups"`: the mean positions of the groups (Figure 13), labelled by
#' `glab`. Every position comes from the core result.
#'
#' @param x A [losjnt()] result.
#' @param which `"config"`, `"joint"` or `"groups"`. Default `"joint"`.
#' @param sub For `"joint"`: draw only the individuals who voted for this
#'   column of `R`. `NULL`, the default, draws all.
#' @param lines For `"joint"`: draw the boundaries. Default `TRUE`.
#' @param clab The labels of the objects (`NULL`: column names or numbers).
#' @param glab The labels of the groups (`NULL`: `"*"` for the population,
#'   then the group labels).
#' @inheritParams adlas
#' @inheritParams plot.losgeo
#' @return Invisibly, `x`.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(7)
#' C <- cbind(cos(1:6), sin(1:6)) * 2
#' V <- matrix(rnorm(200), 100)
#' D <- sqrt(outer(V[, 1], C[, 1], "-")^2 + outer(V[, 2], C[, 2], "-")^2)
#' R <- round(100 - 25 * D + matrix(rnorm(600, 0, 5), 100))
#' j <- losjnt(R, vote = apply(D[, 1:3], 1, which.min))
#' plot(j, which = "config")
#' @export
plot.losjnt <- function(x, which = "joint", sub = NULL, lines = TRUE,
                        clab = NULL, glab = NULL, ..., main = NULL) {
  which <- .ckarg(which, c("config", "joint", "groups"), "which", "plot")
  .pck(x, "losjnt", c("C", "X", "box"))
  if (is.null(clab)) clab <- attr(x, "labels")
  if (is.null(clab)) clab <- seq_len(nrow(x$C))
  op <- .ppar()
  on.exit(graphics::par(op), add = TRUE)
  .pfrm(x$box[1:2], x$box[3:4], .pmain(main, switch(which,
        config = "Configuration of the objects",
        joint = "Individuals and objects", groups = "Groups and objects")),
        "First dimension", "Second dimension", asp = 1)
  if (which == "joint") {
    v <- attr(x, "vote")
    i <- if (is.null(sub)) TRUE else !is.na(v) & v == sub
    graphics::points(x$X[i, 1], x$X[i, 2], pch = 20, cex = 0.4,
                     col = "#525252")
    s <- x$seg
    if (lines && length(s)) {
      graphics::segments(s[, 1], s[, 2], s[, 3], s[, 4], lwd = 2.6)
    }
  }
  if (which == "groups") {
    g <- x$groups
    if (is.null(glab)) glab <- c("*", g$label[-1])
    graphics::text(g$x[, 1], g$x[, 2], glab, font = 2)
  }
  graphics::points(x$C, pch = 21, cex = 3, bg = "white")
  graphics::text(x$C[, 1], x$C[, 2], clab, cex = 0.75)
  invisible(x)
}
