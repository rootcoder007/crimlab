#' Compare distance smoothing, SMACOF, descent and tunnelling over starts
#'
#' Runs each method from the same random starts (or from the classical
#' scaling start) and reports, per method, the mean, standard deviation,
#' quantiles and minimum of Kruskal's stress-1 and how many starts reach
#' the lowest stress found by any method: the comparison of Groenen,
#' Heiser and Meulman (1999, section 5). Their Tables 5 (best stress of 10
#' starts for several Minkowski exponents: `ptab`) and 6 (quantiles of the
#' stress over the starts with missing dissimilarities: `qtab`) have this
#' shape; the tunnelling method of Groenen and Heiser (1996) as Borg and
#' Groenen (2005, section 13.7) define it is a fourth strategy. Computed
#' in the C++ core.
#'
#' @param D An \eqn{n \times n}{n x n} matrix of dissimilarities; `NA`
#'   for a missing one (weight 0).
#' @param w `NULL`, or a symmetric matrix of non-negative weights
#'   \eqn{w_{ij}}{w_ij} (0: missing).
#' @param ndim The dimensionality \eqn{p}{p} of the solution (their
#'   \eqn{p}{p}).
#' @param p The Minkowski exponent (their \eqn{q}{q}; `Inf` allowed).
#' @param nstart The number of random starts (standard normal coordinates),
#'   or one number per method: method \eqn{k}{k} uses the first
#'   `nstart[k]` of the same starts (their Table 6: 10 and 100).
#' @param methods Any of `"smooth"` (distance smoothing), `"smacof"`,
#'   `"kyst"` and `"tunnel"`.
#' @param smooth The number of smoothing steps \eqn{r_{\max}}{r_max} (20 in
#'   the paper).
#' @param maxit The most iterations of each fit (1000 in the paper).
#' @param seed The seed of the random starts.
#' @param upd,relax The update of [smacf()] (`"auto"`: their eq. 22 when
#'   \eqn{n > 50}{n > 50}) and the relaxed update (both used in the paper).
#' @param btol A start reaches the lowest stress when its stress-1 is
#'   within `btol` of it.
#' @param init `"random"`, or `"classical"`: one start, the classical
#'   scaling of `D` (Torgerson 1958; Gower 1966), as their Table 4.
#' @param lambda,omega,ntun The tunnelling method: pole strength
#'   \eqn{\lambda}{lambda}, pole width \eqn{\omega}{omega} (`NULL`:
#'   \eqn{n/2}{n/2}, the value Borg and Groenen 2005, p. 284, report as
#'   suggested by Groenen and Heiser 1996) and the number of tunnelling
#'   steps.
#' @details
#' \strong{Stress reported.} For a solution \eqn{X}{X} with distances
#' \eqn{d_{ij}}{d_ij} (\eqn{q}{q}-Minkowski), Kruskal's stress-1 at the
#' optimal dilation \deqn{\sigma = \Big(1 - \frac{(\sum_{i<j} \delta_{ij}
#' d_{ij})^2}{\sum_{i<j} d_{ij}^2 \sum_{i<j} \delta_{ij}^2}\Big)^{1/2} =
#' \Big(\frac{\sigma^2(bX)}{\eta_\delta^2}\Big)^{1/2}}{sigma = (1 - (sum
#' delta d)^2 / (sum d^2 sum delta^2))^(1/2) = (sigma^2(b X) /
#' eta_delta^2)^(1/2)}
#' with \eqn{b = \sum \delta d/\sum d^2}{b = sum delta d / sum d^2} (their
#' p. 238).
#'
#' \strong{Methods.} `"smooth"`: \eqn{r_{\max}}{r_max} smoothed fits with
#' \eqn{\varepsilon_r = \varepsilon_0 (r_{\max} - r + 1)/r_{\max}}{e_r = e0
#' (r_max - r + 1) / r_max}, each stopped after `maxit` iterations or when
#' \eqn{\sigma^2_\varepsilon/\eta_\delta^2}{sigma_e^2 / eta^2} changes by
#' less than \eqn{10^{-6}}{1e-6}, then the unsmoothed fit (as [smacf()]
#' with `smooth`). `"smacof"`: the majorisation of [smacf()] for the
#' Minkowski exponent, stopped when \eqn{\sigma^2/\eta_\delta^2}{sigma^2 /
#' eta^2} changes by less than \eqn{10^{-8}}{1e-8}. `"kyst"`: steepest
#' descent on \eqn{\sigma^2}{sigma^2} of the line above (the step doubled
#' after a success, halved until the stress falls), stopped when the ratio
#' of successive values lies in \eqn{[.999999, 1]}{[.999999, 1]}; for the
#' dominance metric with \eqn{q = 21}{q = 21}, as the paper ran KYST. This
#' is a heuristic in the manner of KYST (Kruskal 1964; Kruskal, Young and
#' Seery 1977), not that program: its numbers are not the paper's.
#'
#' \strong{Tunnelling} (`"tunnel"`, Euclidean `p = 2` only). With the raw
#' stress \eqn{\sigma_r(X) = \sum_{i<j} w_{ij}(\delta_{ij} -
#' d_{ij}(X))^2}{sigma_r(X) = sum_{i<j} w_ij (delta_ij - d_ij(X))^2} and a
#' local minimum \eqn{X^*}{X*}, the tunnelling function (Borg and Groenen
#' 2005, eq. 13.8) is \deqn{\tau(X) = |\sigma_r(X) -
#' \sigma_r(X^*)|^\lambda \Big(1 + \frac{\omega}{\sum_{i<j} w_{ij}
#' [d_{ij}(X^*) - d_{ij}(X)]^2}\Big)}{tau(X) = |sigma_r(X) -
#' sigma_r(X*)|^lambda (1 + omega / sum_{i<j} w_ij (d_ij(X*) -
#' d_ij(X))^2)} with a pole at \eqn{X^*}{X*} (and at its rotations,
#' reflections and translations) and zeros where the stress equals that
#' of \eqn{X^*}{X*}. The method alternates (1) a local minimum
#' \eqn{X^*}{X*} by SMACOF (stopped as `"smacof"`) and (2) the tunnelling
#' step, a minimisation of \eqn{\tau}{tau}: from \eqn{X^*}{X*} plus
#' independent \eqn{N(0, h^2)}{N(0, h^2)} noise, \eqn{h}{h} one tenth of
#' the root mean square coordinate of \eqn{X^*}{X*}, normalised gradient
#' steps on \eqn{\tau}{tau} (the step doubled after a success, halved
#' until \eqn{\tau}{tau} falls) until a configuration with
#' \eqn{\sigma_r(X) \le \sigma_r(X^*) + 10^{-9}\eta_\delta^2}{sigma_r(X)
#' <= sigma_r(X*) + 1e-9 eta^2} is found (then step 1 from there, kept
#' when its stress is lower) or 1000 steps pass (a failed step). `ntun`
#' tunnelling steps are made, fewer when the stress is zero. The result
#' never has a higher stress than the first local minimum, the SMACOF
#' solution from the same start. The book does not print the iterative
#' majorisation by which Groenen and Heiser (1996) minimise
#' \eqn{\tau}{tau}; the gradient descent here and the perturbed start of
#' each tunnelling step are this implementation's choices, and their
#' Minkowski extension is not implemented. The effect of
#' \eqn{\omega}{omega} depends on the scale of the dissimilarities (the
#' book gives \eqn{\omega \approx n/2}{omega ~ n/2} without one): here
#' \eqn{\omega}{omega} is the pole width for dissimilarities scaled to
#' \eqn{\sum_{i<j} w_{ij}\delta_{ij}^2 = \sum_{i<j} w_{ij}}{sum w
#' delta^2 = sum w}, that is \eqn{\omega \eta_\delta^2 / \sum_{i<j}
#' w_{ij}}{omega eta^2 / sum w} enters \eqn{\tau}{tau}, so the method is
#' invariant to the unit of \eqn{\delta}{delta}.
#'
#' \strong{Missing dissimilarities} (`NA` or weight 0): the stress sums
#' run over the observed pairs, weighted; `"kyst"` and the classical start
#' need complete data (the paper, section 5.5, did not run KYST there).
#'
#' \strong{Tables.} `ptab`: with several `p`, the minimum stress-1 per
#' exponent and method over the same starts (Table 5, cola data with
#' \eqn{q = 1, 1.33, 1.66, 2}{q = 1, 1.33, 1.66, 2}); `qtab`: per method
#' the maximum, the 90, 75, 50, 25 and 10 percent quantiles (type 7 of
#' [stats::quantile()]; the paper does not say which definition it used),
#' the minimum, mean and standard deviation of the stress-1 over the
#' starts (Table 6, telecommunication data). The paper's cola (Green,
#' Carmone and Smith 1989) and telecommunication (R. Mathar, personal
#' communication) dissimilarities are not printed in it: the examples use
#' synthetic data.
#' @return A list of class `smxcmp`: `methods`, `stress` (starts by
#'   methods, `NA` for a start a method did not use), `mean`, `sd`, `min`,
#'   `nbest` (starts within `btol` of `best`), `box` (5 by methods: whisker
#'   ends, quartiles and median, as [graphics::boxplot()] draws them),
#'   `best` and `eps0` (all for `p[1]`), `p`, `ptab` (`p` by methods: the
#'   minimum stress) and `qtab` (9 by methods: max, q90, q75, q50, q25,
#'   q10, min, mean, sd).
#' @references
#' Groenen, P. J. F., Heiser, W. J. and Meulman, J. J. (1999). Global
#' optimization in least-squares multidimensional scaling by distance
#' smoothing. Journal of Classification, 16(2), 225-254.
#' \doi{10.1007/s003579900055}
#'
#' Kruskal, J. B. (1964). Nonmetric multidimensional scaling: a numerical
#' method. Psychometrika, 29(2), 115-129. \doi{10.1007/BF02289694}
#'
#' Groenen, P. J. F. and Heiser, W. J. (1996). The tunneling method for
#' global optimization in multidimensional scaling. Psychometrika, 61(3),
#' 529-550. \doi{10.1007/BF02294553}
#'
#' Borg, I. and Groenen, P. J. F. (2005). Modern Multidimensional Scaling:
#' Theory and Applications, 2nd ed. Springer, New York, section 13.7
#' (pp. 283-284). \doi{10.1007/0-387-28981-X}
#'
#' Torgerson, W. S. (1958). Theory and Methods of Scaling. Wiley, New York.
#'
#' Gower, J. C. (1966). Some distance properties of latent root and vector
#' methods used in multivariate analysis. Biometrika, 53(3-4), 325-338.
#' \doi{10.1093/biomet/53.3-4.325}
#' @seealso [smacf()], [smxsim()]
#' @examples
#' set.seed(2)
#' D <- as.matrix(dist(matrix(runif(20), 10)))
#' r <- smxcmp(D, nstart = 5, smooth = 5)
#' r$mean
#' # Table 5 shape: best of the same starts for several exponents
#' smxcmp(D, p = c(1, 1.5, 2), nstart = 3, smooth = 3,
#'        methods = c("smooth", "smacof"))$ptab
#' # tunnelling in one dimension
#' t1 <- smxcmp(as.matrix(dist(1:6)), ndim = 1, nstart = 3,
#'              methods = c("smacof", "tunnel"))
#' t1$min
#' @export
smxcmp <- function(D, ndim = 2, p = 2, nstart = 100,
                   methods = c("smooth", "smacof", "kyst"), smooth = 20,
                   maxit = 1000, seed = 42, upd = "auto", relax = TRUE,
                   btol = 1e-4, w = NULL, init = "random", lambda = 1 / 3,
                   omega = NULL, ntun = 10) {
  r <- .sv("smxcmp", list(D = as.matrix(D), w = w, ndim = ndim, p = p,
                          nstart = nstart, methods = methods,
                          smooth = smooth, maxit = maxit, seed = seed,
                          upd = upd, relax = relax, btol = btol, init = init,
                          lambda = lambda, omega = if (is.null(omega)) 0
                          else omega, ntun = ntun), "list")
  dimnames(r$ptab) <- list(format(r$p), r$methods)
  dimnames(r$qtab) <- list(c("max", "q90", "q75", "q50", "q25", "q10",
                             "min", "mean", "sd"), r$methods)
  r
}

#' Simulation design of distance smoothing against SMACOF and descent
#'
#' The simulation studies of Groenen, Heiser and Meulman (1999, sections
#' 5.1 and 5.2): for every number of objects `n`, dimensionality `ndim`,
#' Minkowski exponent `p` and error level `err` (and `nrep` configurations
#' each), a configuration is drawn, its (perturbed) distances are scaled by
#' each method from `nstart` random starts ([smxcmp()]), and the stress-1
#' values are summarised per cell: the shape of their Tables 1 and 3 and
#' Figures 6-8. Random numbers come from the package's generator, so the
#' paper's own random data (not published) are not reproduced and the
#' numbers differ; the design is theirs.
#'
#' @param n,ndim,p,err The design factors: numbers of objects, dimensions,
#'   Minkowski exponents (their \eqn{q}{q}) and error variances
#'   \eqn{e}{e} (their 0.15 and 0.30; 0 for error-free data).
#' @param nstart,methods,smooth,maxit,upd,relax,btol,init,lambda,omega,ntun
#'   As for [smxcmp()] (`init = "classical"`: one run per cell from the
#'   classical scaling start, their Table 4).
#' @param nrep Configurations per cell (one in the paper).
#' @param seed The seed of the whole design.
#' @details
#' \strong{Error-free data} (`err = 0`, section 5.1): coordinates uniform
#' on \eqn{[0, 1]}{[0, 1]}, \eqn{\delta_{ij}}{delta_ij} the
#' \eqn{q}{q}-Minkowski distances, so the global minimum is stress 0; they
#' used \eqn{n = 10}{n = 10}, \eqn{p = 1, 2, 3}{p = 1, 2, 3}, \eqn{q = 1, 2,
#' 3, 4, 5, \infty}{q = 1, 2, 3, 4, 5, Inf} and 100 starts.
#'
#' \strong{Error-perturbed data} (`err > 0`, section 5.2): points uniform
#' in the unit ball and \deqn{\delta_{ij} = \Big(\sum_{s=1}^p |x_{is}^{(e)}
#' - x_{js}^{(e)}|^q\Big)^{1/q},\quad x_{is}^{(e)} = x_{is} +
#' N(0, e)}{delta_ij = (sum_s |x_is(e) - x_js(e)|^q)^(1/q), x_is(e) = x_is +
#' N(0, e)} (their eq. 15), a new perturbation for each \eqn{i, j, s}{i, j,
#' s}; they used \eqn{n = 10, 20}{n = 10, 20}, \eqn{p = 2, 3}{p = 2, 3},
#' \eqn{q = 1, 2, \infty}{q = 1, 2, Inf}, \eqn{e = .15, .30}{e = .15, .30}.
#'
#' \strong{Analysis of variance} (`aov`, their Table 2). The stress-1
#' \eqn{y_o}{y_o} of every start is the response; the factors are `n`,
#' `err`, `method`, `p` (their \eqn{q}{q}) and `ndim` (their
#' \eqn{p}{p}); the terms are the five main effects and the interactions
#' method by `p` and `ndim` by `p`, as in their table. The design is
#' crossed and balanced, so the sums of squares are orthogonal:
#' \deqn{SS_A = \sum_a N_a(\bar y_a - \bar y)^2,\quad SS_{AB} =
#' \sum_{a,b} N_{ab}(\bar y_{ab} - \bar y_a - \bar y_b + \bar
#' y)^2}{SS_A = sum_a N_a (ybar_a - ybar)^2, SS_AB = sum_ab N_ab (ybar_ab -
#' ybar_a - ybar_b + ybar)^2} with degrees of freedom \eqn{L_A - 1}{L_A -
#' 1} and \eqn{(L_A - 1)(L_B - 1)}{(L_A - 1)(L_B - 1)}; the residual is
#' the total minus the model, \eqn{F = MS/MS_{res}}{F = MS / MS_res}. A
#' factor with one level drops out with its terms. With 2 by 2 by 3 by 2
#' by 2 cells and 100 starts (their design) the degrees of freedom are
#' theirs: 13 for the model, 7186 for the residual.
#'
#' \strong{Tables in the paper's layout} (`wide`): rows `ndim`, `n`,
#' `err` (their \eqn{p, n, e\%}{p, n, e\%}), columns `p` by `method`;
#' `mean`, `sd` and `min` of the stress over the starts of a cell
#' (Tables 1 and 3; Table 4 with `init = "classical"`, one start per
#' cell). [print.smxsim()] prints them.
#'
#' The empirical data sets of their section 5 (cola, ethnic groups,
#' telecommunication) are not printed in the paper: see [smxcmp()] for
#' their tables' shape on other data.
#' @return A list of class `smxsim`: `cells` (a data frame: `n`, `ndim`,
#'   `p`, `err`, `rep`, `method`, `mean`, `sd`, `min`, `nbest`), `box` (5
#'   by cells: the box-plot statistics of the starts), `out` and `outc`
#'   (the starts beyond the whiskers and their row of `cells`), `starts`
#'   (`cell`, the row of `cells`, and `stress`), `aov` (a data frame:
#'   `source`, `ss`, `df`, `ms`, `F`) and `wide` (`ndim`, `n`, `err` of the
#'   rows, `p`, `method` of the columns, matrices `mean`, `sd`, `min`).
#' @references
#' Groenen, P. J. F., Heiser, W. J. and Meulman, J. J. (1999). Global
#' optimization in least-squares multidimensional scaling by distance
#' smoothing. Journal of Classification, 16(2), 225-254.
#' \doi{10.1007/s003579900055}
#' @seealso [smxcmp()]
#' @examples
#' s <- smxsim(n = 6, p = c(1, 2), nstart = 4, smooth = 4)
#' s$cells
#' # Table 2 and Table 4 shapes on a small design
#' s2 <- smxsim(n = c(6, 8), p = c(1, 2), err = c(.15, .3), nstart = 3,
#'              smooth = 3, methods = c("smooth", "smacof"))
#' print(s2, table = "aov")
#' s4 <- smxsim(n = 6, p = c(1, 2), err = .15, smooth = 3,
#'              init = "classical")
#' print(s4, table = "min")
#' @export
smxsim <- function(n = 10, ndim = 2, p = c(1, 2, Inf), err = 0, nstart = 100,
                   nrep = 1, methods = c("smooth", "smacof", "kyst"),
                   smooth = 20, maxit = 1000, seed = 42, upd = "auto",
                   relax = TRUE, btol = 1e-4, init = "random",
                   lambda = 1 / 3, omega = NULL, ntun = 10) {
  r <- .sv("smxsim", list(n = n, ndim = ndim, p = p, err = err,
                          nstart = nstart, nrep = nrep, methods = methods,
                          smooth = smooth, maxit = maxit, seed = seed,
                          upd = upd, relax = relax, btol = btol, init = init,
                          lambda = lambda, omega = if (is.null(omega)) 0
                          else omega, ntun = ntun), "list")
  r$cells <- as.data.frame(r$cells, stringsAsFactors = FALSE)
  r$starts <- as.data.frame(r$starts)
  r$aov <- as.data.frame(r$aov, stringsAsFactors = FALSE)
  r
}

#' Print a simulation of minimisation methods in the paper's layout
#'
#' @param x A [smxsim()] result.
#' @param table `"mean"` (mean and sd: Table 1), `"min"` (Tables 3 and 4),
#'   or `"aov"` (Table 2).
#' @param digits Digits printed.
#' @param ... Not used.
#' @return Invisibly, `x`.
#' @examples
#' print(smxsim(n = 6, p = c(1, 2), nstart = 3, smooth = 3), table = "min")
#' @export
print.smxsim <- function(x, table = "mean", digits = 3, ...) {
  table <- match.arg(table, c("mean", "min", "aov"))
  if (table == "aov") {
    print(x$aov, digits = digits, row.names = FALSE)
    return(invisible(x))
  }
  w <- x$wide
  cn <- paste0("q=", ifelse(is.infinite(w$p), "Inf", format(w$p)), " ",
               w$method)
  rk <- data.frame(p = w$ndim, n = w$n, `e` = w$err, check.names = FALSE)
  m <- if (table == "min") w$min else w$mean
  colnames(m) <- cn
  out <- cbind(rk, round(m, digits))
  if (table == "mean") {
    s <- round(w$sd, digits)
    colnames(s) <- paste0(cn, " sd")
    out <- cbind(out, s)[, c(1:3, 3 + rbind(seq_along(cn),
                                             length(cn) + seq_along(cn)))]
  }
  print(out, row.names = FALSE)
  invisible(x)
}

#' @export
print.smxcmp <- function(x, ...) {
  print(data.frame(method = x$methods, mean = x$mean, sd = x$sd,
                   min = x$min, nbest = x$nbest))
  invisible(x)
}

#' Plot a comparison of minimisation methods
#'
#' Box plots of the stress-1 of the random starts, one box per method
#' (`smxcmp`), or per Minkowski exponent in one panel per method for one
#' dimensionality (`smxsim`; the layout of Groenen, Heiser and Meulman
#' 1999, Figures 6-8), from the box statistics the core computed.
#'
#' @param x A [smxcmp()] or [smxsim()] result.
#' @param ndim For `smxsim`: the dimensionality drawn.
#' @param ... Not used.
#' @param main Title, or `NULL` for the default.
#' @return Invisibly, `x`.
#' @examples
#' set.seed(2)
#' D <- as.matrix(dist(matrix(runif(20), 10)))
#' plot(smxcmp(D, nstart = 5, smooth = 5))
#' @export
plot.smxcmp <- function(x, ..., main = NULL) {
  .pck(x, "smxcmp", c("box", "methods"))
  op <- .ppar()
  on.exit(graphics::par(op), add = TRUE)
  graphics::bxp(list(stats = x$box, n = rep(nrow(x$stress), ncol(x$box)),
                     names = x$methods), ylab = "Stress",
                main = .pmain(main, "Stress over random starts"),
                boxfill = "white")
  invisible(x)
}

#' @rdname plot.smxcmp
#' @export
plot.smxsim <- function(x, ndim = x$cells$ndim[1], ..., main = NULL) {
  .pck(x, "smxsim", c("cells", "box"))
  ce <- x$cells
  ms <- unique(ce$method)
  op <- .ppar(mfrow = c(1L, length(ms)))
  on.exit(graphics::par(op), add = TRUE)
  graphics::par(cex = 1)
  w <- which(ce$ndim == ndim)
  yl <- range(0, x$box[, w], x$out[x$outc %in% w])
  lab <- c(smooth = "Smooth", smacof = "SMACOF", kyst = "KYST",
           tunnel = "Tunnelling")
  for (m in ms) {
    i <- which(ce$method == m & ce$ndim == ndim)
    o <- x$outc %in% i
    graphics::bxp(list(stats = x$box[, i, drop = FALSE], n = rep(1, length(i)),
                       names = ifelse(is.infinite(ce$p[i]), "Inf",
                                      format(ce$p[i])),
                       out = x$out[o], group = match(x$outc[o], i)),
                  ylim = yl, ylab = "Stress", xlab = "Minkowski parameter",
                  main = .pmain(main, sprintf("%s, %d dim", lab[[m]], ndim)),
                  boxfill = "white", boxwex = 0.4, medlty = "blank",
                  medpch = 15, medcex = 1.1, outpch = 1, outcex = 0.7)
  }
  invisible(x)
}
