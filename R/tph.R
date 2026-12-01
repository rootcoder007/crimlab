#' Log-ratio transforms of compositions
#'
#' Element shares from portable X-ray fluorescence of bone or soil, or any
#' parts of a whole, live on the simplex: they sum to one, and ordinary
#' statistics on the raw shares mislead. The centred log-ratio (`"clr"`)
#' takes each part's log over the geometric mean of its row; the isometric
#' log-ratio (`"ilr"`, Egozcue et al. 2003) gives `d - 1` coordinates in an
#' orthonormal basis (the default pivot basis: coordinate `i` contrasts the
#' first `i` parts with part `i + 1`), on which the usual methods apply.
#' Each row is closed to sum 1 after `ps` is added to every part, so that a
#' part below the detection limit (0) has a log.
#'
#' With \eqn{x_{i1}, \dots, x_{id}}{x_i1, ..., x_id} the closed parts of
#' row \eqn{i} (after the pseudocount) and \eqn{g_i} their geometric mean,
#' \deqn{\mathrm{clr}_j = \log\frac{x_{ij}}{g_i}, \qquad \mathrm{ilr}_j =
#'   \sqrt{\frac{j}{j + 1}}\, \log\frac{(x_{i1} \cdots x_{ij})^{1/j}}{x_{i,j +
#'   1}}, \quad j = 1, \dots, d - 1.}{clr_j = log(x_ij / g_i), ilr_j =
#'   sqrt(j / (j + 1)) log(gm(x_i1, ..., x_ij) / x_i,j+1), j = 1, ..., d -
#'   1.}
#' The clr coordinates of a row sum to 0, so they are singular as a set of
#' predictors; the ilr ones are not. A large `ps` moves the small parts:
#' keep it well below the smallest part measured. Errors: `x` with fewer
#' than two parts, or with values below 0 or not finite; `ps` below 0; an
#' unknown `type`.
#'
#' @details
#' \strong{Notation.} Rows \eqn{i}, parts \eqn{j = 1, \dots, d}{j = 1,
#' ..., d}, closed parts \eqn{x_{ij}} as above.
#'
#' \strong{Algorithm.} Closed form, row by row.
#'
#' \strong{Assumptions.} The parts are a closed composition; zeros are
#' handled only by the pseudocount, which changes the small parts' logs.
#'
#' @param x The compositions: a numeric matrix or data frame of numbers
#'   from 0, one row per sample and one column per part, at least two
#'   parts.
#' @param type `"clr"` or `"ilr"` (default `"clr"`).
#' @param ps The pseudocount added to every part: one number from 0
#'   (default 1e-6).
#' @return A matrix with one row per sample: `d` columns named as the parts
#'   (`"clr"`), or `d - 1` columns `ilr1`, `ilr2`, ... (`"ilr"`).
#' @references
#'   Aitchison, J. (1986). *The Statistical Analysis of Compositional
#'   Data*. Chapman and Hall. \doi{10.1007/978-94-009-4109-0}
#'
#'   Egozcue, J. J., Pawlowsky-Glahn, V., Mateu-Figueras, G. and
#'   Barcelo-Vidal, C. (2003). Isometric logratio transformations for
#'   compositional data analysis. *Mathematical Geology*, 35(3), 279-300.
#'   \doi{10.1023/A:1023818214614}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' x <- rbind(c(Ca = 60, P = 25, Fe = 10, Zn = 5),
#'            c(Ca = 80, P = 12, Fe = 6, Zn = 2))
#' clrilr(x)
#' clrilr(x, "ilr")
#' @export
clrilr <- function(x, type = "clr", ps = 1e-6) {
  if (is.data.frame(x)) x <- as.matrix(x)
  .Call(C_clab_r_clrilr, x, type, ps)
}

#' Likelihood ratio of measured evidence
#'
#' Weighs measurements (a tissue density, a pXRF calcium level, a marker of
#' antemortem ingestion) under two competing hypotheses, each a normal
#' model of what the measurement would be: the likelihood ratio is the
#' probability of the evidence under H1 over that under H2. Its verbal band
#' follows the usual forensic scale on `|log10 LR|`: 0 none, up to 1 weak,
#' 2 moderate, 3 moderately strong, 4 strong, 6 very strong, above
#' extremely strong support. The ratio measures support, not the
#' probability that a hypothesis is true.
#'
#' The measurements \eqn{x_1, \dots, x_n}{x_1, ..., x_n} are taken as
#' independent, so
#' \deqn{\ell_k = \sum_i \Big\{\log \phi\Big(\frac{x_i -
#'   m_{ki}}{s_{ki}}\Big) - \log s_{ki}\Big\}, \qquad \mathrm{LR} =
#'   \exp(\ell_1 - \ell_2),}{l_k = sum_i
#'   (log phi((x_i - m_ki) / s_ki) - log s_ki), LR = exp(l1 - l2),}
#' with \eqn{\phi}{phi} the standard normal density. The bands, on
#' \eqn{a = |\log_{10} \mathrm{LR}|}{a = |log10 LR|}, are: no support
#' either way at \eqn{a = 0}{a = 0}, weak for \eqn{0 < a \le 1}{0 < a <=
#' 1}, moderate to 2, moderately strong to 3, strong to 4, very strong to
#' 6, extremely strong above 6, for H1 when \eqn{\mathrm{LR} > 1}{LR > 1}
#' and for H2 when below. The ratio is only as good as the two models:
#' their means and spreads must come from reference data, not from the
#' case, and correlated measurements count the same evidence twice.
#'
#' Errors: `x` not finite; `m1` or `m2` not finite; `s1` or `s2` not
#' positive; a parameter neither one number nor one per measurement.
#'
#' The bands are the ENFSI (2015) scale as Aitken and Taroni (2020, ch. 1, sec.
#' 1.11) give it: 0 to 1, 1 to 2, 2 to 3, 3 to 4, 4 to 6 and above 6 on the
#' base-10 logarithm.
#'
#' @details
#' \strong{Notation.} \eqn{m_{ki}}{m_ki}, \eqn{s_{ki}}{s_ki} the mean
#' and standard deviation of measurement \eqn{i} under hypothesis
#' \eqn{k}.
#'
#' \strong{Algorithm.} Closed form; the ratio is formed from the log
#' likelihoods, so it is finite where both are.
#'
#' \strong{Assumptions.} Independent normal measurements under each
#' hypothesis, with parameters known (from reference data).
#'
#' @param x The measurements: finite numbers.
#' @param m1,s1 The mean and standard deviation of a measurement under H1:
#'   one number each or one per measurement (`s1` positive).
#' @param m2,s2 The same under H2.
#' @return A list: `ll1`, `ll2` the log-likelihoods, `llr` their
#'   difference (the natural log of the ratio), `lr` the ratio, `l10` its
#'   log10, and `verbal`, the band and the hypothesis it favours.
#' @references
#'   ENFSI (2015). *ENFSI Guideline for Evaluative Reporting in Forensic
#'   Science*, approved version 3.0, 8 March 2015. European Network of
#'   Forensic Science Institutes.
#'   <https://enfsi.eu/wp-content/uploads/2016/09/m1_guideline.pdf>
#'
#'   Aitken, C. and Taroni, F. (2020). The history of forensic inference and
#'   statistics: a thematic perspective. In Banks, D., Kafadar, K., Kaye, D. H.
#'   and Tackett, M. (eds.), *Handbook of Forensic Statistics*, chapter 1.
#'   Chapman and Hall/CRC, Boca Raton. \doi{10.1201/9780367527709-1}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' preslr(c(1.9, 2.3, 2.1), m1 = 2, s1 = 0.3, m2 = 1, s2 = 0.4)
#' @export
preslr <- function(x, m1, s1, m2, s2) {
  .Call(C_clab_r_preslr, x, m1, s1, m2, s2)
}

#' Decay chain of a body
#'
#' A discrete-time Markov chain of decomposition: from each transient stage
#' (fresh, bloat, active and advanced decay, or the user's own stages) a
#' body advances to the next stage with probability `decay * (1 - pres)`
#' (after the last, to skeletal), mummifies with probability `mum * pres`,
#' and otherwise stays.
#' `pres` is the strength of what preserves the body (aridity, quicklime,
#' a sealed casket), 0 for none. From the fundamental matrix come the
#' probability of ending skeletal or mummified from each stage and the
#' expected steps to get there. With no preservation nothing mummifies, so
#' the column `mummified` of `absorb` is also the change in the chance of
#' mummifying that the preservation makes. With `steps` above 0 one path
#' is drawn from `start`.
#'
#' With \eqn{k} transient stages, \eqn{a = \mathrm{decay}(1 -
#' \mathrm{pres})}{a = decay (1 - pres)} and \eqn{u = \mathrm{mum} \cdot
#' \mathrm{pres}}{u = mum pres}, each transient stage stays with
#' probability \eqn{1 - a - u}, advances with \eqn{a} and mummifies with
#' \eqn{u}. With \eqn{Q} the transient block of `P` and \eqn{R} its
#' columns into the two absorbing states (Kemeny and Snell 1960),
#' \deqn{N = (I - Q)^{-1}, \qquad B = N R, \qquad t = N \mathbf{1},}{N = (I
#'   - Q)^-1, absorb = N R, time = N 1,}
#' so `N[i, j]` is the expected visits to stage \eqn{j} from \eqn{i}.
#' The probabilities are chosen by the user, not estimated from data: the
#' chain is a way to reason about the stages, not a dating method.
#'
#' Errors: `pres` or `mum` outside 0 to 1; `decay` not above 0 or above
#' 1; \eqn{a + u = 0}{a + u = 0} (no stage is ever left); `states` not
#' distinct labels; `start` not a stage; `steps` outside its range.
#'
#' @details
#' \strong{Notation.} Transient stages \eqn{1, \dots, k}{1, ..., k}, the
#' absorbing states skeletal and mummified, \eqn{P}, \eqn{Q}, \eqn{R},
#' \eqn{N} as above.
#'
#' \strong{Algorithm.} \eqn{N} by solving \eqn{(I - Q) N = I}; the path
#' is drawn step by step from `P`, until absorption or `steps`.
#'
#' \strong{Assumptions.} A time-homogeneous Markov chain with the
#' probabilities given; not estimated, and not a dating method.
#'
#' @param pres The preservation: one number from 0 to 1 (default 0).
#' @param decay The chance to advance a stage without preservation: one
#'   number above 0, at most 1 (default 0.5).
#' @param mum The chance to mummify at full preservation: one number from 0
#'   to 1 (default 0.5).
#' @param states The names of the transient stages, in order
#'   (default `c("fresh", "bloat", "active", "advanced")`).
#' @param start The stage a drawn path starts from: a name of `states` or
#'   its number (default 1).
#' @param steps The longest path drawn (it stops when absorbed): one whole
#'   number from 0 to 67108864 (2^26), 0 for none (default 0).
#' @inheritParams agemix
#' @return A list: `P`, the transition matrix (stages, then `skeletal` and
#'   `mummified`); `N`, the fundamental matrix of the transient stages;
#'   `absorb`, the probability of ending `skeletal` or `mummified` from each
#'   stage; `time`, the expected steps to absorption from each stage;
#'   `start`; `path`, `NULL` or the states of the drawn path.
#' @references
#'   Kemeny, J. G. and Snell, J. L. (1960). *Finite Markov Chains*. Van
#'   Nostrand.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' tpdmc(pres = 0.4)$absorb
#' tpdmc(pres = 0.4, steps = 50, seed = 1)$path
#' @export
tpdmc <- function(pres = 0, decay = 0.5, mum = 0.5,
                  states = c("fresh", "bloat", "active", "advanced"),
                  start = 1, steps = 0, seed = NULL) {
  .Call(C_clab_r_tpdmc, pres, decay, mum, states, start, steps, seed)
}

#' Bayesian preservation model
#'
#' A Bayesian linear model of a preservation score (or any outcome) on
#' burial conditions and measurements, with a normal prior on each
#' coefficient and the noise variance fixed at the least-squares residual
#' variance (an empirical Bayes plug-in), so that the posterior is normal in
#' closed form. An informative prior on a treatment (say, that quicklime
#' preserves) is set through `pm` and `psd`, and the data revise it. With
#' groups (cemeteries, sites) the mean residual of each group is shrunk
#' towards 0 by the method of moments: `tau2` is the variance between the
#' group means beyond what the noise explains.
#'
#' With \eqn{X} the design (an intercept and the columns of `x`, \eqn{p}
#' terms), \eqn{s^2} the least-squares residual variance on \eqn{n - p}
#' (the variance of `y` when the fit is exact), prior means \eqn{m_0} and
#' \eqn{D = \mathrm{diag}(1 / \mathrm{psd}^2)}{D = diag(1 / psd^2)}, the
#' posterior of the coefficients is normal with
#' \deqn{\Sigma = (X^\top X / s^2 + D)^{-1}, \qquad \mu = \Sigma (X^\top y /
#'   s^2 + D m_0);}{Sigma = (X'X / s^2 + D)^-1, mu = Sigma (X'y / s^2 + D
#'   m0);}
#' `mean` is \eqn{\mu}{mu}, `sd` the root of the diagonal of
#' \eqn{\Sigma}{Sigma}, the interval \eqn{\mu \pm z_{1 - \alpha/2}\,
#' \mathrm{sd}}{mu +/- z(1 - alpha/2) sd} and `ppos`
#' \eqn{\Phi(\mu / \mathrm{sd})}{Phi(mu / sd)}. With groups, \eqn{r_j} is
#' the mean residual from the posterior mean fit in group \eqn{j} of
#' \eqn{n_j} cases, \eqn{J} the groups, and
#' \deqn{\tau^2 = \max\Big(0, \frac{1}{J - 1} \sum_j (r_j - \bar r)^2 -
#'   \frac{1}{J} \sum_j \frac{s^2}{n_j}\Big), \qquad \lambda_j =
#'   \frac{\tau^2}{\tau^2 + s^2 / n_j},}{tau2 = max(0, var(r_j) - mean(s^2 /
#'   n_j)), lambda_j = tau2 / (tau2 + s^2 / n_j),}
#' with `pooled` the shrunk group effect \eqn{\lambda_j r_j}{lambda_j r_j}.
#' Fixing the noise variance at its estimate makes the intervals a little
#' narrow in small samples; the prior matters most when the data are few.
#'
#' Errors: `y` or `x` not finite, fewer than two cases, or `x` with
#' another number of rows; a design that is not of full rank; `pm` or
#' `psd` neither one number nor one per term, or `psd` not positive;
#' `grp` with fewer than two groups; `level` outside 0 to 1.
#'
#' @details
#' \strong{Notation.} Cases \eqn{i}, design \eqn{X} (\eqn{n \times p}{n x
#' p}), groups \eqn{j}, as above.
#'
#' \strong{Algorithm.} Closed form: the least-squares fit for \eqn{s^2},
#' the normal posterior, then the moment estimate of \eqn{\tau^2}{tau2}.
#'
#' \strong{Assumptions.} A linear model with independent normal errors of
#' one variance (fixed at its estimate), normal priors, and group effects
#' independent of the predictors.
#'
#' @param y The outcome: finite numbers, at least two cases. A `clpre` list
#'   from [clprep()] is taken too (the `taph-*` presets): its elements fill
#'   the arguments by name.
#' @param x The predictors: a numeric matrix or data frame of finite
#'   numbers, one row per case (code a factor as indicator columns first).
#' @param grp `NULL` (default; no group effects, so `groups` is `NULL`),
#'   or the group of each case: labels, at least two groups.
#' @param pm,psd The prior means and standard deviations of the intercept
#'   and the coefficients: one number each or one per term (`psd`
#'   positive). Defaults 0 and 10.
#' @inheritParams cntreg
#' @return A list: `coef`, a data frame with one row per term (`term`,
#'   `mean`, `sd`, the interval `lo`, `hi`, `ppos` the posterior
#'   probability that the coefficient is above 0, `prior` the prior's
#'   standard deviation); `sigma`, the noise standard deviation; `tau2`
#'   (`NA` without `grp`);
#'   `groups`, `NULL` or a data frame with one row per group (`group`, `n`,
#'   `raw` the mean residual, `shrink` the factor, `pooled` the shrunk
#'   group effect \eqn{\lambda_j r_j}{lambda_j r_j}, to add to the
#'   intercept); `fitted`; `level`.
#' @references
#'   Gelman, A., Carlin, J. B., Stern, H. S., Dunson, D. B., Vehtari, A.
#'   and Rubin, D. B. (2013). *Bayesian Data Analysis*, 3rd ed. CRC Press.
#'   \doi{10.1201/b16018}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(1)
#' d <- data.frame(lime = rbinom(30, 1, 0.5), temp = rnorm(30, 12, 3))
#' y <- 0.3 + 0.2 * d$lime - 0.01 * d$temp + rnorm(30, sd = 0.05)
#' tpbhm(y, d, grp = rep(c("a", "b", "c"), 10), pm = c(0, 0.2, 0))$coef
#' @export
tpbhm <- function(y, x, grp = NULL, pm = 0, psd = 10, level = 0.95) {
  if (inherits(y, "clpre")) {
    return(.prep(tpbhm, y, match.call(), parent.frame()))
  }
  if (is.data.frame(x)) x <- as.matrix(x)
  .Call(C_clab_r_tpbhm, y, x, grp, pm, psd, level)
}

#' Simulated compositions from a Dirichlet distribution
#'
#' Compositions that are closed (each row sums to `total`) and positive,
#' such as the element shares a portable X-ray fluorescence scan reports,
#' drawn from the Dirichlet distribution with concentrations `alpha`: each
#' part is a gamma variate of shape `alpha[j]` and rate 1 divided by the
#' sum of its row. Normal noise is the wrong model for such data, as it
#' leaves the simplex. The draws are for testing a compositional analysis
#' before real measurements exist ([clrilr()], [tpbhm()]), never a
#' substitute for them. The mean share of part `j` is `alpha[j] /
#' sum(alpha)`; larger concentrations give less spread around it.
#'
#' The gammas are drawn part by part, `n` of each, from R's generator
#' (Mersenne-Twister with inversion, as [set.seed()] seeds it), so that
#' `set.seed(seed); g <-` `matrix(rgamma(n * k,` `rep(alpha, each = n)), n)`
#' gives the same draws and `g / rowSums(g) * total` the same result.
#' Without `seed` one is drawn from R's generator.
#'
#' @details
#' With \eqn{\alpha = (\alpha_1, \dots, \alpha_k)}{alpha = (alpha_1, ...,
#' alpha_k)}, \eqn{\alpha_0 = \sum_j \alpha_j}{alpha0 = sum alpha_j} and
#' \eqn{T} = `total`, each row is
#' \deqn{X = T\, \frac{(G_1, \dots, G_k)}{\sum_j G_j}, \quad G_j \sim
#' \mathrm{Gamma}(\alpha_j, 1)\ \text{independent}, \quad X / T \sim
#' \mathrm{Dirichlet}(\alpha),}{X = T (G_1, ..., G_k) / sum G_j, G_j ~
#' Gamma(alpha_j, 1) independent, X / T ~ Dirichlet(alpha),}
#' with density \eqn{\frac{\Gamma(\alpha_0)}{\prod_j \Gamma(\alpha_j)}
#' \prod_j u_j^{\alpha_j - 1}}{Gamma(alpha0) / prod Gamma(alpha_j) prod
#' u_j^(alpha_j - 1)} on the simplex \eqn{u = X / T}, and
#' \deqn{E X_j = T\frac{\alpha_j}{\alpha_0}, \quad \mathrm{Var}\, X_j =
#' T^2 \frac{\alpha_j(\alpha_0 - \alpha_j)}{\alpha_0^2(\alpha_0 + 1)},
#' \quad \mathrm{Cov}(X_j, X_l) = -T^2 \frac{\alpha_j
#' \alpha_l}{\alpha_0^2(\alpha_0 + 1)}.}{E X_j = T alpha_j / alpha0, Var
#' X_j = T^2 alpha_j (alpha0 - alpha_j) / (alpha0^2 (alpha0 + 1)),
#' Cov(X_j, X_l) = -T^2 alpha_j alpha_l / (alpha0^2 (alpha0 + 1)).}
#' The negative covariances are forced by the closure, not by any
#' relation between the parts. Very small concentrations can give
#' shares that underflow to 0 in double precision.
#'
#' \strong{Notation, algorithm and assumptions.} As in the display: one
#' gamma draw per part and row, no iteration; the Dirichlet law has a
#' single concentration per part, so it cannot give arbitrary
#' correlations between parts.
#'
#' @param n The number of compositions: a whole number from 1 to
#'   2147483647.
#' @param alpha The concentration of each part: positive finite numbers,
#'   at least two; their names name the columns.
#' @param total What each composition sums to: one positive number (1 for
#'   shares, 1e6 for parts per million). Default 1.
#' @inheritParams hwksim
#' @return A numeric matrix of `n` rows and one column per part.
#' @references
#'   Aitchison, J. (1986). *The Statistical Analysis of Compositional
#'   Data*. Chapman and Hall. \doi{10.1007/978-94-009-4109-0}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' # a calcium-rich profile and a natural one, in parts per million
#' lime <- c(Ca = 85, P = 5, Fe = 2, Sr = 0.5, Pb = 0.2, Zn = 0.2)
#' soil <- c(Ca = 30, P = 15, Fe = 5, Sr = 1, Pb = 0.5, Zn = 0.5)
#' x <- rbind(dirsim(5, lime, 1e6, seed = 1), dirsim(5, soil, 1e6, seed = 2))
#' round(x)
#' clrilr(x)[, "Ca"]
#' @export
dirsim <- function(n, alpha, total = 1, seed = NULL) {
  .Call(C_clab_r_dirsim, n, alpha, total, seed)
}
