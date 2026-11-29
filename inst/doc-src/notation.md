# crimlab: the shared notation of the help pages

Every help page that computes something defines its symbols in its
"Setting and notation" section. Where a symbol below fits, the page uses
it with the meaning given here, so that the same letter means the same
thing across the package; a page that needs a symbol with another
meaning says so in its own section. Each symbol is given in LaTeX (as
`\eqn{}` / `\deqn{}` write it) and in the ASCII form the text help, the
command line and the Go, Java and TypeScript references show.

The bindings' references (dev/rdoc.R) are made from the help pages, so
this table governs them too.

## Data and indices

| LaTeX | ASCII | Meaning |
|---|---|---|
| `i = 1, \dots, n` | `i = 1, ..., n` | units (records, people, incidents); `n` the sample size |
| `j`, `k` | `j`, `k` | a second index (items, categories, alleles, neighbours) |
| `p` | `p` | the number of covariates (columns of `X`) |
| `y_i` | `y_i` | the outcome of unit `i` |
| `x_i \in \mathbb{R}^p`, `X` | `x_i`, `X` | the covariates of unit `i`; `X` the `n` by `p` design matrix, an intercept first when there is one |
| `w_i` | `w_i` | a weight of unit `i`: a frequency or sampling weight, as the page says |
| `h = 1, \dots, H` | `h = 1, ..., H` | strata |
| `c` or `(h, c)` | `c` | clusters (primary sampling units), within stratum `h` when there are strata |
| `n_h`, `N_h` | `n_h`, `N_h` | sampled and population units of stratum `h` |
| `t = 1, \dots, T` | `t = 1, ..., T` | time (periods, years); `T` their number |
| `g = 1, \dots, G` | `g = 1, ..., G` | groups compared (races, districts, courts) |
| `s \in D \subset \mathbb{R}^2` | `s` | a location in the study region `D` |
| `d_{ij}` | `d_ij` | the distance between units or locations `i` and `j` |
| `W = (w_{ij})` | `W` | a spatial weights matrix (a row-standardised one when the page says so) |
| `1\{A\}` | `1{A}` | the indicator of the event `A` |

## Causal and treatment notation

| LaTeX | ASCII | Meaning |
|---|---|---|
| `D_i \in \{0, 1\}` | `D_i` | treatment (or exposure) of unit `i` |
| `Y_i(1), Y_i(0)` | `Y_i(1), Y_i(0)` | potential outcomes under treatment and control |
| `Z_i` | `Z_i` | an instrument |
| `e(x) = P(D = 1 \mid X = x)` | `e(x) = P(D = 1 \| X = x)` | the propensity score |
| `\mu_d(x) = E[Y \mid D = d, X = x]` | `mu_d(x)` | the outcome regression |
| `\tau = E[Y(1) - Y(0)]` | `tau` | the average treatment effect; `\tau_{ATT}` (`tau_ATT`) on the treated |

## Parameters, estimators and inference

| LaTeX | ASCII | Meaning |
|---|---|---|
| `\theta` | `theta` | the estimand, a population quantity (a page names it) |
| `\hat\theta` | `theta_hat` | its estimator; a hat always marks an estimate |
| `\beta`, `\hat\beta` | `beta`, `beta_hat` | regression coefficients and their estimates |
| `\mu`, `\sigma^2` | `mu`, `sigma^2` | a mean and a variance |
| `\pi`, `p` | `pi`, `p` | a probability or proportion (`\pi` in a population, `\hat p` estimated) |
| `\lambda` | `lambda` | a rate (events per unit of exposure) or a penalty, as the page says |
| `\alpha` | `alpha` | the significance level; `1 - \alpha` the confidence `level` argument |
| `z_{q}` | `z_q` | the `q` quantile of the standard normal; `z_{1-\alpha/2}` for a two-sided interval |
| `t_{\nu, q}`, `\chi^2_{\nu, q}` | `t_(nu, q)`, `chi2_(nu, q)` | quantiles of Student's t and the chi-square with `\nu` (`nu`) degrees of freedom |
| `\widehat{\mathrm{Var}}(\hat\theta)`, `\mathrm{se}(\hat\theta)` | `Var_hat(theta_hat)`, `se(theta_hat)` | the estimated variance and standard error the function returns |
| `L(\theta)`, `\ell(\theta)` | `L(theta)`, `l(theta)` | the likelihood and log-likelihood |
| `U(\theta)`, `I(\theta)` | `U(theta)`, `I(theta)` | the score and the information |
| `B`, `b = 1, \dots, B` | `B`, `b` | bootstrap, replicate or Monte Carlo draws |
| `\mathrm{LR}` | `LR` | a likelihood ratio (forensic evidence: `P(E \mid H_1) / P(E \mid H_0)`) |
| `H_0`, `H_1` | `H0`, `H1` | null and alternative hypotheses, or the two propositions of an evidence evaluation |

## Operators

| LaTeX | ASCII | Meaning |
|---|---|---|
| `E[\cdot]`, `\mathrm{Var}(\cdot)`, `\mathrm{Cov}(\cdot, \cdot)` | `E[.]`, `Var(.)`, `Cov(.)` | expectation, variance, covariance |
| `P(A \mid B)` | `P(A \| B)` | conditional probability |
| `\sum_i`, `\prod_i` | `sum_i`, `prod_i` | sums and products over the index shown |
| `\bar y`, `\bar y_w` | `ybar`, `ybar_w` | an unweighted and a weighted mean |
| `\log` | `log` | the natural logarithm; `\log_{10}` (`log10`) when another base is meant |
| `A^\top` | `t(A)` | a transpose |
| `\lVert v \rVert` | `\|\|v\|\|` | the Euclidean norm |
| `\Phi`, `\phi` | `Phi`, `phi` | the standard normal distribution and density functions |
| `\operatorname{logit}(p) = \log\{p / (1 - p)\}` | `logit(p)` | the logit |

## Conventions

- A displayed formula is `\deqn{latex}{ascii}`, an inline one
  `\eqn{latex}{ascii}`: always both arguments, so the text help, the
  command line and the plain-text references read correctly.
- Only the LaTeX that KaTeX sets: `\frac`, `\sum`, `\prod`, `\int`,
  `\hat`, `\tilde`, `\bar`, `\mathbf`, `\mathrm`, `\operatorname`,
  `\top`, `\mid`, `\lVert`, `cases`, `aligned`, matrix environments; no
  `\newcommand`, no `\eqref`.
- Each page states the scale of its intervals (natural or log) and the
  back-transformation, the degrees of freedom of a t or F reference, and
  whether a test is exact or asymptotic.
