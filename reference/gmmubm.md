# GMM-UBM score for forensic voice comparison

Trains a Gaussian mixture model with diagonal covariances on feature
vectors pooled from a sample of the relevant population (the universal
background model, UBM) by the EM algorithm, adapts its means to the
known speaker's feature vectors by maximum a posteriori (MAP)
adaptation, and scores the questioned recording by the mean over its
feature vectors of the log ratio of the two mixture densities (Morrison,
Enzinger, Ramos, Gonzalez-Rodriguez and Lozano-Diez 2020, sec. 20.4;
Reynolds, Quatieri and Dunn 2000).

## Usage

``` r
gmmubm(
  bg,
  kn,
  q,
  g = 8,
  tau = 16,
  init = NULL,
  maxit = 200,
  tol = 1e-08,
  vfl = 0.001,
  seed = NULL
)
```

## Arguments

- bg:

  Background feature vectors: a numeric matrix (or data frame), one row
  per vector, at least `g` distinct rows.

- kn:

  Known-speaker feature vectors: a numeric matrix with the columns of
  `bg`.

- q:

  Questioned-recording feature vectors: a numeric matrix with the
  columns of `bg`.

- g:

  \\G\\, the number of components: a whole number at least

  1.  Default `8`.

- tau:

  The relevance factor \\\tau\\: at least 0. Default `16`.

- init:

  `NULL` for k-means starting means, or a `g` by `ncol(bg)` matrix of
  starting means.

- maxit:

  Largest number of EM iterations: a whole number at least 1. Default
  `200`.

- tol:

  Relative tolerance on the mean log-likelihood: positive. Default
  `1e-08`.

- vfl:

  Variance floor as a share of each dimension's overall variance: at
  least 0 and below 1. Default `0.001`.

- seed:

  `NULL` (k-means draws from the caller's random stream), or a seed for
  the k-means start (the caller's random stream is restored).

## Value

A list: `score` (\\S\\), `llr` (the \\\lambda_i\\), `ubm` (a list of
`w`, `mu` (g by d), `var` (g by d)), `mu` (the adapted means, g by d),
`alpha`, `loglik` (\\\bar\ell\\ at the end), `iter` and `conv`.

Errors: non-numeric or missing values; matrices with different columns;
fewer distinct background vectors than `g`; a dimension with no
variation in `bg`; `init` of the wrong size.

## Setting and notation

Feature vectors in \\\mathbb{R}^d\\ (for example MFCCs after mismatch
compensation; their extraction is not done here): \\x_1, \dots, x_N\\
from the background sample (`bg`), \\z_1, \dots, z_M\\ from the known
speaker (`kn`) and \\y_1, \dots, y_Q\\ from the questioned recording
(`q`). A \\G\\-component mixture with diagonal covariances has density
\$\$p(x) = \sum\_{g=1}^{G} w_g \prod\_{j=1}^{d} \phi(x_j; \mu\_{gj},
\sigma^2\_{gj}), \quad \sum_g w_g = 1, \\ w_g \ge 0\$\$ (eq. 20.1),
\\\phi\\ the normal density.

## EM for the UBM

Start: means from k-means of the background vectors into \\G\\ clusters
([`stats::kmeans`](https://rdrr.io/r/stats/kmeans.html), one start,
Hartigan-Wong, at most 50 iterations; the overall mean when \\G = 1\\)
or the user's `init`; every variance the variance (divisor \\N\\) of its
dimension over all background vectors; weights \\1/G\\. E step (eq.
20.2): \$\$\gamma\_{gi} = \frac{w_g p_g(x_i)}{\sum_h w_h p_h(x_i)},\$\$
computed on the log scale (log-sum-exp). M step (eq. 20.3-20.5), with
\\n_g = \sum_i \gamma\_{gi}\\: \$\$\mu_g = \frac{1}{n_g} \sum_i
\gamma\_{gi} x_i, \quad \sigma^2\_{gj} = \frac{1}{n_g} \sum_i
\gamma\_{gi} (x\_{ij} - \mu\_{gj})^2, \quad w_g = \frac{n_g}{N}.\$\$
(The handbook's eq. 20.4 omits the square.) Each variance is floored at
`vfl` times the overall variance of its dimension, so that a component
cannot collapse on a point; a component whose \\n_g\\ falls below
\\10^{-10}\\ keeps its previous mean and variance. The mean
log-likelihood \\\bar\ell = N^{-1} \sum_i \log p(x_i)\\ does not
decrease from one iteration to the next (without flooring); iterations
stop when it changes by less than `tol` times \\\max(1, \|\bar\ell\|)\\
or after `maxit` (`conv` is then `FALSE` and a warning is given). The
likelihood has local maxima: another `seed` may give another fit. Cost
per iteration \\O(N G d)\\.

## MAP adaptation and score

With the UBM responsibilities \\\gamma\_{gm}\\ of the known speaker's
vectors and \\n_g = \sum_m \gamma\_{gm}\\, one adaptation step of the
means only (eq. 20.6): \$\$\mu^{k}\_{g} = \alpha_g \frac{\sum_m
\gamma\_{gm} z_m}{n_g} + (1 - \alpha_g) \mu_g, \quad \alpha_g =
\frac{n_g}{n_g + \tau},\$\$ \\\tau\\ = `tau` (the relevance factor; 16
in Reynolds et al.); the known-speaker model keeps the UBM weights and
variances. The per-frame log likelihood ratio and the score (eq.
20.7-20.8, natural logarithms): \$\$\lambda_i = \log
\frac{p_k(y_i)}{p\_{\mathrm{UBM}}(y_i)}, \quad S = \frac{1}{Q}
\sum\_{i=1}^{Q} \lambda_i.\$\$ \\S\\ is a score, not a calibrated
likelihood ratio: frames are not independent and the models are
approximations; convert it with a calibration model trained on same- and
different-speaker scores (for example
[`lrcal()`](https://rootcoder007.github.io/crimlab/reference/lrcal.md)).
Weight and variance adaptation, i-vectors and PLDA are not provided.

## Assumptions

The background sample represents the relevant population of speakers
under the recording conditions of the case; the feature vectors are
treated as independent draws (they are not: consecutive frames are
correlated), so \\S\\ is a score to be calibrated, not a likelihood
ratio. The diagonal covariance and the number of components \\G\\ are
modelling choices.

## References

Morrison, G. S., Enzinger, E., Ramos, D., Gonzalez-Rodriguez, J. and
Lozano-Diez, A. (2020). Statistical models in forensic voice comparison.
In Banks, D., Kafadar, K., Kaye, D. H. and Tackett, M. (eds.), *Handbook
of Forensic Statistics*, 451-497. Chapman and Hall/CRC, Boca Raton.
Section 20.4.
[doi:10.1201/9780367527709-20](https://doi.org/10.1201/9780367527709-20)

Reynolds, D. A., Quatieri, T. F. and Dunn, R. B. (2000). Speaker
verification using adapted Gaussian mixture models. *Digital Signal
Processing*, 10(1-3), 19-41.
[doi:10.1006/dspr.1999.0361](https://doi.org/10.1006/dspr.1999.0361)

Dempster, A. P., Laird, N. M. and Rubin, D. B. (1977). Maximum
likelihood from incomplete data via the EM algorithm. *Journal of the
Royal Statistical Society, Series B*, 39(1), 1-22.
[doi:10.1111/j.2517-6161.1977.tb01600.x](https://doi.org/10.1111/j.2517-6161.1977.tb01600.x)

## See also

[`lrcal()`](https://rootcoder007.github.io/crimlab/reference/lrcal.md),
[`cllr()`](https://rootcoder007.github.io/crimlab/reference/cllr.md),
[`tlvlr()`](https://rootcoder007.github.io/crimlab/reference/tlvc.md)

## Examples

``` r
set.seed(1)
bg <- rbind(matrix(rnorm(400, 0), 200), matrix(rnorm(400, 3), 200))
kn <- matrix(rnorm(60, 0.5), 30)
q <- matrix(rnorm(40, 0.5), 20)
gmmubm(bg, kn, q, g = 2, seed = 1)$score
#> [1] 0.1879086
```
