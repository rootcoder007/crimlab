# Bayesian population rates of a black-box study with examiner effects

The rate of each conclusion (identification, exclusion, inconclusive, no
value, ...) among mated and among non-mated presentations of a black-box
study, as the posterior of the population mean of a beta-binomial model
in which every examiner has an own rate: the dependence of one
examiner's responses, which binomial intervals ignore, widens the
interval. A deterministic grid posterior; it answers the question of
Hendricks and Neumann's approximate Bayesian computation (Neumann et al.
2020, sec. 13.5.3, Table 13.4) for the examiner level of dependence, not
for the dependence between test items.

## Usage

``` r
bbxbay(truth, call, examiner = NULL, level = 0.95, ngrid = 100, narm = FALSE)
```

## Arguments

- truth:

  Whether each pair is mated: `TRUE`/`FALSE` or 1/0.

- call:

  The conclusion of each response: labels.

- examiner:

  The examiner of each response: labels (required; the `NULL` default is
  refused).

- level:

  The confidence level. Default `0.95`.

- ngrid:

  The grid points per parameter: a whole number from 20 to 2000. Default
  `100`.

- narm:

  `TRUE` to drop responses with a missing value. Default `FALSE`.

## Value

A list: `tab`, a data frame with one row per truth class and conclusion
(`truth` `"mated"`/`"nonmated"`, `call` in byte order, `x`, `n`, `nexam`
(examiners with responses in the class), `raw`, `est`, `mean`, `lo`,
`hi`); `level`; `ngrid`.

## Details

Errors: those of
[`bbxerr()`](https://rootcoder007.github.io/crimlab/reference/bbxerr.md);
no `examiner`; `ngrid` out of range.

## Setting and notation

Within one truth class (mated or non-mated) and one conclusion \\c\\,
examiner \\j = 1, \dots, J\\ gave \\y_j\\ conclusions \\c\\ among
\\n_j\\ responses. Model: \\y_j \mid \pi_j \sim \mathrm{Bin}(n_j,
\pi_j)\\, \\\pi_j \sim \mathrm{Beta}(\mu\kappa, (1 - \mu)\kappa)\\,
independent; \\\mu\\ is the population mean rate (the estimand),
\\\kappa\\ the concentration (large: examiners alike). Priors: \\\mu
\sim U(0, 1)\\ and \\p(\kappa) = (1 + \kappa)^{-2}\\ (\\\kappa/(1 +
\kappa)\\ uniform), independent.

## Estimator

The marginal likelihood of examiner \\j\\ is beta-binomial, so
\$\$p(\mu, \kappa \mid y) \propto p(\kappa) \prod\_{j=1}^J \frac{B(y_j +
\mu\kappa, n_j - y_j + (1 - \mu)\kappa)}{B(\mu\kappa, (1 -
\mu)\kappa)},\$\$ and `est` is the median, `mean` the mean and `lo`,
`hi` the highest-posterior-density interval at `level` of the marginal
of \\\mu\\. Medians of the categories need not sum to 1 (the note of
Table 13.4). `raw` is the pooled share \\\sum y_j / \sum n_j\\.

## Algorithm

A product grid of `ngrid` midpoints in \\\mathrm{logit}\\\mu\\ over
\\\[\mathrm{logit}\\10^{-7}, \mathrm{logit}(1 - 10^{-7})\]\\ and `ngrid`
in \\\log \kappa\\ over \\\[\log 10^{-3}, \log 10^{6}\]\\, the priors
times the Jacobians \\\mu(1 - \mu)\\ and \\\kappa/(1 + \kappa)^2\\;
log-likelihoods by [`lbeta()`](https://rdrr.io/r/base/Special.html),
summed over the distinct \\(y_j, n_j)\\ pairs with their multiplicity,
normalised after subtracting the maximum. The median is interpolated
within its cell (mass uniform in the logit); the HPD interval is the
span of the highest cells holding `level`, which assumes a unimodal
marginal, with a resolution of one cell (\\32.2 / \mathrm{ngrid}\\ on
the logit scale). Mass outside the grid is ignored. \\O(\mathrm{ngrid}^2
\times \text{pairs})\\ per category.

## Assumptions

Exchangeable examiners and, given an examiner's rate, independent
responses; items that several examiners saw add a dependence the model
does not have, so the interval is still too narrow when some items are
harder than others. The priors are weak but not neutral for rates near
0, where few events carry little information.

## References

Neumann, C., Hendricks, J. and Ausdemore, M. (2020). Statistical support
for conclusions in fingerprint examinations. In Banks, D., Kafadar, K.,
Kaye, D. H. and Tackett, M. (eds.), *Handbook of Forensic Statistics*,
chapter 13, section 13.5.3, Table 13.4. Chapman and Hall/CRC, Boca
Raton. ISBN 978-1-138-29540-7.
[doi:10.1201/9780367527709-13](https://doi.org/10.1201/9780367527709-13)

Gelman, A., Carlin, J. B., Stern, H. S., Dunson, D. B., Vehtari, A. and
Rubin, D. B. (2013). *Bayesian Data Analysis*, 3rd ed., section 5.3 (the
hierarchical beta-binomial model). Chapman and Hall/CRC, Boca Raton.

## See also

[`bbxerr()`](https://rootcoder007.github.io/crimlab/reference/bbxerr.md),
[`smlci()`](https://rootcoder007.github.io/crimlab/reference/smlci.md).

## Examples

``` r
set.seed(1)
ex <- rep(1:30, each = 20)
truth <- rep(c(TRUE, FALSE), 300)
p <- ifelse(truth, 0.6 + rnorm(30, 0, 0.1)[ex], 0.02)
u <- runif(600) < p
call <- ifelse(runif(600) < 0.5, "inc", "excl")
call[u] <- "id"
bbxbay(truth, call, ex)$tab
#>      truth call   x   n nexam         raw        est       mean          lo
#> 1    mated excl  54 300    30 0.180000000 0.18702678 0.18739056 0.126289580
#> 2    mated   id 181 300    30 0.603333333 0.61091758 0.60588779 0.500000000
#> 3    mated  inc  65 300    30 0.216666667 0.22527815 0.22338357 0.166337532
#> 4 nonmated excl 145 300    30 0.483333333 0.47118217 0.47732588 0.420100240
#> 5 nonmated   id   2 300    30 0.006666667 0.01953094 0.02588807 0.004151388
#> 6 nonmated  inc 153 300    30 0.510000000 0.52093467 0.51433339 0.420100240
#>          hi
#> 1 0.2754618
#> 2 0.6558205
#> 3 0.2754618
#> 4 0.5798998
#> 5 0.0947874
#> 6 0.5798998
```
