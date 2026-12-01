# Bayes factor by approximate Bayesian computation

Estimates the Bayes factor between two propositions whose likelihoods
cannot be written down but can be simulated from, by rejection ABC model
choice: draw a proposition from its prior, simulate a pseudo-observation
under it, and count how often the pseudo-observations fall within a
tolerance of the observed summary under each proposition (Neumann,
Hendricks and Ausdemore 2020, sec. 13.4.3, eq. 13.13 and Algorithm 1).

## Usage

``` r
abcbf(
  obs,
  sim0,
  sim1,
  n = 10000,
  q = 0.01,
  tol = NULL,
  prior = c(0.5, 0.5),
  dist = NULL,
  seed = NULL
)
```

## Arguments

- obs:

  The observed summary \\\eta(e_u)\\: a numeric vector.

- sim0, sim1:

  Simulators under \\H_0\\ and \\H_1\\: functions of one argument `n`
  returning `n` simulated summaries, as the rows of a numeric matrix
  with `length(obs)` columns (or a vector of `n` numbers when `obs` is
  one number). Each draws its parameters from their prior and then the
  data.

- n:

  \\N\\, the number of iterations: a whole number at least 2. Default
  `10000`.

- q:

  The share of all draws accepted: one number strictly between 0 and 1
  (not read when `tol` is given). Default `0.01`.

- tol:

  `NULL` (the `q` quantile of the distances), or the tolerance \\t\\:
  one number at least 0.

- prior:

  \\(\pi_0, \pi_1)\\: two positive numbers, scaled to sum to 1. Default
  `c(0.5, 0.5)`.

- dist:

  `NULL` for the Euclidean distance, or a function of the observed
  summary and the matrix of simulated summaries returning one distance
  per row.

- seed:

  `NULL` (the session's stream, which is then left where the draws end),
  or a seed for R's generator (the caller's stream is restored).

## Value

A list: `bf` and `rr` at the tolerance, `tol`, `acc` (named `h0`, `h1`:
\\A_0, A_1\\), `n` (named `h0`, `h1`: \\N_0, N_1\\) and `prof`, a data
frame of `q`, `tol`, `a0`, `a1`, `bf` and `rr`.

## Details

Errors: simulators that are not functions or return the wrong shape or
non-finite values; `prior` not two positive numbers; distances that are
not finite numbers at least 0.

The user's functions run apart from the calling code: a restart or a
calling handler established outside the call cannot be reached from
inside them; an error or an interrupt in them is passed on unchanged
once the core has stopped.

## Setting and notation

Two propositions \\H_0\\ and \\H_1\\ (for fingerprints, the same-source
proposition and the different-source one) with prior probabilities
\\\pi_0, \pi_1\\ (`prior`). Under \\H_h\\ the data arise from \\f(e \mid
\theta)\\ with \\\theta \sim \pi(\theta \mid H_h)\\; the user's
simulator `sim0` or `sim1` does both draws and returns the summary
\\\eta(e^\*)\\ of each pseudo-observation. \\\eta(e_u)\\ (`obs`) is the
summary of the observed trace and \\\kappa\\ a distance between
summaries (`dist`; Euclidean by default).

## Estimator

\\N\\ iterations; \\N_0 \sim \mathrm{Bin}(N, \pi_0)\\ of them draw
\\H_0\\ and \\N_1 = N - N_0\\ draw \\H_1\\ (the same as drawing the
proposition at each iteration). With \\d_i = \kappa(\eta(e_u),
\eta(e^{\*(i)}))\\ and the accepted counts \\A_h(t) = \\\\i : H^{(i)} =
H_h, d_i \le t\\\\, \$\$\widehat{\mathrm{BF}}\_{abc}(t) =
\frac{A_0(t)}{A_1(t)} \cdot \frac{\pi_1}{\pi_0}\$\$ (eq. 13.13 at finite
\\N\\ and tolerance \\t\\), and the ratio of acceptance rates
\$\$\widehat{\mathrm{rr}}(t) = \frac{A_0(t) / N_0}{A_1(t) / N_1},\$\$
which is \\\mathrm{ROC}(p) / p\\ at the false-positive rate \\p = A_1(t)
/ N_1\\ of eq. 13.14 (Hendricks et al. 2019); the two differ only
through \\N_0 / N_1\\ versus \\\pi_0 / \pi_1\\. The tolerance is `tol`
when given, otherwise the `q` quantile (type 1, an observed distance) of
all \\N\\ distances. When \\A_1(t) = 0\\ the estimates are `Inf` (`NaN`
when \\A_0(t)\\ is 0 too). `prof` gives both at a range of tolerances
(the quantiles 0.001, 0.002, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2 of the
distances) to show whether they have settled as \\t\\ decreases.

## Algorithm

\\N_0\\ is drawn by the package's C++ core as R's `rbinom(1, N, pi0)`
draws it (inversion of the distribution function below \\N \min(\pi_0,
1 - \pi_0) = 30\\, BTPE of Kachitvichyanukul and Schmeiser (1988) from
30, the corrected Stirling term of R 4.7), from the session's stream
(set from `seed` when it is given), which then passes on to `sim0(N0)`
and `sim1(N - N0)`: the draws of R's own
[`rbinom()`](https://rdrr.io/r/stats/Binomial.html) followed by the
simulators. (With [`RNGkind()`](https://rdrr.io/r/base/Random.html) not
the default, the core draws \\N_0\\ from its own copy of the default
generator, seeded from the session's stream.) The distances, the
quantile and the counts are computed in the core; `sim0`, `sim1` and
`dist` are called back from it, and an error in them is that error. Then
\\O(N k)\\ work for \\k\\ = `length(obs)` beyond the simulations, and
\\O(N \log N)\\ for the sort.

Outside R (the command line, Python, Go, Rust, Java, JavaScript) the
same core runs: `sim0`, `sim1` and `dist` are functions of that
language, or the built-in simulators `{"norm": {"mean": m, "sd": s}}`,
`{"pois": {"mean": m}}` and `{"binom": {"size": k, "prob": p}}`
(independent coordinates, drawn on the core's stream after \\N_0\\, row
by row: one coordinate draws what `function(n) rnorm(n, m, s)`,
`rpois(n, m)` or `rbinom(n, k, p)` draws in R) and the distances
`"manhattan"` and `"max"`; a seed left out there is drawn from the
operating system.

## Properties and assumptions

As \\N \to \infty\\ and then \\t \to 0\\ the estimate tends to the Bayes
factor of the summaries, \\f(\eta(e_u) \mid H_0) / f(\eta(e_u) \mid
H_1)\\; that equals the Bayes factor of the data only when \\\eta\\ is
sufficient across both propositions (Didelot et al. 2011; Robert et al.
2011). At a fixed \\t \> 0\\ it is the ratio of the probabilities of a
ball of radius \\t\\, biased towards 1 as \\t\\ grows; with few
acceptances it is noisy. No standard error is given; rerun with other
seeds or look at `prof`. The cost is \\N\\ simulations and distances.

## References

Neumann, C., Hendricks, J. and Ausdemore, M. (2020). Statistical support
for conclusions in fingerprint examinations. In Banks, D., Kafadar, K.,
Kaye, D. H. and Tackett, M. (eds.), *Handbook of Forensic Statistics*,
277-324. Chapman and Hall/CRC, Boca Raton. Section 13.4.3.
[doi:10.1201/9780367527709-13](https://doi.org/10.1201/9780367527709-13)

Kachitvichyanukul, V. and Schmeiser, B. W. (1988). Binomial random
variate generation. *Communications of the ACM*, 31(2), 216-222.
[doi:10.1145/42372.42381](https://doi.org/10.1145/42372.42381)

Didelot, X., Everitt, R. G., Johansen, A. M. and Lawson, D. J. (2011).
Likelihood-free estimation of model evidence. *Bayesian Analysis*, 6(1),
49-76. [doi:10.1214/11-BA602](https://doi.org/10.1214/11-BA602)

Robert, C. P., Cornuet, J.-M., Marin, J.-M. and Pillai, N. S. (2011).
Lack of confidence in approximate Bayesian computation model choice.
*Proceedings of the National Academy of Sciences*, 108(37), 15112-15117.
[doi:10.1073/pnas.1102900108](https://doi.org/10.1073/pnas.1102900108)

Hendricks, J. H., Neumann, C. and Saunders, C. P. (2019). A ROC-based
approximate Bayesian computation algorithm for model selection:
application to fingerprint comparisons in forensic science. Technical
report, arXiv:1803.10121.
[doi:10.48550/arXiv.1803.10121](https://doi.org/10.48550/arXiv.1803.10121)

## See also

[`lrpost()`](https://rootcoder007.github.io/crimlab/reference/lrpost.md),
[`tlvlr()`](https://rootcoder007.github.io/crimlab/reference/tlvc.md)

## Examples

``` r
s0 <- function(n) rnorm(n, 1)
s1 <- function(n) rnorm(n, 0)
r <- abcbf(0.8, s0, s1, n = 2e4, q = 0.02, seed = 1)
c(r$bf, exact = dnorm(0.8, 1) / dnorm(0.8, 0))
#>             exact 
#> 1.185792 1.349859 
```
