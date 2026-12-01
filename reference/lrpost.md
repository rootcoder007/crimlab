# Posterior probability from a likelihood ratio

Turns a likelihood ratio into the probability of the first hypothesis,
which needs a prior. A large ratio with a small prior can still leave
that probability low; reading the ratio as the probability is the
prosecutor's fallacy. See `proof("lrpost")`.

## Usage

``` r
lrpost(lr, prior)
```

## Arguments

- lr:

  Likelihood ratios: positive numbers.

- prior:

  The prior probability of the first hypothesis, strictly between 0 and
  1: one value, or one per ratio, matched to `lr` by name when both are
  named with unique names.

## Value

The posterior probabilities, one per ratio, between 0 and 1.

Errors: a ratio that is not a positive number; a prior not strictly
between 0 and 1, or of a length neither 1 nor that of `lr`.

## Details

By Bayes' rule in odds form, posterior odds are prior odds times the
ratio, so with \\\pi\\ the prior and \\\mathrm{LR}\\ the ratio, \$\$P =
\frac{\pi\\\mathrm{LR}}{\pi\\\mathrm{LR} + 1 - \pi} = \frac{1}{1 + (1 -
\pi) / (\pi\\\mathrm{LR})}.\$\$ The prior is not a matter for the DNA:
it comes from the other evidence, and a court may not let an expert
state one.

The odds form is that of Kaye (2020, ch. 10, sec. 10.3.4). Banks and
Tackett (2020, ch. 3, sec. 3.2) work the ELISA example, whose 0.1848
`lrpost(0.997 / 0.015, 0.0034)` reproduces; Sjerps (2020, ch. 14, sec.
14.5.3) discusses reporting a table of prior against posterior
probabilities.

## Setting and notation

\\\mathrm{LR}\\ the likelihood ratio of the first hypothesis against the
second, \\\pi\\ the prior probability of the first, \\P\\ its posterior
probability.

## Algorithm

The closed form above, element by element (ratios and priors recycled).

## Assumptions

The two hypotheses are exhaustive and exclusive, and the prior and the
ratio are about the same two; the result is only as good as the prior.

## References

Thompson, W. C. and Schumann, E. L. (1987). Interpretation of
statistical evidence in criminal trials: the prosecutor's fallacy and
the defense attorney's fallacy. *Law and Human Behavior*, 11(3),
167-187. [doi:10.1007/BF01044641](https://doi.org/10.1007/BF01044641)

Kaye, D. H. (2020). Forensic statistics in the courtroom. In Banks, D.,
Kafadar, K., Kaye, D. H. and Tackett, M. (eds.), *Handbook of Forensic
Statistics*, chapter 10. Chapman and Hall/CRC, Boca Raton.
[doi:10.1201/9780367527709-10](https://doi.org/10.1201/9780367527709-10)

Banks, D. and Tackett, M. (2020). Bayesian methods and forensic
inference. In the same handbook, chapter 3.
[doi:10.1201/9780367527709-3](https://doi.org/10.1201/9780367527709-3)

Sjerps, M. J. (2020). Probabilistic considerations when interpreting
database search and selection effects. In the same handbook, chapter 14.
[doi:10.1201/9780367527709-14](https://doi.org/10.1201/9780367527709-14)

## See also

[`gtmp()`](https://rootcoder007.github.io/crimlab/reference/gtmp.md),
[`kinidx()`](https://rootcoder007.github.io/crimlab/reference/kinidx.md),
[`dbsrch()`](https://rootcoder007.github.io/crimlab/reference/dbsrch.md).

## Examples

``` r
lrpost(lr = 1e6, prior = 1 / 5e6)
#> [1] 0.1666667
```
