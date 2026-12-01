# Decision analysis for a likelihood ratio

Turns a likelihood ratio and a prior into the decision that maximises
expected utility among identification, inconclusive and exclusion, with
the utilities of Taroni, Bozza and Biedermann (2020) set by two
indifference probabilities, and, given a loss ratio, into the two-action
rule "identify when the posterior odds exceed the loss ratio" with the
smallest ratio that makes identification the better decision. The prior
and the utilities are the decision maker's, not the scientist's: the
function shows what follows from them.

## Usage

``` r
lrdec(lr, prior, rl = NULL, alpha = 0.001, astar = 0.01)
```

## Arguments

- lr:

  Likelihood ratios: numbers from 0 (`Inf` allowed).

- prior:

  The prior probability of the first proposition, strictly between 0 and
  1: one value or one per ratio.

- rl:

  `NULL` (the default) for no two-action rule, or the loss ratio \\r\\
  of the two-action rule: one positive number.

- alpha, astar:

  The indifference probabilities: `alpha` that of a false identification
  against an inconclusive, `astar` that of a false exclusion, \\0 \<
  \alpha \< \alpha^\* \< 1\\. Defaults `alpha = 0.001`, `astar = 0.01`.

## Value

A list of class `lrdec` (plot method: expected utilities against the
posterior,
[`plot.lrdec()`](https://rootcoder007.github.io/crimlab/reference/frplot.md)):
`tab`, a data frame with one row per ratio: `lr`, `prior`, `post`,
`eu1`, `eu2`, `eu3` (expected utilities of identification, inconclusive,
exclusion) and `dec` (`"id"`, `"inc"`, `"excl"`), and, with `rl`,
`lrmin` and `act` (`TRUE` where identification is the better of the two
actions); and `cut`, the transition points in the posterior: `lo`, `hi`
and `mid` (`NA` where they do not apply).

Errors: values out of range; `alpha` not below `astar`.

## Setting and notation

\\\theta_1\\: the person of interest is the source; \\\theta_2\\: an
unknown person is. \\\pi = P(\theta_1)\\ is the prior, \\\mathrm{LR}\\
the likelihood ratio of the findings \\E\\, and the posterior is \$\$p =
P(\theta_1 \mid E) = \frac{\pi\\\mathrm{LR}}{\pi\\\mathrm{LR} + 1 -
\pi}\$\$ (1 when \\\mathrm{LR} = \infty\\).

## Three decisions

Decisions \\d_1\\ identification, \\d_2\\ inconclusive, \\d_3\\
exclusion, with the utilities of Table 5.3 of Taroni, Bozza and
Biedermann (2020) on a (0, 1) scale: \\U(d_1, \theta_1) = U(d_3,
\theta_2) = 1\\, \\U(d_1, \theta_2) = 0\\, \\U(d_2, \cdot) = 1 -
\alpha\\, \\U(d_3, \theta_1) = 1 - \alpha^\*\\, where \\\alpha\\
(`alpha`) is the chance of a false identification at which the decision
maker is indifferent between that gamble and an inconclusive, and
\\\alpha^\*\\ (`astar`) the same for a false exclusion; coherence needs
\\0 \< \alpha \< \alpha^\* \< 1\\. The expected utilities are
\$\$\mathrm{EU}(d_1) = p, \quad \mathrm{EU}(d_2) = 1 - \alpha, \quad
\mathrm{EU}(d_3) = (1 - \alpha^\*) p + 1 - p,\$\$ and the decision is
the one with the largest. The transition points in \\p\\ are \\\alpha /
\alpha^\*\\ (exclusion to inconclusive) and \\1 - \alpha\\ (inconclusive
to identification) when \\\alpha/\alpha^\* \le 1 - \alpha\\; otherwise
inconclusive is never best and the single transition, exclusion to
identification, is at \\1/(1 + \alpha^\*)\\. At a tie the decision is
inconclusive, then exclusion: the handbook's \\0.25 \le p \le 0.95\\ for
inconclusive at \\\alpha = 0.05\\, \\\alpha^\* = 0.2\\.

## Two decisions and a loss ratio

With a 0-\\l\\ loss (no loss for a correct decision), identification
minimises expected loss iff the posterior odds exceed the loss ratio \\r
= L(d_1, \theta_2) / L(d_2, \theta_1)\\ (equations 5.9 to 5.13 there):
\$\$\frac{\pi}{1 - \pi}\\\mathrm{LR} \> r \iff \mathrm{LR} \>
\mathrm{LR}\_{\min} = r\\\frac{1 - \pi}{\pi}.\$\$

## Assumptions and limits

Two exhaustive, exclusive propositions; utilities that do not depend on
anything but the decision and the truth. No uncertainty in the ratio is
carried: pass several values to see how the decision moves.

## Algorithm

Closed forms, ratio by ratio: the posterior, the expected utility of
each action and the largest; the threshold ratio from the loss ratio and
the prior odds.

## References

Taroni, F., Bozza, S. and Biedermann, A. (2020). Decision theory. In
Banks, D., Kafadar, K., Kaye, D. H. and Tackett, M. (eds.), *Handbook of
Forensic Statistics*, chapter 5, sections 5.2.5-5.2.6 and 5.3.2.1,
Tables 5.3 and 5.4. Chapman and Hall/CRC, Boca Raton.
[doi:10.1201/9780367527709-5](https://doi.org/10.1201/9780367527709-5)

Biedermann, A., Bozza, S. and Taroni, F. (2008). Decision theoretic
properties of forensic identification: underlying logic and
argumentative implications. *Forensic Science International*, 177(2-3),
120-132.
[doi:10.1016/j.forsciint.2007.11.008](https://doi.org/10.1016/j.forsciint.2007.11.008)

## See also

[`lrpost()`](https://rootcoder007.github.io/crimlab/reference/lrpost.md),
[`lrverb()`](https://rootcoder007.github.io/crimlab/reference/lrverb.md).

## Examples

``` r
lrdec(lr = c(10, 1e4, 1e7), prior = 1e-3)
#> $tab
#>      lr prior        post         eu1   eu2       eu3  dec
#> 1 1e+01 0.001 0.009910803 0.009910803 0.999 0.9999009 excl
#> 2 1e+04 0.001 0.909173561 0.909173561 0.999 0.9909083  inc
#> 3 1e+07 0.001 0.999900110 0.999900110 0.999 0.9900010   id
#> 
#> $cut
#>    lo    hi   mid 
#> 0.100 0.999    NA 
#> 
lrdec(lr = 1e5, prior = 1e-3, rl = 100)$tab
#>         lr prior      post       eu1   eu2       eu3 dec lrmin  act
#> post 1e+05 0.001 0.9901088 0.9901088 0.999 0.9900989 inc 99900 TRUE
```
