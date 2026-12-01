# Probability that an eyewitness identification is accurate

Estimates, by maximum likelihood from whether each witness chose someone
in a lineup, the probability \\\theta\\ that the lineups held the
culprit, and from it each witness's probability of an accurate decision,
given each witness's classifier probabilities of choosing the target and
of not choosing when the target is absent (Liu, Kafadar, Garrett and
Yaffe 2020, sec. 21.7).

## Usage

``` r
ewacc(x, p1, p2, a1, level = 0.95, narm = FALSE)
```

## Arguments

- x:

  Whether each witness chose someone: `TRUE`/`FALSE` or 1/0.

- p1:

  Probability of choosing the target when present: one number, or one
  per witness, from 0 to 1.

- p2:

  Probability of choosing a filler when the target is present: as `p1`,
  with `p1 + p2` at most 1.

- a1:

  Probability of choosing no one when the target is absent: as `p1`.

- level:

  Level of the likelihood-ratio interval for \\\theta\\: one number
  strictly between 0 and 1. Default `0.95`.

- narm:

  `TRUE` to drop witnesses with a missing value in any argument; `FALSE`
  (the default) refuses them.

## Value

A list:

- theta:

  \\\hat\theta\\, the estimated probability that a lineup holds the
  culprit.

- se:

  Its standard error from the observed information (`NA` at 0 or 1).

- ci:

  Named `lo`, `hi`: the likelihood-ratio interval.

- acc:

  Each witness's estimated probability of an accurate decision.

- loglik:

  \\\ell(\hat\theta)\\.

- n:

  Witnesses used.

Errors: probabilities outside 0 to 1 or `p1 + p2` above 1; lengths other
than 1 or the number of witnesses; every \\b_i = 0\\ (\\\theta\\ not
identified); a choice of probability 0 for every \\\theta\\.

## Setting and notation

Witnesses \\i = 1, \dots, n\\, each shown one lineup; \\T = 1\\ when the
lineup holds the culprit (target present, TP) and \\T = 0\\ when not
(TA), with \\\theta = P(T = 1)\\ the same for all, the unknown. \\x_i =
1\\ when witness \\i\\ chose someone (target or filler) and 0 when not;
this is always observed, \\T\\ is not. Fixed, known for each witness (in
practice from classifiers fitted to experimental data): \\p\_{1i} =
P(\text{choose target} \mid TP)\\, \\p\_{2i} = P(\text{choose filler}
\mid TP)\\ and \\a\_{1i} = P(\text{no choice} \mid TA)\\. (The
handbook's eq. 21.29 writes the third TP probability with a factor
\\P(TP)\\; with \\p_1 + p_2 + p_3 = 1\\ it is \\P(\text{no choice} \mid
TP)\\, as used here.) An accurate decision is choosing the target when
it is present or choosing no one when it is absent.

## Estimator

\$\$P(x_i = 1) = a_i + b_i \theta, \quad a_i = 1 - a\_{1i}, \quad b_i =
p\_{1i} + p\_{2i} + a\_{1i} - 1,\$\$ \$\$\ell(\theta) = \sum\_{i} x_i
\log(a_i + b_i \theta) + (1 - x_i) \log(1 - a_i - b_i \theta),\$\$ and
\\\hat\theta = \arg\max\_{0 \le \theta \le 1} \ell(\theta)\\ (eq.
21.33-21.36). Each term is the logarithm of a linear function, so
\\\ell\\ is concave and the maximum is unique when some \\b_i \ne 0\\;
it is at 0 or 1 when the score \\\ell'(\theta) = \sum_i x_i b_i / (a_i +
b_i \theta) - (1 - x_i) b_i / (1 - a_i - b_i \theta)\\ does not change
sign on \\\[0, 1\]\\. Then \$\$P(\mathrm{Acc}\_i) = p\_{1i} \hat\theta +
a\_{1i} (1 - \hat\theta)\$\$ (eq. 21.32).

## Standard error and interval

`se` is \\(-\ell''(\hat\theta))^{-1/2}\\, the observed information, with
\\-\ell''(\theta) = \sum_i b_i^2 \[x_i / (a_i + b_i \theta)^2 + (1 -
x_i) / (1 - a_i - b_i \theta)^2\]\\; `NA` when \\\hat\theta\\ is 0 or 1.
The interval `ci` is the likelihood-ratio interval \\\\\theta \in \[0,
1\] : 2(\ell(\hat\theta) - \ell(\theta)) \le \chi^2\_{1,
\mathrm{level}}\\\\, its ends found by root finding (tolerance 1e-12),
cut at 0 and 1; it is asymptotic (the handbook gives no interval). `acc`
carries no interval.

## Algorithm

Bisection on the sign of the score over \\\[0, 1\]\\ (the score
decreases), to an interval width of \\10^{-14}\\: O(n) per step, about
50 steps. Witnesses with \\b_i = 0\\ add nothing to the score (their
choice carries no information on \\\theta\\).

## Assumptions and what is not done

The witnesses are independent given \\\theta\\, and share one
\\\theta\\; the \\p\_{1i}, p\_{2i}, a\_{1i}\\ are taken as known, so
their own estimation error is not in `se` or `ci`. Fitting the
classifiers that give them is left to the user (for example with
[`lgtreg()`](https://rootcoder007.github.io/crimlab/reference/lgtreg.md)).
Whether the chosen person was the target or a filler is not used, as in
the handbook (it is not observed in casework). Missing values: refused,
or dropped row-wise with `narm = TRUE`.

## References

Liu, A. J., Kafadar, K., Garrett, B. L. and Yaffe, J. (2020). Bringing
new statistical approaches to eyewitness evidence. In Banks, D.,
Kafadar, K., Kaye, D. H. and Tackett, M. (eds.), *Handbook of Forensic
Statistics*, 499-539. Chapman and Hall/CRC, Boca Raton. Section 21.7.
[doi:10.1201/9780367527709-21](https://doi.org/10.1201/9780367527709-21)

## See also

[`lnroc()`](https://rootcoder007.github.io/crimlab/reference/lnroc.md),
[`lgtreg()`](https://rootcoder007.github.io/crimlab/reference/lgtreg.md)

## Examples

``` r
ewacc(x = rep(c(TRUE, FALSE), 50), p1 = 0.6, p2 = 0.1, a1 = 0.7)
#> $theta
#> [1] 0.5
#> 
#> $se
#> [1] 0.125
#> 
#> $ci
#>        lo        hi 
#> 0.2573386 0.7426614 
#> 
#> $acc
#>   [1] 0.65 0.65 0.65 0.65 0.65 0.65 0.65 0.65 0.65 0.65 0.65 0.65 0.65 0.65 0.65
#>  [16] 0.65 0.65 0.65 0.65 0.65 0.65 0.65 0.65 0.65 0.65 0.65 0.65 0.65 0.65 0.65
#>  [31] 0.65 0.65 0.65 0.65 0.65 0.65 0.65 0.65 0.65 0.65 0.65 0.65 0.65 0.65 0.65
#>  [46] 0.65 0.65 0.65 0.65 0.65 0.65 0.65 0.65 0.65 0.65 0.65 0.65 0.65 0.65 0.65
#>  [61] 0.65 0.65 0.65 0.65 0.65 0.65 0.65 0.65 0.65 0.65 0.65 0.65 0.65 0.65 0.65
#>  [76] 0.65 0.65 0.65 0.65 0.65 0.65 0.65 0.65 0.65 0.65 0.65 0.65 0.65 0.65 0.65
#>  [91] 0.65 0.65 0.65 0.65 0.65 0.65 0.65 0.65 0.65 0.65
#> 
#> $loglik
#> [1] -69.31472
#> 
#> $n
#> [1] 100
#> 
```
