# Bayesian inspection of a consignment

Decides, with a beta prior and a two-action loss, whether the proportion
of positive units (for example units holding an illegal drug) in a
seized consignment exceeds a threshold, from the number found positive
among the units inspected; gives the posterior probabilities of the two
propositions, the expected losses before and after the inspection, and
the number of units that must be inspected, all of them positive, for
the posterior probability of the exceedance to reach a stated level.

## Usage

``` r
cnsamp(z, n, thr = 0.95, a = 1, b = 1, loss = c(1, 1), nc = NULL, prob = 0.95)
```

## Arguments

- z:

  Number of inspected units found positive: one whole number from 0 to
  `n`.

- n:

  Number of units inspected: one whole number, at least 0.

- thr:

  The threshold proportion \\\theta^\*\\: one number strictly between 0
  and 1. Default `0.95`.

- a, b:

  Parameters of the beta prior: positive numbers (1 and 1: the uniform
  prior). Defaults `a = 1`, `b = 1`.

- loss:

  Two positive numbers: \\l_1\\, the loss of deciding \\\theta \le
  \theta^\*\\ when it is not, and \\l_2\\, the loss of deciding \\\theta
  \> \theta^\*\\ when it is not. Default `c(1, 1)`.

- nc:

  `NULL` for a large consignment, or the number of units in it: a whole
  number, at least 1 and `n` (and at most 1e6).

- prob:

  The level for `nreq`: one number strictly between 0 and 1. Default
  `0.95`.

## Value

A list:

- prior:

  Named numeric `h1`, `h2`: the prior probabilities.

- post:

  Named numeric `h1`, `h2`: the posterior probabilities.

- el0:

  Named numeric `d1`, `d2`: the prior expected losses.

- el:

  Named numeric `d1`, `d2`: the posterior expected losses.

- dec0, dec:

  `"d1"` or `"d2"`: the decision before and after the inspection.

- evpi:

  The posterior expected loss of `dec`.

- vsi:

  `min(el0) - min(el)`.

- nreq:

  The number of all-positive units needed for `prob` (see Details); `NA`
  past 2^31 - 1.

Errors: `z` above `n` or not whole; `thr`, `prob` not strictly between 0
and 1; `a`, `b`, `loss` not positive; `nc` below `n` or above 1e6.

## Setting and notation

A consignment of units of which an unknown proportion \\\theta\\ is
positive. \\n\\ units are inspected at random, without replacement, and
\\z\\ of them are positive. The two propositions are \\H_1: \theta \le
\theta^\*\\ and \\H_2: \theta \> \theta^\*\\ (`thr`), the two decisions
\\d_1\\ (accept \\H_1\\) and \\d_2\\ (accept \\H_2\\). A correct
decision costs 0; \\l_1\\ (`loss[1]`) is the loss of \\d_1\\ when
\\H_2\\ is true and \\l_2\\ (`loss[2]`) that of \\d_2\\ when \\H_1\\ is
true (the "0 - l_i" loss of Taroni, Bozza and Biedermann).

## Model

Large consignment (`nc = NULL`): \\\theta \sim \mathrm{Beta}(\alpha,
\beta)\\ a priori (`a`, `b`) and \\z \mid \theta \sim \mathrm{Bin}(n,
\theta)\\, so that \$\$\theta \mid z \sim \mathrm{Beta}(\alpha + z,
\beta + n - z), \quad P(H_2 \mid z) = 1 - I\_{\theta^\*}(\alpha + z,
\beta + n - z),\$\$ \\I_x\\ the regularised incomplete beta function
(`pbeta`).

Consignment of \\N\\ units (`nc`): \\\theta = X / N\\ with \\X\\ the
number of positive units. The superpopulation proportion has the beta
prior, so that the number \\Y\\ of positive units among the \\N - n\\
not inspected is, given \\z\\, beta-binomial: \$\$P(Y = y \mid z) =
\binom{N - n}{y} \frac{B(\alpha + z + y, \beta + n - z + N - n -
y)}{B(\alpha + z, \beta + n - z)}, \quad y = 0, \dots, N - n,\$\$ and
\\P(H_2 \mid z) = P(z + Y \> \theta^\* N \mid z)\\. The prior
probabilities are the same expressions with \\n = z = 0\\. (\\\theta^\*
N\\ within \\10^{-9}\\ of a whole number is taken as that number, so
that 0.95 x 100 is 95.)

## Expected loss and decision

\$\$\mathrm{EL}(d_1) = P(H_2) \\ l_1, \quad \mathrm{EL}(d_2) = P(H_1) \\
l_2;\$\$ the decision with the smaller expected loss is taken, \\d_1\\
exactly when \\P(H_2) \< l_2 / (l_1 + l_2)\\ (a tie, \\P(H_2) = l_2 /
(l_1 + l_2)\\, is reported as `"d1"`). `el0` and `dec0` use the prior,
`el` and `dec` the posterior. `evpi` is the expected loss of the
posterior optimal decision, \\\min_i \mathrm{EL}(d_i)\\: what perfect
knowledge of \\\theta\\ would save, since a correct decision costs 0.
`vsi`, the value of the sample information as Taroni, Bozza and
Biedermann define it, is \\\min_i \mathrm{EL}\_0(d_i) - \min_i
\mathrm{EL}(d_i)\\; for one realised sample it can be negative (the
expected value over samples, EVSI, is not computed).

## Sample size

`nreq` is the smallest \\m \ge 0\\ such that, from the prior (not from
`z` and `n`), the posterior probability of \\H_2\\ after \\m\\ inspected
units all found positive is at least `prob`: \\1 -
I\_{\theta^\*}(\alpha + m, \beta) \ge p\\ for a large consignment,
\\P(m + Y_m \> \theta^\* N) \ge p\\ with \\Y_m \sim \mathrm{BetaBin}(N -
m, \alpha + m, \beta)\\ for \\N\\ units. Both probabilities increase
with \\m\\; the search doubles \\m\\ until the level is reached and then
bisects, exact in whole numbers. Under the uniform prior and a large
consignment it is the smallest \\m\\ with \\1 - (\theta^\*)^{m + 1} \ge
p\\: 58 for \\\theta^\* = p = 0.95\\. For a large consignment and
\\\beta\\ small the level may need more units than \\2^{31}\\; `nreq` is
then `NA`.

## Algorithm

The posterior is \\\mathrm{Beta}(\alpha + z, \beta + n - z)\\;
\\P(H_2)\\ is the regularised incomplete beta function
([`pbeta()`](https://rdrr.io/r/stats/Beta.html)), or for a finite
consignment the beta-binomial tail summed term by term over the \\N -
n\\ units not inspected. The expected losses and decisions follow in
closed form. `nreq`: \\m = 1, 2, 4, \dots\\ until the level is reached
(or \\m\\ passes \\2^{31}\\, then `NA`), then bisection on the whole
numbers between the last two values.

## Assumptions and what is not done

The inspected units are a simple random sample of the consignment and
each is classified without error. The prior is the user's: the decision
can change with it, as the worked example shows. Expected values of
sample information over the possible outcomes (EVSI, ENVSI), costs of
inspection, and sample sizes that allow some negatives are not computed.

## Worked example

Taroni, Bozza and Biedermann (2020, sec. 5.3.2.3): before any
inspection, uniform prior, \\\theta^\* = 0.95\\, \\l_1 = l_2 = 100000\\:
\\\mathrm{EL}(d_1) = 5000\\, \\\mathrm{EL}(d_2) = 95000\\, \\d_1\\; with
a Beta(3, 0.3) prior \\P(H_2) = 0.595\\ ("approximately 0.6"), 59.5K
against 40.5K (printed 60K and 40K from the rounded probability),
\\d_2\\.

## References

Taroni, F., Bozza, S. and Biedermann, A. (2020). Decision theory. In
Banks, D., Kafadar, K., Kaye, D. H. and Tackett, M. (eds.), *Handbook of
Forensic Statistics*, 103-130. Chapman and Hall/CRC, Boca Raton. Section
5.3.2.3.
[doi:10.1201/9780367527709-5](https://doi.org/10.1201/9780367527709-5)

Aitken, C. G. G. (1999). Sampling: how big a sample? *Journal of
Forensic Sciences*, 44(4), 750-760.
[doi:10.1520/jfs14549j](https://doi.org/10.1520/jfs14549j)

## See also

[`lrpost()`](https://rootcoder007.github.io/crimlab/reference/lrpost.md),
[`smlci()`](https://rootcoder007.github.io/crimlab/reference/smlci.md)

## Examples

``` r
cnsamp(0, 0, loss = c(1e5, 1e5))
#> $prior
#>   h1   h2 
#> 0.95 0.05 
#> 
#> $post
#>   h1   h2 
#> 0.95 0.05 
#> 
#> $el0
#>    d1    d2 
#>  5000 95000 
#> 
#> $el
#>    d1    d2 
#>  5000 95000 
#> 
#> $dec0
#> [1] "d1"
#> 
#> $dec
#> [1] "d1"
#> 
#> $evpi
#> [1] 5000
#> 
#> $vsi
#> [1] 0
#> 
#> $nreq
#> [1] 58
#> 
cnsamp(0, 0, a = 3, b = 0.3, loss = c(1e5, 1e5))
#> $prior
#>        h1        h2 
#> 0.4052458 0.5947542 
#> 
#> $post
#>        h1        h2 
#> 0.4052458 0.5947542 
#> 
#> $el0
#>       d1       d2 
#> 59475.42 40524.58 
#> 
#> $el
#>       d1       d2 
#> 59475.42 40524.58 
#> 
#> $dec0
#> [1] "d2"
#> 
#> $dec
#> [1] "d2"
#> 
#> $evpi
#> [1] 40524.58
#> 
#> $vsi
#> [1] 0
#> 
#> $nreq
#> [1] 25
#> 
cnsamp(z = 20, n = 20, nc = 200)
#> $prior
#>         h1         h2 
#> 0.95024876 0.04975124 
#> 
#> $post
#>        h1        h2 
#> 0.3228702 0.6771298 
#> 
#> $el0
#>         d1         d2 
#> 0.04975124 0.95024876 
#> 
#> $el
#>        d1        d2 
#> 0.6771298 0.3228702 
#> 
#> $dec0
#> [1] "d1"
#> 
#> $dec
#> [1] "d2"
#> 
#> $evpi
#> [1] 0.3228702
#> 
#> $vsi
#> [1] -0.2731189
#> 
#> $nreq
#> [1] 50
#> 
```
