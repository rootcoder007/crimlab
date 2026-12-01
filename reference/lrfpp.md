# Likelihood ratio of a reported match with a laboratory error rate

The weight of a reported DNA match when the laboratory can report a
match that is not there (a false positive, from contamination, a sample
switch or a misreading) and can miss one that is (a false negative). A
false positive probability far above the match probability caps the
ratio near its reciprocal, whatever the match probability: with a match
probability of one in a billion and a false positive probability of one
in a thousand the ratio is about 1000, not a billion.

## Usage

``` r
lrfpp(m, f, fn = 0)
```

## Arguments

- m:

  The match probability: numbers above 0, at most 1.

- f:

  The false positive probability: numbers from 0, below 1.

- fn:

  The false negative probability: numbers from 0, below 1. Default `0`.

## Value

A data frame, one row per case: `m`, `f`, `fn`, `lr` and `log10lr`.

Errors: an input that is not numbers in its range, or of a length other
than 1 and the longest.

## Setting and notation

\\H_p\\: the person of interest is the source of the trace; \\H_d\\: an
unknown, unrelated person is. \\R\\ is the event that the laboratory
reports a match. \\m\\ is the match probability (the chance that the
true source's profile is the same as the person of interest's under
\\H_d\\, as
[`gtmp()`](https://rootcoder007.github.io/crimlab/reference/gtmp.md)
gives it), \\f = P(R \mid \text{profiles differ})\\ the false positive
probability and \\f_n = 1 - P(R \mid \text{profiles agree})\\ the false
negative probability. All three are fixed numbers given by the user.

## Estimator

Under \\H_p\\ the profiles agree, so \\P(R \mid H_p) = 1 - f_n\\. Under
\\H_d\\ the profiles agree with chance \\m\\ and the match is then
reported with chance \\1 - f_n\\, or they differ and a match is reported
falsely with chance \\f\\: \$\$\mathrm{LR} = \frac{P(R \mid H_p)}{P(R
\mid H_d)} = \frac{1 - f_n}{m (1 - f_n) + f (1 - m)}.\$\$ With \\f_n =
0\\ this is \\1 / (m + f(1 - m))\\ of Thompson, Taroni and Aitken
(2003); the ratio never exceeds \\(1 - f_n) / (f (1 - m))\\ and, as \\m
\to 0\\, tends to \\(1 - f_n)/f\\.

## Variance and intervals

None: the inputs are taken as known. To carry the uncertainty of an
error rate estimated from a proficiency or black-box study, pass the
ends of its interval (from
[`bbxerr()`](https://rootcoder007.github.io/crimlab/reference/bbxerr.md)
or
[`smlci()`](https://rootcoder007.github.io/crimlab/reference/smlci.md))
as further values of `f`: the ratio decreases in \\f\\, so the upper end
of \\f\\ gives the lower end of the ratio.

## Assumptions

The false positive probability applies to this case (proficiency results
need not) and is the same for every case of the laboratory; its value is
an input (from proficiency tests, say), and its uncertainty is not
carried. A false positive is equally likely whatever the true source's
profile; the reported match and the coincidental match are the only
routes to \\R\\; relatives of the person of interest are not among the
alternatives.

## Edge cases

Inputs are recycled to the longest; each must have length 1 or that
length. \\m\\ must be above 0 (a match probability of 0 is no
probability), \\f\\ and \\f_n\\ below 1, so the denominator is positive.
With \\f = 0\\ the result is \\1/m\\.

## Relation to other functions

[`gtmp()`](https://rootcoder007.github.io/crimlab/reference/gtmp.md)
gives \\m\\ and its reciprocal, the ratio with \\f = 0\\;
[`lrpost()`](https://rootcoder007.github.io/crimlab/reference/lrpost.md)
turns the ratio into a posterior probability.

## Algorithm

The closed form above, element by element (arguments recycled).

## References

Thompson, W. C., Taroni, F. and Aitken, C. G. G. (2003). How the
probability of a false positive affects the value of DNA evidence.
*Journal of Forensic Sciences*, 48(1), 47-54.
[doi:10.1520/JFS2001171](https://doi.org/10.1520/JFS2001171)

Aitken, C. and Taroni, F. (2020). The history of forensic inference and
statistics: a thematic perspective. In Banks, D., Kafadar, K., Kaye, D.
H. and Tackett, M. (eds.), *Handbook of Forensic Statistics*, chapter 1,
section 1.8.3. Chapman and Hall/CRC, Boca Raton.
[doi:10.1201/9780367527709-1](https://doi.org/10.1201/9780367527709-1)

## See also

[`gtmp()`](https://rootcoder007.github.io/crimlab/reference/gtmp.md),
[`bbxerr()`](https://rootcoder007.github.io/crimlab/reference/bbxerr.md),
[`lrpost()`](https://rootcoder007.github.io/crimlab/reference/lrpost.md).

## Examples

``` r
lrfpp(m = 1e-9, f = c(0, 1e-4, 1e-3))
#>       m     f fn          lr  log10lr
#> 1 1e-09 0e+00  0 1.00000e+09 9.000000
#> 2 1e-09 1e-04  0 9.99990e+03 3.999996
#> 3 1e-09 1e-03  0 9.99999e+02 3.000000
```
