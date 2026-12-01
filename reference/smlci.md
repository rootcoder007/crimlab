# Small-sample intervals for a proportion, a count or a rate

Confidence intervals for small counts: for a proportion of `x` events in
`n` trials, and for a count `x` of events, or the rate `x / expo` when
an exposure (person-years, a population) is given. The exact intervals,
`"cp"` and `"garwood"`, cover at least as often as the level says; the
others are approximate, their coverage near the level but below it at
some values of the proportion or the mean. The usual interval, the
estimate plus and minus a multiple of its standard error, covers far
less often than it claims when `x` is small or near `n` (Brown, Cai and
DasGupta 2001); a few deaths in custody, the escapes of one year or the
complaints against one unit are such counts. Every argument is
vectorised.

## Usage

``` r
smlci(x, n = NULL, expo = NULL, method = NULL, level = 0.95, per = 1)
```

## Arguments

- x:

  The events: whole numbers from 0; `NA` allowed.

- n:

  `NULL` for a count, or the trials of a proportion: whole numbers from
  1, none below its `x`.

- expo:

  `NULL`, or the exposure of each count (person-years, a population):
  positive numbers. Not with `n`.

- method:

  `NULL` (`"wilson"` with `n`, `"garwood"` without), or one of
  `"wilson"`, `"cp"`, `"ac"`, `"jeffreys"`, `"midp"` (with `n`),
  `"garwood"`, `"byar"` (without).

- level:

  The confidence level: one number strictly between 0 and

  1.  Default `0.95`.

- per:

  The scale of a rate or a proportion: one positive number. Default `1`.

## Value

A data frame with a row per count: `x`, `est` (the proportion, the count
or the rate) and the interval `lo`, `hi`, on the scale of `est`. `NA`
where an input is missing.

## Details

**Setting and notation.** For a proportion, \\x\\ is the observed value
of \\X \sim \mathrm{Bin}(n, p)\\ with \\n\\ fixed and \\p\\ the
estimand; for a count, of \\X \sim \mathrm{Poisson}(\mu)\\ with \\\mu\\
the estimand, and with an exposure \\E\\ (`expo`) the rate \\\lambda =
\mu / E\\, \\E\\ fixed. The estimate `est` is \\\hat p \cdot\\ `per`,
\\x\\, or \\x \cdot\\ `per` \\/ E\\; the limits are those below on the
same scale.

With \\\alpha = 1 - \\ `level`, \\z\\ the normal quantile at \\1 -
\alpha / 2\\, \\\hat p = x / n\\ and \\B(q; a, b)\\ the \\q\\ quantile
of the beta distribution, the methods for a proportion:

- `"wilson"` (the default with `n`): the score interval of Wilson
  (1927), \$\$\frac{\hat p + z^2 / (2n) \pm z \sqrt{\hat p (1 - \hat p)
  / n + z^2 / (4 n^2)}}{1 + z^2 / n};\$\$

- `"cp"`: the exact interval of Clopper and Pearson (1934), \\B(\alpha /
  2; x, n - x + 1)\\ to \\B(1 - \alpha / 2; x + 1, n - x)\\, 0 below
  when \\x = 0\\ and 1 above when \\x = n\\;

- `"ac"`: the interval of Agresti and Coull (1998), the Wald interval at
  \\\tilde n = n + z^2\\ and \\\tilde p = (x + z^2 / 2) / \tilde n\\,
  \\\tilde p \pm z \sqrt{\tilde p (1 - \tilde p) / \tilde n}\\, kept
  within 0 and 1;

- `"jeffreys"`: the quantiles of the Jeffreys posterior, \\B(\alpha / 2;
  x + 1/2, n - x + 1/2)\\ to \\B(1 - \alpha / 2; x + 1/2, n - x +
  1/2)\\, with the lower end 0 when \\x = 0\\ and the upper end 1 when
  \\x = n\\, as Brown, Cai and DasGupta (2001) set it;

- `"midp"`: the mid-p interval (Berry and Armitage 1995), the
  proportions \\p\\ at which \\P(X \> x) + P(X = x) / 2\\ and \\P(X
  \< x) + P(X = x) / 2\\, for \\X\\ binomial on \\n\\ and \\p\\, equal
  \\\alpha / 2\\: the exact interval with half the chance of the count
  observed, less conservative than `"cp"`. Each end is found by
  bisection on \\\[0, 1\]\\ until the halves meet in the last digit of a
  double.

For a count, without `n`:

- `"garwood"` (the default without `n`): the exact interval of Garwood
  (1936), \\G(\alpha / 2; x)\\ to \\G(1 - \alpha / 2; x + 1)\\, \\G(q;
  a)\\ the \\q\\ quantile of the gamma distribution of shape \\a\\ (half
  the chi-square quantiles on \\2x\\ and \\2x + 2\\ degrees of freedom),
  0 below when \\x = 0\\;

- `"byar"`: Byar's approximation to it, as Rothman and Boice (1979) give
  it and the SEER\*Stat help of the National Cancer Institute writes it
  out, \$\$x \left(1 - \frac{1}{9x} - \frac{z}{3 \sqrt x}\right)^3
  \quad\textrm{to}\quad (x + 1) \left(1 - \frac{1}{9(x + 1)} +
  \frac{z}{3 \sqrt{x + 1}}\right)^3,\$\$ the lower end 0 when \\x = 0\\
  (and when the cube would be below 0, at a level far above 0.99).

With `expo` the count's interval is divided by the exposure and
multiplied by `per`: the rate per `per` units of exposure (1e5 for a
rate per 100,000). A proportion is multiplied by `per` too (100 for a
percentage).
[`grprr()`](https://rootcoder007.github.io/crimlab/reference/grprr.md)
gives the Wilson and Clopper-Pearson intervals of proportions and the
exact interval of rates for groups, with their ratios;
[`svypci()`](https://rootcoder007.github.io/crimlab/reference/svypci.md)
gives the intervals of a proportion estimated from a complex survey; the
Wilson and Clopper-Pearson intervals here are computed by the same code
as those of
[`svypci()`](https://rootcoder007.github.io/crimlab/reference/svypci.md),
at the sample size.

**Assumptions.** Independent trials with one success chance \\p\\
(binomial), or events from a Poisson process whose mean is proportional
to the exposure; the exposure is known without error. With
overdispersion (clustered events, a rate that varies over the exposure)
every interval here is too narrow; a count in a period chosen because it
was high is not a sample from \\\mu\\ at all.

An interval describes the uncertainty of a count as a sample of a
process; it says nothing about why the events happened.

Errors: `x` not whole numbers from 0; `n` not whole numbers from 1, or
an `x` above its `n`; `expo` not positive, or given with `n`; a method
for a proportion without `n`, or one for a count with `n`; `method` not
one of the seven; `level` outside (0, 1); `per` not one positive number;
arguments of different lengths (a length of 1 is repeated).

Kaye (2020, ch. 2, Tables 2.1 and 2.4) gives Wilson intervals for an
allele proportion and for a false positive probability.

Barocas, Hardt and Narayanan (2023, ch. 9, Figure 9.2) show accuracies
on new test sets with 95 per cent Clopper-Pearson intervals.

## References

Wilson, E. B. (1927). Probable inference, the law of succession, and
statistical inference. *Journal of the American Statistical
Association*, 22(158), 209-212.
[doi:10.1080/01621459.1927.10502953](https://doi.org/10.1080/01621459.1927.10502953)

Clopper, C. J. and Pearson, E. S. (1934). The use of confidence or
fiducial limits illustrated in the case of the binomial. *Biometrika*,
26(4), 404-413.
[doi:10.1093/biomet/26.4.404](https://doi.org/10.1093/biomet/26.4.404)

Garwood, F. (1936). Fiducial limits for the Poisson distribution.
*Biometrika*, 28(3-4), 437-442.
[doi:10.1093/biomet/28.3-4.437](https://doi.org/10.1093/biomet/28.3-4.437)

Agresti, A. and Coull, B. A. (1998). Approximate is better than "exact"
for interval estimation of binomial proportions. *The American
Statistician*, 52(2), 119-126.
[doi:10.1080/00031305.1998.10480550](https://doi.org/10.1080/00031305.1998.10480550)

Brown, L. D., Cai, T. T. and DasGupta, A. (2001). Interval estimation
for a binomial proportion. *Statistical Science*, 16(2), 101-133.
[doi:10.1214/ss/1009213286](https://doi.org/10.1214/ss/1009213286)

Berry, G. and Armitage, P. (1995). Mid-P confidence intervals: a brief
review. *The Statistician*, 44(4), 417-423.
[doi:10.2307/2348891](https://doi.org/10.2307/2348891)

Rothman, K. J. and Boice, J. D. Jr. (1979). *Epidemiologic Analysis with
a Programmable Calculator*. NIH Publication 79-1649. US Government
Printing Office.

National Cancer Institute. SEER\*Stat help: Byar approximate confidence
limits for the standardized incidence ratio.

Kaye, D. H. (2020). Frequentist methods for statistical inference. In
Banks, D., Kafadar, K., Kaye, D. H. and Tackett, M. (eds.), *Handbook of
Forensic Statistics*, chapter 2. Chapman and Hall/CRC, Boca Raton.
[doi:10.1201/9780367527709-2](https://doi.org/10.1201/9780367527709-2)

Barocas, S., Hardt, M. and Narayanan, A. (2023). *Fairness and Machine
Learning: Limitations and Opportunities*. MIT Press.
<https://fairmlbook.org>

## See also

[`grprr()`](https://rootcoder007.github.io/crimlab/reference/grprr.md)
for rates and proportions of groups and their ratios;
[`svypci()`](https://rootcoder007.github.io/crimlab/reference/svypci.md)
for a proportion from a complex survey;
[`exptrnd()`](https://rootcoder007.github.io/crimlab/reference/exptrnd.md)
for the Cochran-Armitage test of a trend in proportions across ordered
groups.

## Examples

``` r
# 2 escapes in 40 transfers: five intervals
for (m in c("wilson", "cp", "ac", "jeffreys", "midp")) {
  print(smlci(2, 40, method = m))
}
#>   x  est         lo        hi
#> 1 2 0.05 0.01382067 0.1650388
#>   x  est          lo        hi
#> 1 2 0.05 0.006113647 0.1691969
#>   x  est          lo        hi
#> 1 2 0.05 0.004959571 0.1738999
#>   x  est         lo        hi
#> 1 2 0.05 0.01053449 0.1508651
#>   x  est          lo       hi
#> 1 2 0.05 0.008469537 0.155517
# as percentages, for several units at once
smlci(c(0, 3, 12), c(25, 25, 60), per = 100)
#>    x est        lo       hi
#> 1  0   0  0.000000 13.31923
#> 2  3  12  4.166817 29.95579
#> 3 12  20 11.828505 31.78181
# 4 deaths in custody over 18,250 person-years, per 100,000
smlci(4, expo = 18250, per = 1e5)
#>   x      est       lo       hi
#> 1 4 21.91781 5.971865 56.11829
smlci(4, expo = 18250, per = 1e5, method = "byar")
#>   x      est       lo       hi
#> 1 4 21.91781 5.896715 56.11371
try(smlci(5, 4))
#> Error : smlci: `x` must not be above `n`.
```
