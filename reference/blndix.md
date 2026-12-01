# Blinding indices of a blinded trial

How well a trial kept its participants (or its assessors) from knowing
their arm, from their answers to "which treatment do you think you
received?": James' index for the whole trial and Bang's index for each
arm. Blinding is part of the design that the CONSORT statement asks
trials to report (Schulz, Altman and Moher 2010, item 11) and one of the
main techniques of ICH E9 against bias (1998, sec. 2.3.1).

## Usage

``` r
blndix(x, level = 0.95)
```

## Arguments

- x:

  The counts: a 2 x 3 matrix (or table), rows the arms (treatment,
  control), columns the guesses (treatment, control, don't know).

- level:

  The level of the intervals: one number strictly between 0 and 1.
  Default 0.95.

## Value

A data frame with three rows, `index` (`"james"`, `"bang"`, `"bang"`)
and `arm` (`"all"`, `"treatment"`, `"control"`): `est`, `se`, `lo`, `hi`
and `n`, the participants it is computed on. `NA` where an arm has no
participant.

## Details

`x` is the table of counts with one row per arm (treatment, then
control) and one column per guess (treatment, control, don't know). With
\\P\_{gj}\\ the share of all participants who guessed \\g\\ in arm
\\j\\, \\P\_{g+}\\ the share who guessed \\g\\, \\Q_j = \sum_g P\_{gj}\\
the share of all participants who are in arm \\j\\ and gave a guess,
\\P\_{dk}\\ the share who did not know, and weights \\w\_{gj}\\ of 0 for
a correct and 1/2 for a wrong guess, James, Bloch, Lee, Kraemer and
Fuller (1996) compare the observed and expected disagreement among those
who guessed, \$\$P_o = \sum w\_{gj} P\_{gj} / (1 - P\_{dk}), \quad P_e =
\sum w\_{gj} P\_{g+} Q_j / (1 - P\_{dk})^2, \quad \kappa = (P_o - P_e) /
P_e,\$\$ and the index is \\BI = (1 + P\_{dk} + (1 - P\_{dk}) \kappa) /
2\\, with the large-sample variance of their paper. It runs from 0
(every guess right) through 0.5 (guesses no better than chance) to 1 (no
one knows); James et al. read a value whose upper confidence limit is
below 0.5 as a lack of blinding. When every answer is "don't know" the
index is 1 with standard error 0.

Bang, Ni and Davis (2004) give an index per arm: with \\n\\ in the arm,
\\p_c\\ the share who guessed their arm and \\p_w\\ the share who
guessed the other, \\BI = p_c - p_w\\ and \\se^2 = (p_c (1 - p_c) + p_w
(1 - p_w) + 2 p_c p_w) / n\\. It reads 0 as guessing at random (or not
knowing), 1 as everyone right (unblinded) and -1 as everyone wrong
(unblinded in the opposite direction, sometimes a sign of a strong
placebo response). Intervals are normal, two-sided at `level`.

The numbers agree with the 'BI' package (version 1.2.0) of M. Schwartz,
which writes the table with guesses as rows. They describe beliefs about
the assignment, not whether the effect estimate is biased.

Errors: `x` not a 2 x 3 table of whole counts from 0 with at least one
answer; `level` not strictly between 0 and 1.

**Notation.** The \\2 \times 3\\ table of counts, its shares \\P\_{gj}\\
and the weights \\w\_{gj}\\ as above.

**Algorithm.** Closed form.

**Assumptions.** Participants answer independently; the normal intervals
are asymptotic and poor in small arms.

## References

James, K. E., Bloch, D. A., Lee, K. K., Kraemer, H. C. and Fuller, R. K.
(1996). An index for assessing blindness in a multi-centre clinical
trial: disulfiram for alcohol cessation, a VA cooperative study.
*Statistics in Medicine*, 15(13), 1421-1434.
[doi:10.1002/(SICI)1097-0258(19960715)15:13\<1421::AID-SIM266\>3.0.CO;2-H](https://doi.org/10.1002/%28SICI%291097-0258%2819960715%2915%3A13%3C1421%3A%3AAID-SIM266%3E3.0.CO%3B2-H)

Bang, H., Ni, L. and Davis, C. E. (2004). Assessment of blinding in
clinical trials. *Controlled Clinical Trials*, 25(2), 143-156.
[doi:10.1016/j.cct.2003.10.016](https://doi.org/10.1016/j.cct.2003.10.016)

Schulz, K. F., Altman, D. G. and Moher, D. (2010). CONSORT 2010
statement: updated guidelines for reporting parallel group randomised
trials. *BMJ*, 340, c332.
[doi:10.1136/bmj.c332](https://doi.org/10.1136/bmj.c332)

International Conference on Harmonisation (1998). *Statistical
Principles for Clinical Trials E9*. ICH Harmonised Tripartite Guideline,
Step 4, 5 February 1998.

## See also

[`rndalc()`](https://rootcoder007.github.io/crimlab/reference/rndalc.md)
for the randomisation lists;
[`rctanc()`](https://rootcoder007.github.io/crimlab/reference/rctanc.md)
for the effect.

## Examples

``` r
# the CRISP trial (Bang et al. 2004, table 7)
x <- matrix(c(82, 29, 170, 27, 25, 83), 2, byrow = TRUE,
            dimnames = list(c("treatment", "control"),
                            c("treatment", "control", "dk")))
blndix(x)
#>   index       arm         est         se         lo         hi   n
#> 1 james       all  0.76151711 0.02136001  0.7196523 0.80338195 416
#> 2  bang treatment  0.18861210 0.03576531  0.1185134 0.25871082 281
#> 3  bang   control -0.01481481 0.05340035 -0.1194776 0.08984796 135
try(blndix(x[, 1:2]))
#> Error : blndix: `x` must be a 2 x 3 table of counts: arms (treatment, control) by guesses (treatment, control, don't know).
```
