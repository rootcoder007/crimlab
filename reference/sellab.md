# Evaluating a release rule from the released alone

Failures (a missed court date, a new arrest) are seen only for the
defendants a judge released. A proposed rule that releases only people
the judge released is scored exactly from their outcomes; one that
releases people the judge detained has a failure rate known only up to
the worst and best cases for them, an interval whose width is the share
of the rule's releases the judge detained. Both ends can occur. The
naive score on the rule's observed releases alone always lies inside the
interval, but reports one point of it as if it were known. See
`proof("sellab")`.

## Usage

``` r
sellab(y, rel, rule, w = NULL, per = c("released", "all"))
```

## Arguments

- y:

  Failures: 1 or 0 for each released defendant; values for detained
  defendants are ignored and may be `NA`.

- rel:

  Released by the judge: `TRUE` or `FALSE` for each defendant. When `y`,
  `rel`, `rule` (and `w`) are all named with unique names, they are
  matched by name; otherwise by position.

- rule:

  Released by the rule: `TRUE` or `FALSE`, same length.

- w:

  `NULL` for equal weights, or one non-negative weight per defendant.

- per:

  `"released"` (the default), the rates per release, or `"all"`, per
  defendant heard.

## Value

A named numeric vector: `obs` (the failure rate among the judge's
releases), `unobs` (the share of the rule's releases the judge
detained), `lower` and `upper` (the bounds on the rule's failure rate),
`width` (`upper - lower`, equal to `unobs`) and `naive` (the failure
rate on the rule's releases that were observed; `NaN` when none were).

## Setting and notation

With weights \\w_i\\, \\R\\ the rule's releases, \\J\\ the judge's,
\\W_R = \sum\_{i \in R} w_i\\ and \\F = \sum\_{i \in R \cap J} w_i
y_i\\, the rule's failure rate lies in \$\$\Big\[\frac{F}{W_R},\\
\frac{F + \sum\_{i \in R \setminus J} w_i}{W_R}\Big\],\$\$ the lower end
if every unobserved release would succeed and the upper if every one
would fail.

Rules that release different shares of the defendants are compared per
defendant heard, not per release (Kleinberg et al. 2018, section IV.C):
with `per = "all"` and \\W = \sum_i w_i\\, `lower`, `upper` and `width`
are \\F / W\\, \\(F + \sum\_{i \in R \setminus J} w_i) / W\\ and their
difference, and `obs` is the judge's failures over \\W\\; `unobs` and
`naive` stay as they are. Each bound is the per-release one times \\W_R
/ W\\, so the interval says the same thing in other units.

`upper` is the worst case of Kleinberg et al. (2018, sec. IV.C), in
which everyone the judge detained would fail. They narrow it by
imputing, for the detained up to the release rate of the most lenient
judge in the cell, the failure rate of comparable released defendants,
and a multiple \\\alpha\\ of it (at most 1) beyond.

Barocas, Hardt and Narayanan (2023, ch. 7) set out the selective labels
problem: error rates measured only on those who received the favourable
decision suffer from selection bias, and the way around it, an
experiment, is row 9 of their Table 7.1.

## Algorithm

Weighted sums over \\R \cap J\\ and \\R \setminus J\\; closed forms.
`naive` is \\F / \sum\_{i \in R \cap J} w_i\\.

## Assumptions

None about the detained beyond their outcome being 0 or 1: the bounds
are sharp under that alone. Narrower bounds need assumptions (that the
judge's detained resemble released defendants with the same observables,
or a bound on their failure rate), which are not made.

## References

Lakkaraju, H., Kleinberg, J., Leskovec, J., Ludwig, J. and Mullainathan,
S. (2017). The selective labels problem: evaluating algorithmic
predictions in the presence of unobservables. *Proceedings of the 23rd
ACM SIGKDD International Conference on Knowledge Discovery and Data
Mining*, 275-284.
[doi:10.1145/3097983.3098066](https://doi.org/10.1145/3097983.3098066)

Kleinberg, J., Lakkaraju, H., Leskovec, J., Ludwig, J. and Mullainathan,
S. (2018). Human decisions and machine predictions. *The Quarterly
Journal of Economics*, 133(1), 237-293.
[doi:10.1093/qje/qjx032](https://doi.org/10.1093/qje/qjx032)

Barocas, S., Hardt, M. and Narayanan, A. (2023). *Fairness and Machine
Learning: Limitations and Opportunities*. MIT Press.
<https://fairmlbook.org>

## Examples

``` r
set.seed(4)
risk <- runif(500)
y <- rbinom(500, 1, risk)
sellab(y, rel = risk < 0.7, rule = risk < 0.8)
#>       obs     unobs     lower     upper     width     naive 
#> 0.3488372 0.1202046 0.3069054 0.4271100 0.1202046 0.3488372 
# per defendant heard
sellab(y, rel = risk < 0.7, rule = risk < 0.8, per = "all")
#>       obs     unobs     lower     upper     width     naive 
#> 0.2400000 0.1202046 0.2400000 0.3340000 0.0940000 0.3488372 
```
