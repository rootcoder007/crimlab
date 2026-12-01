# Bounds on sentence effects under monotone response and selection

Asks what can be said about the effect of a harsher sentence (a longer
term, custody against probation) on an outcome such as reconviction when
who received which sentence was not random. With no assumption the mean
outcome everyone would have under sentence `t` is known only to an
interval (see
[`sntbnd()`](https://rootcoder007.github.io/crimlab/reference/sntbnd.md)
for two sentences). Manski and Pepper (2000) narrow it with two
assumptions about ordered treatments:

## Usage

``` r
mtrbnd(y, z, ylo = 0, yhi = 1, assume = "both", w = NULL)
```

## Arguments

- y:

  The outcome of each person: numbers between `ylo` and `yhi` (0 or 1
  for reconviction).

- z:

  The sentence of each person: labels in their order of severity (a
  factor's levels, or the sorted values), two at least.

- ylo, yhi:

  The least and the greatest possible outcome: one number each, `ylo`
  below `yhi`; 0 and 1 by default.

- assume:

  `"none"`, `"mtr"`, `"mts"` or `"both"` (the default).

- w:

  `NULL` for equal weights, or one weight from 0 per person.

## Value

An object of class `mtrbnd`, a list: `bnd`, one row per sentence (`z`,
`share`, `mean`, `lower` and `upper` of the mean outcome under it, and
`atelo`, `atehi`, the bounds on its effect against the first sentence,
`NA` for that one); `assume`; and `range`.

## Details

- monotone treatment response (MTR): each person's outcome does not fall
  as the sentence gets harsher (code `y` so that this holds); then those
  who got a milder sentence `u < t` would have at least their observed
  outcome under `t`, and those who got a harsher one at most theirs;

- monotone treatment selection (MTS): those who received harsher
  sentences would, on average, have had outcomes at least as high under
  any one sentence (the courts sentence higher-risk people more
  harshly).

With \\P(u)\\ the (weighted) share and \\m(u)\\ the mean outcome of
those who received sentence \\u\\, \\z\\ the sentence received, and
outcomes between \\y\_{lo}\\ (`ylo`) and \\y\_{hi}\\ (`yhi`), the bound
on the mean \\E\[y(t)\]\\ under sentence \\t\\ is, with no assumption,
\$\$m(t) P(t) + y\_{lo} (1 - P(t)) \le E\[y(t)\] \le m(t) P(t) + y\_{hi}
(1 - P(t));\$\$ under MTR, \$\$\sum\_{u \le t} m(u) P(u) + y\_{lo} P(z
\> t) \le E\[y(t)\] \le y\_{hi} P(z \< t) + \sum\_{u \ge t} m(u)
P(u);\$\$ under MTS, \$\$y\_{lo} P(z \< t) + m(t) P(z \ge t) \le
E\[y(t)\] \le m(t) P(z \le t) + y\_{hi} P(z \> t);\$\$ and under both,
\$\$\sum\_{u \< t} m(u) P(u) + m(t) P(z \ge t) \le E\[y(t)\] \le m(t)
P(z \le t) + \sum\_{u \> t} m(u) P(u)\$\$ (their Proposition 2). With
\\\[L(t), H(t)\]\\ the bound under \\t\\ and \\t_1\\ the first (mildest)
sentence, the effect \\E\[y(t)\] - E\[y(t_1)\]\\ is bounded by `atelo`
\\= L(t) - H(t_1)\\ and `atehi` \\= H(t) - L(t_1)\\, `atelo` raised to 0
under MTR (and both); these differences contain the effect but need not
be its sharpest bounds.

**Setting and notation.** People \\i = 1, \dots, n\\ with outcome
\\y_i\\, sentence \\z_i\\ among the ordered sentences \\t_1 \< \dots \<
t_K\\ (the levels of a factor `z`, else its sorted distinct values) and
weight \\w_i\\ (1 without `w`); \\y(t)\\ is the potential outcome under
sentence \\t\\, and the estimands are \\E\[y(t)\]\\ and \\E\[y(t)\] -
E\[y(t_1)\]\\. The plug-in quantities are \$\$\hat P(u) =
\frac{\sum\_{i: z_i = u} w_i}{\sum_i w_i}, \qquad \hat m(u) =
\frac{\sum\_{i: z_i = u} w_i y_i}{\sum\_{i: z_i = u} w_i},\$\$ and \\P(z
\< t) = \sum\_{u \< t} \hat P(u)\\ (likewise for the other
inequalities); the returned `lower` and `upper` are the formulas above
with these plugged in.

**Algorithm.** One pass over the people gives \\\hat P\\ and \\\hat m\\;
for each \\t\\ the sums over \\u \< t\\ and \\u \> t\\ follow in
\\O(K)\\, \\O(n + K^2)\\ in all. Nothing is iterated or optimised, and
the bounds are not intersected with the no-assumption bound (under each
assumption they already lie inside it).

The bounds are sample estimates with no sampling error attached: with
few people under a sentence its mean \\m(u)\\ is noisy, and the bounds
move with it. They are only as good as the assumptions: if harsher
sentences can lower the outcome for some people (MTR fails), or the
courts send lower-risk people to harsher sentences (MTS fails), the
narrowed interval can miss the truth. An interval that contains 0 says
the data and the assumptions cannot sign the effect.

Errors: an outcome outside `[ylo, yhi]` or missing, `ylo` not below
`yhi`, fewer than two sentences, a sentence with no weight, a negative
weight, an unknown `assume`.

## References

Manski, C. F. and Pepper, J. V. (2000). Monotone instrumental variables:
with an application to the returns to schooling. *Econometrica*, 68(4),
997-1010.
[doi:10.1111/1468-0262.00144](https://doi.org/10.1111/1468-0262.00144)

## See also

[`sntbnd()`](https://rootcoder007.github.io/crimlab/reference/sntbnd.md)
for two sentences.

## Examples

``` r
set.seed(13)
z <- factor(sample(c("fine", "probation", "custody"), 800, TRUE),
            levels = c("fine", "probation", "custody"))
y <- rbinom(800, 1, c(0.2, 0.35, 0.5)[as.integer(z)])
mtrbnd(y, z, assume = "both")
#> mtrbnd: bounds under both
#>          z   share      mean     lower     upper atelo     atehi
#>       fine 0.33750 0.2111111 0.2111111 0.3487500    NA        NA
#>  probation 0.33625 0.3680297 0.3150697 0.4017100     0 0.1905989
#>    custody 0.32625 0.4712644 0.3487500 0.4712644     0 0.2601533
mtrbnd(y, z, assume = "none")
#> mtrbnd: bounds under none
#>          z   share      mean   lower   upper atelo   atehi
#>       fine 0.33750 0.2111111 0.07125 0.73375    NA      NA
#>  probation 0.33625 0.3680297 0.12375 0.78750 -0.61 0.71625
#>    custody 0.32625 0.4712644 0.15375 0.82750 -0.58 0.75625
```
