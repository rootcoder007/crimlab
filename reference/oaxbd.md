# Oaxaca-Blinder decomposition of a gap between two groups

Splits the gap in mean outcome between two groups (a sentence length
between two groups of defendants, say) into the part their covariates'
means account for and the part they do not, by least squares in each
group (Oaxaca 1973; Blinder 1973), with delta-method standard errors
(Jann 2008).

## Usage

``` r
oaxbd(y, x, grp, ref = 1, conf = 0.95)
```

## Arguments

- y:

  The outcomes: finite numbers, one per case.

- x:

  The covariates: `NULL` (the constant only), a numeric vector, a
  numeric matrix with one row per case, or a data frame of numeric
  columns; a constant is added. Factors are refused: code them as
  indicator columns.

- grp:

  The group of each case: labels, exactly two groups, each with more
  cases than coefficients.

- ref:

  Group B, whose coefficients price the explained part of the first
  decomposition: its label, or its position from 1 among the two (in the
  order of `grp`); the other is group A. Default 1.

- conf:

  The confidence level of the intervals, strictly between 0 and 1
  (default 0.95).

## Value

A list: `groups`, the labels of `a` and `b`; `means`, a data frame with
one row per term (`const` first): `term`, `a`, `b`; `coef`: `term`, `a`,
`ase`, `b`, `bse`; `dec`, one row per part (`gap`, `exp`, `unexp`,
`expa`, `unexpa`, `endow`, `coef`, `inter`): `part`, `est`, `se` and the
normal interval `lo`, `hi`; `by`: `term`, `exp`, `expse`, `unexp`,
`unexpse` and `shift`.

## Details

With \\\bar x_A\\ and \\\bar x_B\\ the covariate means of the two groups
(the constant first), \\b_A\\ and \\b_B\\ their least squares
coefficients, \\D = \bar x_A - \bar x_B\\ and \\\Delta = b_A - b_B\\,
the gap in mean outcome \\\bar y_A - \bar y_B = \bar x_A' b_A - \bar
x_B' b_B\\ is exactly \$\$\bar y_A - \bar y_B = \underbrace{D'
b_B}\_{\mathrm{exp}} + \underbrace{\bar x_A' \Delta}\_{\mathrm{unexp}} =
\underbrace{D' b_A}\_{\mathrm{expa}} + \underbrace{\bar x_B'
\Delta}\_{\mathrm{unexpa}} = \underbrace{D' b_B}\_{\mathrm{endow}} +
\underbrace{\bar x_B' \Delta}\_{\mathrm{coef}} + \underbrace{D'
\Delta}\_{\mathrm{inter}}:\$\$ explained at B's coefficients and
unexplained, the same with the roles swapped, and endowments,
coefficients and their interaction. The two explained parts differ by
exactly the interaction, so how much of a gap is "explained" depends on
which group's coefficients are taken as the standard: `oaxbd()` reports
both. `by` splits the first decomposition by covariate \\j\\, into \\D_j
b\_{B,j}\\ (`exp`) and \\\bar x\_{A,j} \Delta_j\\ (`unexp`), with
`shift` \\= \Delta_j\\; its unexplained lines are not identified one by
one: moving a covariate's origin by `c` for everyone moves `c` times its
`shift` between that line and the constant's, leaving the total alone
(Oaxaca and Ransom 1999), and for a factor coded as indicators the split
depends on the category left out. See `proof("oaxbd")`.

For a part \\u'w\\ built from two independent estimates \\u\\ and \\w\\
with covariance matrices \\V_u\\ and \\V_w\\, the variance is taken as
\$\$\mathrm{Var}(u'w) \approx w' V_u w + u' V_w u,\$\$ with \\V(\bar
x)\\ the covariance of the covariates over the group's size, \\V(D)\\
the sum of the two groups' and \\V(\Delta)\\ the sum of the two
coefficient covariances (classical least squares variances); the gap's
own standard error is \\\sqrt{s_A^2 / n_A + s_B^2 / n_B}\\, with \\s^2\\
and \\n\\ each group's outcome variance and size. The intervals are
`est` \\\pm z \cdot\\ `se`, with \\z\\ the normal quantile at `conf`.

**Setting and notation.** Cases \\i = 1, \dots, n\\ in groups \\g \in
\\A, B\\\\ of sizes \\n_g\\, \\X_g\\ the \\n_g \times (p + 1)\\ design
of group \\g\\ with a constant first and \\y_g\\ its outcomes. Then
\\b_g = (X_g^\top X_g)^{-1} X_g^\top y_g\\, \\V_g = \hat\sigma^2_g
(X_g^\top X_g)^{-1}\\ with \\\hat\sigma^2_g = \lVert y_g - X_g b_g
\rVert^2 / (n_g - p - 1)\\, \\V(\bar x_g) = S_g / n_g\\ with \\S_g\\ the
sample covariance of the covariates (divisor \\n_g - 1\\; row and column
of the constant 0), \\V(D) = V(\bar x_A) + V(\bar x_B)\\ and \\V(\Delta)
= V_A + V_B\\. So \\\mathrm{se}(\mathrm{exp})^2 = b_B^\top V(D) b_B +
D^\top V_B D\\, and likewise for each part with its own pair; on a line
of `by` the variance is \\D_j^2 \[V_B\]\_{jj} + b\_{B,j}^2
\[V(D)\]\_{jj}\\ (`expse`) and \\\bar x\_{A,j}^2 \[V(\Delta)\]\_{jj} +
\Delta_j^2 \[V(\bar x_A)\]\_{jj}\\ (`unexpse`). The gap's \\s_g^2\\ has
divisor \\n_g - 1\\.

**Algorithm.** Each group's least squares fit is a Householder QR
factorisation in closed form (no iteration), means and sums with
compensated summation; a column whose remaining norm is below
\\10^{-9}\\ of its norm (collinear covariates within a group, or a
covariate constant in a group) is refused. \\O(n p^2)\\.

**Assumptions.** The parts are exact identities of the fitted means;
reading them as effects assumes the linear model holds in each group
with the same covariates. The standard errors treat the two groups, and
the means and coefficients within each, as independent, and leave out
the term \\\mathrm{tr}(V_u V_w)\\ of smaller order, as Jann (2008) does.
The unexplained part is what the model's covariates do not account for.
It is not a measure of discrimination: it holds every influence the
covariates miss, and the covariates can themselves carry earlier unequal
treatment.

Errors: outcomes or covariates not finite, a factor or text column in
`x`, rows of `x` not matching `y`, `grp` without exactly two groups, a
group with no more cases than coefficients, a `ref` that names neither
group, `conf` outside (0, 1).

A regression of the outcome on group given qualifications, of which the
unexplained part is one form, is the test of conditional demographic
parity in Barocas, Hardt and Narayanan (2023, Table 7.1, row 6); the
table notes its weak moral justification.

## References

Oaxaca, R. (1973). Male-female wage differentials in urban labor
markets. *International Economic Review*, 14(3), 693-709.
[doi:10.2307/2525981](https://doi.org/10.2307/2525981)

Blinder, A. S. (1973). Wage discrimination: reduced form and structural
estimates. *Journal of Human Resources*, 8(4), 436-455.
[doi:10.2307/144855](https://doi.org/10.2307/144855)

Oaxaca, R. L. and Ransom, M. R. (1999). Identification in detailed wage
decompositions. *Review of Economics and Statistics*, 81(1), 154-157.
[doi:10.1162/003465399767923908](https://doi.org/10.1162/003465399767923908)

Jann, B. (2008). The Blinder-Oaxaca decomposition for linear regression
models. *The Stata Journal*, 8(4), 453-479.
[doi:10.1177/1536867X0800800401](https://doi.org/10.1177/1536867X0800800401)

Barocas, S., Hardt, M. and Narayanan, A. (2023). *Fairness and Machine
Learning: Limitations and Opportunities*. MIT Press.
<https://fairmlbook.org>

## Examples

``` r
set.seed(3)
g <- rep(c("a", "b"), each = 200)
sev <- rnorm(400, ifelse(g == "a", 5, 4))
pri <- rpois(400, ifelse(g == "a", 2, 1))
len <- 2 + 0.8 * sev + 0.5 * pri + (g == "a") + rnorm(400)
r <- oaxbd(len, data.frame(sev, pri), g, ref = "b")
r$dec
#>     part        est        se         lo        hi
#> 1    gap 2.23260343 0.1384465  1.9612533 2.5039535
#> 2    exp 1.40297787 0.1668697  1.0759193 1.7300365
#> 3  unexp 0.82962555 0.1680470  0.5002595 1.1589916
#> 4   expa 1.43218736 0.1341264  1.1693045 1.6950703
#> 5 unexpa 0.80041606 0.1344082  0.5369809 1.0638512
#> 6  endow 1.40297787 0.1668697  1.0759193 1.7300365
#> 7   coef 0.80041606 0.1344082  0.5369809 1.0638512
#> 8  inter 0.02920949 0.1641780 -0.2925734 0.3509924
```
