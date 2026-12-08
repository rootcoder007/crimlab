# Two-level model for multivariate trace evidence

`tlvc()` estimates the background of the two-level normal model of
Aitken and Lucy (2004) from a reference collection,
`x_ij = theta_i + e_ij`, items `theta_i ~ N(mu, C)` and measurements
within an item `e_ij ~ N(0, U)`: the overall mean, the pooled
within-item covariance and the ANOVA between-item covariance (unbiased
for any pattern of replication). `tlvlr()` gives the likelihood ratio of
same source against different sources for two items (a control and a
recovered fragment, say) from their mean vectors, computed in logarithms
from Cholesky factors so that atypical or distant items give a finite
value.

## Usage

``` r
tlvc(x, item)

tlvlr(xa, xb, na, nb, bg)
```

## Arguments

- x:

  The reference measurements: a numeric matrix, one row per observation
  and one column per variable.

- item:

  The item of each row: labels, every item at least once, some item more
  than once.

- xa, xb:

  The mean vectors of the two items compared: one number per variable.

- na, nb:

  Their numbers of replicates: positive.

- bg:

  The background, as `tlvc()` returns it.

## Value

`tlvc()`: a list of `mu` (the mean), `u` and `c` (the within- and
between-item covariance matrices; `c` need not be positive definite,
which `tlvlr()` then refuses). `tlvlr()`: a named vector, `ln` and
`log10`, the natural and base-10 logarithms of the ratio.

## Details

With \\m\\ items, \\n_i\\ measurements of item \\i\\, \\n = \sum_i
n_i\\, item means \\\bar x_i\\ and overall mean \\\mu = \bar x\\, the
background is \$\$U = \frac{1}{n - m} \sum_i \sum_j (x\_{ij} - \bar
x_i)(x\_{ij} - \bar x_i)', \quad C = \frac{S_B - (m - 1) U}{n - \sum_i
n_i^2 / n},\$\$ with \\S_B = \sum_i n_i (\bar x_i - \mu)(\bar x_i -
\mu)'\\. For item means \\a\\, \\b\\ from \\n_a\\, \\n_b\\ replicates,
\\n_t = n_a + n_b\\ and \\w = (n_a a + n_b b) / n_t\\, write \\Q(r, M) =
r' M^{-1} r + \log\det M\\. Then \$\$\begin{aligned} \log LR =
\tfrac{1}{2} \[ &Q(a - \mu, U / n_a + C) + Q(b - \mu, U / n_b + C) \\ &-
Q(a - b, U / n_a + U / n_b) - Q(w - \mu, U / n_t + C)\],
\end{aligned}\$\$ the normal form of Aitken and Lucy (2004). A positive
value supports the same source, a negative one different sources; its
size depends on the background collection as much as on the two items,
so the value is evidence to weigh, not a decision on identity.

**Notation.** Items \\i = 1, \dots, m\\ of the reference collection,
replicates \\j = 1, \dots, n_i\\, \\x\_{ij} \in \mathbb{R}^r\\ the \\r\\
variables (columns of `x`); \\\theta_i\\ the item's true mean, \\\mu\\,
\\U\\ and \\C\\ as above; \\a\\, \\b\\ the two compared means.

**Algorithm.** `tlvc()` is closed form (one pass for the item means, one
for the cross products). `tlvlr()` factors each of the four matrices by
Cholesky, \\M = L L^\top\\, and evaluates \\Q(r, M) = \lVert L^{-1} r
\rVert^2 + 2 \sum_k \log L\_{kk}\\ by a triangular solve; `log10` is
`ln` \\/ \log 10\\.

**Assumptions.** Measurements normal within an item with a covariance
\\U\\ common to all items, item means normal across items (Aitken and
Lucy's normal between-item model; their kernel version is not
implemented), and the two compared items measured on the same instrument
as the collection. The ANOVA \\C\\ can fail to be positive definite in
small collections; `tlvlr()` then refuses.

Errors: fewer than 2 items, no more observations than items, an item
without a measurement, non-finite values, `bg` not from `tlvc()`, and in
`tlvlr()` a covariance matrix that is not positive definite.

The two-level model is the common-source model of Neumann, Hendricks and
Ausdemore (2020, ch. 13, secs. 13.3.1 and 13.3.3, eq. 13.1), there
univariate, and close in form to the two-covariance model of Morrison et
al. (2020, ch. 20, sec. 20.5.3).

## References

Aitken, C. G. G. and Lucy, D. (2004). Evaluation of trace evidence in
the form of multivariate data. *Journal of the Royal Statistical
Society, Series C*, 53(1), 109-122.
[doi:10.1046/j.0035-9254.2003.05271.x](https://doi.org/10.1046/j.0035-9254.2003.05271.x)

Neumann, C., Hendricks, J. and Ausdemore, M. (2020). Statistical support
for conclusions in fingerprint examinations. In Banks, D., Kafadar, K.,
Kaye, D. H. and Tackett, M. (eds.), *Handbook of Forensic Statistics*,
chapter 13. Chapman and Hall/CRC, Boca Raton.
[doi:10.1201/9780367527709-13](https://doi.org/10.1201/9780367527709-13)

Morrison, G. S., Enzinger, E., Ramos, D., Gonzalez-Rodriguez, J. and
Lozano-Diez, A. (2020). Statistical models in forensic voice comparison.
In the same handbook, chapter 20.
[doi:10.1201/9780367527709-20](https://doi.org/10.1201/9780367527709-20)

## Examples

``` r
set.seed(1)
th <- matrix(rnorm(20, 10, 2), 10, 2)
x <- th[rep(1:10, each = 3), ] + matrix(rnorm(60, 0, 0.2), 30, 2)
bg <- tlvc(x, rep(1:10, each = 3))
tlvlr(th[1, ], th[1, ] + 0.05, 3, 3, bg)
#>       ln    log10 
#> 5.978629 2.596485 
tlvlr(th[1, ], th[2, ], 3, 3, bg)
#>        ln     log10 
#> -387.3127 -168.2078 
```
