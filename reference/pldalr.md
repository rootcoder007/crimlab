# Two-covariance PLDA likelihood ratio for pairs of i-vectors

The probabilistic linear discriminant analysis (PLDA) of Morrison,
Enzinger, Ramos, Gonzalez-Rodriguez and Lozano-Diez (2020, sec. 20.5.3,
eq. 20.10-20.17) in its two-covariance version: Gaussian within- and
between-speaker distributions estimated from a sample of the relevant
population, and for each pair of a questioned- and a known-speaker
vector the ratio of their joint density under a common speaker to the
product of their densities under different speakers. The output is used
as a score, to be calibrated
([`scrlr()`](https://rootcoder007.github.io/crimlab/reference/scrlr.md)),
as the chapter says.

## Usage

``` r
pldalr(vq, vk, x = NULL, spk = NULL, par = NULL)

# S3 method for class 'pldalr'
print(x, ...)

# S3 method for class 'pldalr'
plot(x, ...)
```

## Arguments

- vq, vk:

  Questioned- and known-speaker vectors: numeric vectors of length \\p\\
  (one pair) or matrices of one pair per row.

- x:

  Training vectors (a matrix, one row per recording), or `NULL` with
  `par`.

- spk:

  Speaker of each row of `x`.

- par:

  `NULL`, or a list of `mu` (length \\p\\), `sw` and `sb` (\\p \times
  p\\, or numbers when \\p = 1\\) to use instead of estimates.

- ...:

  Ignored (print) or passed to
  [`graphics::contour()`](https://rdrr.io/r/graphics/contour.html)
  (plot).

## Value

An object of class `"pldalr"`: `llr` (natural log likelihood ratios),
`lr`, `mu`, `sw`, `sb`, `vq`, `vk`.

## Setting and notation

Training vectors \\x_i \in \mathbb{R}^p\\ of \\S\\ speakers (rows of
`x`, speakers `spk`); speaker means \\\hat \mu_s\\; \\\hat\mu_b = S^{-1}
\sum_s \hat\mu_s\\; \\\hat\Sigma_w\\ the pooled within-speaker
covariance (divisor \\n - S\\); \\\hat\Sigma_b\\ the covariance of the
speaker means (divisor \\S - 1\\). For a pair \\(v_q, v_k)\\ (eq.
20.17): \$\$\Lambda\_{q,k} = \frac{f\left(\begin{bmatrix} v_q \\ v_k
\end{bmatrix} \\\middle\|\\ \begin{bmatrix} \hat\mu_b \\ \hat\mu_b
\end{bmatrix}, \begin{bmatrix} \hat\Sigma_w + \hat\Sigma_b &
\hat\Sigma_b \\ \hat\Sigma_b & \hat\Sigma_w + \hat\Sigma_b
\end{bmatrix}\right)}{f(v_q \mid \hat\mu_b, \hat\Sigma_w +
\hat\Sigma_b)\\ f(v_k \mid \hat\mu_b, \hat\Sigma_w + \hat\Sigma_b)},\$\$
\\f\\ the normal density; `llr` is \\\log \Lambda\_{q,k}\\ (natural
logarithm). It is the integral over a normal speaker mean of the two
within-speaker densities (eq. 20.15) in closed form.

## Algorithm

Means and cross-products in one pass; the three log densities from
Cholesky factors of the \\p \times p\\ and \\2p \times 2p\\ covariances;
\\O(n p^2 + p^3 + m p^2)\\ for \\m\\ pairs. Reproduces the chapter's
univariate example (\\\hat\mu_b = 0\\, \\\hat\sigma_w^2 = 0.25\\,
\\\hat\sigma_b^2 = 1\\, \\v_k = -1.5\\, \\v_q = -1\\: \\\Lambda =
2.4\\).

## Assumptions and limits

Normal within- and between-speaker distributions, one within-speaker
covariance for all speakers (including the questioned and known ones),
training speakers a sample of the relevant population, and the training
recordings in the conditions of the case. Estimating \\\Sigma_b\\ by the
covariance of the sample speaker means (as the chapter does) includes
within-speaker noise of those means, which overstates between-speaker
variance when speakers have few recordings. The standard and simplified
PLDA variants (Sizov et al. 2014), length normalisation and whitening
are not provided. The value is a score; a likelihood ratio for a court
needs calibration and validation
([`scrlr()`](https://rootcoder007.github.io/crimlab/reference/scrlr.md),
[`cllr()`](https://rootcoder007.github.io/crimlab/reference/cllr.md),
[`tipplt()`](https://rootcoder007.github.io/crimlab/reference/tipplt.md)).

## References

Morrison, G. S., Enzinger, E., Ramos, D., Gonzalez-Rodriguez, J. and
Lozano-Diez, A. (2020). Statistical models in forensic voice comparison.
In Banks, D., Kafadar, K., Kaye, D. H. and Tackett, M. (eds.), *Handbook
of Forensic Statistics*, 451-497. Chapman and Hall/CRC, Boca Raton.
Section 20.5.3. Reproduces the example of eq. 20.16.
[doi:10.1201/9780367527709-20](https://doi.org/10.1201/9780367527709-20)

Prince, S. J. D. and Elder, J. H. (2007). Probabilistic linear
discriminant analysis for inferences about identity. In *Proceedings of
the IEEE 11th International Conference on Computer Vision*, 1-8.
[doi:10.1109/ICCV.2007.4409052](https://doi.org/10.1109/ICCV.2007.4409052)

## See also

[`ivtrn()`](https://rootcoder007.github.io/crimlab/reference/ivtrn.md),
[`cldfr()`](https://rootcoder007.github.io/crimlab/reference/cldfr.md),
[`scrlr()`](https://rootcoder007.github.io/crimlab/reference/scrlr.md)

## Examples

``` r
# the chapter's univariate example: likelihood ratio 2.4
pldalr(-1, -1.5, par = list(mu = 0, sw = 0.25, sb = 1))$lr
#> [1] 2.378289
set.seed(1)
spk <- rep(1:20, each = 4)
x <- rnorm(20)[spk] + rnorm(80, sd = 0.5)
p <- pldalr(cbind(c(0.2, 2)), cbind(c(0.3, -1)), x = cbind(x),
            spk = spk)
p
#> Two-covariance PLDA, 1 dimension, 2 pairs
#>  pair     llr        lr
#>     1  0.5634 1.7565597
#>     2 -8.7517 0.0001582
plot(p)
```
