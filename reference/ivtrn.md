# i-vectors: total variability matrix and extraction

Trains the total variability matrix \\T\\ of the i-vector model on a set
of recordings and extracts one i-vector per recording, as in Morrison,
Enzinger, Ramos, Gonzalez-Rodriguez and Lozano-Diez (2020, sec. 20.5.1
and appendix 20A), after Dehak, Kenny, Dehak, Dumouchel and Ouellet
(2011) and Kenny, Boulianne and Dumouchel (2005). The universal
background model is that of
[`gmmubm()`](https://rootcoder007.github.io/crimlab/reference/gmmubm.md).

## Usage

``` r
ivtrn(ubm, trn, r = 10, maxit = 10, md = TRUE, new = NULL, seed = 1)

# S3 method for class 'ivtrn'
print(x, ...)

# S3 method for class 'ivtrn'
plot(x, ...)
```

## Arguments

- ubm:

  The UBM: a list of `w` (G weights), `mu` and `var` (G by M matrices),
  as `gmmubm(...)$ubm`.

- trn:

  Training recordings: a list of numeric matrices (frames by M), at
  least two.

- r:

  Number of i-vector dimensions \\R\\. Default `10`.

- maxit:

  Number of EM iterations. Default `10`.

- md:

  `TRUE` for the minimum-divergence step after each iteration. Default
  `TRUE`.

- new:

  `NULL` or a list of further recordings to extract i-vectors from with
  the trained \\T\\.

- seed:

  Seed of the standard normal start of \\T\\. Default `1`.

- x:

  An `"ivtrn"` object.

- ...:

  Ignored by [`print()`](https://rdrr.io/r/base/print.html); passed to
  [`graphics::plot()`](https://rdrr.io/r/graphics/plot.default.html) by
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html).

## Value

An object of class `"ivtrn"`: `T` (\\GM \times R\\, rows component by
component), `iv` (\\J \times R\\ training i-vectors), `new` (i-vectors
of `new`, or `NULL`), `ubm`, `r`, `maxit`, `md`.

## Setting and notation

A UBM of \\G\\ diagonal Gaussians, weights \\w_g\\, means \\\mu_g\\ and
covariances \\\Sigma_g\\ in \\\mathbb{R}^M\\. Recording \\j = 1, \dots,
J\\ has frames \\x\_{j1}, \dots, x\_{jN_j}\\. Model (eq. 20.9): the
recording's supervector is \\s = m + T\phi\\, \\\phi \sim N(0, I_R)\\;
\\T\\ is \\GM \times R\\, blocks \\T_g\\ of \\M\\ rows. Baum-Welch
statistics (eq. 20A.1-20A.3), \\\gamma\_{g,i}\\ the UBM
responsibilities: \$\$n\_{g,j} = \sum_i \gamma\_{g,i}, \qquad f\_{g,j} =
\sum_i \gamma\_{g,i} (x\_{ji} - \mu_g).\$\$ Posterior of \\\phi_j\\ (eq.
20A.4-20A.6): \$\$L_j = I + \sum_g n\_{g,j} T_g^\top \Sigma_g^{-1} T_g,
\quad \langle\phi_j\rangle = L_j^{-1} \sum_g T_g^\top \Sigma_g^{-1}
f\_{g,j}, \quad \langle\phi_j\phi_j^\top\rangle = L_j^{-1} +
\langle\phi_j\rangle\langle\phi_j\rangle^\top.\$\$ Maximisation (eq.
20A.7) and minimum divergence (eq. 20A.8-20A.10): \$\$T_g \leftarrow
\Big(\sum_j f\_{g,j}\langle\phi_j\rangle^\top\Big) \Big(\sum_j
n\_{g,j}\langle\phi_j\phi_j^\top\rangle\Big)^{-1}, \quad P^{-1} =
\frac{1}{J}\sum_j \langle\phi_j\phi_j^\top\rangle = QQ^\top, \quad T_g
\leftarrow T_g Q.\$\$ (The book prints the two factors of eq. 20A.7 in
the other order; with \\T_g\\ of \\M\\ rows the product is the one
above.) The i-vector of a recording is \\\langle\phi_j\rangle\\ with the
final \\T\\ (step 4 of the appendix).

## Algorithm

\\T\\ starts from standard normal draws (R's generator set by `seed`,
filled column by column, so \`set.seed(seed); matrix(rnorm(G \* M

- r), G \*
  M)`is the start);`maxit`EM iterations, each with the minimum-divergence step when`md`is`TRUE\`;
  Q is the lower Cholesky factor. No convergence test: the chapter gives
  none, and the likelihood is not monitored. Responsibilities on the log
  scale. Cost per iteration \\O(J (G M R^2 + R^3) + G R^3)\\; statistics
  once, \\O(N G M)\\.

## Assumptions and limits

The UBM is held fixed; \\\Sigma_g\\ are its covariances (not
re-estimated). The i-vector summarises a whole recording in \\R\\
numbers: speaker, channel and session together ("total variability");
compensate with
[`cldfr()`](https://rootcoder007.github.io/crimlab/reference/cldfr.md)
and compare with
[`pldalr()`](https://rootcoder007.github.io/crimlab/reference/pldalr.md),
then calibrate
([`scrlr()`](https://rootcoder007.github.io/crimlab/reference/scrlr.md)).
A useful \\T\\ needs many recordings of many speakers (the chapter's
systems use hundreds of dimensions and thousands of recordings); with
few, the i-vectors fit noise. The EM result depends on the start
(`seed`). Whitening and length normalisation (Garcia-Romero and
Espy-Wilson 2011) are offered in
[`pldalr()`](https://rootcoder007.github.io/crimlab/reference/pldalr.md).

## References

Morrison, G. S., Enzinger, E., Ramos, D., Gonzalez-Rodriguez, J. and
Lozano-Diez, A. (2020). Statistical models in forensic voice comparison.
In Banks, D., Kafadar, K., Kaye, D. H. and Tackett, M. (eds.), *Handbook
of Forensic Statistics*, 451-497. Chapman and Hall/CRC, Boca Raton.
Section 20.5.1 and appendix 20A.
[doi:10.1201/9780367527709-20](https://doi.org/10.1201/9780367527709-20)

Dehak, N., Kenny, P. J., Dehak, R., Dumouchel, P. and Ouellet, P.
(2011). Front-end factor analysis for speaker verification. *IEEE
Transactions on Audio, Speech, and Language Processing*, 19(4), 788-798.
[doi:10.1109/TASL.2010.2064307](https://doi.org/10.1109/TASL.2010.2064307)

Kenny, P., Boulianne, G. and Dumouchel, P. (2005). Eigenvoice modeling
with sparse training data. *IEEE Transactions on Speech and Audio
Processing*, 13(3), 345-354.
[doi:10.1109/TSA.2004.840940](https://doi.org/10.1109/TSA.2004.840940)

## See also

[`gmmubm()`](https://rootcoder007.github.io/crimlab/reference/gmmubm.md),
[`cldfr()`](https://rootcoder007.github.io/crimlab/reference/cldfr.md),
[`pldalr()`](https://rootcoder007.github.io/crimlab/reference/pldalr.md)

## Examples

``` r
set.seed(1)
rec <- lapply(1:8, function(j) {
  matrix(rnorm(200, rep(c(j %% 2, -1), each = 100)), 100)
})
ubm <- list(w = c(0.5, 0.5), mu = rbind(c(0, -1), c(1, -1)),
            var = matrix(1, 2, 2))
iv <- ivtrn(ubm, rec, r = 2, maxit = 5)
iv
#> i-vectors of dimension 2 from a UBM of 2 components in 2 dimensions
#> 8 training recordings, 5 EM iterations with minimum divergence
plot(iv)
```
