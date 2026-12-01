# The infinite-server offered load of a periodic arrival rate

The mean number \\m\_\infty(t)\\ of busy servers of the \\M_t/M/\infty\\
queue in its periodic regime, exactly: for the sinusoid in closed form,
with its lag and damping, and for a step rate cell by cell; beside the
pointwise stationary load \\\lambda(t)/\mu\\ and the lagged one
\\\lambda(t - 1/\mu)/\mu\\ (Green, Kolesar and Whitt 2007, figures 4 and
5).

## Usage

``` r
erlinf(
  lam = NULL,
  interp = "step",
  lbar = NULL,
  ra = NULL,
  mu,
  cyc = 24,
  ph = 0,
  n = 288
)
```

## Arguments

- lam:

  `NULL` or the arrival rate on equal cells of the cycle: rates from 0
  (a step function, or with `interp = "linear"` the rates at the cell
  starts). `NULL`, the default, takes the sinusoid of `lbar` and `ra`.

- interp:

  `"step"` (the default: `lam` constant on each cell) or `"linear"`
  (`lam` joined by straight lines, periodic).

- lbar, ra:

  With `lam` `NULL`: the mean rate (above 0) and the relative amplitude
  (from 0 to 1) of the sinusoid.

- mu:

  The service rate: one number above 0 (per unit of `cyc`).

- cyc:

  The cycle length: one number above 0. Default `24`.

- ph:

  The shift of the sinusoid: one number. Default `0`.

- n:

  The points of the cycle: one whole number from 2 to \\10^6\\. Default
  `288`.

## Value

A list of class `erlinf`: `curve` (`t`, `lam`, `m`, `psa`, `lpsa`),
`kind`, `lag` and `damp` (`NA` for steps), `mbar` (the mean load
\\\bar\lambda/\mu\\), `tpk`, `mpk`, `mu`, `cyc`.

## Setting and notation

As
[`erlcyc()`](https://rootcoder007.github.io/crimlab/reference/erlcyc.md):
rate \\\lambda(t)\\ of period \\T\\, exponential service at rate
\\\mu\\. The mean solves (Eick, Massey and Whitt 1993, corollary 4;
Green, Kolesar and Whitt 2007, equation 4.12) \$\$m'(t) = \lambda(t) -
\mu\\ m(t).\$\$

## Closed forms

For \\\lambda(t) = \bar\lambda(1 + R_A\sin(\omega(t - \phi)))\\ the
periodic solution is (2007, equation 4.5, with \\\gamma = \omega/\mu\\)
\$\$m(t) = \frac{\bar\lambda}{\mu}\Big(1 + \frac{R_A}{1 + \gamma^2}
\big\[\sin\omega(t - \phi) - \gamma\cos\omega(t - \phi)\big\]\Big) =
\frac{\bar\lambda}{\mu}\big(1 + R_A\\ \delta\\ \sin\omega(t - \phi -
L)\big),\$\$ damping \\\delta = \mu/\sqrt{\mu^2 + \omega^2}\\ (`damp`)
and lag \\L = \arctan(\omega/\mu)/\omega\\ (`lag`, Green, Kolesar and
Soares 2001, equation 4). For steps \\\lambda_j\\ on cells of length
\\\Delta\\, within cell \\j\\ \\m(t_j + u) = \lambda_j/\mu + (m_j -
\lambda_j/\mu)e^{-\mu u}\\ (for linear cells of slope \\b_j\\: \\m(t_j +
u) = A_j + B_j u + (m_j - A_j)e^{-\mu u}\\, \\B_j = b_j/\mu\\, \\A_j =
(\lambda_j - B_j)/\mu\\), and the periodic \\m_0 = M/(1 - e^{-\mu T})\\,
\\M\\ the value after one cycle from 0. `tpk` and `mpk` are the time and
value of the peak of \\m\\ (exact for the sinusoid, on the `n` points
for steps). Not done: general service times (the 2007 equation 4.1 with
a service distribution \\G\\).

## References

Eick, S. G., Massey, W. A. and Whitt, W. (1993). \\M_t/G/\infty\\ queues
with sinusoidal arrival rates. *Management Science*, 39(2), 241-252.
[doi:10.1287/mnsc.39.2.241](https://doi.org/10.1287/mnsc.39.2.241)

Green, L. V., Kolesar, P. J. and Whitt, W. (2007). Coping with
time-varying demand when setting staffing requirements for a service
system. *Production and Operations Management*, 16(1), 13-39.
[doi:10.1111/j.1937-5956.2007.tb00164.x](https://doi.org/10.1111/j.1937-5956.2007.tb00164.x)
(section 4.1).

## See also

[`erlcyc()`](https://rootcoder007.github.io/crimlab/reference/erlcyc.md)
(the MOL rules use this load).

## Examples

``` r
# the 2007 paper's figure 5: mean service 30 minutes, a half cycle a day
i <- erlinf(lbar = 10 / 3 * 60, ra = 0.5, mu = 2, cyc = 48)
c(lag = i$lag, damp = i$damp)
#>       lag      damp 
#> 0.4992879 0.9978650 
plot(i)
```
