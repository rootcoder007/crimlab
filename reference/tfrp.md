# Glass fragments recovered under transfer and persistence

The probability of recovering 0, 1, ... fragments of glass from a
suspect under the transfer, persistence and recovery model of Curran,
Triggs, Buckleton, Walsh and Hicks (1998), with uncertain parameters
averaged over: the transfer amount and the distance deterministically
(by quadrature), the time since the offence exactly, and the loss and
recovery rates by `nsim` Monte Carlo draws (exactly when every rate is
fixed).

## Usage

``` r
tfrp(
  par,
  deffect = TRUE,
  tdist = "nb",
  ymax = 20,
  nsim = 1000,
  seed = NULL,
  hl = 0.02,
  nq = 256
)
```

## Arguments

- par:

  The 17 parameters, in order: `lam`, `lsd` (transfer amount N(lam,
  lsd^2), used as its absolute value), `d` (distance scale), `Q` (share
  of high-persistence fragments), `l0`, `u0` (first-hour loss of the
  others, uniform), `ls0`, `us0` (of the high-persistence ones), `lj`,
  `uj` and `lsj`, `usj` (each later hour), `lR`, `uR` (share recovered),
  `lt`, `ut` (hours since the offence: fixed when equal) and `r` (the
  negative binomial probability of the time).

- deffect:

  `TRUE` for the distance effect, `FALSE` without it (default `TRUE`).

- tdist:

  The law of the time when `lt < ut`: `"nb"` (negative binomial with
  size `(lt + ut) / 2` and probability `r`), `"nbtrunc"` (that law on
  `floor(lt)` to `ceiling(ut)`) or `"unif"` (uniform on those hours).
  Default `"nb"`.

- ymax:

  The largest count reported: a whole number from 0, below 67108864
  (2^26). Default 20.

- nsim:

  The Monte Carlo draws of the rates: a whole number from 1 (default
  1000).

- seed:

  `NULL` to draw the simulations' seed from R's generator (so
  [`set.seed()`](https://rdrr.io/r/base/Random.html) fixes them), or one
  whole number from 0.

- hl, nq:

  The quadrature's grid step (1e-4 to 1) and panels (1 to 100000); the
  defaults resolve the model's usual settings.

## Value

A list: `prob`, a data frame of `y` (0 to `ymax`), `p` and `se` (the
Monte Carlo standard error, 0 when exact); `cut`, the time mass left out
and the intensity mass on the grid.

## Details

**Model.** The count recovered is \\Y \mid V \sim \mathrm{Poisson}(V)\\
with \$\$V = M\\ R\\ \Big\[(1 - Q) \prod\_{h=1}^{H} (1 - L_h) + Q
\prod\_{h=1}^{H} (1 - S_h)\Big\],\$\$ \\M = \|X\|\\ e^{1 - D/d}\\ (or
\\M = \|X\|\\ with `deffect = FALSE`), \\X \sim N(\mathrm{lam},
\mathrm{lsd}^2)\\, \\D \sim \mathrm{Gamma}(\mathrm{shape} = d,
\mathrm{rate} = 1)\\, \\R \sim U(l_R, u_R)\\, \\L_1 \sim U(l_0, u_0)\\,
\\L_h \sim U(l_j, u_j)\\ and \\S_1 \sim U(l\_{s0}, u\_{s0})\\, \\S_h
\sim U(l\_{sj}, u\_{sj})\\ for \\h \ge 2\\, all independent, and \\H =
\max(T, 1)\\ hours of loss, \\T\\ the time: fixed at `lt` when
`lt == ut` (then a whole number); else, with size \\\nu = (l_t +
u_t)/2\\, \\P(T = t) = \binom{t + \nu - 1}{t} r^\nu (1 - r)^t\\ on \\t =
0, 1, \dots\\ (`"nb"`, the tail beyond the point where it is below
\\10^{-16}\\ left out and reported in `cut`), that law restricted to
\\\lfloor l_t \rfloor, \dots, \lceil u_t \rceil\\ and renormalised
(`"nbtrunc"`), or uniform on those hours (`"unif"`).

**Computation.** \\P(Y = y) = E\[e^{-V} V^y / y!\]\\, \\y = 0, \dots,\\
`ymax`. The law of \\M\\ is integrated deterministically: \\\log M\\ has
a density tabulated on a grid of step `hl` from \\\log 10^{-17}\\ to
\\\log(\mathrm{lam} + 12\\\mathrm{lsd}) + 1\\ with trapezoid weights,
the distance effect entering it by a composite 8-point Gauss-Legendre
rule with `nq` panels in \\w = D^d\\ on \\\[0, (d + 60 + 10\sqrt
d)^d\]\\ (with `lsd = 0` that rule alone gives the nodes); nodes below
\\10^{-20}\\ of the total weight are dropped. The law of \\H\\ is summed
exactly. The rates \\(R, L_1, S_1, \dots, L\_{H}, S\_{H})\\ are drawn
`nsim` times from the package's generator (in that order, one set of
hourly rates shared by every \\H\\); with every rate interval degenerate
one replicate is exact. With \\p^{(b)}\_y\\ the probability of replicate
\\b\\, \$\$\hat p_y = \frac{1}{B}\sum_b p^{(b)}\_y, \qquad
\mathrm{se}\_y = \sqrt{\frac{1}{B(B - 1)}\sum_b (p^{(b)}\_y - \hat
p_y)^2},\$\$ \\B\\ the replicates (`se` 0 when \\B = 1\\). `cut` gives
the probability of the time law left out and the total weight of the
intensity nodes (1 up to quadrature error and the mass below the grid,
which adds only to \\P(Y = 0)\\). The probabilities of the counts above
`ymax` are not returned, so `p` sums to less than 1.

**Notation.** As in the model above; \\B\\ = `nsim` (or 1 when every
rate interval is degenerate).

**Algorithm.** The quadrature and Monte Carlo steps above, in that
order; there is no iteration.

**Assumptions.** Those of Curran et al. (1998): transfer, persistence
and recovery independent; loss hour by hour at the drawn rates; the time
since the offence of the stated law. The answer is only as good as the
parameter ranges, which come from experiments rather than from the case.

## References

Curran, J. M., Triggs, C. M., Buckleton, J. S., Walsh, K. A. J. and
Hicks, T. (1998). Assessing transfer probabilities in a Bayesian
interpretation of forensic glass evidence. *Science and Justice*, 38(1),
15-21.
[doi:10.1016/S1355-0306(98)72068-4](https://doi.org/10.1016/S1355-0306%2898%2972068-4)

## Examples

``` r
par <- c(80, 50, 0.5, 0.05, 0.8, 0.9, 0.1, 0.2, 0.4, 0.6, 0.05, 0.1,
         0.5, 0.7, 1, 1, 0.5)
tfrp(par, ymax = 10, nsim = 100, seed = 1)$prob
#>     y          p           se
#> 1   0 0.10287150 0.0010164458
#> 2   1 0.06268975 0.0006369714
#> 3   2 0.05098681 0.0005238537
#> 4   3 0.04475979 0.0004628842
#> 5   4 0.04070553 0.0004220358
#> 6   5 0.03776832 0.0003907530
#> 7   6 0.03548773 0.0003643062
#> 8   7 0.03362473 0.0003402004
#> 9   8 0.03204053 0.0003169996
#> 10  9 0.03064810 0.0002938519
#> 11 10 0.02938989 0.0002702679
```
