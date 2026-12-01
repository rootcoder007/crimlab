# Hot-spot dynamics: the Short-D'Orsogna-Brantingham model

Simulates the model of residential burglary of Short et al. (2008) on an
`n` by `n` grid of houses that wraps at its edges, so that burglaries
draw further burglaries (repeat and near-repeat victimisation). Each
site \\s\\ has an attractiveness \\A_s = a_0 + B_s\\, with \\B_s\\ the
dynamic part `b`.

## Usage

``` r
sdbsim(
  n,
  steps,
  mode = "agent",
  a0 = 1/30,
  omega = 1/15,
  eta = 0.03,
  gam = 0.002,
  theta = 1,
  dt = NULL,
  b = NULL,
  rho = NULL,
  dx = 1,
  dif = 1,
  eps = 1,
  z = 4,
  sup = NULL,
  seed = NULL
)
```

## Arguments

- n:

  The side of the grid: one whole number from 3 (at most 2000).

- steps:

  The number of steps: one whole number from 0 to 67108864 (2^26).

- mode:

  `"agent"` or `"pde"` (default `"agent"`).

- a0:

  The static attractiveness: one positive number (default `1/30`).

- omega:

  The decay rate of `b`: one number from 0 (`omega dt` at most 1).
  Default `1/15`.

- eta:

  The spread of `b` to neighbours: one number from 0 to 1 (default
  0.03).

- gam:

  The arrival rate of offenders per site: one number from 0 (default
  0.002).

- theta:

  The rise of `b` per burglary (`"agent"`): one number from 0 (default
  1).

- dt:

  The time step: one positive number; `NULL` for 1 (`"agent"`) or 0.01
  (`"pde"`).

- b, rho:

  `NULL` or `n` by `n` matrices of numbers from 0: the starting
  attractiveness (0 by default) and offenders (`"agent"`: whole numbers,
  none by default; `"pde"`: a density, `gam / a0` by default).

- dx, dif, eps, z:

  The grid spacing, the offenders' diffusion, the rise of `b` per unit
  of crime and the lattice's neighbour count of the `"pde"` model:
  positive numbers (`eps` from 0). Defaults 1, 1, 1 and 4.

- sup:

  `NULL` (the default: no site suppressed) or an `n` by `n` logical
  matrix of suppressed sites (`"pde"`).

- seed:

  `NULL` to draw the seed from R's generator, or one whole number from 0
  (`"agent"`).

## Value

An object of class `sdbsim`, a list: `b` and `rho`, the fields at the
end; `tot`, the burglaries at each site over the run (the integrated
crime rate for `"pde"`); `burg` and `meanb`, the burglaries and the mean
of `b` at each step; and `mode`.

## Details

In the `"agent"` model each offender at \\s\\ (`rho`, whole numbers per
site) burgles with probability \\1 - e^{-A_s \delta t}\\ and leaves, or
else moves to one of the four neighbours \\s'\\ with probability
\\A\_{s'} / \sum\_{s'' \sim s} A\_{s''}\\. Then, with \\E_s\\ the
burglaries at \\s\\ in the step, \$\$B_s \leftarrow \Big\\(1 - \eta)
B_s + \frac{\eta}{4} \sum\_{s' \sim s} B\_{s'}\Big\\ (1 - \omega\\
\delta t) + \theta E_s,\$\$ and new offenders arrive at each site as a
Poisson count of mean \\\gamma\\ \delta t\\.

In the `"pde"` model the densities follow the continuum limit
\$\$\partial_t B = \frac{\eta D}{z} \Delta B - \omega B + \epsilon D
\rho A, \qquad \partial_t \rho = \frac{D}{z} \Big\\\Delta \rho - 2
\nabla \cdot \Big(\frac{\rho}{A} \nabla A\Big)\Big\\ - \rho A +
\gamma,\$\$ with \\D\\ = `dif`, \\\epsilon\\ = `eps`, \\\Delta\\ the
five-point Laplacian on a grid of spacing `dx` and explicit Euler steps;
`sup` marks sites where policing suppresses crime (the crime rate \\\rho
A\\ is 0 there). The step must satisfy \\\delta t \le z\\ \delta x^2 /
(4 D \max(1, \eta))\\. `tot` is the burglaries at each site (`"agent"`)
or \\\sum_t \rho A\\ \delta t\\ (`"pde"`).

Notation: sites \\s\\ of the \\n \times n\\ torus (column-major), \\s'
\sim s\\ its four neighbours, \\\rho_s\\ the offenders, \\\delta t\\ =
`dt`. Algorithm (`"agent"`): each step computes \\A\\ from \\B\\, visits
the sites in order and each offender in turn (one uniform for the
burglary, a second for the move, from one xorshift64\* stream at
`seed`), then updates every \\B_s\\ from the old values (a Jacobi step),
and sets \\\rho_s\\ to the arrivals by moves plus a Poisson draw;
offenders who burgled leave. \\O(n^2 + \text{offenders})\\ per step.
Assumptions: the model's own (homogeneous constants, nearest-neighbour
moves, a torus without edges).

The model is a stylised mechanism for how hot spots form; its constants
are not estimated from data, and a simulated hot spot is not a forecast
for a real place.

Errors: constants outside the ranges below, or \\\omega\\ \delta t \>
1\\; `b`, `rho` or `sup` not `n` by `n`, or below 0; for `"pde"`, a step
too large for the bound above, or a field that goes below 0 during the
run (take a smaller `dt`).

Started at the uniform steady state
[`sdbthr()`](https://rootcoder007.github.io/crimlab/reference/sdbthr.md)
gives, the `"pde"` model stays there; started near it, a mode grows or
dies at the rate
[`sdbthr()`](https://rootcoder007.github.io/crimlab/reference/sdbthr.md)
predicts for its wavenumber. Without offenders the attractiveness only
decays: each step multiplies its largest value by at most `1 - omega dt`
(`proof("sdbsim")`) and its mean by exactly that.

## References

Short, M. B., D'Orsogna, M. R., Pasour, V. B., Tita, G. E., Brantingham,
P. J., Bertozzi, A. L. and Chayes, L. B. (2008). A statistical model of
criminal behavior. *Mathematical Models and Methods in Applied
Sciences*, 18(supp01), 1249-1267.
[doi:10.1142/S0218202508003029](https://doi.org/10.1142/S0218202508003029)

## Examples

``` r
s <- sdbsim(20, 50, a0 = 1 / 30, omega = 1 / 15, eta = 0.03,
            gam = 0.02, theta = 0.5, seed = 1)
s
#> sdbsim: agent model, 20 x 20 grid, 50 steps; burglaries 392; mean attractiveness at the end 0.1493598
p <- sdbsim(16, 200, mode = "pde", eps = 2, dt = 0.05,
            rho = matrix(0.07, 16, 16))
range(p$b)
#> [1] 0.05691214 0.05691214
```
