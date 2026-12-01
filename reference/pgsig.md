# Atmospheric dispersion: sigmas, plume rise, plume, puff, grid and particles

Six standard models of how a pollutant released into the air spreads
downwind, for exposure estimates around a stack, a fire or an industrial
site (for example when relating air quality to health or justice
outcomes by neighbourhood):

- `pgsig()`: how wide and how tall a plume has grown at a given
  distance, by atmospheric stability class;

- `briggs()`: how far a hot plume rises above the stack top;

- `gplume()`: the steady concentration at receptor points from a
  continuous release;

- `gspuff()`: the concentration from a single instantaneous release,
  some time after it;

- `advdif2d()`: a concentration field on a grid moved by wind and spread
  by diffusion, step by step;

- `lagrprt()`: the same physics as a random walk of many particles.

They are screening models with textbook assumptions (flat terrain,
steady uniform wind, no chemistry or deposition), not regulatory model
runs.

In criminology these models serve environmental criminology in its two
established senses. In the first, pollution is itself the harm or the
offence: the study of environmental crime and harm (green criminology)
asks who bears the exposure from an emitting site, and the modelled
concentrations by area and group are the exposure behind burden and
environmental justice measures
([`polbrdn`](https://rootcoder007.github.io/crimlab/reference/polbrdn.md),
[`polbrdarea`](https://rootcoder007.github.io/crimlab/reference/polbrdarea.md),
[`expconcidx`](https://rootcoder007.github.io/crimlab/reference/expconcidx.md)).
In the second, the environment is a driver of offending and
victimisation: studies relating air pollution to crime join an exposure
series to crime counts by place and day (Bondy, Roth and Sager 2020, on
London wards; Herrnstadt et al. 2019, on Los Angeles), and these models
supply the exposure where no monitor stands.

## Usage

``` r
pgsig(x, stab = "D", set = "rural")

briggs(
  x,
  u,
  diam,
  exitvel,
  stktmp,
  ambtmp,
  stab = "D",
  dthdz = NULL,
  g = 9.80616
)

gplume(q, u, h, rcpt, stab = "D", set = "rural", mixh = NULL, nimg = 3)

gspuff(mass, u, h, rcpt, t, stab = "D", set = "rural", mixh = NULL, nimg = 3)

advdif2d(c0, u, v, kx, ky, dx, dy, dt, nsteps, source = NULL, maxwork = 1e+08)

lagrprt(
  n,
  x0,
  y0,
  u,
  v,
  kx,
  ky,
  dt,
  nsteps,
  seed = 0,
  grid = NULL,
  normals = NULL,
  maxwork = 1e+08
)

# S3 method for class 'advdif2d'
print(x, ...)

# S3 method for class 'lagrprt'
print(x, ...)
```

## Arguments

- x:

  Downwind distance(s) in metres.

- stab:

  Pasquill stability class, one of `"A"` to `"F"`. Default `"D"`.

- set:

  `"rural"` (the default) or `"urban"`: which set of Briggs coefficients
  to use.

- u:

  Wind speed in m/s (the x velocity for the grid models).

- diam, exitvel, stktmp, ambtmp:

  Stack diameter (m), exit velocity (m/s), stack gas and ambient
  temperatures (K). Only buoyant rise is modelled: a stack at the air's
  temperature (within half a kelvin) has zero rise, and momentum rise
  from the exit velocity is not added.

- dthdz:

  Potential temperature gradient (K/m) for the stable classes; the
  defaults are 0.020 (E) and 0.035 (F).

- g:

  Gravitational acceleration in m/s^2, default 9.80616.

- q:

  Emission rate (mass per second, for example g/s).

- h:

  Effective stack height (m): physical height plus plume rise.

- rcpt:

  A matrix with columns x, y, z, or a list of length-3 vectors, or a
  vector of x, y, z triples.

- mixh:

  Mixing-lid height in metres, or `NULL` (the default) for no lid. Under
  a lid the plume is reflected between the ground and the lid.

- nimg:

  Whole number, default 3: the number of lid image pairs (0 to 1,000).
  The terms decay quickly; a few are enough.

- mass:

  Puff mass (for example g).

- t:

  Time since release (s).

- c0:

  Initial concentration grid: a non-negative numeric matrix, one row per
  x cell and one column per y cell.

- v:

  Wind velocity along y (m/s), may be negative.

- kx, ky:

  Eddy diffusivities along x and y (m^2/s), non-negative.

- dx, dy:

  Grid spacings (m), positive.

- dt:

  Time step (s), positive.

- nsteps:

  Whole number of time steps (0 returns the start).

- source:

  Source grid (concentration per unit time), or `NULL` (no source).

- maxwork:

  The most cell updates (cells x steps x sub-steps; for `lagrprt()`,
  particles x steps) a run may take, 100 million by default; `Inf` lifts
  it.

- n:

  Whole number of particles, at most 100 million.

- x0, y0:

  Release point (m).

- seed:

  Number, default 0: the seed of the particle random walk, a whole
  number from -2147483647 to 2^53 - 1.

- grid:

  `NULL`, or `c(xmin, xmax, ymin, ymax, nx, ny)` to count particles into
  a concentration grid.

- normals:

  `NULL` (the default stream above), or a function `(n, seed, stream)`
  returning `n` standard normals; step `k` (from 0) draws streams `2k`
  for x and `2k + 1` for y.

- ...:

  Not used here.

## Value

`pgsig()`: a list with `sigmay` and `sigmaz`. `briggs()`: a list with
`flux`, `finalrise`, `xfinal` and `rise` (at each `x`). `gplume()` and
`gspuff()`: a numeric vector of concentrations, one per receptor.
`advdif2d()`: a list of class `advdif2d` with `field`, `mass`, `cfl`,
`difn`, `stabn`, `stable`, `dt`, `substeps`, the axes `x` and `y`, `dx`,
`dy`, `units` and `title`. `lagrprt()`: a list of class `lagrprt` with
`x`, `y` (final particle positions), `meanx`, `meany`, `grid` (as given)
and, with a grid, `concentration` (an `nx` by `ny` matrix of particle
density per unit area, summing to the share of particles inside the grid
divided by the cell area).

## Details

`pgsig()`: Briggs (1973) fits of the Pasquill-Gifford dispersion
coefficients by stability class A-F, \$\$\sigma_y = a_y x (1 + c
x)^{-1/2}, \qquad \sigma_z = a_z x (1 + b_z x)^{e_z},\$\$ \\x\\ the
downwind distance in metres, \\c = 0.0001\\ rural and 0.0004 urban, and
\\(a_y, a_z, b_z, e_z)\\ Briggs's coefficients of the class (rural A:
0.22, 0.20, 0, 0; D: 0.08, 0.06, 0.0015, -1/2; F: 0.04, 0.016, 0.0003,
-1; urban D: 0.16, 0.14, 0.0003, -1/2). `briggs()`: with \\v_s\\ the
exit velocity, \\d\\ the diameter, \\T_s\\ and \\T_a\\ the stack and air
temperatures and \\u\\ the wind speed, the buoyancy flux and the final
rise are \$\$F = \frac{g v_s d^2 (T_s - T_a)}{4 T_s}, \qquad \Delta h =
\frac{21.425 F^{3/4}}{u} \\ (F \< 55), \quad \frac{38.71 F^{3/5}}{u} \\
(F \ge 55)\$\$ for classes A-D, reached at \\x_f = 49 F^{5/8}\\ or \\119
F^{2/5}\\; for E and F, with \\s = g \\ (d\theta/dz) / T_a\\, \$\$\Delta
h = 2.6 \Big(\frac{F}{u s}\Big)^{1/3}, \qquad x_f = \frac{2.0715 \\
u}{\sqrt{s}};\$\$ before \\x_f\\ the rise is \\\min(1.6 F^{1/3} x^{2/3}
/ u, \Delta h)\\ (Briggs 1975). `gplume()`: at a receptor \\(x, y, z)\\
with \\x \> 0\\, \$\$C = \frac{Q}{2 \pi u \sigma_y \sigma_z}
\exp\Big(-\frac{y^2}{2\sigma_y^2}\Big) V, \qquad V = \sum\_{j=-J}^{J}
\Big\[e^{-(z - h + 2 j L)^2 / (2\sigma_z^2)} + e^{-(z + h + 2 j L)^2 /
(2\sigma_z^2)}\Big\],\$\$ the sigmas at \\x\\, \\h\\ the effective
height, \\L\\ the `mixh` and \\J\\ the `nimg` (\\J = 0\\, ground
reflection only, without a lid) (Turner 1970). `gspuff()`: with the
sigmas at the travel distance \\u t\\ and \\\sigma_x = \sigma_y\\, \$\$C
= \frac{M}{(2\pi)^{3/2} \sigma_y^2 \sigma_z} \exp\Big(-\frac{(x - u
t)^2 + y^2}{2 \sigma_y^2}\Big) V.\$\$ `advdif2d()`: explicit upwind
advection, central diffusion, forward Euler, zero boundaries. The
explicit scheme is stable when
`|u dt/dx| + |v dt/dy| + 2 (kx dt/dx^2 + ky dt/dy^2) <= 1` (the von
Neumann bound for upwind advection with forward-time centred-space
diffusion); that sum is returned as `stabn` with `stable`. A call
outside the bound is not run as given: each step is split into enough
sub-steps of a smaller `dt` to satisfy it (reported as `substeps` and
`dt`), with a warning, so the field still covers the physical time asked
for and stays bounded. The separate `cfl` and `difn` are reported for
reference; each below 1 is necessary, not sufficient. `lagrprt()`: the
random walk \$\$x\_{k+1} = x_k + u \\ \Delta t + \sqrt{2 K_x \Delta t}
\\ \xi_k, \qquad y\_{k+1} = y_k + v \\ \Delta t + \sqrt{2 K_y \Delta t}
\\ \eta_k\$\$ (Thomson 1987) with an optional counting grid. The
standard normals `xi` of step `k` (from 0) come from the splitmix64
uniform stream (Steele, Lea and Flood 2014) seeded with
`(seed * 65536 + s) mod 2147483647`, `s = 2k` for x and `2k + 1` for y,
through the normal quantile; R's own random number stream is not
touched.

The stability classes run from `"A"` (very unstable, sunny with light
wind) through `"D"` (neutral, overcast or windy) to `"F"` (stable, clear
night with light wind). Units are SI: metres, seconds, kelvin; with `q`
in g/s, `gplume()` returns g/m^3, and with `mass` in g, `gspuff()`
returns g/m^3. The plume is not defined at or upwind of the source: a
receptor with \\x \le 0\\ gets 0. The plume's `h` is the effective
height, the stack height plus the rise from `briggs()`.

Every physical input is checked: emission rates, masses, heights and
distances are non-negative, wind speed, travel time and grid steps
positive, `nimg` a whole number up to 1,000, the stack as hot as the air
or hotter (temperatures below 150 are refused as probably Celsius), and
`x0`, `y0` single numbers; a release above `mixh` warns, and so does a
receptor below ground or above the lid (the reflection terms give mirror
values there). Unknown stability classes or settings are errors. Both
grid models refuse a run above `maxwork` cell or particle updates.

## Setting and notation

Coordinates in metres with the source at the origin, the wind \\u\\
(m/s) along \\+x\\ (the grid models also take \\v\\ along \\y\\), \\z\\
the height; a receptor is \\(x, y, z)\\. \\\sigma_y(x), \sigma_z(x)\\
the crosswind and vertical standard deviations of the plume, \\h\\ the
effective release height, \\L\\ the mixing height and \\J\\ the image
pairs, \\Q\\ the emission rate (mass/s) and \\M\\ the puff mass. The
full coefficient tables are, by class A to F (rural): \\a_y\\ 0.22,
0.16, 0.11, 0.08, 0.06, 0.04; \\a_z\\ 0.20, 0.12, 0.08, 0.06, 0.03,
0.016; \\b_z\\ 0, 0, 0.0002, 0.0015, 0.0003, 0.0003; \\e_z\\ 0, 0, -1/2,
-1/2, -1, -1; (urban) \\a_y\\ 0.32, 0.32, 0.22, 0.16, 0.11, 0.11;
\\a_z\\ 0.24, 0.24, 0.20, 0.14, 0.08, 0.08; \\b_z\\ 0.001, 0.001, 0,
0.0003, 0.0015, 0.0015; \\e_z\\ 1/2, 1/2, 0, -1/2, -1/2, -1/2 (urban A
and B share a row, as E and F do). Without `dthdz`, \\d\theta/dz\\ is
0.020 K/m for class E and 0.035 for F. The grid of `advdif2d()` is
\\c\_{ij}\\, cell \\(i, j)\\ at \\x = i\\dx\\, \\y = j\\dy\\,
\\s\_{ij}\\ the source (per unit time); the walk of `lagrprt()` has
particles \\p = 1, \dots, n\\ and steps \\k = 0, \dots, K - 1\\.

## Algorithm

`pgsig()`, `briggs()`, `gplume()`, `gspuff()`: closed forms at each
distance or receptor; the vertical term adds the \\2 + 4J\\ exponentials
of the ground and lid images (with no lid, the two of the ground).
`briggs()`'s rise before \\x_f\\ is the 2/3 law capped at the final
rise, and the final rise from \\x_f\\ on. `advdif2d()`: with \\a_x =
u\\dt/dx\\, \\a_y = v\\ dt/dy\\, \\d_x = k_x dt / dx^2\\, \\d_y = k_y dt
/ dy^2\\, each step sets every interior cell to \$\$c'\_{ij} = c\_{ij} -
a_x \Delta^x\_{ij} - a_y \Delta^y\_{ij} + d_x (c\_{i+1,j} - 2c\_{ij} +
c\_{i-1,j}) + d_y (c\_{i,j+1} - 2c\_{ij} + c\_{i,j-1}) +
s\_{ij}\\dt,\$\$ \\\Delta^x\_{ij} = c\_{ij} - c\_{i-1,j}\\ when \\u \ge
0\\ and \\c\_{i+1,j} - c\_{ij}\\ otherwise (upwind; likewise in \\y\\),
and the outer ring 0. With the stability number \\S = \|a_x\| +
\|a_y\| + 2(d_x + d_y) \> 1\\ every step becomes \\\lceil S \rceil\\
sub-steps of \\dt / \lceil S \rceil\\ (then \\S \le 1\\). Cost \\O(n_x
n_y K)\\. `lagrprt()`: per step, first all \\x\\ moves then all \\y\\,
the uniforms \\U\\ of the stream clamped to \\\[\epsilon, 1 -
\epsilon\]\\, \\\epsilon = 2^{-52}\\, and \\\xi = \Phi^{-1}(U)\\; the
grid counts a particle in cell \\(\lfloor (x - x\_{min}) / w_x \rfloor,
\lfloor (y - y\_{min}) / w_y \rfloor)\\ when inside, each adding \\1 /
(n w_x w_y)\\. Cost \\O(n K)\\.

## Assumptions

The Gaussian plume and puff hold for flat open terrain, a steady uniform
wind of at least about 1 m/s, one stability class over the whole travel,
a conserved pollutant (no deposition, decay or chemistry), full
reflection at the ground and at the lid, and distances from about 100 m
to 10 km, where the Briggs fits were made; near calm, near buildings or
over hills they can be wrong by a factor of several. The puff takes
\\\sigma_x = \sigma_y\\, sigmas of the plume at the travel distance, and
the wind fixed during the travel. The grid scheme is first-order upwind:
it adds numerical diffusion of order \\u\\dx (1 - a_x) / 2\\ in \\x\\,
so a coarse grid spreads a blob faster than \\k_x\\ alone. The random
walk is exact for constant \\u, v, K\\ (its positions are Gaussian with
the advection-diffusion moments) up to the Monte Carlo error of \\n\\
particles.

## Boundary

the outermost ring of cells is held at zero (an open boundary): mass
that reaches it leaves the domain and `mass` falls accordingly. Pad `c0`
with empty cells so the plume of interest stays inside the ring.

## References

Bondy, M., Roth, S. and Sager, L. (2020). Crime is in the air: the
contemporaneous relationship between air pollution and crime. *Journal
of the Association of Environmental and Resource Economists*, 7(3),
555-585. [doi:10.1086/707127](https://doi.org/10.1086/707127)

Herrnstadt, E., Heyes, A., Muehlegger, E. and Saberian, S. (2019). Air
pollution as a cause of violent crime. Working paper (data from Los
Angeles). A different study by the same authors, with data from Chicago:
Herrnstadt, E., Heyes, A., Muehlegger, E. and Saberian, S. (2021). Air
pollution and criminal activity: microgeographic evidence from Chicago.
*American Economic Journal: Applied Economics*, 13(4), 70-100.
[doi:10.1257/app.20190091](https://doi.org/10.1257/app.20190091)

Briggs, G. A. (1973). *Diffusion Estimation for Small Emissions*. ATDL
Contribution File No. 79. Oak Ridge, TN: Atmospheric Turbulence and
Diffusion Laboratory.
[doi:10.2172/5118833](https://doi.org/10.2172/5118833)

Briggs, G. A. (1975). Plume rise predictions. In D. A. Haugen (ed.),
*Lectures on Air Pollution and Environmental Impact Analyses*, 59-111.
Boston: American Meteorological Society.

Turner, D. B. (1970). *Workbook of Atmospheric Dispersion Estimates*.
Publication AP-26. Cincinnati: US Environmental Protection Agency.

Seinfeld, J. H. and Pandis, S. N. (2016). *Atmospheric Chemistry and
Physics: From Air Pollution to Climate Change*, 3rd ed. Hoboken: Wiley.

Thomson, D. J. (1987). Criteria for the selection of stochastic models
of particle trajectories in turbulent flows. *Journal of Fluid
Mechanics*, 180, 529-556.
[doi:10.1017/S0022112087001940](https://doi.org/10.1017/S0022112087001940)

Steele, G. L., Lea, D. and Flood, C. H. (2014). Fast splittable
pseudorandom number generators. *Proceedings of the 2014 ACM
International Conference on Object Oriented Programming Systems
Languages and Applications (OOPSLA)*, 453-472.
[doi:10.1145/2660193.2660195](https://doi.org/10.1145/2660193.2660195)

## Examples

``` r
# plume widths 1 km downwind: neutral, then very stable, urban
pgsig(1000, "D")
#> $sigmay
#> [1] 76.27701
#> 
#> $sigmaz
#> [1] 37.94733
#> 
pgsig(c(500, 1000, 2000), "F", set = "urban")
#> $sigmay
#> [1]  50.20790  92.96697 163.97832
#> 
#> $sigmaz
#> [1] 30.23716 50.59644 80.00000
#> 

# rise of a hot plume, and the effective height it gives a 50 m stack
rise <- briggs(c(100, 1000), u = 4, diam = 1, exitvel = 12,
               stktmp = 420, ambtmp = 285)
rise$rise
#> [1] 18.22335 28.88281
heff <- 50 + rise$finalrise

# ground-level concentration (g/m^3) from 100 g/s along the centreline
rec <- cbind(x = c(500, 1000, 2000, 8000), y = 0, z = 0)
gplume(100, u = 4, h = heff, rcpt = rec)
#> [1] 2.120279e-05 3.168716e-04 3.826280e-04 1.051326e-04

# under a 120 m mixing lid the far receptor sees a trapped plume
gplume(100, u = 4, h = heff, rcpt = rec, mixh = 120)
#> [1] 2.120279e-05 3.172063e-04 4.073068e-04 1.738501e-04

# a 1 kg puff, 10 minutes after release, at the puff centre
gspuff(1000, u = 3, h = 10, rcpt = rbind(c(1800, 0, 0)), t = 600)
#> [1] 0.0001266794

# a small grid: a blob moved by wind and spread by diffusion
c0 <- matrix(0, 15, 15)
c0[4, 8] <- 1
f <- advdif2d(c0, u = 1, v = 0, kx = 0.5, ky = 0.5,
              dx = 1, dy = 1, dt = 0.2, nsteps = 20)
f$stable
#> [1] TRUE
round(f$mass, 3)
#> [1] 0.962

# 2,000 simulated particles, counted on a grid
p <- lagrprt(2000, x0 = 0, y0 = 0, u = 1, v = 0, kx = 1, ky = 1,
             dt = 1, nsteps = 10, seed = 1,
             grid = c(-10, 30, -20, 20, 8, 8))
c(p$meanx, p$meany)
#> [1] 10.033977334 -0.003237509

# inputs that cannot be right are refused
try(pgsig(100, "G"))
#> Error : pgsig: `stab` must be one of the Pasquill classes "A" to "F".
try(briggs(100, u = 4, diam = 1, exitvel = 12, stktmp = 155, ambtmp = 20))
#> Error : briggs: temperatures are in kelvin: stktmp 155 and ambtmp 20 look like degrees Celsius (ambient air is about 290 K).
```
