# Concentration of a substance in plasma over time

The concentration in plasma that the one-compartment model with
first-order absorption and elimination gives after one or more doses: an
estimate of the average course of a drug in the body, for reading a
toxicology report against a timeline or a study's dosing against its
measurements. It is not a measurement. The parameters are population
averages, people differ widely around them (half-lives and volumes by a
factor of two or more between healthy adults in the studies below), and
the result is not a basis for a finding about one person without a
toxicologist.

## Usage

``` r
pkconc(
  t,
  dose,
  weight = NULL,
  sub = NULL,
  route = c("oral", "iv"),
  f = NULL,
  vd = NULL,
  tabs = NULL,
  thalf = NULL,
  tdose = 0,
  thr = NULL,
  unit = c("kg", "lb")
)
```

## Arguments

- t:

  The times at which the concentration is wanted, in hours from the
  first dose's clock: numbers from 0.

- dose:

  The amount of each dose (any unit of mass): one, or one per time of
  `tdose`.

- weight:

  The body weight, in `unit`: one positive number; needed when the
  volume is per kilogram.

- sub:

  `NULL` or a substance of the table: `"psilocin"`, `"lsd"`, `"mdma"` or
  `"ketamine"`.

- route:

  `"oral"` (first-order absorption, the default) or `"iv"` (a bolus).

- f:

  The bioavailability: one number above 0 and at most 1; not used for
  `"iv"`. `NULL` takes it from the table of `sub`.

- vd:

  The volume of distribution, litres per kilogram; `NULL` takes it (or
  the table's total volume) from the table of `sub`.

- tabs:

  The absorption half-life, hours (`"oral"`); `NULL` takes it from the
  table of `sub`.

- thalf:

  The elimination half-life, hours; `NULL` takes it from the table of
  `sub`.

- tdose:

  The times of the doses, hours: numbers from 0. Default 0, one dose at
  the start.

- thr:

  `NULL` or a concentration (unit of `dose` per litre) whose crossing on
  the way down is wanted.

- unit:

  `"kg"` (the default) or `"lb"`: the unit of `weight`.

## Value

A list: `conc`, a data frame of `t` and `conc`; `tmax` and `cmax`, the
peak; `auc`, the area under the curve to infinity (unit of `dose` times
hours per litre); `tbelow` (`NA` without `thr`); and `par`, a one-row
data frame of the parameters used (`sub`, `route`, `f`, `vol` in litres,
`tabs`, `thalf`).

## Details

After a dose \\D\\ taken at time \\\tau\\ by mouth (`route = "oral"`),
with bioavailability \\F\\, volume of distribution \\V\\ (litres),
absorption rate \\k_a = \ln 2 / t\_{1/2,a}\\ and elimination rate \\k_e
= \ln 2 / t\_{1/2}\\, the concentration at \\s = t - \tau \ge 0\\ is
Bateman's function \$\$C(t) = \frac{F D k_a}{V (k_a - k_e)} (e^{-k_e
s} - e^{-k_a s}),\$\$ or \\F D k_e s e^{-k_e s} / V\\ when \\k_a =
k_e\\; after an intravenous bolus (`"iv"`) it is \\D e^{-k_e s} / V\\
(Gibaldi and Perrier 1982). Doses add (superposition). \\V\\ is `vd`
times the body weight, or the total volume of the table when it gives
one. The area under the curve to infinity is \\\sum F D / (V k_e)\\. The
peak is the highest concentration after a dose (found by bisection on
the derivative between each dose and the single-dose peak time \\\ln(k_a
/ k_e) / (k_a - k_e)\\ after it). `tbelow` is the time at which the
concentration, falling after the last dose's single-dose peak time,
reaches `thr`; `NA` when it is below `thr` there already (it may have
crossed `thr` earlier: read `conc`).

**Setting and notation.** Doses \\D_j\\ at times \\\tau_j\\, \\j = 1,
\dots, J\\ (`dose`, `tdose`); \\F\\ = `f` (1 for `"iv"`), \\V\\ the
volume in litres, \\k_a\\, \\k_e\\ per hour as above, all fixed (not
estimated). By superposition \$\$C(t) = \sum\_{j: \tau_j \le t} c(t -
\tau_j; D_j),\$\$ \\c(s; D)\\ the single-dose curve above, computed as
\\\frac{F D k_a}{V} e^{-k_e s} \frac{-\mathrm{expm1}(-(k_a -
k_e)s)}{k_a - k_e}\\ so that close rates do not cancel. The single-dose
peak time is \\t^\* = \log(k_a / k_e) / (k_a - k_e)\\ (\\1 / k_e\\ when
\\k_a = k_e\\; 0 for `"iv"`); a weight in pounds is multiplied by
0.45359237.

**Algorithm.** The peak: in each window from \\\tau_j\\ to
\\\min(\tau_j + t^\*, \tau\_{j+1})\\, 100 bisections on the sign of
\\C'(t)\\ when it is positive at the start and negative at the end, else
the window's two ends are candidates; `tmax`, `cmax` are the candidate
of highest concentration (the first at a tie). `tbelow`: from \\a =
\tau_J + t^\*\\ the step \\h\\ = `thalf` doubles until \\C(a + h) \< \\
`thr`, then 100 bisections between \\a\\ and \\a + h\\. Both are
accurate to rounding (100 halvings).

**Assumptions.** Linear one-compartment kinetics with first-order
absorption and elimination, constant over time and the same for every
dose; a second compartment, saturable metabolism (MDMA), metabolites and
between-person variation are not modelled, so the result is the curve of
the average parameters, with no interval.

The concentration is in the unit of `dose` per litre: a dose in mg gives
mg/L (= \\\mu\\g/mL), in \\\mu\\g gives \\\mu\\g/L (= ng/mL).

`sub` fills, from published averages, the parameters not given; a value
the sources below do not give is not filled, and the function asks for
it. Oral studies estimate the apparent volume \\V/F\\; the table pairs
it with \\F = 1\\, which gives the same curve.

- `"psilocin"` (the active form, after oral psilocybin; give the dose of
  psilocin, or of psilocybin with `f` for its conversion): \\t\_{1/2}\\
  1.8 h, the unconjugated psilocin after 25 mg of psilocybin (Becker et
  al. 2022, table 2; 1.8, 1.4 and 1.8 h after 15, 25 and 30 mg in Holze
  et al. 2023; Brown et al. 2017 reported 3 h). `f`, `vd` and `tabs`:
  not given there.

- `"lsd"`: \\t\_{1/2}\\ 2.6 h, \\V/F\\ 46 L in all (not per kg; the
  subjects weighed 68 kg on average) and \\k_a\\ 1.4 per hour, so
  \\t\_{1/2,a} = \ln 2 / 1.4\\ h: the geometric means of the
  one-compartment fit after 100 \\\mu\\g by mouth (Dolder et al. 2017,
  table 1).

- `"mdma"`: \\t\_{1/2}\\ 6.9 h and \\V/F\\ 5.5 L/kg after 1.0 mg/kg by
  mouth (Kolbrich et al. 2008, tables 2-3); `tabs`: not given (the
  analysis had no compartments). MDMA's kinetics are not linear: the
  concentration rises more than in proportion to the dose (de la Torre
  et al. 2000), which this model does not follow.

- `"ketamine"`: \\t\_{1/2}\\ 186 min, the terminal half-life of a
  two-compartment fit, and \\F\\ 0.17 by mouth (0.93 by intramuscular
  injection) (Clements, Nimmo and Grant 1982); `vd` and `tabs`: not
  given in that abstract.

Errors: `t`, `dose` or `tdose` not finite numbers (from 0; `dose`
positive), or `dose` neither one value nor one per time of `tdose`;
`weight`, `vd`, `tabs`, `thalf` or `thr` not one positive number, `f`
not one number above 0 and at most 1; a parameter neither given nor in
the table; `weight` missing where the volume is per kilogram; `sub`,
`route` or `unit` not one of the choices.

## References

Gibaldi, M. and Perrier, D. (1982). *Pharmacokinetics*, 2nd ed. Marcel
Dekker. ISBN 0-8247-1042-8.

Becker, A. M., Holze, F., Grandinetti, T., Klaiber, A., Toedtli, V. E.,
Kolaczynska, K. E., Duthaler, U., Varghese, N., Eckert, A., Grünblatt,
E. and Liechti, M. E. (2022). Acute effects of psilocybin after
escitalopram or placebo pretreatment in a randomized, double-blind,
placebo-controlled, crossover study in healthy subjects. *Clinical
Pharmacology & Therapeutics*, 111(4), 886-895.
[doi:10.1002/cpt.2487](https://doi.org/10.1002/cpt.2487)

Holze, F., Becker, A. M., Kolaczynska, K. E., Duthaler, U. and Liechti,
M. E. (2023). Pharmacokinetics and pharmacodynamics of oral psilocybin
administration in healthy participants. *Clinical Pharmacology &
Therapeutics*, 113(4), 822-831.
[doi:10.1002/cpt.2821](https://doi.org/10.1002/cpt.2821)

Brown, R. T., Nicholas, C. R., Cozzi, N. V., Gassman, M. C., Cooper, K.
M., Muller, D., Thomas, C. D., Hetzel, S. J., Henriquez, K. M., Ribaudo,
A. S. and Hutson, P. R. (2017). Pharmacokinetics of escalating doses of
oral psilocybin in healthy adults. *Clinical Pharmacokinetics*, 56(12),
1543-1554.
[doi:10.1007/s40262-017-0540-6](https://doi.org/10.1007/s40262-017-0540-6)

Dolder, P. C., Schmid, Y., Steuer, A. E., Kraemer, T., Rentsch, K. M.,
Hammann, F. and Liechti, M. E. (2017). Pharmacokinetics and
pharmacodynamics of lysergic acid diethylamide in healthy subjects.
*Clinical Pharmacokinetics*, 56(10), 1219-1230.
[doi:10.1007/s40262-017-0513-9](https://doi.org/10.1007/s40262-017-0513-9)

Kolbrich, E. A., Goodwin, R. S., Gorelick, D. A., Hayes, R. J., Stein,
E. A. and Huestis, M. A. (2008). Plasma pharmacokinetics of
3,4-methylenedioxymethamphetamine after controlled oral administration
to young adults. *Therapeutic Drug Monitoring*, 30(3), 320-332.
[doi:10.1097/FTD.0b013e3181684fa0](https://doi.org/10.1097/FTD.0b013e3181684fa0)

de la Torre, R., Farré, M., Ortuño, J., Mas, M., Brenneisen, R., Roset,
P. N., Segura, J. and Camí, J. (2000). Non-linear pharmacokinetics of
MDMA ('ecstasy') in humans. *British Journal of Clinical Pharmacology*,
49(2), 104-109.
[doi:10.1046/j.1365-2125.2000.00121.x](https://doi.org/10.1046/j.1365-2125.2000.00121.x)

Clements, J. A., Nimmo, W. S. and Grant, I. S. (1982). Bioavailability,
pharmacokinetics, and analgesic activity of ketamine in humans. *Journal
of Pharmaceutical Sciences*, 71(5), 539-542.
[doi:10.1002/jps.2600710516](https://doi.org/10.1002/jps.2600710516)

## See also

[`psydose()`](https://rootcoder007.github.io/crimlab/reference/psydose.md)
for the doses of the studies;
[`ebac()`](https://rootcoder007.github.io/crimlab/reference/ebac.md) for
blood alcohol.

## Examples

``` r
# 100 micrograms of LSD by mouth: micrograms per litre (ng/mL)
p <- pkconc(0:12, 100, sub = "lsd", thr = 0.5)
p$cmax
#> [1] 1.471708
p$tbelow
#> [1] 6.302184
# MDMA, 1 mg/kg for 70 kg, a second half dose after 2 hours; the
# absorption half-life is not in the table, so it is given
pkconc(c(1, 2, 3, 6), c(70, 35), weight = 70, sub = "mdma", tabs = 0.5,
       tdose = c(0, 2))$conc
#>   t      conc
#> 1 1 0.1282821
#> 2 2 0.1480921
#> 3 3 0.2060968
#> 4 6 0.1724341
# an intravenous bolus of 10 mg, every parameter given
pkconc(0:4, 10, weight = 80, route = "iv", vd = 3, thalf = 3)$auc
#> [1] 0.1803369
try(pkconc(1, 25, sub = "psilocin"))
#> Error : pkconc: `f` is not in the table for "psilocin": give it.
```
