# Weighted displacement quotient: did crime move next door?

Asks whether an intervention in an area pushed crime into the area
around it (displacement) or reduced it there too (a diffusion of
benefits). Counts before and after the intervention are needed for the
treated area `a`, a buffer `b` around it and a control area `c` that
neither can reach (see
[`bufas()`](https://rootcoder007.github.io/crimlab/reference/bufas.md)
for drawing them). With subscripts 0 before and 1 after, the measures of
Bowers and Johnson (2003), as Guerette (2009, Appendix B, equations 1 to
4) states them:

## Usage

``` r
wdqx(a, b, c)
```

## Arguments

- a, b, c:

  The counts before and after in the treated area, the buffer and the
  control: two numbers from 0 each, before first; those of `c` positive.

## Value

A named numeric vector: `sm`, `bdm`, `wdq`, `ge`, `ne`, `ea`, `eb` and
`tne`.

## Details

\$\$\mathrm{sm} = \frac{a_1}{c_1} - \frac{a_0}{c_0}, \qquad \mathrm{bdm}
= \frac{b_1}{c_1} - \frac{b_0}{c_0}, \qquad \mathrm{wdq} =
\frac{\mathrm{bdm}}{\mathrm{sm}},\$\$ \$\$\mathrm{ge} = a_0 - a_1,
\qquad \mathrm{ne} = \frac{a_0}{c_0} - \frac{a_1}{c_1}, \qquad
\mathrm{tne} = \left(\frac{a_0 c_1}{c_0} - a_1\right) + \left(\frac{b_0
c_1}{c_0} - b_1\right).\$\$

- `sm`, the success measure, is the change in the treated area relative
  to the control; negative when the intervention worked;

- `bdm`, the buffer displacement measure, is positive when crime rose in
  the buffer (displacement), negative when it fell (diffusion);

- `wdq`, the weighted displacement quotient: with `sm` negative, `wdq`
  above 0 is a diffusion of benefits, below 0 displacement, and below -1
  displacement larger than the gain in the treated area;

- `ge`, the gross effect, is the fall in the treated area, and `ne`, the
  net effect (that is \\-\mathrm{sm}\\), the fall relative to the
  control;

- `tne`, the total net effect, is the crimes prevented in the treated
  area and the buffer together (positive when crime was prevented), with
  \\\mathrm{ea} = a_0 c_1 / c_0\\ and \\\mathrm{eb} = b_0 c_1 / c_0\\
  the counts expected after had both areas followed the control. `ge`
  and `tne` count crimes, so they need counts, not rates.

The quotient means little when `sm` is close to 0 (`NA` at exactly 0) or
the counts are small; the control must be like the other two areas in
trend, and far enough not to be reached by either. Guerette's worked
example (Appendix D: the treated area 207 before and 110 after, the
buffer 178 and 157, the control 308 and 318) gives `ge` 97, `ne` 0.326
and `tne` 130.5, as printed there; the guide prints the quotient as
0.411, which its own formula and counts do not give (they give 0.258).
The measures carry no interval or test: with small counts a change of a
few crimes moves them a long way.

Errors: `a`, `b` or `c` not two finite numbers from 0; a count of 0 in
the control.

**Notation.** Counts \\a_0, a_1\\ (treated), \\b_0, b_1\\ (buffer) and
\\c_0, c_1\\ (control) before and after; \\\mathrm{ea} = a_0 c_1 /
c_0\\.

**Algorithm.** Closed form.

**Assumptions.** The control's change is what the treated area and
buffer would have seen without the intervention, and neither is reached
by the other's effects except as measured; no sampling variation is
modelled.

## References

Bowers, K. J. and Johnson, S. D. (2003). Measuring the geographical
displacement and diffusion of benefit effects of crime prevention
activity. *Journal of Quantitative Criminology*, 19(3), 275-301.
[doi:10.1023/A:1024909009240](https://doi.org/10.1023/A%3A1024909009240)

Guerette, R. T. (2009). *Analyzing Crime Displacement and Diffusion*.
Problem-Oriented Guides for Police, Problem-Solving Tools Series No. 10.
Office of Community Oriented Policing Services, U.S. Department of
Justice, Washington, DC. ISBN 1-932582-93-2.

## Examples

``` r
# burglaries: treated 100 -> 60, buffer 50 -> 40, control 200 -> 180
wdqx(a = c(100, 60), b = c(50, 40), c = c(200, 180))
#>          sm         bdm         wdq          ge          ne          ea 
#> -0.16666667 -0.02777778  0.16666667 40.00000000  0.16666667 90.00000000 
#>          eb         tne 
#> 45.00000000 35.00000000 
# Guerette (2009), Appendix D
wdqx(a = c(207, 110), b = c(178, 157), c = c(308, 318))
#>           sm          bdm          wdq           ge           ne           ea 
#>  -0.32616597  -0.08421139   0.25818569  97.00000000   0.32616597 213.72077922 
#>           eb          tne 
#> 183.77922078 130.50000000 
```
