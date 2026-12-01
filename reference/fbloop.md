# Runaway feedback in predictive policing: the urn model

Simulates the feedback loop of Ensign et al. (2018): patrols are sent to
regions in proportion to the incidents discovered so far, and incidents
are discovered only where patrols go. Without correction the patrol
shares drift away from the regions' true incident rates (and with
unequal rates run away to the highest); counting each discovery with the
inverse of the probability that the region was patrolled restores shares
proportional to the true rates.

## Usage

``` r
fbloop(
  lambda,
  days = 365,
  prior = 1,
  fix = FALSE,
  nrep = 100,
  seed = NULL,
  level = 0.9
)
```

## Arguments

- lambda:

  The discovery rates of the regions: at least two numbers from 0 to 1,
  at least one above 0, named or not.

- days:

  The days simulated: a whole number from 1. Default `365`.

- prior:

  The initial urn weights: one positive number or one per region.
  Default `1`.

- fix:

  `TRUE` for the inverse-probability update. Default `FALSE`.

- nrep:

  The runs: a whole number from 1. Default `100`.

- seed:

  `NULL` to use R's generator as it stands, or one whole number (the
  caller's stream is restored).

- level:

  The coverage of the bands. Default `0.9`.

## Value

An object of class `fbloop`, a list: `share`, a data frame with one row
per day and region (`day`, `region`, `mean`, `lo`, `hi`); `tab`, one row
per region: `region`, `lambda`, `target`, `mean`, `sd`, `lo`, `hi` of
the final share; `final`, the final shares (runs by regions); `fix`,
`days`, `nrep`.

## Setting, notation and model

Regions \\r = 1, \dots, R\\ with discovery rates \\\lambda_r \in \[0,
1\]\\ (`lambda`: the chance that a patrol in region \\r\\ discovers an
incident on a day). The urn holds weights \\n_r(0)\\ (`prior`). On day
\\t = 1, \dots, T\\ (`days`) one patrol goes to region \\r\\ with
probability \\p_r(t) = n_r(t-1) / \sum_k n_k(t-1)\\; it discovers an
incident with probability \\\lambda_r\\, and a discovery adds to the
patrolled region's weight \$\$n_r(t) = n_r(t-1) + \begin{cases} 1 &
\text{fix = FALSE (the Polya urn)}, \\ 1 / p_r(t) & \text{fix = TRUE
(inverse-probability weighting)}. \end{cases}\$\$ The expected daily
addition to region \\r\\ is \\p_r \lambda_r\\ without the fix and
\\\lambda_r\\ with it, so with the fix the shares \\p_r(t)\\ tend to
\\\lambda_r / \sum_k \lambda_k\\ (`target`); without it, with equal
rates the shares converge to a random limit (that of a Pólya urn) and
with unequal rates the region of highest rate takes all the patrols
(Ensign et al. 2018).

## Output and Monte Carlo error

`nrep` independent runs. `share` gives, for each day and region, the
mean of \\p_r(t+1)\\ (the share after day \\t\\) over the runs and its
`level` percentile band over the runs (the spread of the process, not a
confidence interval); `tab` gives the final shares' mean, standard
deviation and band; the Monte Carlo standard error of a mean is its sd
over \\\sqrt{}\\`nrep`).

## Algorithm

Two uniforms per run and day from R's generator: \\O(T \cdot
\mathrm{nrep} \cdot R)\\ time, \\O(\mathrm{nrep} \cdot R)\\ memory
beyond the output.

## Assumptions

The conclusions hold under the model: one patrol a day, discoveries only
where the patrol goes, a constant chance \\\lambda_r\\ of discovery,
days independent given the urn. The simulation is exact for that model;
the limits quoted above are long-run properties of it, approached slowly
(the shares at `days` are what is reported).

## What is not done

The model has one patrol a day and no incidents reported by the public
(Ensign et al. also treat reported incidents); its corrected update here
is the inverse-probability weight, the form of their correction that
keeps every discovery (they also describe keeping a discovery with a
probability instead; its long-run shares are the same). It is a model of
the mechanism, not an estimate for a real city.

## References

Ensign, D., Friedler, S. A., Neville, S., Scheidegger, C. and
Venkatasubramanian, S. (2018). Runaway feedback loops in predictive
policing. *Proceedings of the 1st Conference on Fairness, Accountability
and Transparency*, PMLR 81, 160-171.

Lum, K. and Isaac, W. (2016). To predict and serve? *Significance*,
13(5), 14-19.
[doi:10.1111/j.1740-9713.2016.00960.x](https://doi.org/10.1111/j.1740-9713.2016.00960.x)

Barocas, S., Hardt, M. and Narayanan, A. (2023). *Fairness and Machine
Learning: Limitations and Opportunities*. MIT Press.
<https://fairmlbook.org>

## See also

[`fairsim()`](https://rootcoder007.github.io/crimlab/reference/fairsim.md).

## Examples

``` r
a <- fbloop(c(north = 0.1, south = 0.1), days = 200, nrep = 50, seed = 1)
b <- fbloop(c(north = 0.1, south = 0.1), days = 200, nrep = 50, seed = 1,
            fix = TRUE)
rbind(urn = a$tab$sd, fixed = b$tab$sd)
#>            [,1]      [,2]
#> urn   0.2723218 0.2723218
#> fixed 0.2059830 0.2059830
```
