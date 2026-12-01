# Outcome test

The stop rate and the hit rate of a group searched whenever the chance
of guilt exceeds a threshold. Hit rates compare averages, not
thresholds: two groups held to the same threshold can show different hit
rates, and a group held to a lower threshold can show the higher one
(infra-marginality). See `proof("outtst")`.

## Usage

``` r
outtst(q, t, w = NULL)
```

## Arguments

- q:

  The chances of guilt in the group: numbers in the interval 0 to 1.

- t:

  The search threshold: one number.

- w:

  `NULL` for equal weights, or one non-negative weight per element of
  `q` with a positive total; when both are named with unique names, `w`
  is matched to `q` by name.

## Value

A named numeric vector: `stop` (the weighted share searched) and `hit`
(the weighted mean chance of guilt among them; `NaN` when nobody is
searched).

## Details

With chances of guilt \\q_i\\, weights \\w_i\\ and threshold \\t\\,
\\\mathrm{stop} = \sum_i w_i 1(q_i \> t) / \sum_i w_i\\ and
\\\mathrm{hit} = \sum_i w_i q_i 1(q_i \> t) / \sum_i w_i 1(q_i \> t)\\.

The outcome test and the threshold test are rows 7 and 8 of the summary
of tests in Barocas, Hardt and Narayanan (2023, Table 7.1), which notes
infra-marginality as the limit of the first.

## Setting and notation

Members \\i\\ of one group with chance of guilt \\q_i\\, weight \\w_i\\
(1 by default), threshold \\t\\.

## Algorithm

Weighted sums over \\q_i \> t\\; closed form (`hit` is `NaN` when nobody
is searched).

## Assumptions

Officers search exactly when the chance of guilt exceeds \\t\\ and the
chances are known: the function shows what follows from that model, it
estimates nothing.

## References

Ayres, I. (2002). Outcome tests of racial disparities in police
practices. *Justice Research and Policy*, 4(1-2), 131-142.
[doi:10.3818/JRP.4.1.2002.131](https://doi.org/10.3818/JRP.4.1.2002.131)

Simoiu, C., Corbett-Davies, S. and Goel, S. (2017). The problem of
infra-marginality in outcome tests for discrimination. *The Annals of
Applied Statistics*, 11(3), 1193-1216.
[doi:10.1214/17-AOAS1058](https://doi.org/10.1214/17-AOAS1058)

Barocas, S., Hardt, M. and Narayanan, A. (2023). *Fairness and Machine
Learning: Limitations and Opportunities*. MIT Press.
<https://fairmlbook.org>

## Examples

``` r
outtst(q = c(0.1, 0.5, 0.9), t = 0.3)
#>      stop       hit 
#> 0.6666667 0.7000000 
```
