# Collider bias of arrest data

Two causes of arrest with prevalences `a` and `e`, independent in the
population, and a background cause of prevalence \\b_g\\ (`bg`); a
person is arrested when any is present. Among arrestees the two causes
are no longer independent: with \\c\_{11} \propto a e\\, \\c\_{10}
\propto a (1 - e)\\, \\c\_{01} \propto (1 - a) e\\ and \\c\_{00} \propto
(1 - a)(1 - e) \\ b_g\\, their odds ratio \\c\_{11} c\_{00} / (c\_{10}
c\_{01})\\ is exactly \\b_g\\, below 1 whenever \\b_g \< 1\\, and the
negative association grows as arrests for other reasons become rare.
Studying arrestees alone manufactures it (Hernan and Robins, Fine Point
8.2).

## Usage

``` r
colarr(a, e, bg)
```

## Arguments

- a, e:

  The prevalences of the two causes: numbers strictly between 0 and 1,
  one per scenario or one for all.

- bg:

  The prevalence of the background cause: numbers from 0 to 1, one per
  scenario or one for all.

## Value

A data frame with one row per scenario: `a`, `e`, `bg`, `or` the odds
ratio among arrestees, `lor` its log, and the shares of arrestees with
both causes (`c11`), `a` only (`c10`), `e` only (`c01`) and neither
(`c00`).

## Details

For the collider (Berkson) bias that selection on a common effect
creates, see Barocas, Hardt and Narayanan (2023, ch. 5).

## Setting and notation

\\a, e, b_g\\ as above; \\c\_{jk}\\ the share of arrestees with cause
one \\j\\ and cause two \\k\\, normalised to sum to 1.

## Algorithm

Closed forms per pair of prevalences.

## Assumptions

Independent causes in the population and arrest as the deterministic OR
of the causes; any arrest model in which the causes add to the chance of
arrest gives the same sign of association among arrestees.

## References

Hernan, M. A. and Robins, J. M. (2020). *Causal Inference: What If*.
Boca Raton: Chapman and Hall/CRC. <https://miguelhernan.org/whatifbook>

Barocas, S., Hardt, M. and Narayanan, A. (2023). *Fairness and Machine
Learning: Limitations and Opportunities*. MIT Press.
<https://fairmlbook.org>

## Examples

``` r
colarr(a = 0.3, e = 0.2, bg = c(0.5, 0.1, 0.01))
#>     a   e   bg   or        lor        c11       c10       c01        c00
#> 1 0.3 0.2 0.50 0.50 -0.6931472 0.08333333 0.3333333 0.1944444 0.38888889
#> 2 0.3 0.2 0.10 0.10 -2.3025851 0.12096774 0.4838710 0.2822581 0.11290323
#> 3 0.3 0.2 0.01 0.01 -4.6051702 0.13464991 0.5385996 0.3141831 0.01256732
```
