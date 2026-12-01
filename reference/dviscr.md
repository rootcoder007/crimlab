# Screen unidentified remains against relatives' reference profiles

For disaster victim identification, missing-person work or familial
searching: every profile of `rem` (remains, or a crime-scene profile) is
compared with every reference profile, each reference standing in a
stated relationship to the person sought (the person's own sample, a
parent, a full or half sibling, a cousin), and the pairs are ranked by
the kinship index of that relationship against no relationship (Weir
2020, sections 12.2.2.3 and 12.3; Brenner and Weir 2003). Each index is
that of
[`kinidx()`](https://rootcoder007.github.io/crimlab/reference/kinidx.md)
at the markers both profiles have.

## Usage

``` r
dviscr(rem, refs, freq, rel)
```

## Arguments

- rem:

  The profiles to identify: a data frame with columns `id`, `locus`,
  `a1` and `a2`.

- refs:

  The reference profiles, same form.

- freq:

  The allele frequencies: a data frame with columns `locus`, `allele`
  and `freq`; every allele of `rem` must be listed.

- rel:

  The relationship of each reference to the person sought: `"self"`,
  `"parent"`, `"sibling"`, `"half"` or `"cousin"`, as a character vector
  named by the ids of `refs`, or one value for all.

## Value

A data frame, one row per pair, by decreasing index (ties by `rem`, then
`ref`, in byte order): `rem`, `ref`, `rel`, `nloc`, `log10lr`, `lr` and
`nfp`.

Errors: profiles not in that form; an unknown relationship or a
reference without one; an allele of `rem` not in `freq`.

## Setting and notation

For remains profile \\G_2\\ and reference \\G_1\\ whose relationship to
the person sought has identity-by-descent probabilities \\(k_0, k_1,
k_2)\\: (0, 0, 1) for `"self"`, (0, 1, 0) `"parent"` (or child), (1/4,
1/2, 1/4) `"sibling"`, (1/2, 1/2, 0) `"half"` (half sibling,
grandparent, uncle) and (3/4, 1/4, 0) `"cousin"`.

## Estimator

At a marker, with \\P(G_2)\\ the product-rule probability of \\G_2\\,
\$\$\mathrm{KI} = k_0 + k_1 \frac{\tfrac12 \sum\_{x \in G_1}
q_x(G_2)}{P(G_2)} + k_2 \frac{1\\G_2 = G_1\\}{P(G_2)},\$\$ the sum over
the two alleles of \\G_1\\, with \\q_x(G_2)\\ the chance that a person
given \\x\\ by descent and another allele at random has \\G_2\\: \\p_x\\
if \\G_2 = xx\\, \\p_y\\ if \\G_2 = xy\\, 0 if \\G_2\\ lacks \\x\\. The
pair's index is the product over the markers typed in both; `nloc`
counts them.

## Error rates

For any relationship the index is a likelihood ratio, so its mean over
unrelated pairs is 1 and, by Markov's inequality, an unrelated pair
reaches an index \\t\\ with chance at most \\\min(1, 1/t)\\ (a chance is
at most 1): among \\N\\ unrelated pairs at most \\\min(N, N/t)\\ are
expected at or above \\t\\. `nfp` gives that bound for each pair's index
(\\N\\ the number of pairs screened, an upper bound on the unrelated
ones), so an index below 1 gives \\N\\.

## Algorithm

For every pair of a remains profile and a reference: the markers typed
in both, the marker index above from `freq` (an allele absent from
`freq` is refused), their product, and `nfp` \\= \min(N, N / KI)\\; the
pairs sorted by index, largest first (ties by `rem`, then `ref`).
\\O(n\_{rem}\\ n\_{ref}\\ L)\\ for \\L\\ markers.

## Assumptions and limits

Unrelated founders, Hardy-Weinberg and independent markers, no mutation
(one inconsistent marker gives an index of 0 for parent and self), no
coancestry, and frequencies from the relevant population. A pair is
compared at the markers both profiles have, so pairs with fewer markers
carry less weight. A high index is a lead, not an identification.

## References

Weir, B. S. (2020). Kinship. In Banks, D., Kafadar, K., Kaye, D. H. and
Tackett, M. (eds.), *Handbook of Forensic Statistics*, chapter 12,
sections 12.2.2.3 and 12.3. Chapman and Hall/CRC, Boca Raton.
[doi:10.1201/9780367527709-12](https://doi.org/10.1201/9780367527709-12)

Brenner, C. H. and Weir, B. S. (2003). Issues and strategies in the DNA
identification of World Trade Center victims. *Theoretical Population
Biology*, 63(3), 173-178.
[doi:10.1016/S0040-5809(03)00008-X](https://doi.org/10.1016/S0040-5809%2803%2900008-X)

## See also

[`kinidx()`](https://rootcoder007.github.io/crimlab/reference/kinidx.md),
[`pedlr()`](https://rootcoder007.github.io/crimlab/reference/pedlr.md).

## Examples

``` r
freq <- data.frame(locus = rep(c("L", "M"), each = 3),
                   allele = c("a", "b", "c", "x", "y", "z"),
                   freq = c(0.1, 0.3, 0.6, 0.2, 0.3, 0.5))
rem <- data.frame(id = rep(c("R1", "R2"), each = 2), locus = c("L", "M"),
                  a1 = c("a", "x", "b", "z"), a2 = c("b", "y", "c", "z"))
refs <- data.frame(id = rep(c("F1", "F2"), each = 2), locus = c("L", "M"),
                   a1 = c("a", "x", "c", "y"), a2 = c("c", "x", "c", "z"))
dviscr(rem, refs, freq, rel = c(F1 = "parent", F2 = "sibling"))
#>   rem ref     rel nloc    log10lr        lr  nfp
#> 1  R1  F1  parent    2  0.7958800 6.2500000 0.64
#> 2  R2  F2 sibling    2 -0.3010300 0.5000000 4.00
#> 3  R1  F2 sibling    2 -0.7781513 0.1666667 4.00
#> 4  R2  F1  parent    2       -Inf 0.0000000 4.00
```
