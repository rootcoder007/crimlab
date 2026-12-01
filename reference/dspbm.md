# Benchmark decomposition of a disparity

Splits each group's disparity in force per resident, against a reference
group, into a disparity in contact per resident times a disparity in
force per contact. The split is a product, never a sum. See
`proof("dspbm")`.

## Usage

``` r
dspbm(pop, contact, force, ref = 1)
```

## Arguments

- pop:

  Residents by group: positive numbers, as a numeric vector, a 1-d
  table, a list of single numbers or a one-row data frame.

- contact:

  Police contacts by group: positive numbers, in the forms of `pop`;
  named inputs are matched to `pop` by name, unnamed ones by position
  (only names protect against a mismatch).

- force:

  Uses of force by group: positive numbers, in the forms of `pop`,
  matched by name.

- ref:

  The reference group, by name (matched exactly, case included; a factor
  by its label) or by position in `pop` as given. Default `1`.

## Value

A data frame with one row per group, in the order of `pop`: `group`,
`ref` (`TRUE` for the reference group), `cd` (contact per resident),
`fd` (force per contact) and `rd` (force per resident), each against the
reference group, with `rd = cd * fd`.

## Details

With population \\P_g\\, contacts \\C_g\\ and uses of force \\F_g\\ of
group \\g\\, against the reference \\r\\, \$\$\underbrace{\frac{F_g /
P_g}{F_r / P_r}}\_{rd} = \underbrace{\frac{C_g / P_g}{C_r / P_r}}\_{cd}
\times \underbrace{\frac{F_g / C_g}{F_r / C_r}}\_{fd}.\$\$ Which
benchmark (residents, contacts) is right is a question the arithmetic
does not settle.

## Setting and notation

Groups \\g\\, reference \\r\\, \\P_g, C_g, F_g\\ as above.

## Algorithm

Three ratios per group, each against the reference; the product identity
holds exactly. Closed forms.

## Assumptions

The contact benchmark is itself the outcome of policing: a disparity in
contacts may be the disparity of interest, so the force-per-contact
ratio can understate it.

## Examples

``` r
dspbm(pop = c(a = 9000, b = 1000), contact = c(a = 900, b = 300),
      force = c(a = 9, b = 6))
#>   group   ref cd fd rd
#> 1     a  TRUE  1  1  1
#> 2     b FALSE  3  2  6
```
