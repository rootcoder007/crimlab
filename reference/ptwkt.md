# Points from longitude and latitude

Turns coordinate columns into WKT point geometry. Vectorised, so it goes
straight into a data frame:

## Usage

``` r
ptwkt(lon, lat, crs = NULL)
```

## Arguments

- lon:

  Longitude, numeric.

- lat:

  Latitude, numeric, the same length as `lon`.

- crs:

  Optional EPSG code recorded as an attribute on the result.

## Value

A character vector of WKT `POINT` strings, `NA` where a coordinate is
missing.

## Details

    d$geometry <- ptwkt(d$longitude, d$latitude)

A row with a missing coordinate gives `NA` rather than a point at an
origin that does not exist. The numbers are written in plain decimal,
never in exponent form, at the shortest precision that reads back as the
same number, and each coordinate is written on its own, so a latitude of
40.8 stays 40.8 beside a 40.81 rather than being padded to a common
width.

## Examples

``` r
ptwkt(c(1, 2), c(3, 4))
#> [1] "POINT (1 3)" "POINT (2 4)"
ptwkt(c(1, NA), c(3, 4))
#> [1] "POINT (1 3)" NA           
```
