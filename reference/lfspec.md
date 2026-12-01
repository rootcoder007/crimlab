# The specification of a web map

Describes an interactive map of the points as data, for a mapping
library to draw: the tile provider, the centre (the mean longitude and
latitude), a zoom level and the points in longitude and latitude. Web
Mercator coordinates (EPSG:3857) are taken back to longitude and
latitude by the inverse of the spherical Mercator projection. Nothing is
drawn or fetched.

## Usage

``` r
lfspec(x)
```

## Arguments

- x:

  A
  [`spobj()`](https://rootcoder007.github.io/crimlab/reference/spobj.md)
  object.

## Value

A list: `provider` (`"OpenStreetMap"`), `interactive` (`TRUE`), `center`
(a numeric vector named `lon`, `lat`, in degrees), `zoom` (integer, 8)
and `points` (a numeric \\n \times 2\\ matrix with columns `lon` and
`lat`, in degrees).

## Details

Only EPSG:4326 and EPSG:3857 are accepted (any other code is an error).
For 3857, with \\R = 6378137\\ m and \\(x, y)\\ in metres, \$\$\lambda =
\frac{180}{\pi}\\\frac{x}{R}, \qquad \varphi =
\frac{180}{\pi}\left(2\arctan e^{y/R} - \frac{\pi}{2} \right)\$\$ in
degrees; 4326 coordinates are copied. The centre is the arithmetic mean
of the \\n\\ longitudes and of the \\n\\ latitudes, \\(\bar\lambda,
\bar\varphi)\\, not a geodesic centroid (points either side of the
antimeridian give a centre far from both). The zoom is always 8 and the
provider always `"OpenStreetMap"`: neither is fitted to the points.

## Setting and notation

\\(x, y)\\ planar coordinates in metres (EPSG:3857), \\R\\ the sphere's
radius, \\\lambda\\, \\\varphi\\ longitude and latitude in degrees.

## Algorithm

The closed forms above, point by point; the mean of each coordinate.

## Assumptions

Coordinates in EPSG:4326 or the spherical Web Mercator of EPSG:3857.

## See also

Other geostatistics:
[`bkrig()`](https://rootcoder007.github.io/crimlab/reference/bkrig.md),
[`crsof()`](https://rootcoder007.github.io/crimlab/reference/crsof.md),
[`krigcv()`](https://rootcoder007.github.io/crimlab/reference/krigcv.md),
[`okrge()`](https://rootcoder007.github.io/crimlab/reference/okrge.md),
[`sglmx()`](https://rootcoder007.github.io/crimlab/reference/sglmx.md),
[`smixm()`](https://rootcoder007.github.io/crimlab/reference/smixm.md),
[`spobj()`](https://rootcoder007.github.io/crimlab/reference/spobj.md),
[`spsamp()`](https://rootcoder007.github.io/crimlab/reference/spsamp.md),
[`spxy()`](https://rootcoder007.github.io/crimlab/reference/spxy.md),
[`trsurf()`](https://rootcoder007.github.io/crimlab/reference/trsurf.md),
[`vgemp()`](https://rootcoder007.github.io/crimlab/reference/vgemp.md),
[`vgfit()`](https://rootcoder007.github.io/crimlab/reference/vgfit.md)

## Examples

``` r
lfspec(spobj(data.frame(lon = c(-79.4, -79.3), lat = c(43.6, 43.7))))
#> $provider
#> [1] "OpenStreetMap"
#> 
#> $interactive
#> [1] TRUE
#> 
#> $center
#>    lon    lat 
#> -79.35  43.65 
#> 
#> $zoom
#> [1] 8
#> 
#> $points
#>        lon  lat
#> [1,] -79.4 43.6
#> [2,] -79.3 43.7
#> 
```
