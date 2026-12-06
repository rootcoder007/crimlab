# A map as one self-contained HTML file

Renders the specification from
[`lfspec()`](https://rootcoder007.github.io/crimlab/reference/lfspec.md)
as inline SVG with inline script. The file opens offline, fits the
points to the window, pans by dragging, zooms on the wheel or with the
buttons, and shows each point's coordinates on hover.

## Usage

``` r
svgmap(spec, file = NULL, title = "Crime points", radius = 4)
```

## Arguments

- spec:

  A specification from
  [`lfspec()`](https://rootcoder007.github.io/crimlab/reference/lfspec.md).

- file:

  Where to write. `NULL` returns the HTML as a character string instead,
  which is what the example uses.

- title:

  The page title.

- radius:

  Radius of each point in pixels.

## Value

The path written, invisibly, or the HTML when `file` is `NULL`.

## Examples

``` r
s <- lfspec(spobj(data.frame(lon = c(-0.13, -0.12),
  lat = c(51.50, 51.51))))
substr(svgmap(s), 1, 15)
#> [1] "<!DOCTYPE html>"
```
