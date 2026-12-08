# Plot styling: palettes and session options

Every plot in the package draws with base graphics and one small set of
style choices, which these functions expose. `blpal()` returns
colour-blind-safe palettes: `"okabe"` (the Okabe-Ito categorical set),
`"diverging"` (blue, grey, orange-red), `"sequential"` (light to dark
blue) and `"grey"`. `plotopt()` sets, for the session, the defaults
every plot uses: `palette`, `grid`, `cex`, `las`, `bg` and `panel`. Each
plot also takes `main`, `col` (which overrides the palette), `pal` and
`...` (passed to the base-graphics call), so one plot can change without
changing the session.

## Usage

``` r
blpal(name = "okabe", n = NULL)

plotopt(...)

yoypals()
```

## Arguments

- name:

  The palette: one of `"okabe"` (the default), `"diverging"`,
  `"sequential"` and `"grey"`.

- n:

  `NULL` (the palette's own colours) or the number of colours wanted:
  one whole number from 1 to 67108864 (2^26).

- ...:

  For `plotopt()`, named options to set (see Details). With none, the
  options in force are returned.

## Value

`blpal()`: a character vector of colours as `"#RRGGBB"` hex strings, of
length `n` (or the palette's own 8, 3, 5 or 5). The colours: `"okabe"`
`#0072B2` `#D55E00` `#009E73` `#E69F00` `#CC79A7` `#56B4E9` `#F0E442`
`#000000`; `"diverging"` `#2166AC` `#8C8C8C` `#D6604D`; `"sequential"`
`#C6DBEF` `#6BAED6` `#2171B5` `#08306B` `#041E42`; `"grey"` `#000000`
`#636363` `#969696` `#3D3D3D` `#B0B0B0`. Interpolation is linear in RGB
between consecutive anchors
([`grDevices::colorRampPalette()`](https://rdrr.io/r/grDevices/colorRamp.html)),
so `blpal("diverging", 4)` is `#2166AC` `#687F96` `#A47D77` `#D6604D`;
`n = 1` gives the first anchor. `plotopt()`: the named list of the six
options in force, invisibly when setting.

`yoypals()`: the names of the change-table palettes.

## Details

Colour never carries meaning alone: series that differ in colour differ
in line type or point shape too, so a plot reads the same in grey print.

`"okabe"` is the eight-colour set of Okabe and Ito (2008),
distinguishable under the common forms of colour-vision deficiency, in
the order blue, vermilion, bluish green, orange, reddish purple, sky
blue, yellow, black (the first colours contrast most). `"diverging"` has
three anchors (blue `#2166AC`, grey `#8C8C8C`, orange-red `#D6604D`) and
is used for changes and residuals; `"sequential"` has five blues from
light to dark, and `"grey"` five greys, black first. With `n` given,
`"okabe"` and `"grey"` repeat their colours and `"diverging"` and
`"sequential"` are interpolated.

The session options are kept in `options(crimlab.plot)`; the defaults
are `palette = "grey"`, `grid = FALSE`, `cex = 1`, `las = 1`,
`bg = "white"` and `panel = NA` (the fill of the plot region; `NA` for
none): black and grey on white, as a journal prints it. For colour,
`plotopt(palette = "okabe")`; for a tinted panel behind white grid
lines, `plotopt(grid = TRUE, panel =` `"#EEF1F6")`. Setting some options
keeps the others; an unusable value set by hand with
[`options()`](https://rdrr.io/r/base/options.html) falls back to its
default.

`yoypals()` lists the palettes of the year-over-year change tables:
`"diverging"` (orange-red for a rise judged bad, teal for one judged
good), `"safe"` (orange and blue, safe for red-green colour blindness)
and `"mono"` (black and grey).

## References

Okabe, M. and Ito, K. (2008). Color Universal Design (CUD): how to make
figures and presentations that are friendly to colorblind people. Web
page, first published 20 November 2002, last modified 24 September 2008.
<https://jfly.uni-koeln.de/color/>

## Examples

``` r
blpal("okabe", 3)
#> [1] "#0072B2" "#D55E00" "#009E73"
old <- plotopt()
plotopt(palette = "okabe", grid = TRUE)
plotopt(palette = old$palette, grid = old$grid)
plot(1:8, pch = 19, cex = 3, col = blpal())
```
