# Render a change table to HTML or PDF

`yoyhtml()` writes one self-contained HTML page (every style inlined,
nothing fetched, so the file renders the same years later): the table, a
card per series with its change over the span
([`yoysmry()`](https://rootcoder007.github.io/crimlab/reference/yoysmry.md))
and the notes. `yoypdf()` writes a PDF of the table, paginated when it
does not fit, with the standard Helvetica font and no other program:
crimlab writes the file itself.

## Usage

``` r
yoyhtml(
  x,
  file = NULL,
  title = "Year-over-year change",
  sub = "",
  pal = "diverging",
  better = "neutral",
  digits = 1L,
  bars = TRUE,
  intv = TRUE,
  notes = NULL,
  lag = 1
)

yoypdf(
  x,
  file = NULL,
  title = "Year-over-year change",
  sub = "",
  pal = "diverging",
  better = "neutral",
  digits = 1L,
  intv = TRUE,
  notes = NULL,
  width = 11,
  height = 8.5,
  lag = 1
)
```

## Arguments

- x:

  A change table
  ([`yoypx()`](https://rootcoder007.github.io/crimlab/reference/yoypx.md)).

- file:

  The file path, or `NULL` (the default) for the document itself,
  returned as one string (as the command line writes it). A name with no
  suffix is given the format's own (`.html`, `.pdf`).

- title:

  The heading (and the page title); one string, default
  `"Year-over-year change"`.

- sub:

  The line under the heading; one string, default `""`.

- pal:

  The palette: `"diverging"` (default), `"safe"` or `"mono"`.

- better:

  Which direction is better: `"neutral"` (default), `"higher"` or
  `"lower"`.

- digits:

  The decimals of the change shown, 0 to 15 (default 1).

- bars:

  `TRUE` (default) draws a bar under each change, proportional to its
  size.

- intv:

  `TRUE` (default) shows the interval column of a count table.

- notes:

  `NULL` (default), or footnotes, a character vector.

- lag:

  The periods per step of the table, for the summary and the note on the
  first periods (default 1).

- width, height:

  The PDF page in inches, each from 2 to 200 (default 11 by 8.5, US
  Letter landscape).

## Value

The path written (one string, with its suffix), invisibly; with
`file = NULL` the document, one string. The file is UTF-8 HTML, or a PDF
with ASCII text; an existing file is overwritten.

## Details

Colour encodes the direction of an improvement, not the sign of the
change: with `better = "lower"` (fewer assaults, fewer days in
segregation) a rise is drawn in the colour for worse, with `"higher"` (a
completion rate) in the colour for better, and with `"neutral"` (the
default) every change in the neutral colour. The palette `"safe"` (blue
and orange) stays apart in the common forms of colour blindness;
`"mono"` is for print. The first period of each series has nothing to
compare with; one note under the table says so for all the series. The
PDF holds ASCII only: dashes and arrows become `-` and `+`, other
characters their transliteration
([`toascii()`](https://rootcoder007.github.io/crimlab/reference/toascii.md)).

What is drawn: one row per row of `x` with the columns of
[`yoymd()`](https://rootcoder007.github.io/crimlab/reference/yoycsv.md)
(group, period or `perlbl`, value, previous, change, the change in
percent or points with an arrow up, down or a dash for none, the
interval when `intv` and the table has one, the note). The change of row
\\i\\, \\c_i\\ (`pctchg`, or `ppchg` when the table has it), is coloured
`good`, `bad` or `flat` by `better` (with `"lower"`, \\c_i \< 0\\ is
good and \\c_i \> 0\\ bad; reversed for `"higher"`; missing and zero
changes flat), and with `bars` its bar is \\\min(100, 100 \|c_i\| /
\max_j \|c_j\|)\\ percent of the cell wide (the largest change in the
table fills it). The cards give, per series, the
[`yoysmry()`](https://rootcoder007.github.io/crimlab/reference/yoysmry.md)
row: first and last period and value, `totalpct` and `cagrpct`.

## See also

[`yoywr()`](https://rootcoder007.github.io/crimlab/reference/yoywr.md),
[`yoycsv()`](https://rootcoder007.github.io/crimlab/reference/yoycsv.md).

## Examples

``` r
# simulated police-reported counts by offence and year, any agency
d <- data.frame(year = rep(2021:2023, 2),
                offence = rep(c("Assault", "Robbery"), each = 3),
                n = c(812, 845, 790, 120, 131, 98))
y <- yoypx(d$n, d$year, d$offence)
f <- tempfile(fileext = ".html")
yoyhtml(y, f, title = "Reported offences (simulated)", better = "lower")
g <- tempfile(fileext = ".pdf")
yoypdf(y, g, title = "Reported offences (simulated)")
# simulated days in segregation by fiscal year
s <- yoylbl(yoypx(c(4100, 3900, 4400), 2021:2023), fylbl)
yoyhtml(s, f, title = "Days in segregation (simulated)", better = "lower")
unlink(c(f, g))
```
