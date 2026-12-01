# Register, remove and write presets of the operations functions in code

`opsreg()` registers a named preset for this R session: the values it
sets for one of
[`srfac()`](https://rootcoder007.github.io/crimlab/reference/srfac.md),
[`ptstaf()`](https://rootcoder007.github.io/crimlab/reference/ptstaf.md),
[`erlstf()`](https://rootcoder007.github.io/crimlab/reference/erlstf.md)
or
[`rotcov()`](https://rootcoder007.github.io/crimlab/reference/rotcov.md),
used afterwards by name (`pre = "name"`) exactly as a preset of a file;
`opsdel()` removes one; `opswr()` writes the session's presets to a file
of the layout
[`opspre()`](https://rootcoder007.github.io/crimlab/reference/opspre.md)
reads, so that a team can share them (`pfile =`, the option
`crimlab.opsfile` or the environment variable `CRIMLAB_OPSFILE`). The
values are checked as a file's rows are (see
[`opspre()`](https://rootcoder007.github.io/crimlab/reference/opspre.md)).
A session preset with the name of a shipped or file preset takes its
place, with a message. Nothing is written outside the file named, and
the registry lives only in the package's session state.

## Usage

``` r
opsreg(name, generic, ..., note = "", source = "")

opsdel(name)

opswr(file)
```

## Arguments

- name:

  The name of the preset: one word.

- generic:

  The function it is for: `"srfac"`, `"ptstaf"`, `"erlstf"` or
  `"rotcov"`.

- ...:

  The values, named by argument (`runs = c(2, 2, 3, 2, 2, 3)`,
  `len = 12`).

- note, source:

  Free text kept with the preset (one line each).

- file:

  The file to write.

## Value

`opsreg()` and `opsdel()`: the session's presets as
[`opspre()`](https://rootcoder007.github.io/crimlab/reference/opspre.md)
lists them, invisibly; `opswr()`: the file, invisibly.

## Details

The same preset can be given four ways with the same result: by its
values in the call (the arguments themselves, or `pre =` a named list of
them); for one call by `presets =` (a named list of such lists) and
`pre =` its name; registered by `opsreg()`; or in a file. In the command
line and the other languages, `pre` takes the name or the object of
values, `presets` an object of named objects and `pfile` a file (Python
keeps a registry of its own, `crimlab.opsreg()`, passed on as
`presets`).

Errors: `name` not one word; `generic` not one of the four; no values,
or a value the generic does not take or that is not numbers (or a word
where the argument takes text); `runs` not an even count of whole
positive numbers; for `opsdel()`, a name that is not registered; for
`opswr()`, nothing registered.

## See also

[`opspre()`](https://rootcoder007.github.io/crimlab/reference/opspre.md)
to list every preset with its values and sources.

## Examples

``` r
opsreg("our223", "rotcov", runs = c(2, 2, 3, 2, 2, 3), len = 12,
       start = 7, note = "the 14-day rotation", source = "our roster")
rotcov(pre = "our223")$wkh
#> [1] 42
f <- opswr(tempfile(fileext = ".tsv"))
rotcov(pre = "our223", pfile = f)$wkh
#> [1] 42
opsdel("our223")
```
