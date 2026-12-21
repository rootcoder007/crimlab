# Changelog

## crimlab 0.1.1

- [`ingjdx()`](https://rootcoder007.github.io/crimlab/reference/ingjdx.md)
  reads a spectrum in JCAMP-DX, the format infrared, Raman, mass,
  ultraviolet and NMR instruments export: plain numbers and the packed
  forms PAC, SQZ, DIF and DUP, pairs and peak tables, and the pages of
  an NTUPLES record. It makes the checks the format carries (the count
  of the points, the repeated ordinate, the abscissa of each line) and
  refuses a file that fails one. On the format’s published test files it
  gives the values of the readJDX package (`dev/jdxref.R`).
- [`ingcsv()`](https://rootcoder007.github.io/crimlab/reference/ingcsv.md)
  reads a delimited table from a file with the reader of
  [`odtab()`](https://rootcoder007.github.io/crimlab/reference/odtab.md).
  A table read by either, or a spectrum, carries the SHA-256 of the
  bytes it came from as the attribute `"prov"`.
- [`custkey()`](https://rootcoder007.github.io/crimlab/reference/custkey.md),
  [`custseal()`](https://rootcoder007.github.io/crimlab/reference/custkey.md),
  [`custchk()`](https://rootcoder007.github.io/crimlab/reference/custkey.md)
  and
  [`custrep()`](https://rootcoder007.github.io/crimlab/reference/custkey.md)
  seal the folder of a case with a signature, check it and write the
  check as a page. The package noqtis signs or, where it is not
  installed, rmoriebricklayer.
- [`dtamet()`](https://rootcoder007.github.io/crimlab/reference/dtamet.md)
  gives an interval for each likelihood ratio (`lrposlo`, `lrposhi`,
  `lrneglo`, `lrneghi`).
  [`?dtamet`](https://rootcoder007.github.io/crimlab/reference/dtamet.md)
  says how far they fall short of their level with few studies.
- [`erltr()`](https://rootcoder007.github.io/crimlab/reference/erltr.md)
  and
  [`erlmap()`](https://rootcoder007.github.io/crimlab/reference/erlmap.md)
  refuse `days`, and
  [`erlmap()`](https://rootcoder007.github.io/crimlab/reference/erlmap.md)
  refuses `np`, past the solver’s integer range before conversion, in R
  and every binding.
- An empty name for a missing panel column is refused by the JSON path,
  as R already does, instead of reaching an out-of-range lookup.
- [`odtab()`](https://rootcoder007.github.io/crimlab/reference/odtab.md)
  keeps its POSIX cache folder open while a verified table is read or
  written, so replacing its name cannot redirect that work, and caches
  the exact bytes whose SHA-256 it checked. Windows retains the previous
  path-based handling.

## crimlab 0.1.0

- Arguments that were required in 0.0.1 are optional (calls that give
  them work as before):
  [`dwnexp()`](https://rootcoder007.github.io/crimlab/reference/dwnexp.md)
  takes `sper = NULL` by default, one period labelled 1, for sources
  observed in a single period;
  [`yoyhtml()`](https://rootcoder007.github.io/crimlab/reference/yoyhtml.md)
  takes `file = NULL` by default and returns the document as one string,
  as the command line writes it, and so does
  [`yoypdf()`](https://rootcoder007.github.io/crimlab/reference/yoyhtml.md)
  with its `file = NULL` default.

- [`lftab()`](https://rootcoder007.github.io/crimlab/reference/lftab.md)
  reads a published duration table of conditional probabilities: `q`,
  the share of the cases entering each band that end in it, in place of
  `events` (now `NULL` by default), gives the survival, the hazard and
  the median, without standard errors.

- An argument of the wrong kind (an environment, a function, `NULL`) or
  a count past any use (`1e308`) in an otherwise valid call is refused
  in the function’s own words in
  [`polval()`](https://rootcoder007.github.io/crimlab/reference/polval.md),
  [`rernkr()`](https://rootcoder007.github.io/crimlab/reference/rernkr.md),
  [`jdgdm()`](https://rootcoder007.github.io/crimlab/reference/jdgdm.md),
  [`tfarim()`](https://rootcoder007.github.io/crimlab/reference/tfarim.md),
  [`cfrst()`](https://rootcoder007.github.io/crimlab/reference/cfrst.md),
  [`blproj()`](https://rootcoder007.github.io/crimlab/reference/blproj.md)
  and
  [`abcbf()`](https://rootcoder007.github.io/crimlab/reference/abcbf.md),
  and
  [`hlmfit()`](https://rootcoder007.github.io/crimlab/reference/hlmfit.md)
  with an infinite covariate says the value is not finite (it named the
  column as a combination of the others), as the other model fits now do
  too.

- A size argument past what one object can hold is refused in the
  function’s words before anything is made: `lckbox(n = )` alone, the
  horizons `h` of
  [`crstn()`](https://rootcoder007.github.io/crimlab/reference/crstn.md),
  [`crwalk()`](https://rootcoder007.github.io/crimlab/reference/crwalk.md),
  [`fcroll()`](https://rootcoder007.github.io/crimlab/reference/fcroll.md)
  and
  [`etsfit()`](https://rootcoder007.github.io/crimlab/reference/etsfit.md)
  (at most 2^26), where R’s “cannot allocate vector” came back, or the
  memory was taken; a table too large for the memory in any function
  that returns one is refused in its name.

- A time limit that expires while
  [`optbs()`](https://rootcoder007.github.io/crimlab/reference/optbs.md),
  [`cxsim()`](https://rootcoder007.github.io/crimlab/reference/cxsim.md),
  [`exprspplr()`](https://rootcoder007.github.io/crimlab/reference/exprspplr.md),
  [`cfair()`](https://rootcoder007.github.io/crimlab/reference/cfair.md),
  the bootstraps of
  [`gelbd()`](https://rootcoder007.github.io/crimlab/reference/gelbd.md)
  and
  [`medpth()`](https://rootcoder007.github.io/crimlab/reference/medpth.md),
  or
  [`odtab()`](https://rootcoder007.github.io/crimlab/reference/odtab.md)’s
  retries run a step that may fail is raised as the error it is; it used
  to count as one failed resample (or one failed try), and the call ran
  on to the end with a changed answer.

- Long computations reach R, Python and the host’s time limit about five
  times a second however their work is counted:
  [`qntreg()`](https://rootcoder007.github.io/crimlab/reference/qntreg.md)’s
  bootstrap and
  [`dstfit()`](https://rootcoder007.github.io/crimlab/reference/dstfit.md),
  [`anomin()`](https://rootcoder007.github.io/crimlab/reference/anomin.md),
  [`vrfmrg()`](https://rootcoder007.github.io/crimlab/reference/vrfmrg.md),
  [`cntmix()`](https://rootcoder007.github.io/crimlab/reference/cntmix.md)
  and
  [`cxvol()`](https://rootcoder007.github.io/crimlab/reference/cxvol.md)
  answered Ctrl-C or
  [`setTimeLimit()`](https://rdrr.io/r/base/setTimeLimit.html) seconds
  late, and
  [`nordet()`](https://rootcoder007.github.io/crimlab/reference/nordet.md),
  [`pinpl()`](https://rootcoder007.github.io/crimlab/reference/pinpl.md),
  [`erltr()`](https://rootcoder007.github.io/crimlab/reference/erltr.md),
  [`erlcyc()`](https://rootcoder007.github.io/crimlab/reference/erlcyc.md)
  with huge rates, the label checks of
  [`fairsim()`](https://rootcoder007.github.io/crimlab/reference/fairsim.md)
  and
  [`tpdmc()`](https://rootcoder007.github.io/crimlab/reference/tpdmc.md)
  (now O(n log n)), and the bootstraps and simulations of the Python
  functions (`qntreg(se = "boot")` and the other functions that resample
  through the JSON runner) did not answer at all.

- [`odtab()`](https://rootcoder007.github.io/crimlab/reference/odtab.md)
  bounds the memory of a table by its gzip file (256 times the file, at
  least 256 MiB, at most 2 GiB), whatever the manifest lists: a gzip
  bomb without `rows`, with many, or of one endless line or quote took
  gigabytes (8.6 GB from 1 MB). A wide honest table, or one with a long
  text cell, is no longer refused for its bytes a row, and running out
  of memory is reported under `odtab`’s name.

- [`odtab()`](https://rootcoder007.github.io/crimlab/reference/odtab.md)
  and the other downloads read a slow server in small pieces, so Ctrl-C
  and [`setTimeLimit()`](https://rdrr.io/r/base/setTimeLimit.html) stop
  them within moments, and stop a server that sends under 1 kB a second
  after the first minute; a server that sent a byte every 50 ms held the
  session for minutes. Python’s downloads check their deadline between
  reads of what has come.

- The Go package computes the same bits as R and the command line on
  arm64 without `CGO_CXXFLAGS` (its kernels are compiled without fused
  multiply-add by a pragma, since cgo refuses the flag).

- A time limit set with
  [`setTimeLimit()`](https://rdrr.io/r/base/setTimeLimit.html) (as
  `R.utils::withTimeout()`, `callr` and Shiny set one) that expires
  inside a long computation is now R’s ordinary error, which
  `tryCatch(error = )` catches, and the computation stops at once; it
  used to end a script as an interrupt. Ctrl-C stops every long
  computation in R, Python and the command line, the command line also
  when started in the background.

- [`odtab()`](https://rootcoder007.github.io/crimlab/reference/odtab.md)
  reads a table as it is inflated, and holds each column as its values:
  memory of the order of the table, not of a gzip bomb or of an object
  per cell, in R and on the command line.

- [`ctabx()`](https://rootcoder007.github.io/crimlab/reference/ctabx.md)
  and
  [`cramerv()`](https://rootcoder007.github.io/crimlab/reference/cramerv.md)
  give the same phi, V and contingency coefficient whatever the unit of
  the counts (1e-200 or 1e300); only a table whose expected counts are
  themselves out of range is refused, and Cramer’s V gets no interval
  where the noncentral interval would not hold it.

- Fits on a covariate with a large origin and its interaction with a
  dummy (a timestamp times a treatment) fit as
  [`glm()`](https://rdrr.io/r/stats/glm.html) does:
  [`lgtreg()`](https://rootcoder007.github.io/crimlab/reference/lgtreg.md),
  [`nbreg()`](https://rootcoder007.github.io/crimlab/reference/nbreg.md),
  [`svyglr()`](https://rootcoder007.github.io/crimlab/reference/svyglr.md),
  [`fepnl()`](https://rootcoder007.github.io/crimlab/reference/fepnl.md),
  [`cmpreg()`](https://rootcoder007.github.io/crimlab/reference/cmpreg.md),
  [`zicnt()`](https://rootcoder007.github.io/crimlab/reference/zicnt.md),
  [`nstlgt()`](https://rootcoder007.github.io/crimlab/reference/nstlgt.md);
  [`qntreg()`](https://rootcoder007.github.io/crimlab/reference/qntreg.md)
  with weights fits shifted covariates, and refuses the `se = "nid"`
  errors where the sandwich is singular, as `quantreg` does.

- [`erlstf()`](https://rootcoder007.github.io/crimlab/reference/erlstf.md)
  refuses a load whose staffing cannot be counted, and
  [`ediv()`](https://rootcoder007.github.io/crimlab/reference/ediv.md) a
  series of more than 20000 rows, in words.

- [`xpimp()`](https://rootcoder007.github.io/crimlab/reference/xpimp.md)
  takes `loss = "ce"`, the classification error at 1/2 for a 0/1 outcome
  (Berk 2019, sec. 5.5.2), and `by`, an importance for each group from
  the same shuffles (`byimp`, `bybase`); `xppdp(scale = "clogit")`
  averages the centred logit of a two-class probability, logit(p) / 2.

- `crimlab update` installs the newest release in place of the running
  copy, the way that copy came: Homebrew is upgraded with
  `brew upgrade crimlab`, a system package, Nix, Snap, winget or Scoop
  copy is left to its manager (named), and a copy that `install.sh` or
  `install.ps1` put in `PREFIX/bin` is replaced by the release’s own
  installer. That installer is taken from GitHub, or from the copy at
  `https://crimlab.dev/rel` when GitHub cannot be reached, and runs only
  once it matches the release’s `SHA256SUMS` and, on Unix, `SHA256SUMS`
  matches its SSH signature. `crimlab --update` still only says whether
  there is a newer release.

- [`svgmap()`](https://rootcoder007.github.io/crimlab/reference/svgmap.md)
  draws the map that
  [`lfspec()`](https://rootcoder007.github.io/crimlab/reference/lfspec.md)
  describes as one self-contained HTML file: inline SVG, inline script,
  no tile request and no library. It fits the points to the window,
  pans, zooms and shows coordinates on hover, and opens on a machine
  with no network at all.

- [`hlmfit()`](https://rootcoder007.github.io/crimlab/reference/hlmfit.md)
  fits a random intercept by restricted or maximum likelihood. Crime
  counts cluster in forces, in neighbourhoods and in respondents, and
  ignoring that understates the error of a group-level effect. The
  variance components are profiled onto one ratio, so the likelihood is
  maximised directly; it reproduces `lme4` on the sleep study to 1e-7.

- A model kept as JSON
  ([`lrmdl()`](https://rootcoder007.github.io/crimlab/reference/lrprd.md),
  [`frmdl()`](https://rootcoder007.github.io/crimlab/reference/rfprd.md))
  and the numbers of an option preset read back to the last bit on every
  platform, Windows on arm64 included, where the C library and R could
  read a 17-digit number one bit off.

- The notice of a newer release is on in an interactive session, as pip
  does: attaching (R) or importing (Python) says in one line when a
  newer release exists, asking the release page at most once a day.
  Scripts, checks and tests never ask. `options(crimlab.update = FALSE)`
  or `CRIMLAB_NO_UPDATE_CHECK=1` turns it off.

- crimlab is now licensed under GPL version 3 or later
  (GPL-3.0-or-later); releases up to 0.0.4 remain under Apache-2.0 WITH
  LLVM-exception.

- Scaling from three papers:
  [`smacf()`](https://rootcoder007.github.io/crimlab/reference/smacf.md)
  fits Minkowski distances for p above 2 and the dominance metric, with
  the distance smoothing, the bound update and the relaxed update of
  Groenen, Heiser and Meulman (1999), and
  [`smxsrf()`](https://rootcoder007.github.io/crimlab/reference/smxsrf.md),
  [`smxcrv()`](https://rootcoder007.github.io/crimlab/reference/smxcrv.md),
  [`smxsim()`](https://rootcoder007.github.io/crimlab/reference/smxsim.md),
  [`smxcmp()`](https://rootcoder007.github.io/crimlab/reference/smxcmp.md)
  reproduce its surfaces, curves, simulations and comparisons;
  [`shpfit()`](https://rootcoder007.github.io/crimlab/reference/shpfit.md)
  fits circles, ellipses, squares, rectangles and rhombi to points (Van
  Deun and Groenen 2005), with
  [`shpsrf()`](https://rootcoder007.github.io/crimlab/reference/shpsrf.md),
  [`shpnr()`](https://rootcoder007.github.io/crimlab/reference/shpnr.md)
  and
  [`shpsim()`](https://rootcoder007.github.io/crimlab/reference/shpsim.md);
  [`losord()`](https://rootcoder007.github.io/crimlab/reference/losord.md)
  and
  [`losgeo()`](https://rootcoder007.github.io/crimlab/reference/losgeo.md)
  order object pairs by the line of sight of Rabinowitz (1976), and
  [`lossim()`](https://rootcoder007.github.io/crimlab/reference/lossim.md)
  and
  [`losjnt()`](https://rootcoder007.github.io/crimlab/reference/losjnt.md)
  give his simulation and joint space; the tables of Groenen, Heiser and
  Meulman come from
  [`smxsim()`](https://rootcoder007.github.io/crimlab/reference/smxsim.md)
  and
  [`smxcmp()`](https://rootcoder007.github.io/crimlab/reference/smxcmp.md);
  `smxcmp(methods = "tunnel")` runs the tunnelling method of Groenen and
  Heiser (1996) as published (iterative majorization of the tunnelling
  function, Minkowski 1 \<= p \<= 2, pole width n/4, stop at the first
  failed step), and
  [`smxtnl()`](https://rootcoder007.github.io/crimlab/reference/smxtnl.md),
  [`smxtau()`](https://rootcoder007.github.io/crimlab/reference/smxtau.md),
  [`smxtun()`](https://rootcoder007.github.io/crimlab/reference/smxtun.md),
  [`smxloc()`](https://rootcoder007.github.io/crimlab/reference/smxloc.md),
  [`smxlsm()`](https://rootcoder007.github.io/crimlab/reference/smxlsm.md)
  and
  [`smxgrv()`](https://rootcoder007.github.io/crimlab/reference/smxgrv.md)
  give the paper’s figures and tables;
  [`srf3d()`](https://rootcoder007.github.io/crimlab/reference/srf3d.md)
  draws their perspective surfaces in R, on the command line (`plotsvg`,
  `plotpng`) and in Python; `patidx(mu = )` allows one mutation at an
  inconsistent trio locus.

- [`abcbf()`](https://rootcoder007.github.io/crimlab/reference/abcbf.md)
  and
  [`optbs()`](https://rootcoder007.github.io/crimlab/reference/optbs.md)
  call the user’s functions apart from the calling code, so an error or
  an interrupt in them no longer jumps over the C++ core: on Windows the
  R process died without a message at the first such error. The
  condition is raised again unchanged once the core has stopped; a
  restart established outside the call can no longer be reached from
  inside the user’s function (an error naming the restart).

- Corrections that change results from 0.0.4.
  [`indscl()`](https://rootcoder007.github.io/crimlab/reference/indscl.md)
  now fits Carroll and Chang’s INDSCAL as they fit it, by CANDECOMP
  alternating least squares on the double-centred scalar products, and
  returns the strain, the loss of each sweep and a convergence flag; the
  old scheme could diverge.
  [`smunf()`](https://rootcoder007.github.io/crimlab/reference/smunf.md)
  takes true SMACOF steps (the Moore-Penrose inverse of V, not a
  diagonal), so its stress never rises, and accepts missing cells.
  [`mlsmu()`](https://rootcoder007.github.io/crimlab/reference/mlsmu.md)
  alternates majorisation steps for respondents and stimuli against the
  stress it reports, no longer centres the two sets apart, and accepts
  missing cells.
  [`anchv()`](https://rootcoder007.github.io/crimlab/reference/anchv.md)
  returns the nonparametric C of King et al. (2004) with ties and order
  violations as intervals (`cs`, `ce`), in place of a count of sorted
  thresholds.
  [`optcls()`](https://rootcoder007.github.io/crimlab/reference/optcls.md)
  leaves votes without a cutting direction out of each legislator’s
  mean.
  [`bkrig()`](https://rootcoder007.github.io/crimlab/reference/bkrig.md)
  discretises a box at the centres of equal cells (the midpoint rule),
  not on a grid that includes its edges.
  [`dkfig()`](https://rootcoder007.github.io/crimlab/reference/dkfig.md)
  gives no bounds, with a warning, where the recorded rate exceeds what
  the survey allows, instead of a point.
  [`smacf()`](https://rootcoder007.github.io/crimlab/reference/smacf.md),
  [`nmdsf()`](https://rootcoder007.github.io/crimlab/reference/nmdsf.md),
  [`smunf()`](https://rootcoder007.github.io/crimlab/reference/smunf.md)
  and
  [`mlsmu()`](https://rootcoder007.github.io/crimlab/reference/mlsmu.md)
  report `conv = TRUE` for a stop by the criterion at the last allowed
  step.
  [`missgrid()`](https://rootcoder007.github.io/crimlab/reference/missgrid.md)
  draws a block with any missing cell (shade ceiling(4 m / k)); before,
  a block with at most one eighth missing was blank.
  [`rgnmapalt()`](https://rootcoder007.github.io/crimlab/reference/rgnmapalt.md)
  names a unit whose region is missing instead of a row of NA.
  [`srchfig()`](https://rootcoder007.github.io/crimlab/reference/srchfig.md):
  figure 5-9 is an approximation, and every `yours` line runs (22 called
  plot methods that do not exist).

- Small counts and missing outcomes.
  [`smlci()`](https://rootcoder007.github.io/crimlab/reference/smlci.md)
  gives intervals for small counts: for a proportion Wilson’s, Clopper
  and Pearson’s exact, Agresti and Coull’s, the Jeffreys and the mid-p
  interval; for a count or a rate per exposure Garwood’s exact interval
  and Byar’s approximation. The exact ones cover at least as often as
  the level says; the others come near it.
  [`mnarsn()`](https://rootcoder007.github.io/crimlab/reference/mnarsn.md)
  asks how far outcomes lost to follow-up would have to differ from
  those observed before a mean, or a difference between two arms,
  changes its conclusion: the delta adjustment of a pattern-mixture
  model over a grid of shifts, the tipping points at which the interval
  reaches the null, and the worst-case bounds of Manski when the outcome
  has known limits.

- More estimators of a treatment effect from given scores, beside
  [`cbatt()`](https://rootcoder007.github.io/crimlab/reference/cbatt.md)
  and
  [`dmlx()`](https://rootcoder007.github.io/crimlab/reference/dmlx.md).
  [`hjkipw()`](https://rootcoder007.github.io/crimlab/reference/hjkipw.md)
  gives the Horvitz-Thompson and the Hajek weighting estimates side by
  side, with influence-function standard errors.
  [`aipwx()`](https://rootcoder007.github.io/crimlab/reference/aipwx.md)
  is augmented inverse probability weighting without cross-fitting, from
  nuisances given or fitted on the whole sample.
  [`psmtch()`](https://rootcoder007.github.io/crimlab/reference/psmtch.md)
  matches each treated unit to its nearest controls on the logit of the
  score, with replacement and an optional caliper, with the standard
  error of Abadie and Imbens.

- Negative binomial regression.
  [`nbreg()`](https://rootcoder007.github.io/crimlab/reference/nbreg.md)
  fits the NB2 model of a count on covariates, with an exposure: every
  coefficient with its rate ratio, the dispersion, and the
  likelihood-ratio test against Poisson;
  [`cntreg()`](https://rootcoder007.github.io/crimlab/reference/cntreg.md)
  stays the function for rate ratios between groups.

- Sampling designs, a state-space smoother, splines and the disparity
  between judges, in every language.
  [`strsmp()`](https://rootcoder007.github.io/crimlab/reference/strsmp.md)
  shares a sample among strata (in proportion, by Neyman’s rule, at
  least cost, or equally, with a minimum per stratum) and draws it from
  a seed;
  [`clssmp()`](https://rootcoder007.github.io/crimlab/reference/clssmp.md)
  draws clusters with equal chance or in proportion to size, then units
  within them, and gives the design effect of an intracluster
  correlation. Both return the weights and finite-population corrections
  that
  [`svymx()`](https://rootcoder007.github.io/crimlab/reference/svymx.md)
  takes, and a seed gives the same rows in R and on the command line.
  [`kalfl()`](https://rootcoder007.github.io/crimlab/reference/kalfl.md)
  filters and smooths a series by the local level or local linear trend
  model, gaps allowed, from the exact diffuse start of Durbin and
  Koopman (2012, chapter 5) (`init = "approx"` takes a large finite
  start variance instead), with the variances given or estimated by
  maximising the diffuse likelihood, and forecasts with intervals.
  [`splfit()`](https://rootcoder007.github.io/crimlab/reference/splfit.md)
  fits a natural cubic spline, or a P-spline smoothed by generalised
  cross-validation, with pointwise intervals.
  [`jdgdsp()`](https://rootcoder007.github.io/crimlab/reference/jdgdsp.md)
  measures how far judges who receive cases as if at random differ in a
  decision: rates with intervals, the Cochran-Mantel-Haenszel and
  permutation tests within strata, the spread net of the noise of
  caseloads, shrunken rates, and whether the gap between two groups of
  defendants differs across judges.

- Experiments and trials, in every language.
  [`rndtst()`](https://rootcoder007.github.io/crimlab/reference/rndtst.md)
  is the randomisation test of a completely randomised, paired or
  blocked experiment, exact when the assignments are few and drawn
  otherwise, with the interval for a constant effect that the test gives
  when inverted.
  [`ltnsq()`](https://rootcoder007.github.io/crimlab/reference/ltnsq.md)
  builds randomised Latin and Graeco-Latin squares and analyses one,
  with Tukey’s intervals.
  [`fct2k()`](https://rootcoder007.github.io/crimlab/reference/fct2k.md)
  builds two-level factorials and their fractions, with the defining
  relation, aliases and resolution, and estimates the effects, by
  Lenth’s pseudo standard error when there are no replicates.
  [`blndix()`](https://rootcoder007.github.io/crimlab/reference/blndix.md)
  gives James’ and Bang’s blinding indices of a blinded trial.
  [`rctanc()`](https://rootcoder007.github.io/crimlab/reference/rctanc.md)
  adjusts a trial’s effect for baseline covariates by Lin’s regression
  with HC2 errors, and gives the risk difference by standardisation.
  [`pkconc()`](https://rootcoder007.github.io/crimlab/reference/pkconc.md)
  follows the concentration of a substance in plasma by the
  one-compartment model, with published parameters for psilocin, LSD,
  MDMA and ketamine where the sources give them;
  [`psydose()`](https://rootcoder007.github.io/crimlab/reference/psydose.md)
  lists the doses of psilocybin and LSD in published studies, with
  conversions.

- Tests of transactions, in every language.
  [`nigtst()`](https://rootcoder007.github.io/crimlab/reference/nigtst.md)
  adds to the Benford screens of
  [`bnft()`](https://rootcoder007.github.io/crimlab/reference/bdig.md)
  Nigrini’s summation, last-two digits and number duplication tests and
  the conformity labels of the mean absolute deviation for the first,
  second and first-two digits.
  [`rsfac()`](https://rootcoder007.github.io/crimlab/reference/rsfac.md)
  gives the relative size factor of the largest amount of each vendor,
  payee or employee.
  [`rndnum()`](https://rootcoder007.github.io/crimlab/reference/rndnum.md)
  counts round amounts against a smooth spread and amounts just under an
  approval or reporting limit, with the density test of
  [`rddens()`](https://rootcoder007.github.io/crimlab/reference/rddens.md)
  at the limit.
  [`ssdup()`](https://rootcoder007.github.io/crimlab/reference/ssdup.md)
  finds the same-same-same and same-same-different duplicate payments.
  Each is a screen that says which records to read, not a finding.

- The FBI’s crime data.
  [`fbiget()`](https://rootcoder007.github.io/crimlab/reference/fbiget.md)
  asks the interface of the Crime Data Explorer for monthly counts and
  rates of the nation, a state or an agency (offenses and clearances,
  arrests, hate crime, NIBRS offenses, expanded homicide and property
  data, police employees, the agencies of a state), with a free
  api.data.gov key read from `FBI_API_KEY` and sent only as a header.
  [`fbiblk()`](https://rootcoder007.github.io/crimlab/reference/fbiblk.md)
  lists the bulk files of the Explorer (the NIBRS file of each state and
  year, the master files of the Summary Reporting System, hate crime and
  LEOKA), read from the Explorer at every call, downloads them with
  their SHA-256, and points to the research-ready copies at NACJD and
  openICPSR.
  [`nibjn()`](https://rootcoder007.github.io/crimlab/reference/nibjn.md)
  joins the segments of a NIBRS file at the incident, the offense or the
  victim, with the names of the offenses and counts of the rows left
  unmatched. When a download fails,
  [`fbiget()`](https://rootcoder007.github.io/crimlab/reference/fbiget.md)
  and
  [`fbiblk()`](https://rootcoder007.github.io/crimlab/reference/fbiblk.md)
  give a message and an invisible `NULL`, as the other functions that
  read from the internet do.

- Panels of people and the victimisation survey.
  [`wdlng()`](https://rootcoder007.github.io/crimlab/reference/wdlng.md)
  turns a panel released wide (`DESTROY_CY14`, `ASSAULT_CY15`, … as in
  the recidivism file of the NLSY97, ICPSR 34562) into one row per
  person and period, and back, reading the ICPSR labelled codes as
  numbers.
  [`crcar()`](https://rootcoder007.github.io/crimlab/reference/crcar.md)
  gives the criminal career of each person (onset, frequency, career
  length, gaps, desistance by a stated rule that says what the end of
  observation allows) and of the population (participation, frequency
  and the age-crime curve by period, the share of offences of the most
  active).
  [`gbtrj()`](https://rootcoder007.github.io/crimlab/reference/gbtrj.md)
  fits the group-based trajectory model (Poisson, zero-inflated Poisson,
  logit, censored normal) by a deterministic EM, with BIC, average
  posterior probabilities, odds of correct classification and entropy
  for choosing the number of groups.

- The National Crime Victimization Survey as BJS’s guides and its
  evaluation of direct variance estimation estimate it.
  [`ncvjn()`](https://rootcoder007.github.io/crimlab/reference/ncvjn.md)
  joins the household, person and incident files on their keys with the
  series count of BJS.
  [`ncvrt()`](https://rootcoder007.github.io/crimlab/reference/ncvrt.md)
  gives victimisation rates per 1,000 persons or households, or the
  number of victimisations (`est`), by year and domain, with Taylor
  standard errors on the pseudo-strata (`V2117`) and first-stage units
  (`V2118`), as BJS’s guide to direct variance estimation sets out;
  pools years, with the strata of the Year Groups so that years of one
  group are correlated (`pool`, `ygrp`, the years from 2016 on one
  further group by default); gives standard errors by balanced repeated
  replication with Fay’s coefficient or by the stratified delete-one
  jackknife, which takes the strata of three first-stage units of the
  files from 2017 on (`var`, `fay`); returns the estimated population
  `N`; gives the estimate of a year without design variables (2016, part
  of 1993) alone, with a warning; flags by a bound on the relative
  standard error (`cvmax`, 30 as the evaluation recommends, 50 for the
  rule of the bulletins); and gives the log-transform interval, which
  stays above 0, by default (`ci = "log"`; `ci = "wald"` gives the
  symmetric interval).
  [`ncvpc()`](https://rootcoder007.github.io/crimlab/reference/ncvpc.md)
  gives the percentage of victimisations with a characteristic, with the
  logit interval and the flag on the relative standard error of its log;
  every code of the characteristic in one call (`val = NULL`); with the
  victimisations without a code in the denominator, as in the bulletins,
  or left out, as in the guide’s worked examples (`na`); a percentage of
  0 is marked (`zero`), not flagged.
  [`ncvdf()`](https://rootcoder007.github.io/crimlab/reference/ncvdf.md)
  tests the difference between two years, two poolings or two groups,
  with the covariance the design gives them, for rates, totals,
  prevalences, incidents and percentages (`est = "pc"`), by
  linearisation or the jackknife.
  [`ncvgvf()`](https://rootcoder007.github.io/crimlab/reference/ncvgvf.md)
  gives standard errors, intervals and tests from the published
  generalised variance functions, single-year or pooled.
  [`ncvplt()`](https://rootcoder007.github.io/crimlab/reference/ncvplt.md)
  draws the trend figure of the bulletins and the evaluation’s
  comparison of two methods against the line of equality.

- `ncvrt(est = "prev")` gives the prevalence, the percentage and number
  of persons or households victimised at least once in the year, by the
  one-victimization adjustment method BJS uses from 2023 on
  (`prev = "ovam"`), the person or household weight of its reports
  before (`"old"`) or the one-interview adjustment method (`"oiam"`,
  with the time in sample `tis`); `ncvdf(est = "prev")` tests two
  prevalences.

- `ncvrt(est = "incident")` and `ncvdf(est = "incident")` count
  incidents with the incident weight, and `ncvpc(est = "incident")`
  gives percentages of incidents.

- [`ncvgvf()`](https://rootcoder007.github.io/crimlab/reference/ncvgvf.md)
  holds the published GVF parameters of 1993 to 2014 and the 2-year
  correlations of 1993 to 2015: `year`, `set` and `crime` look them up,
  and `table = TRUE` returns them.

- [`ncvst()`](https://rootcoder007.github.io/crimlab/reference/ncvst.md)
  gives NCVS rates, annual average totals and percentages for states or
  any other area of the user’s file, pooled over years, as BJS’s
  state-level analysis guide computes them, with its evaluation criteria
  (coverage, response rates and relative bias of critical subdomains
  from the counts given, sample size, relative standard error,
  outliers), a verdict and the mitigation its table 3 recommends, and
  its tests between areas and over overlapping periods.

- Ordered outcomes as the risk-score literature reports them.
  [`acatlg()`](https://rootcoder007.github.io/crimlab/reference/acatlg.md)
  fits the adjacent-category logit, with slopes free by threshold or
  held equal (`par`), the Wald tests of equal slopes and the
  likelihood-ratio test against equal slopes; its help says when to
  prefer it to the cumulative
  [`gologt()`](https://rootcoder007.github.io/crimlab/reference/gologt.md).
  [`goprob()`](https://rootcoder007.github.io/crimlab/reference/goprob.md)
  gives, after
  [`gologt()`](https://rootcoder007.github.io/crimlab/reference/gologt.md),
  [`acatlg()`](https://rootcoder007.github.io/crimlab/reference/acatlg.md),
  [`bayord()`](https://rootcoder007.github.io/crimlab/reference/bayord.md)
  or
  [`lgtreg()`](https://rootcoder007.github.io/crimlab/reference/lgtreg.md),
  the probability of each level at chosen covariate profiles and the
  differences (in percentage points) and ratios between profiles, with
  delta-method or simulated intervals.
  [`bayord()`](https://rootcoder007.github.io/crimlab/reference/bayord.md)
  fits either model in a Bayesian way, by Hamiltonian Monte Carlo driven
  by
  [`cunif()`](https://rootcoder007.github.io/crimlab/reference/cunif.md),
  so that a seed gives the same draws in every language, with the split
  R-hat and effective sample size of each parameter. Together they give
  the structure of the tables and figures of O’Connell and Laniyonu
  (2025).

- Spatial dependence after least squares.
  [`lmspd()`](https://rootcoder007.github.io/crimlab/reference/lmspd.md)
  gives Moran’s I of the residuals with its exact moments under the
  regression, the Lagrange multiplier tests of a spatial error and a
  spatial lag, their robust forms and the joint test, the diagnostics
  that choose between
  [`sarml()`](https://rootcoder007.github.io/crimlab/reference/sarml.md)’s
  models; they equal `spdep::lm.morantest()` and `spdep::lm.RStests()`.

- Scores of financial statements.
  [`altz()`](https://rootcoder007.github.io/crimlab/reference/altz.md)
  is Altman’s Z-score of financial distress, in its forms for public
  manufacturers, private firms and non-manufacturers, with the zone each
  score falls in;
  [`benm()`](https://rootcoder007.github.io/crimlab/reference/benm.md)
  is Beneish’s M-score of earnings manipulation from two years of
  statements, with its eight indices.

- [`svyrep()`](https://rootcoder007.github.io/crimlab/reference/svyrep.md)
  gives survey means, totals, proportions, ratios and quantiles with
  variances from replicate weights (bootstrap, mean bootstrap with its
  factor, BRR, Fay, JK1, JKn, or any scale), by domain with differences
  and ratios, the unweighted counts and a release grade; without
  replicates it builds the stratified jackknife.
  [`svyglr()`](https://rootcoder007.github.io/crimlab/reference/svyglr.md)
  fits linear, logistic and Poisson regressions with design-based
  standard errors (linearisation or replicates) and Wald tests;
  [`svystd()`](https://rootcoder007.github.io/crimlab/reference/svystd.md)
  gives directly standardised rates with design-based errors and their
  differences and ratios;
  [`panatt()`](https://rootcoder007.github.io/crimlab/reference/panatt.md)
  gives panel attrition weights, diagnostics and worst-case bounds.
  [`svyglr()`](https://rootcoder007.github.io/crimlab/reference/svyglr.md)
  and
  [`svystd()`](https://rootcoder007.github.io/crimlab/reference/svystd.md)
  take `lonely` for strata of one first-stage unit.

- Three regression models for court and police decisions.
  [`mnlogt()`](https://rootcoder007.github.io/crimlab/reference/mnlogt.md)
  fits the multinomial (baseline-category) logit of an unordered outcome
  (the result of a stop, the release decision, the type of sentence) by
  Newton-Raphson, with relative-risk ratios, likelihood-ratio and Wald
  tests of each covariate, a cluster-robust covariance, average marginal
  effects and predicted probabilities with delta-method errors, and a
  named warning when the outcome is separated.
  [`mlvlgt()`](https://rootcoder007.github.io/crimlab/reference/mlvlgt.md)
  fits the logistic regression with a random intercept per group
  (decisions nested in officers, judges or courts) by adaptive
  Gauss-Hermite quadrature, agreeing with `lme4::glmer(nAGQ = )`: odds
  ratios, sigma with the latent intraclass correlation and the median
  odds ratio, the boundary likelihood-ratio test of no group
  differences, empirical-Bayes group effects with a caterpillar plot,
  population-averaged probabilities, and a report of what doubling the
  nodes changes.
  [`qntreg()`](https://rootcoder007.github.io/crimlab/reference/qntreg.md)
  fits linear quantile regression at several quantiles exactly (a
  simplex method that ends on the duality certificate; coefficients
  equal `quantreg::rq()` where the minimum is unique), with pairs or
  cluster bootstrap, iid or sandwich standard errors, Wald tests that
  slopes are equal across quantiles, the R1 of Koenker and Machado, and
  a plot of a coefficient against the quantile.

- Durations, risks and careers.
  [`coxphr()`](https://rootcoder007.github.io/crimlab/reference/coxphr.md)
  fits the Cox proportional-hazards model (Efron or Breslow ties,
  strata, (start, time\] rows, weights, a clustered sandwich) with its
  tests, the test of proportional hazards, Harrell’s concordance, the
  baseline hazard and absolute risks by given times, and applies a
  published model (`coef =`, `base =`) without refitting.
  [`cmprk()`](https://rootcoder007.github.io/crimlab/reference/cmprk.md)
  gives cumulative incidence when a case can end in several ways, with
  its standard error and Gray’s test between groups.
  [`rskval()`](https://rootcoder007.github.io/crimlab/reference/rskval.md)
  validates a risk score: the area under the ROC curve with DeLong’s
  variance by group and paired, the Brier score with its references,
  calibration intercept, slope, calibration in the large and calibration
  errors, rates in risk bands and at cuts with a cost-weighted error,
  outcomes by a time horizon with censoring weights, and a second
  measure of the cases by score bin and group (`alt =`) for the audit of
  the choice of label.
  [`dynprb()`](https://rootcoder007.github.io/crimlab/reference/dynprb.md)
  separates state dependence from heterogeneity with the dynamic
  random-effects probit (Wooldridge’s initial conditions, adaptive
  quadrature).

- Places and periods.
  [`vodprp()`](https://rootcoder007.github.io/crimlab/reference/vodprp.md)
  prepares stop records for the veil-of-darkness test: sunrise, sunset
  and civil twilight of each stop (NOAA/Meeus), the inter-twilight
  window, the table
  [`vodtst()`](https://rootcoder007.github.io/crimlab/reference/vodtst.md)
  takes, the raw odds ratio with its interval and the ratio adjusted for
  clock time by a logit with a natural spline.
  [`itsreg()`](https://rootcoder007.github.io/crimlab/reference/itsreg.md)
  fits segmented regression to an interrupted series (Newey-West errors
  with an automatic lag, Prais-Winsten, Poisson with exposure, a control
  series) with the counterfactual and effects at chosen horizons.
  [`sndcmp()`](https://rootcoder007.github.io/crimlab/reference/sndcmp.md)
  gives the classical seasonal decomposition and STL, equal to
  [`stats::decompose()`](https://rdrr.io/r/stats/decompose.html) and
  [`stats::stl()`](https://rdrr.io/r/stats/stl.html), with the seasonal
  figure and strengths.
  [`locqt()`](https://rootcoder007.github.io/crimlab/reference/locqt.md)
  gives location quotients with delta or exact intervals, against the
  table, a reference mix or populations.
  [`snapln()`](https://rootcoder007.github.io/crimlab/reference/snapln.md)
  snaps points to street segments (exact nearest segment through a grid
  index) and counts them per segment.

- Six learners:
  [`cartr()`](https://rootcoder007.github.io/crimlab/reference/cartr.md)
  (classification and regression trees with priors, losses,
  cost-complexity pruning and cross-validation),
  [`rfcls()`](https://rootcoder007.github.io/crimlab/reference/rfcls.md)
  (classification forests whose bags are drawn by class, with out-of-bag
  votes, margins, confusion tables and importance by class, after Berk
  2019),
  [`sgbst()`](https://rootcoder007.github.io/crimlab/reference/sgbst.md)
  (stochastic gradient boosting with six losses, case weights and the
  choice of trees, shrinkage and size by cross-validation),
  [`svmfit()`](https://rootcoder007.github.io/crimlab/reference/svmfit.md)
  (support vector machines with the radial kernel and class bounds),
  [`mlpfit()`](https://rootcoder007.github.io/crimlab/reference/mlpfit.md)
  (perceptrons of one hidden layer) and
  [`bartfx()`](https://rootcoder007.github.io/crimlab/reference/bartfx.md)
  (Bayesian additive regression trees, numeric or probit).
  [`suplrn()`](https://rootcoder007.github.io/crimlab/reference/suplrn.md),
  [`dmlx()`](https://rootcoder007.github.io/crimlab/reference/dmlx.md)
  and
  [`ulcate()`](https://rootcoder007.github.io/crimlab/reference/ulcate.md)
  take the tree of
  [`cartr()`](https://rootcoder007.github.io/crimlab/reference/cartr.md)
  and the boosting of
  [`sgbst()`](https://rootcoder007.github.io/crimlab/reference/sgbst.md)
  as the learners `"cart"` and `"boost"`.

- `mlpfit(finish = "newton")` takes Newton steps after BFGS to the
  minimum, so the weights agree across platforms to rounding; the
  default `finish = "bfgs"` stops where BFGS stops and reproduces
  ‘nnet’. The result says which finish its weights have (`finish`) and,
  when the Newton finish was not applied, why (`notes`).

- [`rfprd()`](https://rootcoder007.github.io/crimlab/reference/rfprd.md)
  forecasts from a forest kept by
  [`rfor()`](https://rootcoder007.github.io/crimlab/reference/rfor.md)
  or
  [`rfcls()`](https://rootcoder007.github.io/crimlab/reference/rfcls.md),
  from the result, its model or the model as JSON
  ([`frmdl()`](https://rootcoder007.github.io/crimlab/reference/rfprd.md)),
  the same to the last bit in R, on the command line and in every
  binding; the kept forest is a documented, versioned JSON form.

- [`lrprd()`](https://rootcoder007.github.io/crimlab/reference/lrprd.md)
  forecasts from the model that
  [`cartr()`](https://rootcoder007.github.io/crimlab/reference/cartr.md),
  [`sgbst()`](https://rootcoder007.github.io/crimlab/reference/sgbst.md),
  [`svmfit()`](https://rootcoder007.github.io/crimlab/reference/svmfit.md),
  [`mlpfit()`](https://rootcoder007.github.io/crimlab/reference/mlpfit.md),
  [`poltr()`](https://rootcoder007.github.io/crimlab/reference/poltr.md)
  and
  [`ctrhon()`](https://rootcoder007.github.io/crimlab/reference/ctrhon.md)
  keep, in its portable, versioned and checked JSON form
  ([`lrmdl()`](https://rootcoder007.github.io/crimlab/reference/lrprd.md)
  writes and reads it), the same to the last bit as
  [`predict()`](https://rdrr.io/r/stats/predict.html) in R, on the
  command line and in every binding; each learner’s result holds that
  model as `mdl`.

- `plotsvg()` draws
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) of `xpimp`,
  `xppdp`, `xpale`, `xpcp`, `xpshap`, `enpath` and
  `smdbal(type = "hist")`, and of `cartr`, `cateq`, `cmprk`, `crcar`,
  `cstcrv`, `gbtrj`, `itsreg`, `locqt`, `mlvlgt`, `qntreg`, `ratetc`,
  `rfcls`, `rskval`, `sgbst` and `sndcmp`.

- New `plotpng` and `svgpng` in the command line and every binding,
  [`svgpng()`](https://rootcoder007.github.io/crimlab/reference/svgpng.md)
  in R, and `Tip.png()` / `Ece.png()` in Python: the plots as PNG
  images, drawn by the package’s own rasteriser, stroke font (Latin-1,
  Latin Extended-A, Greek and the common signs; other characters an open
  box) and PNG writer, with no new dependency.

- Risk tools:
  [`cnftab()`](https://rootcoder007.github.io/crimlab/reference/cnftab.md)
  reads a K-class confusion table by row and column with skill, cost
  ratios and intervals;
  [`cstcut()`](https://rootcoder007.github.io/crimlab/reference/cstcut.md)
  finds the cut for a cost ratio or a cap;
  [`eqbase()`](https://rootcoder007.github.io/crimlab/reference/eqbase.md)
  reweights to equal base rates;
  [`eqthr()`](https://rootcoder007.github.io/crimlab/reference/eqthr.md)
  sets group cut-offs for a stated rate or, at least cost, for equal
  opportunity or equalised odds;
  [`fairfr()`](https://rootcoder007.github.io/crimlab/reference/fairfr.md)
  traces the accuracy-fairness frontier and compares five policies;
  [`rskslm()`](https://rootcoder007.github.io/crimlab/reference/rskslm.md)
  fits integer risk scores;
  [`optbs()`](https://rootcoder007.github.io/crimlab/reference/optbs.md)
  gives bootstrap optimism-corrected performance;
  [`lrncmp()`](https://rootcoder007.github.io/crimlab/reference/lrncmp.md)
  compares learners on held-out cases with nested cross-validation;
  [`tripod()`](https://rootcoder007.github.io/crimlab/reference/tripod.md)
  keeps the TRIPOD reporting checklist.

- Policy evaluation and heterogeneous treatment effects, after the
  Stanford tutorial of Athey and colleagues:
  [`polval()`](https://rootcoder007.github.io/crimlab/reference/polval.md)
  values a treatment rule (or the difference of two) by sample means in
  a trial or by doubly robust scores;
  [`poltr()`](https://rootcoder007.github.io/crimlab/reference/poltr.md)
  finds the best policy tree of depth 1 or 2;
  [`ratetc()`](https://rootcoder007.github.io/crimlab/reference/ratetc.md)
  gives the TOC curve, AUTOC and Qini of a ranking and
  [`cstcrv()`](https://rootcoder007.github.io/crimlab/reference/cstcrv.md)
  its gain against cost;
  [`cateq()`](https://rootcoder007.github.io/crimlab/reference/cateq.md),
  [`catcal()`](https://rootcoder007.github.io/crimlab/reference/catcal.md)
  and
  [`blproj()`](https://rootcoder007.github.io/crimlab/reference/blproj.md)
  summarise predicted effects (ranked groups with step-down p-values,
  the calibration test, the best linear projection);
  [`cfrst()`](https://rootcoder007.github.io/crimlab/reference/cfrst.md)
  is an honest, cross-fitted causal forest with variances (or a doubly
  robust regression forest of given scores),
  [`ctrhon()`](https://rootcoder007.github.io/crimlab/reference/ctrhon.md)
  an honest causal tree, and
  [`mcnnm()`](https://rootcoder007.github.io/crimlab/reference/mcnnm.md)
  imputes treated panel cells by nuclear-norm matrix completion. Each
  takes a precomputed matrix of doubly robust scores
  ([`mcnnm()`](https://rootcoder007.github.io/crimlab/reference/mcnnm.md)
  excepted) or forms them from outcome, treatment and nuisances.

- [`cntrct()`](https://rootcoder007.github.io/crimlab/reference/cntrct.md),
  [`rernkr()`](https://rootcoder007.github.io/crimlab/reference/rernkr.md),
  [`jdgbal()`](https://rootcoder007.github.io/crimlab/reference/jdgbal.md),
  [`jdgdm()`](https://rootcoder007.github.io/crimlab/reference/jdgdm.md),
  [`flgcmp()`](https://rootcoder007.github.io/crimlab/reference/flgcmp.md),
  [`lckbox()`](https://rootcoder007.github.io/crimlab/reference/lckbox.md)
  and
  [`prxaud()`](https://rootcoder007.github.io/crimlab/reference/prxaud.md)
  evaluate a release rule against the decision-makers it would replace
  when outcomes are seen only for the released, as Kleinberg et al.

  2018. do: contraction of the most lenient group’s released set,
        reranking with imputation and the alpha bound, the balance of
        cases across leniency groups, the predicted decision-maker’s
        decomposition of the gap, the overlap of two or more scores
        (with the share flagged by all against independence), a lock-box
        hold-out and a proxy audit with a permutation test; intervals by
        resampling decision-makers, which the paper does not give, are
        labelled as such.

- Fifteen functions from the *Handbook of Forensic Statistics* (Banks,
  Kafadar, Kaye and Tackett, 2020):
  [`lrfpp()`](https://rootcoder007.github.io/crimlab/reference/lrfpp.md)
  (a reported match with a false-positive rate),
  [`hapmp()`](https://rootcoder007.github.io/crimlab/reference/hapmp.md)
  (Y-STR and mtDNA haplotypes),
  [`alfreq()`](https://rootcoder007.github.io/crimlab/reference/alfreq.md)
  (Dirichlet uncertainty of a match probability),
  [`hwex()`](https://rootcoder007.github.io/crimlab/reference/hwex.md)
  (exact and permutation Hardy-Weinberg tests),
  [`betaw()`](https://rootcoder007.github.io/crimlab/reference/betaw.md)
  (allele-matching theta and kinship),
  [`semilr()`](https://rootcoder007.github.io/crimlab/reference/semilr.md)
  (semi-continuous mixture ratio with drop-out and drop-in),
  [`ncpost()`](https://rootcoder007.github.io/crimlab/reference/ncpost.md)
  (posterior on the number of contributors),
  [`ncntst()`](https://rootcoder007.github.io/crimlab/reference/ncntst.md)
  (non-contributor test),
  [`dviscr()`](https://rootcoder007.github.io/crimlab/reference/dviscr.md)
  (kinship screen of remains against relatives),
  [`sslr()`](https://rootcoder007.github.io/crimlab/reference/sslr.md)
  (specific-source normal ratio),
  [`scrlr()`](https://rootcoder007.github.io/crimlab/reference/scrlr.md)
  (score-to-ratio calibration by logistic regression, LDA or kernel
  densities),
  [`lrperf()`](https://rootcoder007.github.io/crimlab/reference/lrperf.md)
  (Cllr, Brier, AUC, EER, misleading evidence),
  [`bbxerr()`](https://rootcoder007.github.io/crimlab/reference/bbxerr.md)
  (black-box error rates under three treatments of inconclusives),
  [`lrverb()`](https://rootcoder007.github.io/crimlab/reference/lrverb.md)
  (ENFSI, Nordgaard and Jeffreys scales) and
  [`lrdec()`](https://rootcoder007.github.io/crimlab/reference/lrdec.md)
  (decision analysis).

- Nine methods of the *Handbook of Forensic Statistics* (Banks, Kafadar,
  Kaye and Tackett, 2020):
  [`cnsamp()`](https://rootcoder007.github.io/crimlab/reference/cnsamp.md)
  decides on a seized consignment with a beta prior and losses, and
  gives the number of units to inspect;
  [`glsmch()`](https://rootcoder007.github.io/crimlab/reference/glsmch.md)
  compares glass by the ASTM match interval, t intervals or Hotelling’s
  T2 and simulates match rates;
  [`blfeat()`](https://rootcoder007.github.io/crimlab/reference/blfeat.md)
  gives the cross-correlation of two bullet signatures and the sequence
  average maximum of a land-score matrix;
  [`gmmubm()`](https://rootcoder007.github.io/crimlab/reference/gmmubm.md)
  scores a voice recording by a GMM-UBM;
  [`adhpmi()`](https://rootcoder007.github.io/crimlab/reference/adhpmi.md)
  estimates insect age by degree hours or by growth curves under the
  scene temperatures;
  [`ewacc()`](https://rootcoder007.github.io/crimlab/reference/ewacc.md)
  estimates the share of lineups holding the culprit and each witness’s
  probability of an accurate identification;
  [`dtamet()`](https://rootcoder007.github.io/crimlab/reference/dtamet.md)
  pools sensitivity and specificity by the bivariate random-effects
  model or nonparametrically;
  [`bnet()`](https://rootcoder007.github.io/crimlab/reference/bnet.md)
  computes exactly in small discrete Bayesian networks;
  [`abcbf()`](https://rootcoder007.github.io/crimlab/reference/abcbf.md)
  estimates a Bayes factor by approximate Bayesian computation.

- Nine functions from Barocas, Hardt and Narayanan’s *Fairness and
  Machine Learning* (2023):
  [`gelbd()`](https://rootcoder007.github.io/crimlab/reference/gelbd.md)
  (Gelbach decomposition of a group coefficient),
  [`medpth()`](https://rootcoder007.github.io/crimlab/reference/medpth.md)
  (natural and controlled direct and indirect effects; on the book’s
  Berkeley table its natural effects are 0.0759 and -0.1337, which
  [`clrsmp()`](https://rootcoder007.github.io/crimlab/reference/clrsmp.md)’s
  Kitagawa split is not),
  [`cfair()`](https://rootcoder007.github.io/crimlab/reference/cfair.md)
  (counterfactual and path-specific fairness under a linear causal
  model),
  [`ldasrc()`](https://rootcoder007.github.io/crimlab/reference/ldasrc.md)
  (a less discriminatory alternative among candidate models),
  [`fbloop()`](https://rootcoder007.github.io/crimlab/reference/fbloop.md)
  (the runaway feedback loop of predictive policing),
  [`rcours()`](https://rootcoder007.github.io/crimlab/reference/rcours.md)
  (recourse for a linear or points score),
  [`roemer()`](https://rootcoder007.github.io/crimlab/reference/roemer.md)
  (Roemer’s equality of opportunity),
  [`fdrep()`](https://rootcoder007.github.io/crimlab/reference/fdrep.md)
  (Feldman’s repair of features) and
  [`ladrbd()`](https://rootcoder007.github.io/crimlab/reference/ladrbd.md)
  (the Ladder leaderboard).

- [`plcvol()`](https://rootcoder007.github.io/crimlab/reference/plcvol.md),
  [`alrtcx()`](https://rootcoder007.github.io/crimlab/reference/alrtcx.md),
  [`otpyr()`](https://rootcoder007.github.io/crimlab/reference/otpyr.md),
  [`cxyoy()`](https://rootcoder007.github.io/crimlab/reference/cxyoy.md),
  [`bnet()`](https://rootcoder007.github.io/crimlab/reference/bnet.md),
  [`nibjn()`](https://rootcoder007.github.io/crimlab/reference/nibjn.md),
  [`ncvjn()`](https://rootcoder007.github.io/crimlab/reference/ncvjn.md),
  [`cntmix()`](https://rootcoder007.github.io/crimlab/reference/cntmix.md),
  [`cxvol()`](https://rootcoder007.github.io/crimlab/reference/cxvol.md),
  [`cxdml()`](https://rootcoder007.github.io/crimlab/reference/cxdml.md)
  and
  [`lrncmp()`](https://rootcoder007.github.io/crimlab/reference/lrncmp.md)
  are on the command line and in the Python package and the other
  bindings.

- [`abcbf()`](https://rootcoder007.github.io/crimlab/reference/abcbf.md),
  [`optbs()`](https://rootcoder007.github.io/crimlab/reference/optbs.md),
  [`rul()`](https://rootcoder007.github.io/crimlab/reference/rul.md),
  [`cxsim()`](https://rootcoder007.github.io/crimlab/reference/cxsim.md)
  and
  [`ncvplt()`](https://rootcoder007.github.io/crimlab/reference/ncvplt.md)
  are on the command line and in the Python, Go, Rust, Java and
  JavaScript packages: where R takes a function they take one of that
  language, called back by the C++ core (`clab_jrunf()`), or a built-in
  choice on the command line.
  [`cxsim()`](https://rootcoder007.github.io/crimlab/reference/cxsim.md)
  draws its tables,
  [`abcbf()`](https://rootcoder007.github.io/crimlab/reference/abcbf.md)
  its propositions and
  [`optbs()`](https://rootcoder007.github.io/crimlab/reference/optbs.md)
  its resamples in the C++ core on R’s own generator: the same draws as
  before for every seed
  ([`cxsim()`](https://rootcoder007.github.io/crimlab/reference/cxsim.md)
  results of 0.0.4 unchanged).

- [`yoyjs()`](https://rootcoder007.github.io/crimlab/reference/yoycsv.md)
  takes `lag`, as
  [`yoyhtml()`](https://rootcoder007.github.io/crimlab/reference/yoyhtml.md)
  and
  [`yoypdf()`](https://rootcoder007.github.io/crimlab/reference/yoyhtml.md)
  do, for the summary it writes; the default, 1, gives the summary it
  gave before.

- Fixed:
  [`didfe()`](https://rootcoder007.github.io/crimlab/reference/didfe.md)
  with two units in a design with unit and period effects printed a
  clustered standard error of about 1e-17 and a p-value near 0: the
  scores of the two clusters cancel exactly, so CR1 is 0 by
  construction. A clustered variance that vanishes against the classical
  one is now `NA` (with its interval and test), with a warning, in R and
  on the command line.

- Fixed:
  [`chomap()`](https://rootcoder007.github.io/crimlab/reference/chomap.md)
  and
  [`smmap()`](https://rootcoder007.github.io/crimlab/reference/smmap.md)
  stopped with “Invalid graphics path” on an area whose rings end with a
  separator row of `NA` (what `rbind(ring, NA)` in a loop builds); such
  rows at the start or end are now ignored, as the command line did.

- Fixed:
  [`bandx()`](https://rootcoder007.github.io/crimlab/reference/bandx.md)
  (and
  [`lftab()`](https://rootcoder007.github.io/crimlab/reference/lftab.md),
  which reads labels through it) could not read a single value or an
  open band followed by a unit word, such as the “1 day”, “2 days” and
  “6+ days” of the OTIS tables; the word is now ignored there as it was
  after a range, in R and on the command line.

- Fixed:
  [`ibench()`](https://rootcoder007.github.io/crimlab/reference/ibench.md)
  returned `NA` for every officer when the circumstances are place
  indicators and each officer works in one place (the propensity
  likelihood has no maximum). Such fits are repeated with a ridge
  penalty of 1e-6 on the slopes, which gives the stops in places the
  officer never works a weight of 0 to within 1e-6, with a warning;
  officers whose fits still fail are counted in a warning.

- Fixed: `trndrr(seas = 1:12)` tabled numeric seasons as text (1, 10,
  11, 12, 2, …); they are now in numeric order (the test is unchanged).

- [`jdgdsp()`](https://rootcoder007.github.io/crimlab/reference/jdgdsp.md)
  warns when its test has 0 degrees of freedom (decision makers nested
  in strata, or a decision constant within each stratum), where it
  returned `q`, `df` and `p` as `NA` and 0 without a word.

- Fixed:
  [`rndnum()`](https://rootcoder007.github.io/crimlab/reference/rndnum.md)
  gave three base-R warnings on amounts too large for their last digits
  to be held; amounts of 2^53 / 10^dp or more are now refused in words,
  in R and on the command line.

- Fixed: `xcser(dif = TRUE)` took the changes of named series in the
  order of their common periods, so a change over a gap (2019 to 2021,
  when one series lacks 2020) was correlated as a change from one period
  to the next. This was so since 0.0.1. When the names are numbers it
  now refuses common periods that are not evenly spaced; evenly spaced
  periods, unnamed series and names that are not numbers give the same
  result as before.

- Fixed:
  [`scests()`](https://rootcoder007.github.io/crimlab/reference/scests.md)
  computed the limits of an estimate from its standard error or
  coefficient of variation without regard to its unit, so the limits of
  a percentage could fall below 0 or above 100. This was so since 0.0.1.
  When the table’s unit of measure (`UOM`) is a percentage the computed
  limits are now cut at 0 and 100; published limits and other units are
  unchanged.

- Fixed: the Hill estimate of
  [`dstfit()`](https://rootcoder007.github.io/crimlab/reference/dstfit.md)
  was `Inf` when the `k` largest values all equal the value below them
  (heavy ties at the top): there is no spread above the threshold to
  estimate a tail from. This was so since 0.0.1. It is now `NA`, with a
  warning, in R and on the command line.

- Fixed: the `cumul` denominator of
  [`mndla()`](https://rootcoder007.github.io/crimlab/reference/mndla.md)
  added up the days of every stay, also of those where `excl` records
  contact meeting the rules (which are not solitary confinement) and
  those `elig` leaves out, so a person could count as prolonged on days
  that do not qualify:
  `mndla(c(10, 10), id = c(1, 1), excl = c(TRUE, TRUE))` gave a share of

  1.  This was so since 0.0.1, in R and on the command line. Those stays
      are now left out of the sum.

- Fixed: the paths of
  [`ousim()`](https://rootcoder007.github.io/crimlab/reference/ousim.md)
  stopped one step short of `days`: with `days = 10` and `dt = 1` they
  had ten columns, the start and nine steps, and `q` was read at day 9.
  This was so since 0.0.1. They now take `floor(days / dt)` steps, one
  column more, and `q` is read at `days`.

- Fixed:
  [`fpdens()`](https://rootcoder007.github.io/crimlab/reference/fpdens.md)
  took one explicit step of 0.05 whatever the grid, past the stability
  limit of the scheme at the default settings (a diffusion number of
  0.93 in the help example), so every other grid point came out 0; and
  it copied the edge values each step, which fed mass in at the edges,
  so the density did not tend to the stationary one. This was so since
  0.0.1. Each step is now taken in as many sub-steps as keep the scheme
  stable, in a form that keeps the mass with no flux through the edges;
  the density is smooth and tends to the normal density of mean `mu` and
  variance `statvar`. Coarse grids where the old step was stable give
  slightly different densities too.

- Fixed: with weights the limits of detection and quantitation of
  [`txcal()`](https://rootcoder007.github.io/crimlab/reference/txcal.md)
  were not concentrations: they took the weighted residual standard
  error, which is in units of the response only without weights, so with
  the default `w = "1/x^2"` the limit did not change when the
  concentrations were given in another unit (and with `"1/x"` it changed
  by the square root). This was so since 0.0.1. The limits now take the
  standard deviation of the response that the weighted line gives at the
  lowest calibrator, as ICH Q2(R2) section 3.2.3.3 asks, and scale with
  the unit of `conc` under every weighting; unweighted they are
  unchanged.

- Fixed: the Theil index of
  [`trnmat()`](https://rootcoder007.github.io/crimlab/reference/trnmat.md)
  counted only the pairs of states with a move, so moves that all fell
  on one pair gave 0, the value of moves spread evenly. This was so
  since 0.0.1, in R and on the command line. It now runs over all k
  (k - 1) pairs of states, as Theil (1967) defines it: 0 for moves
  spread evenly, log(k (k - 1)) for one pair.

- Fixed: the bootstrap of
  [`stgdid()`](https://rootcoder007.github.io/crimlab/reference/stgdid.md)
  drew every unit, also those treated from the first period that the
  estimate leaves out. With `mthd = "wool"` they entered each draw as
  untreated comparisons, so the standard error and interval moved with
  outcomes the estimate does not use (from 0.19 to 442 in one example);
  with `"csa"` they only changed the number of clusters drawn. This was
  so since 0.0.1. The draws now take the same units as the estimate,
  from the clusters that hold them, in R and on the command line;
  without such units nothing changes.

- Fixed:
  [`duprows()`](https://rootcoder007.github.io/crimlab/reference/duprows.md)
  compared rows by their values joined with a carriage return, so a row
  `"x\ry"`, `"z"` was a duplicate of `"x"`, `"y\rz"`, and a missing
  value one of the text `"NA"`. This was so since 0.0.1, in R and on the
  command line. Rows are now compared by a key no value can imitate. The
  command line had the same fault in
  [`ruledstn()`](https://rootcoder007.github.io/crimlab/reference/ruleinset.md)
  (which R checks exactly), and in the keys of
  [`expjn()`](https://rootcoder007.github.io/crimlab/reference/expjn.md),
  [`smkiv()`](https://rootcoder007.github.io/crimlab/reference/smkiv.md)
  and the other air-pollution designs that R already built safely; the
  kernels of the published tables
  ([`scests()`](https://rootcoder007.github.io/crimlab/reference/scests.md)
  and the functions on its results) keyed their cells the same way. All
  are fixed with it.
  [`tabrpt()`](https://rootcoder007.github.io/crimlab/reference/tabrpt.md)
  refuses two groups of `by` that its labels would join into one
  (`"a / b"`, `"c"` and `"a"`, `"b / c"`), which it used to sum
  together.

- Fixed: the interval of
  [`cumrsk()`](https://rootcoder007.github.io/crimlab/reference/cumrsk.md)
  was Greenwood’s on the log scale of the survival, whose lower limit
  falls below 0 when there are few events and the survival is near 1:
  `cumrsk(18:19, c(0, 3), c(500, 500))` gave -0.00079 at age 19. This
  was so since 0.0.1. The interval is now that of log(-log S)
  (Kalbfleisch and Prentice 2002), the one of
  `survival::survfit(conf.type = "log-log")`, which stays inside \[0,
  1\]; every interval of
  [`cumrsk()`](https://rootcoder007.github.io/crimlab/reference/cumrsk.md)
  changes with it.

- Fixed: an empty vector given where numbers are needed was refused as
  if it held a value that is not finite: `cllr(numeric(0), 1)` said
  “`same` must be finite numbers with no missing values.” The shared
  check of the compiled core and of the command line now says “`same`
  must have at least one value.”, the words the R checks use, for
  [`cllr()`](https://rootcoder007.github.io/crimlab/reference/cllr.md),
  [`cllrmin()`](https://rootcoder007.github.io/crimlab/reference/cllrmin.md),
  [`lrcal()`](https://rootcoder007.github.io/crimlab/reference/lrcal.md),
  [`lrpost()`](https://rootcoder007.github.io/crimlab/reference/lrpost.md),
  [`gtmp()`](https://rootcoder007.github.io/crimlab/reference/gtmp.md)
  and every other function whose numbers it checks. This was so since
  0.0.1.

- Fixed: some functions that call others refused a bad argument under
  the name the called function gives it, which the caller does not have:
  [`tabrpt()`](https://rootcoder007.github.io/crimlab/reference/tabrpt.md)
  said “`x` must be at least 0.” for a negative count and “`n` must be
  greater than 0.” for a population of 0,
  [`cramerv()`](https://rootcoder007.github.io/crimlab/reference/cramerv.md)
  named its table `row`,
  [`xfrvrf()`](https://rootcoder007.github.io/crimlab/reference/xfrvrf.md)
  named its published counts `pub`, and
  [`xpale()`](https://rootcoder007.github.io/crimlab/reference/xpale.md),
  [`xpcp()`](https://rootcoder007.github.io/crimlab/reference/xpcp.md),
  [`xpimp()`](https://rootcoder007.github.io/crimlab/reference/xpimp.md),
  [`xppdp()`](https://rootcoder007.github.io/crimlab/reference/xppdp.md)
  and
  [`xpshap()`](https://rootcoder007.github.io/crimlab/reference/xpshap.md)
  named the learners of `f` `lrns`. This was so since they were added.
  Each now checks these arguments itself and names them as its help
  does: the columns of `value`, `prd` and `pop` in
  [`tabrpt()`](https://rootcoder007.github.io/crimlab/reference/tabrpt.md),
  `tbl`, `soucnts` and `f`. The command line and the bindings say the
  same.

- Fixed:
  [`yoysmry()`](https://rootcoder007.github.io/crimlab/reference/yoysmry.md)
  took the steps of its compound rate (`cagrpct`) from the number of
  values, not from the span of the periods, so a series with periods
  missing got a rate per value, not per step: 100 in 2019 and 200 in
  2023 gave 100 percent a year in place of 18.92. This was so since
  0.0.1, in R, on the command line and in every binding, and in the
  summary of
  [`yoyjs()`](https://rootcoder007.github.io/crimlab/reference/yoycsv.md)
  and the cards of
  [`yoyhtml()`](https://rootcoder007.github.io/crimlab/reference/yoyhtml.md).
  The steps are now the last period less the first over `lag`; with
  consecutive periods the rate is unchanged. Periods that are not
  numbers have no span, and their values are still taken as consecutive,
  as the help says.

- Large files and poor connections. Every download
  ([`odtab()`](https://rootcoder007.github.io/crimlab/reference/odtab.md),
  [`srcget()`](https://rootcoder007.github.io/crimlab/reference/ckanres.md),
  [`ovrget()`](https://rootcoder007.github.io/crimlab/reference/ovrget.md)
  and the functions built on them) tries a request again after a
  timeout, a lost connection or a busy server (429, 5xx), with pauses
  that double up to a minute and the server’s Retry-After; a refusal
  (403, 404, 410) is not asked again. A file of more than one chunk (8
  MiB) from a server that serves byte ranges comes in chunks, four at a
  time, each checked for its length; a download that stops is continued
  by calling the function again, also in a later session, and started
  over only when the server has a new version of the file. Base R only:
  the options `crimlab.dl.chunk`, `crimlab.dl.pool`,
  `crimlab.dl.retries` and `crimlab.dl.wait` change it (see
  [`?odtab`](https://rootcoder007.github.io/crimlab/reference/odtab.md)).

- Rules a table must satisfy.
  [`valrules()`](https://rootcoder007.github.io/crimlab/reference/rul.md)
  runs a list of rules on a data frame and returns the ones that failed,
  with the rows that broke them. The ready-made rules cover the usual
  checks: a value in a set
  ([`ruleinset()`](https://rootcoder007.github.io/crimlab/reference/ruleinset.md)),
  a number in a range
  ([`rulebtw()`](https://rootcoder007.github.io/crimlab/reference/ruleinset.md)),
  no missing value
  ([`rulenull()`](https://rootcoder007.github.io/crimlab/reference/ruleinset.md)),
  no repeated value
  ([`ruleuniq()`](https://rootcoder007.github.io/crimlab/reference/ruleinset.md)),
  a pattern
  ([`rulerx()`](https://rootcoder007.github.io/crimlab/reference/ruleinset.md)),
  an order
  ([`ruleincr()`](https://rootcoder007.github.io/crimlab/reference/ruleinset.md)),
  an outlier by the median absolute deviation
  ([`rulemad()`](https://rootcoder007.github.io/crimlab/reference/ruleinset.md)),
  complete rows
  ([`rulecmpl()`](https://rootcoder007.github.io/crimlab/reference/ruleinset.md)),
  distinct rows
  ([`ruledstn()`](https://rootcoder007.github.io/crimlab/reference/ruleinset.md))
  and a number of columns
  ([`rulecolcnt()`](https://rootcoder007.github.io/crimlab/reference/ruleinset.md)).
  A ready-made rule is data, so the same rules run from the command line
  and in Python, Go, Rust, Java and JavaScript.
  [`rul()`](https://rootcoder007.github.io/crimlab/reference/rul.md)
  declares a rule from any R function in R, and from a function of the
  calling language in the bindings.

- Drift of a whole table.
  [`drfttab()`](https://rootcoder007.github.io/crimlab/reference/drfttab.md)
  compares two releases of a table column by column (Kolmogorov-Smirnov
  and the population stability index for numbers, the chi-square test of
  homogeneity for labels) and flags the columns that moved.
  [`drftcal()`](https://rootcoder007.github.io/crimlab/reference/drfttab.md)
  says how often those screens fire on a table that has not changed,
  from random half-splits that are the same in every language for a
  seed.

- Alcohol and drug use, in every language.
  [`ebac()`](https://rootcoder007.github.io/crimlab/reference/ebac.md)
  estimates a blood alcohol concentration from standard drinks by
  Widmark’s formula, with the fixed factors of Matthews and
  Miller (1979) or, given a height, the body-water factors of Seidl,
  Jensen and Alt (2000) that the Canadian Postsecondary Education
  Alcohol and Drug Use Survey uses for its `ebac_tot`; its help page
  says how to reproduce that variable.
  [`stddrk()`](https://rootcoder007.github.io/crimlab/reference/stddrk.md)
  counts standard drinks by a country’s grams.
  [`hvydrk()`](https://rootcoder007.github.io/crimlab/reference/hvydrk.md)
  and
  [`lrdg()`](https://rootcoder007.github.io/crimlab/reference/hvydrk.md)
  are the survey’s flags of heavy drinking (four or more drinks for
  women, five or more for men) and of drinking above the daily limit of
  Canada’s low-risk guideline.
  [`auditc()`](https://rootcoder007.github.io/crimlab/reference/auditc.md),
  [`dast10()`](https://rootcoder007.github.io/crimlab/reference/auditc.md),
  [`cudit()`](https://rootcoder007.github.io/crimlab/reference/auditc.md)
  and
  [`canast()`](https://rootcoder007.github.io/crimlab/reference/auditc.md)
  score the AUDIT and AUDIT-C, the DAST-10, the CUDIT-R and the cannabis
  items of the ASSIST.

- Intervals for a survey proportion.
  [`svypci()`](https://rootcoder007.github.io/crimlab/reference/svypci.md)
  gives, from an estimate and its design-based standard error, the
  modified Clopper-Pearson interval of Korn and Graubard (1998), the
  modified Wilson interval, the logit interval or the Wald interval; the
  first three are the ones statistical agencies ask for near 0 and 1.
  [`svyqual()`](https://rootcoder007.github.io/crimlab/reference/svyqual.md)
  grades an estimate as acceptable, marginal or unacceptable by its
  unweighted counts and coefficient of variation, with Health Canada’s
  thresholds by default.

- Presets for two public files of Health Canada, which the user
  supplies: the Canadian Postsecondary Education Alcohol and Drug Use
  Survey 2021-22 (`cpads-canast`, `cpads-lrdg`, `cpads-hvydrk`,
  `cpads-can12`) and the Canadian Substance Use Survey 2023
  (`csus-canast`, `csus-alc7d`). A preset’s recode `num:a,b` reads
  numbers with the codes a and b missing.

- [`cramerv()`](https://rootcoder007.github.io/crimlab/reference/cramerv.md):
  Cramer’s V of a two-way table of counts, bias-corrected (Bergsma 2013)
  or not, with its interval, the chi-square test and the smallest
  expected count.

- Data from its publisher, in R, on the command line and in every
  binding.
  [`ckanres()`](https://rootcoder007.github.io/crimlab/reference/ckanres.md)
  and
  [`ckanls()`](https://rootcoder007.github.io/crimlab/reference/ckanres.md)
  list the files of a dataset and search a CKAN portal,
  [`socres()`](https://rootcoder007.github.io/crimlab/reference/ckanres.md)
  describes a Socrata dataset,
  [`arcres()`](https://rootcoder007.github.io/crimlab/reference/ckanres.md)
  an ArcGIS layer, and
  [`scres()`](https://rootcoder007.github.io/crimlab/reference/ckanres.md)
  gives the address of a Statistics Canada table.
  [`srcls()`](https://rootcoder007.github.io/crimlab/reference/ckanres.md)
  lists sources of police, court and correctional data in Canada, the
  United States, the United Kingdom, Europe and Australia,
  [`srcurl()`](https://rootcoder007.github.io/crimlab/reference/ckanres.md)
  asks the publisher where one of them is now, and
  [`srcget()`](https://rootcoder007.github.io/crimlab/reference/ckanres.md)
  downloads a file and reports its SHA-256.
  [`ovrget()`](https://rootcoder007.github.io/crimlab/reference/ovrget.md)
  saves a director’s report of Ontario’s Special Investigations Unit by
  its number.
  [`indtabs()`](https://rootcoder007.github.io/crimlab/reference/indtabs.md)
  and
  [`indiex()`](https://rootcoder007.github.io/crimlab/reference/indiex.md)
  find the Indigenous health and census tables of the open data service.
  No address of a file is written in the package: each is read from the
  portal at the call.

- The command-line program asks for a newer release only with
  `crimlab --update`, as before.

- The installers `install.sh` and `install.ps1` check the release key by
  default and show each step.

- [`cntmix()`](https://rootcoder007.github.io/crimlab/reference/cntmix.md)
  takes an exposure, `expo`, entering as the offset `log(expo)`: a count
  per population or per person-days with a random intercept per area,
  the model of Laniyonu and Goff (2021) fitted by maximum likelihood.
  Without it the fit is as before.

- [`gologt()`](https://rootcoder007.github.io/crimlab/reference/gologt.md)
  fits the adjacent-category logit with `fam = "acat"`, the log odds of
  each level against the one below with slopes free by pair unless named
  in `par`, beside the cumulative logit, still the default.
  [`gocoef()`](https://rootcoder007.github.io/crimlab/reference/gocoef.md)
  and the print method show either.

- [`cntreg()`](https://rootcoder007.github.io/crimlab/reference/cntreg.md)
  fits a count on adjustment columns alone when `grp` is not given. Its
  `coef` gives every term’s rate ratio with its interval (`irr`, `lo`,
  `hi`), and the result the likelihood-ratio test of overdispersion,
  `lr`, with `plr` from half a chi-square on one degree of freedom, as
  the Poisson model sits on the boundary of the negative binomial’s.

- [`cbatt()`](https://rootcoder007.github.io/crimlab/reference/cbatt.md)
  options: `norm = FALSE`, the Horvitz-Thompson form of inverse
  probability weighting; `se = "if"`, its influence-function standard
  error with the scores taken as known; `w`, weights of the average
  effect in place of the scores; `x` may be left out when the scores or
  weights are given; `repl = TRUE`, matching with replacement with the
  standard error of Abadie and Imbens and the match weights;
  `calsc = "logit"`, distance and caliper on the logit of the score.

- [`dmlx()`](https://rootcoder007.github.io/crimlab/reference/dmlx.md)
  takes nuisances fitted elsewhere without folds or covariates: with
  `pred` given, `fold = NULL` puts every row in one fold (the share
  treated for `"atte"` is then the whole sample’s) and `x` may be left
  out. `arm = TRUE` adds the mean outcome under each arm with its
  standard error for `"irm"`, `"aipw"` and `"tmle"`. Without them the
  results are as before.

- [`rcttml()`](https://rootcoder007.github.io/crimlab/reference/rcttml.md)
  gives its g-computation row a standard error with `se = "hc2"`, the
  HC2 sandwich of the least-squares fit (Lin’s error with
  `inter = TRUE`), or `se = "if"`, the influence function of the
  standardised effect for either outcome. Without it the row has none,
  as before.

- [`blkprm()`](https://rootcoder007.github.io/crimlab/reference/blkprm.md)
  tests in aligned ranks with `stat = "rank"` (the Wilcoxon rank-sum
  test without blocks), and with `ci = TRUE` inverts the test into an
  interval for a constant effect, exact for the difference statistics
  and by bisection for ranks, with the one-sided p-values that go with
  it and the arrangements behind `dist`. Without them the results are as
  before.

- [`insphs()`](https://rootcoder007.github.io/crimlab/reference/insphs.md)
  plays, with `model = "perc"`, the spatial inspection game of Perc,
  Donnay and Helbing (2013): ordinary people, criminals and inspectors
  on a square lattice with periodic boundaries, imitating neighbours by
  the Fermi rule in random sequence, with the shares after each step and
  the final lattices; every draw comes from
  [`cunif()`](https://rootcoder007.github.io/crimlab/reference/cunif.md)
  at `seed`, so a run is the same in every language. The well-mixed game
  stays the default, its results as before. `pay` picks the inspectors’
  payoff: `"each"` (the default) charges the inspection cost at each of
  the four encounters, the form that reproduces the paper’s Fig. 3;
  `"once"` charges it once, as the paper’s equation 3 is printed.

- Police operations and traffic:
  [`erlq()`](https://rootcoder007.github.io/crimlab/reference/erlq.md)
  (Erlang B, C and A queue measures by period),
  [`erlcmp()`](https://rootcoder007.github.io/crimlab/reference/erlcmp.md)
  (staffing rules for cyclic demand compared on the time-varying queue,
  as Green, Kolesar and Soares 2001), plot methods for the ops results,
  [`erlstf()`](https://rootcoder007.github.io/crimlab/reference/erlstf.md)
  (staff per period to an answer-time, waiting or abandonment target;
  square-root rule),
  [`erlpri()`](https://rootcoder007.github.io/crimlab/reference/erlpri.md)
  (waits by priority class),
  [`srfac()`](https://rootcoder007.github.io/crimlab/reference/srfac.md)
  (shift-relief factor),
  [`ptstaf()`](https://rootcoder007.github.io/crimlab/reference/ptstaf.md)
  (patrol officers from calls-for-service workload, saturation index),
  [`ptintv()`](https://rootcoder007.github.io/crimlab/reference/ptintv.md)
  (patrol interval),
  [`rotcov()`](https://rootcoder007.github.io/crimlab/reference/rotcov.md)
  (cover and hours of a rotation),
  [`shmin()`](https://rootcoder007.github.io/crimlab/reference/shmin.md)
  (fewest shifts covering an hourly demand curve, exact),
  [`howprf()`](https://rootcoder007.github.io/crimlab/reference/howprf.md)
  (demand by hour of week),
  [`rtpct()`](https://rootcoder007.github.io/crimlab/reference/rtpct.md)
  (response-time percentiles with distribution-free intervals),
  [`hwfc()`](https://rootcoder007.github.io/crimlab/reference/hwfc.md)
  (Holt-Winters forecasts),
  [`fcacc()`](https://rootcoder007.github.io/crimlab/reference/fcacc.md)
  and
  [`fcroll()`](https://rootcoder007.github.io/crimlab/reference/fcroll.md)
  (forecast accuracy and rolling-origin backtests),
  [`opspre()`](https://rootcoder007.github.io/crimlab/reference/opspre.md),
  [`opsreg()`](https://rootcoder007.github.io/crimlab/reference/opsreg.md),
  [`opsdel()`](https://rootcoder007.github.io/crimlab/reference/opsreg.md),
  [`opswr()`](https://rootcoder007.github.io/crimlab/reference/opsreg.md)
  (named settings: shipped with sources, a user’s file, or registered in
  code),
  [`mtord()`](https://rootcoder007.github.io/crimlab/reference/mtord.md)
  (reader of the Ontario MTO traffic volumes),
  [`trfx()`](https://rootcoder007.github.io/crimlab/reference/trfx.md)
  (vehicle-km, design-hour volumes, collision rates),
  [`trfgr()`](https://rootcoder007.github.io/crimlab/reference/trfgr.md)
  (traffic growth and forecasts),
  [`crtrt()`](https://rootcoder007.github.io/crimlab/reference/crtrt.md)
  (critical crash rate),
  [`ebsafe()`](https://rootcoder007.github.io/crimlab/reference/ebsafe.md)
  (empirical Bayes expected crashes and before-after index),
  [`enfal()`](https://rootcoder007.github.io/crimlab/reference/enfal.md)
  (enforcement hours by risk or exposure).

- [`erlcyc()`](https://rootcoder007.github.io/crimlab/reference/erlcyc.md),
  [`erlinf()`](https://rootcoder007.github.io/crimlab/reference/erlinf.md),
  [`erlrel()`](https://rootcoder007.github.io/crimlab/reference/erlrel.md),
  [`erlisa()`](https://rootcoder007.github.io/crimlab/reference/erlisa.md):
  staffing for cyclic demand by SIPP, lagged SIPP, SPHA, MOL and
  iterative staffing, evaluated exactly on the Mt/M/st(+M) queue with
  rates varying within periods; the six figures and tables 2-9 of Green,
  Kolesar and Soares (2001).

- [`qdes()`](https://rootcoder007.github.io/crimlab/reference/qdes.md)
  and
  [`qdesv()`](https://rootcoder007.github.io/crimlab/reference/qdesv.md)
  simulate the G_t/GI/s_t + GI queue;
  [`erlcyc()`](https://rootcoder007.github.io/crimlab/reference/erlcyc.md)
  and
  [`erlisa()`](https://rootcoder007.github.io/crimlab/reference/erlisa.md)
  take `eval = "sim"` for non-exponential service and patience.

- Forensic statistics:
  [`bbxbay()`](https://rootcoder007.github.io/crimlab/reference/bbxbay.md)
  (Bayesian population rates of a black-box study with examiner
  effects),
  [`cjpost()`](https://rootcoder007.github.io/crimlab/reference/cjpost.md)
  (conjugate posterior of a proportion or a rate),
  [`cmcnt()`](https://rootcoder007.github.io/crimlab/reference/cmcnt.md)
  (congruent matching cells of two cartridge-case surfaces),
  [`detcrv()`](https://rootcoder007.github.io/crimlab/reference/detcrv.md)
  (detection error trade-off (DET) curve and equal error rate),
  [`fmreg()`](https://rootcoder007.github.io/crimlab/reference/fmreg.md)
  (rotation- and scale-invariant registration (Fourier-Mellin)),
  [`frstat()`](https://rootcoder007.github.io/crimlab/reference/frstat.md)
  (FRStat: the ratio of the two error rates at an observed score),
  [`phcorr()`](https://rootcoder007.github.io/crimlab/reference/phcorr.md)
  (phase-only and normalised cross-correlation of two images),
  [`pmeta()`](https://rootcoder007.github.io/crimlab/reference/pmeta.md)
  (inverse-variance meta-analysis and weighted analysis of variance),
  [`pwr2s()`](https://rootcoder007.github.io/crimlab/reference/pwr2s.md)
  (power and sample size of a two-sample comparison of means),
  [`runtst()`](https://rootcoder007.github.io/crimlab/reference/runtst.md)
  (runs test of randomness: above and below, or up and down) and
  [`snpkin()`](https://rootcoder007.github.io/crimlab/reference/snpkin.md)
  (kinship of pairs of individuals from SNP genotypes).

- Shoeprints and images:
  [`pngrd()`](https://rootcoder007.github.io/crimlab/reference/pngrd.md)
  (read a PNG image),
  [`pnmrd()`](https://rootcoder007.github.io/crimlab/reference/pnmrd.md)
  (read a PGM or PPM image),
  [`shprep()`](https://rootcoder007.github.io/crimlab/reference/shprep.md)
  (preprocessing of shoeprint images: contrast and filters),
  [`thrbin()`](https://rootcoder007.github.io/crimlab/reference/thrbin.md)
  (binarisation by minimum cross entropy or Otsu thresholds),
  [`cclab()`](https://rootcoder007.github.io/crimlab/reference/cclab.md)
  (connected regions of a binary shoeprint image),
  [`rgsl()`](https://rootcoder007.github.io/crimlab/reference/rgsl.md)
  (single-linkage clusters of image regions (“cluster elements”)) and
  [`shacc()`](https://rootcoder007.github.io/crimlab/reference/shacc.md)
  (candidates for accidentals and wear on a shoeprint).

- Voice comparison:
  [`wavrd()`](https://rootcoder007.github.io/crimlab/reference/wavrd.md)
  (read a PCM WAV recording),
  [`vadrm()`](https://rootcoder007.github.io/crimlab/reference/vadrm.md)
  (voice activity detection by RMS amplitude),
  [`spgrm()`](https://rootcoder007.github.io/crimlab/reference/spgrm.md)
  (framed power spectra (spectrogram) of a recording),
  [`mfccx()`](https://rootcoder007.github.io/crimlab/reference/mfccx.md)
  (mel-frequency cepstral coefficients with deltas),
  [`cepnm()`](https://rootcoder007.github.io/crimlab/reference/cepnm.md)
  (cepstral mean and variance normalisation and feature warping),
  [`ivtrn()`](https://rootcoder007.github.io/crimlab/reference/ivtrn.md)
  (i-vectors: total variability matrix and extraction),
  [`cldfr()`](https://rootcoder007.github.io/crimlab/reference/cldfr.md)
  (canonical linear discriminant functions for i-vectors) and
  [`pldalr()`](https://rootcoder007.github.io/crimlab/reference/pldalr.md)
  (two-covariance PLDA likelihood ratio for pairs of i-vectors).

- Learning:
  [`adlas()`](https://rootcoder007.github.io/crimlab/reference/adlas.md)
  (adaptive lasso and lasso with penalty factors),
  [`cnfprd()`](https://rootcoder007.github.io/crimlab/reference/cnfprd.md)
  (conformal prediction intervals and sets for risk forecasts),
  [`dnnfit()`](https://rootcoder007.github.io/crimlab/reference/dnnfit.md)
  (feed-forward neural network with several hidden layers),
  [`gamfit()`](https://rootcoder007.github.io/crimlab/reference/gamfit.md)
  (generalised additive model with a penalised spline for every column),
  [`gaopt()`](https://rootcoder007.github.io/crimlab/reference/gaopt.md)
  and
  [`gasel()`](https://rootcoder007.github.io/crimlab/reference/gaopt.md)
  (genetic algorithm: a general maximiser, and predictor selection),
  [`knnfit()`](https://rootcoder007.github.io/crimlab/reference/knnfit.md)
  (k-nearest-neighbour classification and regression),
  [`knnsm()`](https://rootcoder007.github.io/crimlab/reference/knnsm.md)
  (nearest-neighbour smoother),
  [`krrfit()`](https://rootcoder007.github.io/crimlab/reference/krrfit.md)
  (kernelised regression with radial and ANOVA kernels),
  [`ldafit()`](https://rootcoder007.github.io/crimlab/reference/ldafit.md)
  (linear and quadratic discriminant analysis),
  [`marsfit()`](https://rootcoder007.github.io/crimlab/reference/marsfit.md)
  (multivariate adaptive regression splines (MARS)),
  [`nbfit()`](https://rootcoder007.github.io/crimlab/reference/nbfit.md)
  (naive Bayes classifier),
  [`qrfor()`](https://rootcoder007.github.io/crimlab/reference/qrfor.md)
  (quantile regression forests),
  [`rcalib()`](https://rootcoder007.github.io/crimlab/reference/rcalib.md)
  (recalibrate a risk score: logistic (Platt), isotonic or beta),
  [`rfimp()`](https://rootcoder007.github.io/crimlab/reference/rfimp.md)
  (impute missing predictors with a classification forest’s
  proximities),
  [`rsfor()`](https://rootcoder007.github.io/crimlab/reference/rsfor.md)
  (random survival forests),
  [`rspfit()`](https://rootcoder007.github.io/crimlab/reference/rspfit.md)
  (regression splines of several predictors),
  [`ssinf()`](https://rootcoder007.github.io/crimlab/reference/ssinf.md)
  (inference after model selection by sample splitting),
  [`svmkr()`](https://rootcoder007.github.io/crimlab/reference/svmkr.md)
  (support vector machines with a choice of kernel and several classes),
  [`svrfit()`](https://rootcoder007.github.io/crimlab/reference/svrfit.md)
  (support vector regression),
  [`tpsreg()`](https://rootcoder007.github.io/crimlab/reference/tpsreg.md)
  (thin-plate spline regression surface of two predictors),
  [`tvtspl()`](https://rootcoder007.github.io/crimlab/reference/tvtspl.md)
  (training, evaluation and test sets) and
  [`xgbst()`](https://rootcoder007.github.io/crimlab/reference/xgbst.md)
  (second-order (XGBoost-style) gradient boosting, two or more classes).

- Spatial crime analysis:
  [`clgt()`](https://rootcoder007.github.io/crimlab/reference/clgt.md)
  (conditional logit of crime location choice),
  [`grvty()`](https://rootcoder007.github.io/crimlab/reference/grvty.md)
  (gravity model of crime trip distribution),
  [`kdsurf2()`](https://rootcoder007.github.io/crimlab/reference/kdsurf2.md)
  (dual kernel density: ratio, log ratio, difference or sum of two
  surfaces),
  [`lnnidx()`](https://rootcoder007.github.io/crimlab/reference/lnnidx.md)
  (linear nearest-neighbour index along a street network),
  [`mgwreg()`](https://rootcoder007.github.io/crimlab/reference/mgwreg.md)
  (multiscale geographically weighted regression),
  [`spcorr()`](https://rootcoder007.github.io/crimlab/reference/spcorr.md)
  (Moran, Geary and Getis-Ord correlograms by distance band),
  [`grfsim()`](https://rootcoder007.github.io/crimlab/reference/grfsim.md)
  (conditional simulation of a Gaussian random field) and
  [`plncar()`](https://rootcoder007.github.io/crimlab/reference/plncar.md)
  (Poisson-lognormal regression with a CAR area effect by MCMC).

- Scaling:
  [`addcst()`](https://rootcoder007.github.io/crimlab/reference/addcst.md)
  (additive constant for Euclidean dissimilarities),
  [`asymds()`](https://rootcoder007.github.io/crimlab/reference/asymds.md)
  (models of asymmetric proximities),
  [`corran()`](https://rootcoder007.github.io/crimlab/reference/corran.md)
  (correspondence analysis),
  [`gproc()`](https://rootcoder007.github.io/crimlab/reference/gproc.md)
  (generalised Procrustes analysis),
  [`mdsbt()`](https://rootcoder007.github.io/crimlab/reference/mdsbt.md)
  (bootstrap confidence regions for an MDS solution),
  [`udscl()`](https://rootcoder007.github.io/crimlab/reference/udscl.md)
  (unidimensional scaling),
  [`vecunf()`](https://rootcoder007.github.io/crimlab/reference/vecunf.md)
  (vector model of unfolding) and
  [`webip()`](https://rootcoder007.github.io/crimlab/reference/webip.md)
  (weighted Euclidean biplot).

- Queues and operations:
  [`bdq()`](https://rootcoder007.github.io/crimlab/reference/bdq.md)
  (Markovian queues with a waiting-room limit, a finite source or
  state-dependent service),
  [`erlcost()`](https://rootcoder007.github.io/crimlab/reference/erlcost.md)
  (cost-optimal number of servers of an M/M/c queue),
  [`erlmap()`](https://rootcoder007.github.io/crimlab/reference/erlmap.md)
  (reliability of stationary staffing over a grid of cyclic demands),
  [`erltr()`](https://rootcoder007.github.io/crimlab/reference/erltr.md)
  (transient M(t)/M/s(t) queue: the delay a staffing plan achieves),
  [`fluidq()`](https://rootcoder007.github.io/crimlab/reference/fluidq.md)
  (deterministic fluid queue: cumulative arrival and departure curves),
  [`jackcl()`](https://rootcoder007.github.io/crimlab/reference/jackcl.md)
  (closed Jackson network: a fixed population cycling through stages),
  [`jacknw()`](https://rootcoder007.github.io/crimlab/reference/jacknw.md)
  (open Jackson network of service stages),
  [`mgq()`](https://rootcoder007.github.io/crimlab/reference/mgq.md)
  (waits with general service: M/G/1 exactly, G/G/c approximately),
  [`prepri()`](https://rootcoder007.github.io/crimlab/reference/prepri.md)
  (preemptive-resume priority queue with one server),
  [`qmlfit()`](https://rootcoder007.github.io/crimlab/reference/qmlfit.md)
  (maximum-likelihood rates of an observed M/M/1 queue) and
  [`qsamp()`](https://rootcoder007.github.io/crimlab/reference/qsamp.md)
  (queue bookkeeping from observed arrival and service times).

- Forecasts and change points:
  [`crstn()`](https://rootcoder007.github.io/crimlab/reference/crstn.md)
  (intermittent-demand forecasts: Croston, SBA and TSB),
  [`etsfit()`](https://rootcoder007.github.io/crimlab/reference/etsfit.md)
  (exponential smoothing state-space models with automatic selection),
  [`tfarim()`](https://rootcoder007.github.io/crimlab/reference/tfarim.md)
  (transfer-function and intervention ARIMA models),
  [`ediv()`](https://rootcoder007.github.io/crimlab/reference/ediv.md)
  (multiple change points in distribution by energy statistics),
  [`cpelt()`](https://rootcoder007.github.io/crimlab/reference/cpelt.md)
  (multiple changes in mean by PELT) and
  [`gpdmle()`](https://rootcoder007.github.io/crimlab/reference/gpdmle.md)
  (generalised Pareto and extreme-value fits with return levels).

- Road safety and crash models:
  [`cmpreg()`](https://rootcoder007.github.io/crimlab/reference/cmpreg.md)
  (Conway-Maxwell-Poisson regression of counts),
  [`zicnt()`](https://rootcoder007.github.io/crimlab/reference/zicnt.md)
  (zero-inflated and hurdle Poisson and negative binomial regression),
  [`nbmix()`](https://rootcoder007.github.io/crimlab/reference/nbmix.md)
  (finite mixture of negative binomial regressions),
  [`nstlgt()`](https://rootcoder007.github.io/crimlab/reference/nstlgt.md)
  (nested logit for an unordered outcome (crash severity)),
  [`mxlgt()`](https://rootcoder007.github.io/crimlab/reference/mxlgt.md)
  (mixed (random-parameters) logit for an unordered outcome),
  [`spfprd()`](https://rootcoder007.github.io/crimlab/reference/spfprd.md)
  (predictive method: SPF times crash modification factors and
  calibration),
  [`slwin()`](https://rootcoder007.github.io/crimlab/reference/slwin.md)
  (sliding-window and peak-searching screening along a route),
  [`pexcs()`](https://rootcoder007.github.io/crimlab/reference/pexcs.md)
  (probability that a crash type is over-represented, and its excess),
  [`shfpr()`](https://rootcoder007.github.io/crimlab/reference/shfpr.md)
  (shift of proportions of a target collision type after a treatment),
  [`cgba()`](https://rootcoder007.github.io/crimlab/reference/cgba.md)
  (before-after evaluation with a comparison group),
  [`curepl()`](https://rootcoder007.github.io/crimlab/reference/curepl.md)
  (cumulative residual (CURE) plot of a crash-frequency model),
  [`safbc()`](https://rootcoder007.github.io/crimlab/reference/safbc.md)
  (economic appraisal and priority of safety projects) and
  [`ttcpet()`](https://rootcoder007.github.io/crimlab/reference/ttcpet.md)
  (time to collision and post-encroachment time (surrogate safety)).

- Surveys and causal estimates:
  [`ppssmp()`](https://rootcoder007.github.io/crimlab/reference/ppssmp.md)
  (probability-proportional-to-size, balanced and spread samples),
  [`svyrat()`](https://rootcoder007.github.io/crimlab/reference/svyrat.md)
  (ratio and regression estimators, one- and two-phase),
  [`ebwt()`](https://rootcoder007.github.io/crimlab/reference/ebwt.md)
  (entropy balancing weights),
  [`evfac()`](https://rootcoder007.github.io/crimlab/reference/evfac.md)
  (evidence factors: combine independent tests, with partial-rank
  factors) and
  [`gform()`](https://rootcoder007.github.io/crimlab/reference/gform.md)
  (parametric g-formula and g-estimation for a point treatment).

- Proofs: `inst/lean/Eck3.lean` (Eckart-Young for every real matrix,
  rank- deficient ones included: the truncated decomposition is a best
  rank-r approximation with error the sum of the discarded eigenvalues
  of PᵀP), `inst/lean/Tpm2.lean` (the null law of evfac()’s truncated
  product, Fisher’s method included, proved from K independent uniforms)
  and `inst/lean/Rud2.lean` (the recursion of runtst(type = “ud”) counts
  the permutations by their runs up and down).

- [`lagrprt()`](https://rootcoder007.github.io/crimlab/reference/pgsig.md)
  names its mean positions `meanx` and `meany`; before 0.1.0 the first
  was `mean_x`.

- [`ousim()`](https://rootcoder007.github.io/crimlab/reference/ousim.md)
  and
  [`fpdens()`](https://rootcoder007.github.io/crimlab/reference/fpdens.md)
  take sigma as the residual standard error of the drift regression, its
  residual sum of squares over n - 3, as
  [`lm()`](https://rdrr.io/r/stats/lm.html) gives it; before 0.1.0 the
  divisor was n - 2.

- [`scboot()`](https://rootcoder007.github.io/crimlab/reference/scboot.md)
  aligns each replicate before it summarises them (`align = TRUE`, the
  default); `align = FALSE` summarises them as they come, as 0.0.4 did.

- [`smacf()`](https://rootcoder007.github.io/crimlab/reference/smacf.md)
  uses `seed` also when it fits without smoothing; before 0.1.0 that
  path always started from the draw of seed 42. The default 42 gives the
  results of 0.0.4.

- [`sdbthr()`](https://rootcoder007.github.io/crimlab/reference/sdbthr.md)
  takes the neighbour count `z = 4` by default, as
  [`sdbsim()`](https://rootcoder007.github.io/crimlab/reference/sdbsim.md)
  does; before 0.1.0 the default was 1.

- [`nnidx()`](https://rootcoder007.github.io/crimlab/reference/nnidx.md)
  divides the edge-corrected z (`zc`) by Donnelly’s corrected standard
  error, as Dixon (2006) pairs them; before 0.1.0 it used the
  uncorrected Clark-Evans standard error.

- [`gtmp()`](https://rootcoder007.github.io/crimlab/reference/gtmp.md)
  gives a finite `log10mp` for a locus probability below the smallest
  normal double (-400 for `p = 1e-200` at a homozygous locus) where
  0.0.4 gave `-Inf` and `NaN` posteriors with weights.

- `rfor(keep = FALSE)` returns an object of class `rfor`, so
  [`rfprd()`](https://rootcoder007.github.io/crimlab/reference/rfprd.md)
  says the forest was not kept.

- [`thrtst()`](https://rootcoder007.github.io/crimlab/reference/thrtst.md)
  names the quantities whose chains did not move before it reports any
  R-hat, in place of an R-hat of about 3e15.

- [`cntreg()`](https://rootcoder007.github.io/crimlab/reference/cntreg.md)
  finds the dispersion of counts without overdispersion from a score
  whose terms do not cancel, so its estimate no longer depends on the
  last digits of [`log()`](https://rdrr.io/r/base/Log.html);
  overdispersed fits change only in their last digits.

- [`lostay()`](https://rootcoder007.github.io/crimlab/reference/lostay.md)
  gives no lognormal or Pareto fit when every stay is the same length,
  on every platform.

## crimlab 0.0.4

- Fixed: `spill` from the command-line program, and from the Python, Go,
  Java, JavaScript and Rust packages, read outside a list when the fit
  it was given named more lagged terms than it had terms (a fit not made
  by `sarml`, as text). Such a fit is now refused. The R function was
  not affected. Found by the fuzzing of every change.
- No function changes. The command-line program and the library build on
  systems with an older C library (glibc before 2.34, where the loader
  and the threads are outside libc): the Makefile and the Python, Go and
  Rust builds name those libraries at the link. A build with an older
  compiler (gcc 8) no longer stops at a warning, and `make install`
  creates each directory in a command of its own.
- A Windows arm64 archive of the command-line program, beside the x86_64
  one; `install.ps1` and the Scoop manifest take the one that fits the
  machine.
- The pages of the package on PyPI, npm, crates.io, pkg.go.dev and Maven
  Central carry the badges of the main README, and the README lists
  every way to install.
- The source archive no longer carries build output of the Python
  package, which the archive of 0.0.3 included by mistake.
- The Linux wheels on PyPI are a tenth of their size: the extension was
  built with debug records (about 40 MB a wheel at 0.0.3), and is now
  built without them. A wheel over 20 MB stops the build.
- A notice of a newer release. In an interactive R session, attaching
  the package says in one line when a newer release exists, and
  `import crimlab` does the same at the Python prompt or in a notebook:
  the page of the latest release is asked for at most once a day, with a
  limit of two seconds, and a script or a test never asks.
  `options(crimlab.update = FALSE)` in R, or the environment variable
  `CRIMLAB_NO_UPDATE_CHECK`, turns it off. The command-line program asks
  only when told to, with `crimlab --update`, and keeps nothing. Nothing
  is sent but that request.

## crimlab 0.0.3

- No function changes. The command-line build can lower the compiler
  flags of its JSON layer alone (`JOPT`), which the Fedora package does
  on riscv64: that one file took the emulated builders over an hour, and
  the packages of 0.0.2 were not built there.

## crimlab 0.0.2

- The fits of
  [`ppmlfe()`](https://rootcoder007.github.io/crimlab/reference/ppmlfe.md),
  [`ivfe()`](https://rootcoder007.github.io/crimlab/reference/ivfe.md),
  [`ppmlcf()`](https://rootcoder007.github.io/crimlab/reference/ppmlcf.md),
  [`expgmm()`](https://rootcoder007.github.io/crimlab/reference/expgmm.md),
  [`fepnl()`](https://rootcoder007.github.io/crimlab/reference/fepnl.md),
  [`gmmpnl()`](https://rootcoder007.github.io/crimlab/reference/gmmpnl.md),
  [`didfe()`](https://rootcoder007.github.io/crimlab/reference/didfe.md),
  [`rdloc()`](https://rootcoder007.github.io/crimlab/reference/rdloc.md)
  and
  [`sarml()`](https://rootcoder007.github.io/crimlab/reference/sarml.md)
  answer to the usual accessors:
  [`coef()`](https://rdrr.io/r/stats/coef.html),
  [`confint()`](https://rdrr.io/r/stats/confint.html),
  [`vcov()`](https://rdrr.io/r/stats/vcov.html) and
  [`nobs()`](https://rdrr.io/r/stats/nobs.html) (help page `racc`). The
  intervals are the fit’s own, at its own level.

- A file written under a name with no suffix is given one:
  [`wrtxtfb()`](https://rootcoder007.github.io/crimlab/reference/wrtxtfb.md)
  adds `.txt`, and
  [`yoycsv()`](https://rootcoder007.github.io/crimlab/reference/yoycsv.md),
  [`yoytsv()`](https://rootcoder007.github.io/crimlab/reference/yoycsv.md),
  [`yoyjs()`](https://rootcoder007.github.io/crimlab/reference/yoycsv.md),
  [`yoymd()`](https://rootcoder007.github.io/crimlab/reference/yoycsv.md),
  [`yoyhtml()`](https://rootcoder007.github.io/crimlab/reference/yoyhtml.md)
  and
  [`yoypdf()`](https://rootcoder007.github.io/crimlab/reference/yoyhtml.md)
  the suffix of their format. Each returns the path it wrote.

- The rOpenSci standards notes describe the package as it is now: the
  regression standards are documented (`src/srrre.h`), the general and
  spatial notes written when the package was small are brought up to
  date, every internal R function has a roxygen comment, and
  `tests/README.md` says how the full test suite is switched on.

- The argument that names a method is `mthd` (it was `meth`), and so is
  the part of a result that records it: in
  [`lodimp()`](https://rootcoder007.github.io/crimlab/reference/lodimp.md),
  [`stgdid()`](https://rootcoder007.github.io/crimlab/reference/stgdid.md),
  [`wcbx()`](https://rootcoder007.github.io/crimlab/reference/wcbx.md),
  [`sarml()`](https://rootcoder007.github.io/crimlab/reference/sarml.md),
  [`cortbl()`](https://rootcoder007.github.io/crimlab/reference/cortbl.md),
  [`topcors()`](https://rootcoder007.github.io/crimlab/reference/topcors.md),
  [`evfilt()`](https://rootcoder007.github.io/crimlab/reference/evfilt.md),
  [`scboot()`](https://rootcoder007.github.io/crimlab/reference/scboot.md),
  [`chomap()`](https://rootcoder007.github.io/crimlab/reference/chomap.md),
  [`smmap()`](https://rootcoder007.github.io/crimlab/reference/smmap.md)
  and
  [`co2fp()`](https://rootcoder007.github.io/crimlab/reference/co2fp.md),
  in R and in every other language. A call that names the old argument
  is refused.

- Plots are black and grey on a white ground with a black frame and a
  bold title, as a journal prints them: the tinted panel and its grid
  are no longer the default. `plotopt(palette = "okabe")` brings the
  colours back, and `plotopt(grid = TRUE, panel = "#EEF1F6")` the panel
  and grid. The `"grey"` palette starts at black and has no grey too
  pale to read on white.

- Intervals are drawn with a cap at each end.
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) of
  [`evtst()`](https://rootcoder007.github.io/crimlab/reference/evtst.md)
  and
  [`stgdid()`](https://rootcoder007.github.io/crimlab/reference/stgdid.md)
  with `pal = "diverging"` is blue before adoption and red after.
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the
  power curve of `wcbx(mthd = "power")`.
  `plotevgrid(x, style = "stata")`, and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) of
  [`evtst()`](https://rootcoder007.github.io/crimlab/reference/evtst.md)
  and
  [`stgdid()`](https://rootcoder007.github.io/crimlab/reference/stgdid.md)
  with it, draws hollow points joined by a line with dashed intervals.
  The Goodman-Bacon panel of `plot(didfe())` names the two-way estimate
  its line marks.

- New functions for the review of restrictive confinement, after the
  analyses of Sprott and Doob (2021) and of Sprott, Doob and
  Iftene (2021) of Canada’s Structured Intervention Units, in R and in
  every other language.
  [`rvwtim()`](https://rootcoder007.github.io/crimlab/reference/rvwtim.md):
  whether a review due by a set day was held, the stays past that day
  never reviewed, and how long the reviews held took.
  [`entcmp()`](https://rootcoder007.github.io/crimlab/reference/entcmp.md):
  the days of a stay on which an entitlement (hours out of cell, human
  contact) was missed, by how often, with the hours received on those
  days and the part refusals account for.
  [`dmvar()`](https://rootcoder007.github.io/crimlab/reference/dmvar.md):
  whether decision makers decide alike, with each one’s rate, the
  chi-square test, and the test with the small ones and with each one
  left out.

- New plots. [`plot()`](https://rdrr.io/r/graphics/plot.default.html) of
  `wcbx(mthd = "perm")` draws the permuted statistics of each outcome
  with the observed one, as a histogram or a density (the result now
  keeps them, as `null`, in every language).
  `plot(didfe(loo = TRUE), type = "hist")` draws the leave-one-out
  estimates as a histogram with a summary.
  [`plotcoh()`](https://rootcoder007.github.io/crimlab/reference/plotcoh.md)
  draws the mean outcome of each adoption cohort around its adoption,
  and returns the points in every language.
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) of
  [`yoypx()`](https://rootcoder007.github.io/crimlab/reference/yoypx.md)
  with `what = "value"` draws the values over the periods.

- The command-line program and the library are built with the arithmetic
  of SSE2 on 32-bit x86, as every other platform computes. With x87
  arithmetic and a distribution’s options (link-time optimisation, no
  frame pointer) three results of the test table differed in their last
  digits, and the openSUSE i586 package of 0.0.1 failed its checks. A
  build that names `-mfpmath` itself keeps its choice.

- A check of CRAN runs one test file, the compiled self-test of every
  kernel and one call of every exported function; the whole suite, which
  takes minutes, runs in the project’s own checks on every push
  (`NOT_CRAN=true`).

- The package installs faster: R compiles its C++ sources in 40 groups
  (a unity build, `src/u_*.cpp`) and no longer one file at a time, so
  the headers are read 40 times, not 337. Nothing a caller sees changes.

- Outside R the plots are drawn too. `plotsvg()` (Python, Go, Rust,
  Java, JavaScript and the command line) runs a plot function on its
  arguments and returns the picture as a standalone SVG document with
  the rows drawn:
  [`plotlrnz()`](https://rootcoder007.github.io/crimlab/reference/plotlrnz.md),
  [`plotgain()`](https://rootcoder007.github.io/crimlab/reference/plotrdg.md),
  [`plotcdfs()`](https://rootcoder007.github.io/crimlab/reference/plotrdg.md),
  [`plotrdg()`](https://rootcoder007.github.io/crimlab/reference/plotrdg.md),
  [`plotvln()`](https://rootcoder007.github.io/crimlab/reference/plotrdg.md),
  [`plothex()`](https://rootcoder007.github.io/crimlab/reference/plotrdg.md),
  [`plotfnl()`](https://rootcoder007.github.io/crimlab/reference/plotlrnz.md),
  [`plotcal()`](https://rootcoder007.github.io/crimlab/reference/plotcal.md),
  [`plotmult()`](https://rootcoder007.github.io/crimlab/reference/plotcal.md),
  [`plotbump()`](https://rootcoder007.github.io/crimlab/reference/plotcal.md),
  [`plothrz()`](https://rootcoder007.github.io/crimlab/reference/plotcal.md),
  [`plotevgrid()`](https://rootcoder007.github.io/crimlab/reference/plotevgrid.md)
  and
  [`plotcoh()`](https://rootcoder007.github.io/crimlab/reference/plotcoh.md),
  and every result R draws with
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html)
  ([`evtst()`](https://rootcoder007.github.io/crimlab/reference/evtst.md),
  [`stgdid()`](https://rootcoder007.github.io/crimlab/reference/stgdid.md),
  [`synthc()`](https://rootcoder007.github.io/crimlab/reference/synthc.md),
  [`sdidx()`](https://rootcoder007.github.io/crimlab/reference/sdidx.md),
  [`didfe()`](https://rootcoder007.github.io/crimlab/reference/didfe.md),
  [`cntreg()`](https://rootcoder007.github.io/crimlab/reference/cntreg.md),
  [`kmrec()`](https://rootcoder007.github.io/crimlab/reference/kmrec.md),
  [`rdloc()`](https://rootcoder007.github.io/crimlab/reference/rdloc.md),
  [`indgap()`](https://rootcoder007.github.io/crimlab/reference/indgap.md)
  and the rest, 109 plots in all;
  [`bandx()`](https://rootcoder007.github.io/crimlab/reference/bandx.md)
  is left to R, since its plot needs a statistic given as an R
  function), with the choices `type`, `what`, `units` and `terms` of
  those plots and the look of the R plots (black and grey, a black
  frame, a bold title; `palette = "okabe"` for colours, `grid = TRUE`
  for a grid). One drawing code in the C++ core serves every language.

- [`plot()`](https://rdrr.io/r/graphics/plot.default.html) of
  [`synthc()`](https://rootcoder007.github.io/crimlab/reference/synthc.md)
  and
  [`sdidx()`](https://rootcoder007.github.io/crimlab/reference/sdidx.md)
  draws the treated path solid and its comparison dashed, as plain
  lines, with a dotted line where the policy was adopted.
  `plot(x, type = "o")` puts a point mark on every period, as before.

- Every package carries the title of the R package, “Statistical Toolkit
  for Criminology and Sociolegal Research”: the Python, JavaScript,
  Rust, Java and Go packages, the command’s manual page, the C header
  and the Homebrew, Scoop, Debian, RPM and container descriptions said
  “criminology and sociolegal statistics”. The README of the Python,
  JavaScript and Rust packages, which is what each registry shows, says
  how to cite crimlab.

- Fixed: `ecolrg(family = "negbin")` on counts with no overdispersion.
  The search for the size sends it off without bound there, and past
  about ten million its score is no more than rounding; on 32-bit x86
  without SSE2 (x87 arithmetic) a step taken from that noise ended at a
  wrong fit, with a lower likelihood. The search now ends at the cap
  once the size passes a million, where the fit is the Poisson fit to
  six digits. Results elsewhere do not change.

- The tests of the command run on x87 as well: its test table compares
  the numbers inside a text result, and two cases whose last digits
  differ there have a bound.

## crimlab 0.0.1

- The results of the Indigenous health and wellbeing functions have
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) methods: gaps
  between groups with their intervals
  ([`indgap()`](https://rootcoder007.github.io/crimlab/reference/indgap.md),
  [`trchlthgap()`](https://rootcoder007.github.io/crimlab/reference/trchlthgap.md)),
  wellness beside distress
  ([`dualcont()`](https://rootcoder007.github.io/crimlab/reference/dualcont.md),
  [`welprof()`](https://rootcoder007.github.io/crimlab/reference/welprof.md),
  [`holbal()`](https://rootcoder007.github.io/crimlab/reference/holbal.md)),
  community indices and Community Well-Being scores
  ([`commidx()`](https://rootcoder007.github.io/crimlab/reference/commidx.md),
  [`cnscwb()`](https://rootcoder007.github.io/crimlab/reference/cnscwb.md),
  [`cwbscr()`](https://rootcoder007.github.io/crimlab/reference/cwbscr.md)),
  standardised prevalence
  ([`stdprev()`](https://rootcoder007.github.io/crimlab/reference/stdprev.md)),
  ordered ratings
  ([`ordcmp()`](https://rootcoder007.github.io/crimlab/reference/ordcmp.md))
  and change between surveys
  ([`healchg()`](https://rootcoder007.github.io/crimlab/reference/healchg.md)).
  A dot plot keeps every row label, in letters sized to the rows, and
  leaves room for its key above the data; lines over periods written as
  text (“2020/21”) are drawn in the order given and labelled as written.

- Open data:
  [`odtab()`](https://rootcoder007.github.io/crimlab/reference/odtab.md)
  loads a table of the project’s open data service by its key and
  [`odls()`](https://rootcoder007.github.io/crimlab/reference/odtab.md)
  lists the tables, with their rows, columns and SHA-256. Everything
  about a table is read from the service’s manifest at the time of the
  call, so a table its publisher replaces is loaded as it is now, with
  no new release. A file is used only when its SHA-256 is the one the
  manifest lists; tables are kept in
  `tools::R_user_dir("crimlab", "cache")` while they still match. `cols`
  picks columns without regard to case or underscores, and `base` (or
  `options(crimlab.data)`) points at a mirror.

- Placement volatility and alert complexity:
  [`plcvol()`](https://rootcoder007.github.io/crimlab/reference/plcvol.md)
  counts the changes of placement region in each person-year (within a
  record and between consecutive records) and
  [`alrtcx()`](https://rootcoder007.github.io/crimlab/reference/alrtcx.md)
  the distinct alert configurations its records span, as defined in
  Ruhela’s study of Ontario’s restrictive confinement records.
  [`otpyr()`](https://rootcoder007.github.io/crimlab/reference/otpyr.md)
  reduces a release of those records (a data frame, or a key of the open
  data service read by
  [`odtab()`](https://rootcoder007.github.io/crimlab/reference/odtab.md))
  to one row per person and fiscal year, finding the columns without
  regard to case or underscores and taking the fiscal years from the
  data.
  [`cxvol()`](https://rootcoder007.github.io/crimlab/reference/cxvol.md)
  gives, pooled or for each fiscal year, the descriptives, the crude
  rate ratio, the one-to-one propensity matching, the count model with a
  random intercept per regional cluster and the bounds on the effect
  without ignorability;
  [`cxdml()`](https://rootcoder007.github.io/crimlab/reference/cxdml.md)
  the interactive double machine learning estimates (ATE and ATTE);
  [`cxyoy()`](https://rootcoder007.github.io/crimlab/reference/cxyoy.md)
  the year-over-year table of regional changes per 1,000 placements and
  per 1,000 person-years with exact intervals. A single fiscal year with
  a year term, or a sample with no complex or no other person-year, is
  refused in words.
  [`cntmix()`](https://rootcoder007.github.io/crimlab/reference/cntmix.md)
  fits a Poisson or negative binomial count with a normal random
  intercept per cluster by the Laplace approximation, and
  [`cxsim()`](https://rootcoder007.github.io/crimlab/reference/cxsim.md)
  simulates the bias, spread and coverage of the estimators, with or
  without an unobserved confounder.

- [`ctabx()`](https://rootcoder007.github.io/crimlab/reference/ctabx.md)
  bounds Cramer’s V right at any total: for a chi-square past about
  1.5e6 (a 2 x 2 table of 1e8 counts) both bounds in R fell below the
  estimate, with warnings from R’s
  [`pchisq()`](https://rdrr.io/r/stats/Chisquare.html), and on the
  command line and in Python the bounds took 149 s at 1e9 counts. R, the
  command line and Python now take them from one routine of the core, an
  integral of the noncentral chi-square whose work does not grow with
  the counts (about a millisecond a bound, to 1e-14 of references of 34
  to 40 digits). With `exact = TRUE` the odds ratio of a 2 x 2 table and
  its interval are summed about their mode: a table of 1e6 counts took a
  minute.

- [`pwranv()`](https://rootcoder007.github.io/crimlab/reference/pwranv.md)
  gives power 1 for a large effect (0.9999999486 at `f = 1000`) and
  returns at once for any `f`; `f = 2^31` and larger never returned.

- [`gstr()`](https://rootcoder007.github.io/crimlab/reference/gstr.md)
  takes the same time whatever the counts: the binomial tail of its
  exposure test summed the terms one by one (20 s for counts near 2e6
  with `nsim = 0`, no end for larger ones).

- [`opteffort()`](https://rootcoder007.github.io/crimlab/reference/ltrlrng.md)
  gives finite efforts that add to the total for any total: from about
  1e4 the multiplier underflowed and the first cell’s effort was `Inf`.

- [`locgi()`](https://rootcoder007.github.io/crimlab/reference/locgi.md),
  [`olsdx()`](https://rootcoder007.github.io/crimlab/reference/olsdx.md)
  and
  [`sarml()`](https://rootcoder007.github.io/crimlab/reference/sarml.md)
  give the same results for values shifted by a constant (and
  [`locgi()`](https://rootcoder007.github.io/crimlab/reference/locgi.md)
  for values scaled): with values large next to their spread
  [`locgi()`](https://rootcoder007.github.io/crimlab/reference/locgi.md)’s
  z-values moved by 0.4 (1e8) or became `NaN` (1e9),
  [`olsdx()`](https://rootcoder007.github.io/crimlab/reference/olsdx.md)
  moved its slope (1e6) or refused the column as collinear (1e7) and
  [`sarml()`](https://rootcoder007.github.io/crimlab/reference/sarml.md)
  refused it (1e6).

- [`gtwreg()`](https://rootcoder007.github.io/crimlab/reference/gtwreg.md)
  fits an integer `x` with `cons = FALSE` (it stopped in R’s C words).

- [`plothrz()`](https://rootcoder007.github.io/crimlab/reference/plotcal.md)
  refuses a period that is not finite; with one it never returned.

- Refusals and warnings start with the function’s name, in the package’s
  words: about forty functions refused some inputs in base R’s words (a
  date where a column name goes, a function where a vector goes, text
  that is not valid UTF-8, a path in a folder that does not exist, a
  count past what can be allocated, a 1 x 1 matrix for a number), and
  the warnings of
  [`stdprev()`](https://rootcoder007.github.io/crimlab/reference/stdprev.md),
  [`dosebin()`](https://rootcoder007.github.io/crimlab/reference/dosebin.md),
  [`hetfx()`](https://rootcoder007.github.io/crimlab/reference/hetfx.md)
  and
  [`jntx()`](https://rootcoder007.github.io/crimlab/reference/jntx.md)
  did not name their function. A text argument that is not valid UTF-8
  is refused in R as on the command line (“`ref` holds text that is not
  valid UTF-8”); in Python with the same words.
  [`plotgain()`](https://rootcoder007.github.io/crimlab/reference/plotrdg.md)
  no longer says that counts whose total overflows are all 0. A date or
  a time given where the scaling and IRT models take a count (`burn`,
  `nsamp`, `ndim`, `maxit`) is refused; it was read as its days or
  seconds since 1970 and ran for hours.

- [`dktflw()`](https://rootcoder007.github.io/crimlab/reference/dktflw.md)
  takes its clearance intervals from the core’s beta quantile, as the
  command line does: R’s lost its digits, with warnings, once one count
  was 1e13 times the other.

- Proofs: `inst/lean/Volat.lean` (the two measures: bounds, the cases of
  no change and of one record, relabelling, order of the records with a
  counterexample and the sorted case, adding a record, pooling, weighted
  and unweighted means, and two counterexamples on what alert complexity
  counts), `inst/lean/Ident.lean` (identification by adjustment,
  weighting and augmentation, double robustness, exact matching, the
  log-link rate ratio, a negative control, Manski’s bounds and the
  non-identification of the counterfactual arm) and
  `inst/lean/Custody.lean` (Lakner’s average daily population, length of
  stay and expansion estimator with the manual’s worked examples, and
  the arithmetic of year-over-year changes, including what a
  first-to-last column means once a year is added).
  [`proof()`](https://rootcoder007.github.io/crimlab/reference/proof.md)
  lists them.

- [`odtab()`](https://rootcoder007.github.io/crimlab/reference/odtab.md)
  gives the values the file holds: every column is read as text and
  becomes numbers only when each value is a plain decimal number held
  exactly, so identifiers such as `"007"`, `"7"` and `"0007"` stay
  distinct and a column of `"F"` stays text (it became `FALSE`). A line
  with more or fewer fields than the header is refused, naming the line
  (a long line was wrapped into a row of its own), and so is a table
  whose number of rows is not the one the manifest lists. The manifest
  reader takes all JSON: an empty key, a string of any length (one of a
  few megabytes failed in PCRE), and characters past U+FFFF written as
  surrogate pairs.

- Messages quote invalid UTF-8 bytes of the input as `<xx>`, in every
  refusal and warning of the package and of its C++ binding:
  [`dspbm()`](https://rootcoder007.github.io/crimlab/reference/dspbm.md),
  [`clprep()`](https://rootcoder007.github.io/crimlab/reference/clprep.md)
  and about twenty others carried the bytes themselves, and
  [`substr()`](https://rdrr.io/r/base/substr.html) or
  [`grepl()`](https://rdrr.io/r/base/grep.html) on such a message
  failed.

- The keys that join several columns (the person-years of
  [`plcvol()`](https://rootcoder007.github.io/crimlab/reference/plcvol.md)
  and
  [`alrtcx()`](https://rootcoder007.github.io/crimlab/reference/alrtcx.md),
  the units and days of
  [`expjn()`](https://rootcoder007.github.io/crimlab/reference/expjn.md),
  [`smkiv()`](https://rootcoder007.github.io/crimlab/reference/smkiv.md),
  [`ccross()`](https://rootcoder007.github.io/crimlab/reference/ccross.md)
  and
  [`updwn()`](https://rootcoder007.github.io/crimlab/reference/updwn.md))
  no longer merge labels holding a carriage return: each value is
  escaped before the values are joined, so no label can imitate the
  join.

- [`qltyrcd()`](https://rootcoder007.github.io/crimlab/reference/qltyrcd.md)
  reads its flags once: a vector of a million flags took minutes,
  copying a row per value, and is now read in a fraction of a second.

- Arguments of the wrong type are refused in the package’s words, not
  base R’s:
  [`gtwreg()`](https://rootcoder007.github.io/crimlab/reference/gtwreg.md)
  takes `x = NULL` (a model with the constant only, which stopped on its
  column names) and refuses a function or an environment as `x`;
  [`grdbin()`](https://rootcoder007.github.io/crimlab/reference/grdbin.md)
  a `col` that is not one name;
  [`xfrvrf()`](https://rootcoder007.github.io/crimlab/reference/xfrvrf.md)
  an `imported` that is not a vector;
  [`dagcol()`](https://rootcoder007.github.io/crimlab/reference/dagcol.md)
  a `triple` that is not labels;
  [`lrcce()`](https://rootcoder007.github.io/crimlab/reference/lrcce.md)
  an `x` that names no column; the plots a `col` that is not colours (a
  function was warned about, a data frame failed in the graphics).

- The help of
  [`vrfpol()`](https://rootcoder007.github.io/crimlab/reference/vrfpol.md)
  says what it refuses with an R error: only a `poll` that is not one
  pollutant name, as the command line refuses it; it said the function
  never stops with an R error.

- [`bayout()`](https://rootcoder007.github.io/crimlab/reference/bayout.md)
  gives R’s [`qnbinom()`](https://rdrr.io/r/stats/NegBinomial.html)
  bound for every reference sum, in R, the command line and Python. For
  sums near 4,800 (a week of about 800) the probability of 0 was a
  subnormal number: the bound came out too low (805 for 856, raising
  alarms wrongly) and for nearby sums the search never ended
  (`bayout(1:810)` did not return). The quantile is now a search of at
  most about 160 evaluations of the distribution function, and the
  Poisson quantile of the command line and Python takes the same search.

- [`vrfpol()`](https://rootcoder007.github.io/crimlab/reference/vrfpol.md)
  is in `clab_jrun()`, the command line and Python, with the report R
  gives: the demo data are R’s draws, and the exposure file is read as R
  reads plain and gzip UTF-8 text. A bzip2 or xz file and UTF-16, UTF-32
  or Latin-1 text, which R decodes, are an error report outside R.

- New:
  [`tabrpt()`](https://rootcoder007.github.io/crimlab/reference/tabrpt.md),
  one call on a published table:
  [`catchk()`](https://rootcoder007.github.io/crimlab/reference/catchk.md)
  on its groups,
  [`yoypx()`](https://rootcoder007.github.io/crimlab/reference/yoypx.md)
  on the change between periods,
  [`grprr()`](https://rootcoder007.github.io/crimlab/reference/grprr.md)
  on the rates and
  [`trndrr()`](https://rootcoder007.github.io/crimlab/reference/trndrr.md)
  on each group’s trend.

- New:
  [`ovrchk()`](https://rootcoder007.github.io/crimlab/reference/ovrchk.md)
  flags the cells of a coded table of oversight reports that are not of
  the form of their field (a real date, a count, a flag) or of a pattern
  such as a case number.

- New:
  [`ovrkwd()`](https://rootcoder007.github.io/crimlab/reference/ovrkwd.md)
  marks the reports that mention the words of keyword groups, whole
  words in any case, with a preset for mental health and race and any
  groups of one’s own.

- New:
  [`ovrsoc()`](https://rootcoder007.github.io/crimlab/reference/ovrsoc.md)
  counts the subject officials of an oversight report by the first of
  six rules that applies (a roster, numbered tags, a plural, a singular
  mention, a statement of none) and says which rule and words gave the
  count.

- New:
  [`ovrpar()`](https://rootcoder007.github.io/crimlab/reference/ovrpar.md)
  codes police oversight reports into the fields of a schema
  ([`ovrsch()`](https://rootcoder007.github.io/crimlab/reference/ovrsch.md)),
  by rules that are deterministic and offline, one row per report.

- New:
  [`ovrsch()`](https://rootcoder007.github.io/crimlab/reference/ovrsch.md),
  the field schemas of oversight reports: each field read by a rule
  (text after a cue, a number, a date in the cue’s sentence, numbered
  tags, a flag and others), with a preset for the director’s reports of
  Ontario’s Special Investigations Unit.

- New:
  [`ovrdte()`](https://rootcoder007.github.io/crimlab/reference/ovrdte.md)
  reads the first date written out in a text, in English or French, as
  `YYYY-MM-DD`.

- New:
  [`ovrtxt()`](https://rootcoder007.github.io/crimlab/reference/ovrtxt.md),
  the plain text of a police oversight report’s page, with each block on
  a line of its own so that section headings stand alone; the first of
  the tools that code oversight reports.

- New:
  [`synfix()`](https://rootcoder007.github.io/crimlab/reference/synfix.md)
  draws example data in the shape of a published table: presets with the
  columns of Ontario’s corrections tables (segregation, deaths in
  custody, use of force), or any table given as the values of its
  columns. The draws are R’s after
  [`set.seed()`](https://rdrr.io/r/base/Random.html), in every language.

- New:
  [`pscred()`](https://rootcoder007.github.io/crimlab/reference/pscred.md),
  the credit for custody before sentence under s. 719(3) and (3.1) of
  the Criminal Code, at up to one and a half days a day, and the time
  left to serve.

- New:
  [`olsdx()`](https://rootcoder007.github.io/crimlab/reference/olsdx.md),
  least squares with the checks Algahtany, Kumar and Barclay (2022)
  report for their weather and crime regressions (standardised
  coefficients, tolerance and variance inflation, the Durbin-Watson
  statistic, leverage, studentised residuals and Cook’s distance) and
  the expected count, or a new month’s, at given weather.

- Preset `laniyonu-gent-cnt`: a count-model adaptation of the tract
  design of Laniyonu (2018), whose own models are spatial Durbin models
  of the logged stops per resident: stops on the three-level
  gentrification factor (the `gent` recipe, eligible tracts that did not
  gentrify the reference) with the population as the offset and the
  crime and 311 controls, for
  [`cntreg()`](https://rootcoder007.github.io/crimlab/reference/cntreg.md).

- New:
  [`dagcol()`](https://rootcoder007.github.io/crimlab/reference/dagcol.md),
  the colliders of a directed acyclic graph given by its edges, shielded
  or not (v-structures), and whether a given triple is one.

- New:
  [`tpsurf()`](https://rootcoder007.github.io/crimlab/reference/tpsurf.md),
  a thin-plate spline surface through values at points in the plane
  (Duchon 1977), smoothed by `lam`, on a grid with
  [`print()`](https://rdrr.io/r/base/print.html) and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) methods.

- New:
  [`eofst()`](https://rootcoder007.github.io/crimlab/reference/eofst.md),
  the empirical orthogonal functions of a matrix of periods by places:
  spatial patterns, their series over time and the share of the variance
  of each.

- New:
  [`prpmap()`](https://rootcoder007.github.io/crimlab/reference/prpmap.md),
  a proportional symbol map: circles whose areas are proportional to the
  values, drawn largest first.

- New:
  [`ptmap()`](https://rootcoder007.github.io/crimlab/reference/ptmap.md),
  a point map in base graphics, with clusters from
  [`dbscn()`](https://rootcoder007.github.io/crimlab/reference/dbscn.md)
  or given, each in its own colour and shape with its number at its
  centre;
  [`dbscn()`](https://rootcoder007.github.io/crimlab/reference/dbscn.md)
  results now have a
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) method that
  draws them through it.

- New:
  [`smmap()`](https://rootcoder007.github.io/crimlab/reference/smmap.md),
  small multiples of a choropleth map, one panel per period with the
  breaks and colours shared by every period.

- New:
  [`chomap()`](https://rootcoder007.github.io/crimlab/reference/chomap.md),
  a choropleth map in base graphics from polygon coordinates, with no
  spatial package: quantile, equal or given class breaks computed in the
  compiled kernel.

- New:
  [`gocoef()`](https://rootcoder007.github.io/crimlab/reference/gocoef.md),
  the slopes of a
  [`gologt()`](https://rootcoder007.github.io/crimlab/reference/gologt.md)
  fit laid out by threshold, with their standard errors and Wald tests.

- New:
  [`gologt()`](https://rootcoder007.github.io/crimlab/reference/gologt.md),
  the generalised ordered logit (Peterson and Harrell 1990; Williams
  2006): an intercept and slopes for each threshold of an ordered
  outcome, chosen covariates held parallel, with the Wald test of each
  covariate’s slopes and the likelihood-ratio test against proportional
  odds.

- New:
  [`ulcate()`](https://rootcoder007.github.io/crimlab/reference/ulcate.md),
  the U-learner of conditional average treatment effects (Kunzel et
  al. 2019) on the cross-fitted learners of
  [`dmlx()`](https://rootcoder007.github.io/crimlab/reference/dmlx.md),
  with a final learner of its own and a clipped denominator.

- New:
  [`xpshap()`](https://rootcoder007.github.io/crimlab/reference/xpshap.md),
  the sampling Shapley values of Strumbelj and Kononenko (2014) for
  single predictions, with their standard errors.

- New:
  [`xpale()`](https://rootcoder007.github.io/crimlab/reference/xpale.md),
  the accumulated local effects of one input (Apley and Zhu 2020), with
  the binning and centring of their ‘ALEPlot’.

- New:
  [`xpcp()`](https://rootcoder007.github.io/crimlab/reference/xpcp.md),
  ceteris paribus profiles: the prediction for single rows as one input
  moves over a grid.

- New:
  [`xppdp()`](https://rootcoder007.github.io/crimlab/reference/xppdp.md),
  the partial dependence of a prediction on one input (Friedman 2001)
  over an even or a quantile grid.

- New:
  [`xpimp()`](https://rootcoder007.github.io/crimlab/reference/xpimp.md),
  the permutation importance of a risk tool’s inputs (Breiman 2001;
  Fisher, Rudin and Dominici 2019), for an R function or the learners of
  [`suplrn()`](https://rootcoder007.github.io/crimlab/reference/suplrn.md),
  with the shuffles drawn in the compiled core and returned.

- New:
  [`mipmm()`](https://rootcoder007.github.io/crimlab/reference/mipmm.md),
  multiple imputation of numeric columns by predictive mean matching in
  chained equations, with an analysis pooled by Rubin’s rules and the
  degrees of freedom of Barnard and Rubin, after
  [`mcartst()`](https://rootcoder007.github.io/crimlab/reference/mcartst.md).

- New:
  [`rscchi()`](https://rootcoder007.github.io/crimlab/reference/rscchi.md),
  the Rao-Scott test of independence in a two-way table from a
  stratified, clustered and weighted survey, first and second order and
  as an F, with the generalised design effects, beside
  [`svymx()`](https://rootcoder007.github.io/crimlab/reference/svymx.md)
  and
  [`ctabx()`](https://rootcoder007.github.io/crimlab/reference/ctabx.md).

- New:
  [`rcttml()`](https://rootcoder007.github.io/crimlab/reference/rcttml.md),
  targeted maximum likelihood for a randomised trial with covariate
  adjustment (Moore and van der Laan 2009), for continuous and binary
  outcomes, beside the g-computation and the difference in means.

- New:
  [`trnsp()`](https://rootcoder007.github.io/crimlab/reference/trnsp.md),
  a trial’s average effect transported to a target population, or
  generalised to the population it came from, by the outcome model and
  by inverse odds weighting, with bootstrap errors.

- New:
  [`gensw()`](https://rootcoder007.github.io/crimlab/reference/gensw.md),
  the sampling score of a trial against its target population and the
  weights that generalise or transport its units, with the logit
  standardised difference, Tipton’s generalisability index, the
  effective size and the covariate balance.

- New:
  [`specrv()`](https://rootcoder007.github.io/crimlab/reference/specrv.md),
  the specification curve of Simonsohn, Simmons and Nelson (2020): the
  treatment’s estimate for every outcome and every subset of optional
  covariates, with the joint inference of the median, the count
  significant and the summed t against permuted or bootstrapped null
  curves.

- New:
  [`plntfx()`](https://rootcoder007.github.io/crimlab/reference/plntfx.md),
  the recovery of planted effects: the outcome shuffled, an effect of
  known size added to the treated and the analysis run again, reporting
  bias, spread, coverage and rejection.

- New:
  [`falsctl()`](https://rootcoder007.github.io/crimlab/reference/falsctl.md),
  falsification with negative-control outcomes: the treatment’s
  coefficient on outcomes it cannot affect, with classical or HC1
  errors, Kennedy’s permutation p-values and an adjustment for the
  number of controls.

- New:
  [`pwrsim()`](https://rootcoder007.github.io/crimlab/reference/pwrsim.md),
  the power of a two-arm trial by simulation, for normal, binary or
  count outcomes, unequal arms and Welch’s or the permutation test, with
  its Monte Carlo error.

- New:
  [`pwranv()`](https://rootcoder007.github.io/crimlab/reference/pwranv.md),
  the power of the one-way analysis of variance from the noncentral F
  distribution, or the group size that reaches a given power.

- New:
  [`blkprm()`](https://rootcoder007.github.io/crimlab/reference/blkprm.md),
  the permutation test of a treatment effect with the assignment
  permuted within blocks, by enumeration or by draws, for the difference
  in means or the block-weighted difference.

- New:
  [`rndalc()`](https://rootcoder007.github.io/crimlab/reference/rndalc.md),
  randomisation lists by simple, permuted-block or stratified block
  randomisation from a seed, the same list in R and on the command line.

- [`plotrdg()`](https://rootcoder007.github.io/crimlab/reference/plotrdg.md)
  and
  [`plotvln()`](https://rootcoder007.github.io/crimlab/reference/plotrdg.md)
  take their densities from the compiled kernel that the command line
  and the other languages use, so the curve is the same everywhere and
  on every version of R. The kernel agrees with
  [`stats::density()`](https://rdrr.io/r/stats/density.html) of R 4.3
  and later to rounding.

- New:
  [`cemtch()`](https://rootcoder007.github.io/crimlab/reference/cemtch.md),
  coarsened exact matching (Iacus, King and Porro 2012) with the weights
  for the effect on the treated and the L1 imbalance, as Sampson and
  Winter (2018) match lead-exposed children.

- New:
  [`lrcce()`](https://rootcoder007.github.io/crimlab/reference/lrcce.md),
  the CS-ARDL long-run effects and adjustment speed from the unit
  estimates of
  [`ccepnl()`](https://rootcoder007.github.io/crimlab/reference/ccepnl.md),
  as Ditzen (2021) sets them out.

- New:
  [`ifesc()`](https://rootcoder007.github.io/crimlab/reference/ifesc.md),
  the generalized synthetic control of Xu (2017) on the interactive
  fixed effects model of Bai (2009), with staggered adoption, the number
  of factors by cross-validation and a bootstrap of units.

- New: `ppmlcf(family = "nb")`, the control function with a negative
  binomial second stage and a cluster bootstrap of both stages, as
  Feigenbaum and Muller (2016) estimate lead’s effect on homicide.

- New: `ivfe(se = "dk")`, the standard errors of Driscoll and Kraay
  (1998), robust to correlation across units and over time, as Batkeyev
  and DeRemer (2023) report them.

- New:
  [`idwint()`](https://rootcoder007.github.io/crimlab/reference/idwint.md)
  carries monitor readings to places by inverse-distance weighting of
  the nearest monitors and averages them by zone, as Rahman et
  al. (2023), Wongchanapai et al. (2025) and Wesselbaum (2022) assign
  exposure;
  [`gtwreg()`](https://rootcoder007.github.io/crimlab/reference/gtwreg.md)
  is the geographically and temporally weighted regression of Kuo and
  Putra (2021), its bandwidth and time scale chosen by cross-validation
  or AICc;
  [`asrule()`](https://rootcoder007.github.io/crimlab/reference/asrule.md)
  gives the association rules between two binned variables that
  Wongchanapai et al. (2025) mine with Apriori.

- The command line computes the quantiles and medians of
  [`jntx()`](https://rootcoder007.github.io/crimlab/reference/jntx.md),
  `ccross(ns =)` and
  [`dosebin()`](https://rootcoder007.github.io/crimlab/reference/dosebin.md)
  as R’s [`quantile()`](https://rdrr.io/r/stats/quantile.html) and
  [`median()`](https://rdrr.io/r/stats/median.html) do, and the
  restricted cubic spline’s cube as a product in both, so that a spline
  surface of
  [`jntx()`](https://rootcoder007.github.io/crimlab/reference/jntx.md)
  is the same fit in R and outside it (it differed by about 1e-8).

- Fixed, after a review of the checks:
  [`ppmlfe()`](https://rootcoder007.github.io/crimlab/reference/ppmlfe.md)
  and
  [`ivfe()`](https://rootcoder007.github.io/crimlab/reference/ivfe.md)
  with `se = "twoway"` and other than two fixed effects,
  [`rddens()`](https://rootcoder007.github.io/crimlab/reference/rddens.md)
  and
  [`rdloc()`](https://rootcoder007.github.io/crimlab/reference/rdloc.md)
  with fewer than 10 rows,
  [`rdloc()`](https://rootcoder007.github.io/crimlab/reference/rdloc.md)
  with a constant treatment, a refused row of
  [`polbrdarea()`](https://rootcoder007.github.io/crimlab/reference/polbrdarea.md)
  and an outcome
  [`polbrdn()`](https://rootcoder007.github.io/crimlab/reference/polbrdn.md)
  lacks for PM2.5 are refused in words that name what is wrong;
  [`tailwd()`](https://rootcoder007.github.io/crimlab/reference/tailwd.md)
  refuses a negative speed and `dwnexp(lonlat = TRUE)` a latitude past
  90;
  [`windiv()`](https://rootcoder007.github.io/crimlab/reference/windiv.md)
  gives winds that cancel, and calm, no direction (`NA`); a whole number
  past 2147483647 is refused naming that limit; and the bin labels of
  [`invsn()`](https://rootcoder007.github.io/crimlab/reference/invsn.md),
  [`dosebin()`](https://rootcoder007.github.io/crimlab/reference/dosebin.md)
  and
  [`updwn()`](https://rootcoder007.github.io/crimlab/reference/updwn.md)
  write `Inf` without a space, as the command line does.

- Fixed: Python
  [`orrisk()`](https://rootcoder007.github.io/crimlab/reference/orrisk.md)
  refused `or_`, although an argument named as a Python keyword takes a
  final underscore elsewhere (`from_`, `lambda_`).

- Fixed:
  [`inlhist()`](https://rootcoder007.github.io/crimlab/reference/inlhist.md)
  lost a value when the range of the values overflowed
  (`c(-1e308, 1e308)`); the breaks are now built from halves there.

- [`windiv()`](https://rootcoder007.github.io/crimlab/reference/windiv.md)
  with very narrow sectors builds its column names in less than half the
  time: each edge is formatted once.

- [`ccross()`](https://rootcoder007.github.io/crimlab/reference/ccross.md)
  takes a day column of ISO date text or of days since 1970-01-01, as
  the command line gives dates, and
  [`smkiv()`](https://rootcoder007.github.io/crimlab/reference/smkiv.md)
  reads ISO date text as dates, in R and on the command line alike;
  before, R’s
  [`ccross()`](https://rootcoder007.github.io/crimlab/reference/ccross.md)
  refused numbers and the command line could not give
  [`smkiv()`](https://rootcoder007.github.io/crimlab/reference/smkiv.md)
  dates.

- Fixed:
  [`irtem()`](https://rootcoder007.github.io/crimlab/reference/irtem.md),
  [`optcls()`](https://rootcoder007.github.io/crimlab/reference/optcls.md),
  [`dwnom()`](https://rootcoder007.github.io/crimlab/reference/dwnom.md),
  [`cjrirt()`](https://rootcoder007.github.io/crimlab/reference/cjrirt.md),
  [`nomll()`](https://rootcoder007.github.io/crimlab/reference/nomll.md),
  [`irtlik()`](https://rootcoder007.github.io/crimlab/reference/irtlik.md)
  and
  [`nombt()`](https://rootcoder007.github.io/crimlab/reference/nombt.md)
  accepted votes other than 1, 0 and `NA`, and a matrix of no votes;
  they refuse them now in the words of
  [`anomin()`](https://rootcoder007.github.io/crimlab/reference/anomin.md).
  [`ordocl()`](https://rootcoder007.github.io/crimlab/reference/ordocl.md)
  refuses a matrix of no responses, and a vector at once.

- Fixed:
  [`clncolnms()`](https://rootcoder007.github.io/crimlab/reference/clncolnms.md)
  could return repeated names (`c("x", "x", "x_2")` gave `"x_2"` twice);
  a number whose name is taken is now skipped. A tab inside a name is a
  word break, as the help says, and no longer deleted.

- Fixed:
  [`mcartst()`](https://rootcoder007.github.io/crimlab/reference/mcartst.md)
  refused columns in different units (income next to a rate) as
  collinear; the rank check and the EM step’s eigenvalue floor are now
  on the scale of the correlations.

- Fixed: `rdloc(bw = "ik")` and
  [`rddens()`](https://rootcoder007.github.io/crimlab/reference/rddens.md)
  refused a running variable in metres or in thousands of kilometres;
  the bandwidths now scale with the running variable, and the estimates
  do not change.

- Fixed:
  [`ppmlfe()`](https://rootcoder007.github.io/crimlab/reference/ppmlfe.md),
  [`ivfe()`](https://rootcoder007.github.io/crimlab/reference/ivfe.md)
  and the other least-squares fits refused columns about 1e7 apart in
  scale as collinear; a column is now judged against its own size, and a
  column the fixed effects absorb is found by an explicit check in
  [`didfe()`](https://rootcoder007.github.io/crimlab/reference/didfe.md),
  [`wcbx()`](https://rootcoder007.github.io/crimlab/reference/wcbx.md)
  and the tests of
  [`ivfe()`](https://rootcoder007.github.io/crimlab/reference/ivfe.md).

- Fixed:
  [`plot.lnkpr()`](https://rootcoder007.github.io/crimlab/reference/plotm.md)
  returned an ROC curve of `NA` and an area of `NA` when some crimes
  were unsolved; the pairs with an unsolved crime are now left out, as
  [`lnkpr()`](https://rootcoder007.github.io/crimlab/reference/lnkpr.md)
  leaves them out of its fit, and the area is the model’s AUC.

- [`polrpttxt()`](https://rootcoder007.github.io/crimlab/reference/vrfpol.md)
  is in `clab_jrun()`, the command line and Python: it writes the text
  of a
  [`vrfpol()`](https://rootcoder007.github.io/crimlab/reference/vrfpol.md)
  report given as JSON, its numbers as R’s
  [`sprintf()`](https://rdrr.io/r/base/sprintf.html) and
  [`format()`](https://rdrr.io/r/base/format.html) write them.
  [`vrfpol()`](https://rootcoder007.github.io/crimlab/reference/vrfpol.md)
  itself runs in R only.

- [`yoypdf()`](https://rootcoder007.github.io/crimlab/reference/yoyhtml.md)
  is in `clab_jrun()`, the command line and Python, writing the PDF R
  writes; without `file` the PDF is returned as text, and
  [`yoywr()`](https://rootcoder007.github.io/crimlab/reference/yoywr.md)
  there writes PDF too.

- [`yoyhtml()`](https://rootcoder007.github.io/crimlab/reference/yoyhtml.md)
  is in `clab_jrun()`, the command line and Python, writing the page R
  writes; without `file` the page is returned as text, and
  [`yoywr()`](https://rootcoder007.github.io/crimlab/reference/yoywr.md)
  there writes HTML too.

- [`prechk()`](https://rootcoder007.github.io/crimlab/reference/prechk.md)
  is in `clab_jrun()`, the command line and Python, with the publishers’
  codes of `codes.tsv` built into the command line as the presets are
  (`cli/codes.sh` writes `cli/codes.inc`, and CI checks it is up to
  date).

- [`plotopt()`](https://rootcoder007.github.io/crimlab/reference/blpal.md)
  is in `clab_jrun()`, the command line and Python, where no session
  keeps options: it checks the options given as R does and returns them
  with the defaults for the others.

- [`plotevgrid()`](https://rootcoder007.github.io/crimlab/reference/plotevgrid.md)
  is in `clab_jrun()`, the command line and Python: its `x` maps each
  panel to a result of
  [`evtst()`](https://rootcoder007.github.io/crimlab/reference/evtst.md)
  or
  [`stgdid()`](https://rootcoder007.github.io/crimlab/reference/stgdid.md),
  or to the rows `evtm`, `est`, `lo` and `hi` themselves.

- [`plothex()`](https://rootcoder007.github.io/crimlab/reference/plotrdg.md)
  returns its hexagons in order of row, then column, in every locale (it
  ordered them by [`table()`](https://rdrr.io/r/base/table.html) of text
  keys, which sorts in the session’s collation), and is in
  `clab_jrun()`, the command line and Python with the same order.

- [`co2fp()`](https://rootcoder007.github.io/crimlab/reference/co2fp.md)
  is in `clab_jrun()`, the command line and Python as the conversion it
  makes: the caller gives the wall and CPU seconds (and, where measured,
  the machine’s CPU accounting and the RAPL counters before and after)
  and gets R’s result without `value`. Timing an expression stays in R.

- [`hwpwr()`](https://rootcoder007.github.io/crimlab/reference/hwpwr.md)
  is in `clab_jrun()`, the command line and Python. The result holds the
  rows R returns, the interval `dt` and the last reading as text
  (`snap`), which a later call takes as `since`; R keeps the last two as
  attributes.

- [`plotrdg()`](https://rootcoder007.github.io/crimlab/reference/plotrdg.md)
  and
  [`plotvln()`](https://rootcoder007.github.io/crimlab/reference/plotrdg.md)
  are in `clab_jrun()`, the command line and Python, returning the rows
  R returns (without the quartiles
  [`plotvln()`](https://rootcoder007.github.io/crimlab/reference/plotrdg.md)
  keeps as an attribute). Their densities come from a kernel that
  reproduces [`stats::density()`](https://rdrr.io/r/stats/density.html):
  the bandwidth rules nrd0, nrd, ucv, bcv and SJ, the binning, the FFT
  convolution and the interpolation, equal to R’s to rounding. In R both
  still call [`stats::density()`](https://rdrr.io/r/stats/density.html).

- New:
  [`dwnexp()`](https://rootcoder007.github.io/crimlab/reference/dwnexp.md)
  builds downwind-exposure instruments from sources of pollution and the
  wind: the sector and transport-wedge rules of Bao and Da (2026) for
  smoke plumes that move from day to day, and the angle and distance
  instrument of Ayesh (2023) for fixed sources.
  [`tailwd()`](https://rootcoder007.github.io/crimlab/reference/tailwd.md)
  gives the tailwind component along a flight course, from which
  Hener (2022) builds the instrument of the landing direction for
  aircraft noise.

- New:
  [`invsn()`](https://rootcoder007.github.io/crimlab/reference/invsn.md)
  takes `by` and `rule` to turn readings into one inversion per day, as
  Batkeyev and DeRemer (2023) require every three-hourly reading of a
  day to be inverted.

- The help pages of
  [`windiv()`](https://rootcoder007.github.io/crimlab/reference/windiv.md),
  [`ivfe()`](https://rootcoder007.github.io/crimlab/reference/ivfe.md),
  [`ppmlcf()`](https://rootcoder007.github.io/crimlab/reference/ppmlcf.md),
  [`smkiv()`](https://rootcoder007.github.io/crimlab/reference/smkiv.md)
  and
  [`ccross()`](https://rootcoder007.github.io/crimlab/reference/ccross.md)
  cite the designs of Karamik and von Graevenitz (2022), Sarmiento
  (2020), Batkeyev and DeRemer (2023), Hener (2022), Bao and Da

  2026. and Rahman et al. (2023), with the arguments that reproduce
        each.

- New:
  [`dirsim()`](https://rootcoder007.github.io/crimlab/reference/dirsim.md)
  draws compositions from a Dirichlet distribution (a gamma variate per
  part over its row sum), from R’s generator, so that
  [`set.seed()`](https://rdrr.io/r/base/Random.html) and
  [`rgamma()`](https://rdrr.io/r/stats/GammaDist.html) give the same
  draws; for testing a compositional analysis such as
  [`clrilr()`](https://rootcoder007.github.io/crimlab/reference/clrilr.md)
  before real measurements exist.

- New:
  [`evlx()`](https://rootcoder007.github.io/crimlab/reference/evlx.md)
  takes `true`, a true value other than the null to set the estimate
  against, as the argument of that name in the ‘EValue’ package.

- Fixed: the second sweep found 25 more functions
  ([`lodimp()`](https://rootcoder007.github.io/crimlab/reference/lodimp.md),
  [`lnroc()`](https://rootcoder007.github.io/crimlab/reference/lnroc.md),
  [`ibench()`](https://rootcoder007.github.io/crimlab/reference/ibench.md),
  [`synexp()`](https://rootcoder007.github.io/crimlab/reference/synexp.md),
  [`bndxw()`](https://rootcoder007.github.io/crimlab/reference/bndxw.md),
  [`rptvic()`](https://rootcoder007.github.io/crimlab/reference/rptvic.md),
  [`etohlr()`](https://rootcoder007.github.io/crimlab/reference/etohlr.md),
  [`mndla()`](https://rootcoder007.github.io/crimlab/reference/mndla.md),
  [`crchyp()`](https://rootcoder007.github.io/crimlab/reference/crchyp.md),
  [`clrilr()`](https://rootcoder007.github.io/crimlab/reference/clrilr.md),
  …) whose compiled readers asked for the length of `NULL`, a function
  or an environment; they now refuse it in words.

- Fixed, after a second sweep: a function given as `est` to the exposure
  designs, `end` of a point
  [`datumpmap()`](https://rootcoder007.github.io/crimlab/reference/ltrlrng.md),
  a list for the data of
  [`expconcidx()`](https://rootcoder007.github.io/crimlab/reference/expconcidx.md),
  [`exprspplr()`](https://rootcoder007.github.io/crimlab/reference/exprspplr.md)
  and
  [`polbrdarea()`](https://rootcoder007.github.io/crimlab/reference/polbrdarea.md),
  `ref` and a single `p2` of
  [`jntx()`](https://rootcoder007.github.io/crimlab/reference/jntx.md),
  a bootstrap `seed` past an integer in the exposure estimators, an `x`
  of
  [`sarml()`](https://rootcoder007.github.io/crimlab/reference/sarml.md)
  that is not numbers, an
  [`onlsmry()`](https://rootcoder007.github.io/crimlab/reference/onlsmry.md)
  accumulator without its state, an infinite `cnts` of
  [`bandx()`](https://rootcoder007.github.io/crimlab/reference/bandx.md),
  a non-numeric `source` of
  [`advdif2d()`](https://rootcoder007.github.io/crimlab/reference/pgsig.md),
  an object without a `crs` in
  [`crsof()`](https://rootcoder007.github.io/crimlab/reference/crsof.md),
  invalid text in
  [`pbbnd()`](https://rootcoder007.github.io/crimlab/reference/pbbnd.md)
  and a table of no rows in
  [`yoysmry()`](https://rootcoder007.github.io/crimlab/reference/yoysmry.md)
  used to fail in R’s words; each is now refused in the package’s, and
  [`ccross()`](https://rootcoder007.github.io/crimlab/reference/ccross.md)
  names itself where it named
  [`plcday()`](https://rootcoder007.github.io/crimlab/reference/plcday.md).

- Fixed:
  [`kscan()`](https://rootcoder007.github.io/crimlab/reference/kscan.md)’s
  Monte Carlo p-values used to depend on the order of the rows for a
  given seed (the times were shuffled over the rows as given); the
  shuffles now run over the incidents in the order of their coordinates
  and times. The p-values for a given seed change once; the clusters do
  not.

- Fixed:
  [`ctabx()`](https://rootcoder007.github.io/crimlab/reference/ctabx.md)
  of a table of zeros used to print “n = NA” and give no statistics;
  such a table has no total, and it is now refused (here and on the
  command line).

- Fixed, one function at a time:
  [`bufas()`](https://rootcoder007.github.io/crimlab/reference/bufas.md)
  multiplied a factor or text `r` for its default `buf` before checking
  it (a warning or “non-numeric argument to binary operator”);
  [`gtmp()`](https://rootcoder007.github.io/crimlab/reference/gtmp.md)
  tested a function `q` for `NA` with a warning; the `rgnmap*()` checks
  turned a function into text;
  [`ppmlfe()`](https://rootcoder007.github.io/crimlab/reference/ppmlfe.md),
  [`ppmlcf()`](https://rootcoder007.github.io/crimlab/reference/ppmlcf.md)
  and
  [`expgmm()`](https://rootcoder007.github.io/crimlab/reference/expgmm.md)
  converted a `maxit` past an integer with a warning;
  [`yoypdf()`](https://rootcoder007.github.io/crimlab/reference/yoyhtml.md)
  did not check `lag`;
  [`dstnskch()`](https://rootcoder007.github.io/crimlab/reference/dstnskch.md),
  [`rsvsmp()`](https://rootcoder007.github.io/crimlab/reference/rsvidx.md),
  [`relbl()`](https://rootcoder007.github.io/crimlab/reference/grdrcd.md),
  [`grdrcd()`](https://rootcoder007.github.io/crimlab/reference/grdrcd.md)
  and
  [`grdlvls()`](https://rootcoder007.github.io/crimlab/reference/grdlvls.md)
  took a function for their values or labels;
  [`crfno2()`](https://rootcoder007.github.io/crimlab/reference/crfpm25.md),
  [`crfpm25()`](https://rootcoder007.github.io/crimlab/reference/crfpm25.md)
  and
  [`polbrdn()`](https://rootcoder007.github.io/crimlab/reference/polbrdn.md)
  failed quoting a function as an outcome or pollutant. Each now refuses
  in its own words.

- Fixed: a colour index past the range of an integer (`col = 1e300`,
  `Inf`) used to pass the plots’ colour check with a coercion warning,
  or fail in [`col2rgb()`](https://rdrr.io/r/grDevices/col2rgb.html)
  (“numerical color values must be \>= 0”), in 12 plot functions; it is
  now refused as any bad colour (“`col` must be colours.”). A 1 x 1
  matrix for a number such as `bins` used to be accepted with a
  recycling warning; it is now refused.

- Fixed: a file path longer than a path can be (1e6 characters) used to
  reach [`path.expand()`](https://rdrr.io/r/base/path.expand.html) and
  its warning (“expanded path length … would be too long”) in
  [`co2fp()`](https://rootcoder007.github.io/crimlab/reference/co2fp.md),
  [`raplok()`](https://rootcoder007.github.io/crimlab/reference/raplok.md),
  [`wrtxtfb()`](https://rootcoder007.github.io/crimlab/reference/wrtxtfb.md)
  and the `yoy*()` writers; it is now refused, at most 4096 bytes.

- Fixed: text that is not valid UTF-8 given for an argument used to stop
  49 functions inside base R’s string functions (“invalid multibyte
  string”, “input string 1 is invalid UTF-8”) or, in a title, at the
  graphics device; the shared text check now refuses it first, naming
  the argument
  ([`bandx()`](https://rootcoder007.github.io/crimlab/reference/bandx.md),
  [`dstfit()`](https://rootcoder007.github.io/crimlab/reference/dstfit.md),
  [`gplume()`](https://rootcoder007.github.io/crimlab/reference/pgsig.md),
  [`fylbl()`](https://rootcoder007.github.io/crimlab/reference/yoylbl.md),
  the `yoy*()` writers, the descriptive statistics, the plots’ `main`,
  …), and a refusal that quotes such text shows its bytes.

- Fixed: `NULL`, a function or an environment given for a vector
  argument used to reach the compiled code and fail there in R’s words
  (“LENGTH or similar applied to NULL object”, “cannot coerce type
  ‘builtin’ to vector”), in 31 functions
  ([`calaud()`](https://rootcoder007.github.io/crimlab/reference/calaud.md),
  [`fairdf()`](https://rootcoder007.github.io/crimlab/reference/fairdf.md),
  [`tmpaud()`](https://rootcoder007.github.io/crimlab/reference/tmpaud.md),
  [`lodimp()`](https://rootcoder007.github.io/crimlab/reference/lodimp.md),
  [`trnmat()`](https://rootcoder007.github.io/crimlab/reference/trnmat.md),
  [`fairsim()`](https://rootcoder007.github.io/crimlab/reference/fairsim.md),
  …); it is now refused in the package’s (“`area` must be a vector, got
  NULL.”).

- New:
  [`ccepnl()`](https://rootcoder007.github.io/crimlab/reference/ccepnl.md)
  estimates dynamic heterogeneous panels as Chudik and Pesaran (2015)
  set out: `ylag` lags of the outcome among the regressors, `lags` lags
  of the cross-section averages (by default the integer part of
  `T^(1/3)` when `ylag > 0`), the mean group estimator and its variance,
  and the half-panel jackknife (`bias = "jack"`) or recursive mean
  adjustment (`bias = "rma"`), with the uncorrected estimate alongside
  in `mg0`. The pooled estimator is not made for dynamic models
  (`pool`), as their theory is that of the mean group estimator. Calls
  without the new arguments give the results they gave.

- New:
  [`ccepnl()`](https://rootcoder007.github.io/crimlab/reference/ccepnl.md)
  reports the heterogeneity-bias test of the pooled estimator of Juodis
  and Reese (2026, `hb`) and the number of factors the averages identify
  by their two regularized procedures (`nfac`), and offers the fixed-T
  variance of the pooled estimator of Brown, Schmidt and Wooldridge
  (2026, `pvar = "bsw"`). The help page sets out the five lessons of
  Juodis and Reese and what each asks of a user.

- New:
  [`gmmpnl()`](https://rootcoder007.github.io/crimlab/reference/gmmpnl.md)
  returns the residuals in levels (`resid`), for Pesaran’s test of
  cross-sectional dependence and Moran’s I on each year, and the joint
  test as xtabond2 prints it (`xwald`); its help page maps each estimate
  and test of Andreatta et al. (2023) to a call and has an example of
  their specification on simulated data.

- Changed: `gmmpnl(small = TRUE)` now makes the small-sample corrections
  as xtabond2 3.7.2 computes them (Roodman 2009): the conventional
  one-step variance and `sigma2` times `w / (w - k)`, the robust and
  two-step variances times `(n - 1) / (n - k) G / (G - 1)`, and t and F
  on `n - q - c` or `G - c` degrees of freedom; it used `n / (n - k)`
  throughout. The joint test counts its degrees of freedom as the
  program does, with or without `small`. `small = TRUE` is refused with
  one group, or with no more transformed rows than coefficients.

- Fixed:
  [`xcser()`](https://rootcoder007.github.io/crimlab/reference/xcser.md)
  used to report r = 0 with an interval, p = 1 and nonzero
  cross-correlations for a constant series whose mean rounds
  (`rep(1, 10)`, `rep(0.1, 10)`); a correlation with a constant series
  is undefined, and
  [`xcser()`](https://rootcoder007.github.io/crimlab/reference/xcser.md)
  and the command line now refuse it, naming the series.

- Fixed: the other statistics that divide by the spread of the data used
  to return numbers for a constant input whose mean rounds
  (`rep(0.1, n)`, `rep(1 / 3, n)`), where they refused a constant with
  an exact mean:
  [`gearc()`](https://rootcoder007.github.io/crimlab/reference/gearc.md),
  [`lmorn()`](https://rootcoder007.github.io/crimlab/reference/lmorn.md),
  [`locgi()`](https://rootcoder007.github.io/crimlab/reference/locgi.md)
  and
  [`bvmor()`](https://rootcoder007.github.io/crimlab/reference/bvmor.md)
  (Geary’s C, local Moran, G and the bivariate Moran are undefined),
  [`txcal()`](https://rootcoder007.github.io/crimlab/reference/txcal.md)
  (no calibration line),
  [`rdloc()`](https://rootcoder007.github.io/crimlab/reference/rdloc.md)
  (no Imbens-Kalyanaraman bandwidth),
  [`pcdtst()`](https://rootcoder007.github.io/crimlab/reference/pcdtst.md)
  (a pair with a constant unit, now skipped) and the Jarque-Bera test of
  [`fepnl()`](https://rootcoder007.github.io/crimlab/reference/fepnl.md).
  They now refuse it, or skip it, as for any constant.
  `locgi(star = FALSE)` gives `NaN` for the one unit whose value differs
  from all the others (its reference values are constant).
  [`cmpsc()`](https://rootcoder007.github.io/crimlab/reference/cmpsc.md)
  gives no correlation to a stretch that does not vary, as
  [`cor()`](https://rdrr.io/r/stats/cor.html) does, instead of one made
  of the rounding of its running sums.
  [`ecolrg()`](https://rootcoder007.github.io/crimlab/reference/ecolrg.md)
  and
  [`evfilt()`](https://rootcoder007.github.io/crimlab/reference/evfilt.md)
  refuse a covariate column that does not vary (it cannot be told from
  the intercept), naming it, and
  [`evfilt()`](https://rootcoder007.github.io/crimlab/reference/evfilt.md)
  an outcome that does not vary.

- Fixed:
  [`hsacc()`](https://rootcoder007.github.io/crimlab/reference/hsacc.md)
  used to break ties in the predicted score at the cut-off of `top` by
  the order of the rows, so that reordering the cells changed the hit
  rate, PAI, PEI and RRI (0.571 or 0.536 at `top = 0.2` in one example);
  and `nmax` broke ties in density the same way. The new argument `ties`
  says which tied cells are hot: `"in"` (all, the default), `"out"`
  (none) or `"frac"` (each by the share of their area still needed);
  `nmax` takes the larger of equally dense cells first. The result no
  longer depends on the order of the rows; without ties at the cut-off
  it is as before.

- Fixed: the point patterns and distance functions used to run without
  end, or until the machine was stopped, on extreme radii and
  magnitudes: a radius or distance of 5e-324
  ([`ripk()`](https://rootcoder007.github.io/crimlab/reference/ripk.md),
  [`ripenv()`](https://rootcoder007.github.io/crimlab/reference/ripenv.md),
  [`dbscn()`](https://rootcoder007.github.io/crimlab/reference/dbscn.md),
  [`knxnr()`](https://rootcoder007.github.io/crimlab/reference/knxnr.md)
  and the other functions on the shared grid of points), a radius of 1e9
  ([`ripk()`](https://rootcoder007.github.io/crimlab/reference/ripk.md),
  [`ripenv()`](https://rootcoder007.github.io/crimlab/reference/ripenv.md)),
  `opteffort(W = 5e-324)`,
  [`dstfit()`](https://rootcoder007.github.io/crimlab/reference/dstfit.md)
  and
  [`yoypx()`](https://rootcoder007.github.io/crimlab/reference/yoypx.md)
  on counts of 1e50 and
  [`smixm()`](https://rootcoder007.github.io/crimlab/reference/smixm.md)
  on coordinates of 1e200. The grid now starts from the smallest normal
  double and its searches stop at its edge;
  [`opteffort()`](https://rootcoder007.github.io/crimlab/reference/ltrlrng.md)
  refuses a `W` whose densities underflow or overflow; the goodness of
  fit of
  [`dstfit()`](https://rootcoder007.github.io/crimlab/reference/dstfit.md)’s
  discrete fits looks only at the jumps of the data;
  [`yoypx()`](https://rootcoder007.github.io/crimlab/reference/yoypx.md)
  refuses counts above 2^53 for its exact test;
  [`smixm()`](https://rootcoder007.github.io/crimlab/reference/smixm.md)
  and
  [`sglmx()`](https://rootcoder007.github.io/crimlab/reference/sglmx.md)
  refuse points whose squared distances overflow; and the optimisers
  stop on an infinite start or search direction. Results for other
  inputs are unchanged.

- Fixed:
  [`arimfc()`](https://rootcoder007.github.io/crimlab/reference/arimfc.md)
  and
  [`sarfc()`](https://rootcoder007.github.io/crimlab/reference/sarfc.md)
  used to refuse a series that does not vary once differenced (a
  constant, a straight line) in the optimiser’s words (“initial value in
  ‘vmmin’ is not finite”); they now say “`y` does not vary once
  differenced: the model has nothing to fit.”, as does the command line.

- Fixed: the command line’s
  [`fylbl()`](https://rootcoder007.github.io/crimlab/reference/yoylbl.md)
  converted an `endyear` of 1e300, `Inf` or `NaN` to a whole number with
  undefined behaviour; like R it now gives `NA` for a year outside the
  range of an integer.
  [`ousim()`](https://rootcoder007.github.io/crimlab/reference/ousim.md)
  counted `days / dt` steps as an integer before checking them (1e16 at
  `dt = 1e-9`), and the periodic baseline of the Hawkes functions its
  integration steps; both are now counted in double first.

- Fixed: the command line and `clab_jrun()` used to copy text that is
  not valid UTF-8 from an argument or a CSV cell into their output,
  which was then not valid JSON; they now refuse it, naming the
  argument, in the words of R (“`group` holds text that is not valid
  UTF-8.”). A NUL byte in a CSV cell used to end the cell’s number
  silently (`4<NUL>0` was read as 4); it is now refused with its row and
  column.

- Fixed: a function that calls another
  ([`runfx()`](https://rootcoder007.github.io/crimlab/reference/exprun.md)
  calls
  [`exprun()`](https://rootcoder007.github.io/crimlab/reference/exprun.md)
  and an estimator,
  [`plmfld()`](https://rootcoder007.github.io/crimlab/reference/plmfld.md)
  [`gplume()`](https://rootcoder007.github.io/crimlab/reference/pgsig.md),
  [`polbrdn()`](https://rootcoder007.github.io/crimlab/reference/polbrdn.md)
  [`crfno2()`](https://rootcoder007.github.io/crimlab/reference/crfpm25.md),
  [`rsvsmp()`](https://rootcoder007.github.io/crimlab/reference/rsvidx.md)
  [`rsvidx()`](https://rootcoder007.github.io/crimlab/reference/rsvidx.md),
  [`xfrvrf()`](https://rootcoder007.github.io/crimlab/reference/xfrvrf.md)
  [`vrfmrg()`](https://rootcoder007.github.io/crimlab/reference/vrfmrg.md),
  [`yoywr()`](https://rootcoder007.github.io/crimlab/reference/yoywr.md)
  the writers, and the exposure functions
  [`ppmlfe()`](https://rootcoder007.github.io/crimlab/reference/ppmlfe.md))
  used to pass on the inner function’s refusals and warnings under the
  inner name (“gplume: …”); they now carry the name of the function
  called
  ([`ccross()`](https://rootcoder007.github.io/crimlab/reference/ccross.md),
  [`dosebin()`](https://rootcoder007.github.io/crimlab/reference/dosebin.md),
  [`hetfx()`](https://rootcoder007.github.io/crimlab/reference/hetfx.md),
  [`jntx()`](https://rootcoder007.github.io/crimlab/reference/jntx.md),
  [`lftab()`](https://rootcoder007.github.io/crimlab/reference/lftab.md),
  [`plcday()`](https://rootcoder007.github.io/crimlab/reference/plcday.md),
  [`plmfld()`](https://rootcoder007.github.io/crimlab/reference/plmfld.md),
  [`polbrdn()`](https://rootcoder007.github.io/crimlab/reference/polbrdn.md),
  [`prechk()`](https://rootcoder007.github.io/crimlab/reference/prechk.md),
  [`rsvsmp()`](https://rootcoder007.github.io/crimlab/reference/rsvidx.md),
  [`runfx()`](https://rootcoder007.github.io/crimlab/reference/exprun.md),
  [`typefx()`](https://rootcoder007.github.io/crimlab/reference/typefx.md),
  [`xfrvrf()`](https://rootcoder007.github.io/crimlab/reference/xfrvrf.md),
  [`yoyhtml()`](https://rootcoder007.github.io/crimlab/reference/yoyhtml.md),
  [`yoywr()`](https://rootcoder007.github.io/crimlab/reference/yoywr.md)).

- Fixed: the choice arguments of the exposure functions
  ([`ppmlfe()`](https://rootcoder007.github.io/crimlab/reference/ppmlfe.md),
  [`ppmlcf()`](https://rootcoder007.github.io/crimlab/reference/ppmlcf.md),
  [`ivfe()`](https://rootcoder007.github.io/crimlab/reference/ivfe.md),
  [`ccross()`](https://rootcoder007.github.io/crimlab/reference/ccross.md),
  [`expgmm()`](https://rootcoder007.github.io/crimlab/reference/expgmm.md),
  [`hetfx()`](https://rootcoder007.github.io/crimlab/reference/hetfx.md),
  [`invsn()`](https://rootcoder007.github.io/crimlab/reference/invsn.md),
  [`jntx()`](https://rootcoder007.github.io/crimlab/reference/jntx.md),
  [`plcday()`](https://rootcoder007.github.io/crimlab/reference/plcday.md),
  [`rdloc()`](https://rootcoder007.github.io/crimlab/reference/rdloc.md),
  [`smkiv()`](https://rootcoder007.github.io/crimlab/reference/smkiv.md),
  [`typefx()`](https://rootcoder007.github.io/crimlab/reference/typefx.md),
  [`updwn()`](https://rootcoder007.github.io/crimlab/reference/updwn.md),
  [`windiv()`](https://rootcoder007.github.io/crimlab/reference/windiv.md))
  used to be refused by
  [`match.arg()`](https://rdrr.io/r/base/match.arg.html) in base R’s
  words (“‘arg’ should be one of …”); they are now refused like every
  other choice (“ppmlfe: `se` must be one of …”).

- Fixed:
  [`hwpwr()`](https://rootcoder007.github.io/crimlab/reference/hwpwr.md)
  used to report as measured a RAPL counter that fell by more than a
  wrap could explain (a reset read as 257 kJ) or read above its range,
  and read counter text that is not a whole decimal number (“0x10”,
  “1.5e3”, an embedded NUL, 26 digits); such rows are now not measured,
  with the reason in `why`. A FIFO in place of a counter used to block
  the call for ever; files are now read only when regular, opened
  without blocking. A library that is not NVML, or an `nvidia-smi` that
  fails, no longer adds a GPU row. `dt` is at most 604800 (a week) and
  `pid` at most 2147483647 (`pid = 2^31` used to be accepted with a
  warning).

- Environmental crime, with offences against the environment as the
  outcome: the LMDI decomposition of a count over the factors of a Kaya
  identity, over time and against a reference region
  ([`lmdix()`](https://rootcoder007.github.io/crimlab/reference/lmdix.md),
  after Duan et al. 2026), the two-way fixed-effects regression of a
  count on drivers with an interaction, standardised coefficients,
  variance inflation factors, simple slopes and the Jarque-Bera test of
  the residuals
  ([`fepnl()`](https://rootcoder007.github.io/crimlab/reference/fepnl.md)),
  and Pesaran’s CD test of cross-sectional dependence
  ([`pcdtst()`](https://rootcoder007.github.io/crimlab/reference/pcdtst.md),
  as Andreatta et al. 2023 use it). They are in `clab_jrun()`, the
  command line and Python.

- Dynamic and heterogeneous panels, for the models Andreatta et
  al. (2023) fit to waste crime: difference and system GMM
  ([`gmmpnl()`](https://rootcoder007.github.io/crimlab/reference/gmmpnl.md),
  Arellano and Bond 1991, Arellano and Bover 1995, Blundell and Bond
  1998, with the instruments of Roodman 2009), one-step and two-step,
  first differences or forward orthogonal deviations, GMM-style
  instruments with lag limits and collapsing, IV-style instruments, the
  robust or conventional one-step variance and Windmeijer’s corrected or
  the uncorrected two-step variance, small-sample t and F statistics, a
  joint Wald or F test, the Arellano-Bond tests, the Sargan, Hansen and
  difference-in-Hansen tests and the instrument count; Wooldridge’s test
  of serial correlation
  ([`wsctst()`](https://rootcoder007.github.io/crimlab/reference/wsctst.md),
  Drukker 2003); and the common correlated effects mean group and pooled
  estimators
  ([`ccepnl()`](https://rootcoder007.github.io/crimlab/reference/ccepnl.md),
  Pesaran 2006), on balanced and unbalanced panels, with a choice of the
  averages taken out. They are in `clab_jrun()`, the command line and
  Python.

- Panels with a repeated unit and period are found by sorting the rows,
  not with a grid of units by periods, which for many units and periods
  could ask for more memory than the rows hold.
  [`pcdtst()`](https://rootcoder007.github.io/crimlab/reference/pcdtst.md)
  and
  [`lmdix()`](https://rootcoder007.github.io/crimlab/reference/lmdix.md)
  refuse a panel whose units by periods pass 2^26 cells.

- Spatial epidemiology and surveillance: Bayes outbreak detection
  ([`bayout()`](https://rootcoder007.github.io/crimlab/reference/bayout.md)),
  exposure within a buffer and by kernel
  ([`bufexp()`](https://rootcoder007.github.io/crimlab/reference/bufexp.md),
  [`kerexp()`](https://rootcoder007.github.io/crimlab/reference/kerexp.md)),
  the Leroux and BYM2 area structures
  ([`lerprc()`](https://rootcoder007.github.io/crimlab/reference/lerprc.md),
  [`bym2sc()`](https://rootcoder007.github.io/crimlab/reference/bym2sc.md)),
  ecological Poisson, negative binomial and zero-inflated regression
  with expected counts
  ([`ecolrg()`](https://rootcoder007.github.io/crimlab/reference/ecolrg.md)),
  eigenvector spatial filtering
  ([`evfilt()`](https://rootcoder007.github.io/crimlab/reference/evfilt.md)),
  the metapopulation SIR model
  ([`spsir()`](https://rootcoder007.github.io/crimlab/reference/spsir.md)),
  Weibull frailty and promotion-time cure models with CAR area effects
  ([`sfrail()`](https://rootcoder007.github.io/crimlab/reference/sfrail.md),
  [`sfcure()`](https://rootcoder007.github.io/crimlab/reference/sfrail.md))
  and the spatial encoding of graph attention
  ([`spbias()`](https://rootcoder007.github.io/crimlab/reference/spbias.md)).
  They are in `clab_jrun()`, the command line and Python.

- Geostatistics on planar coordinates: the empirical semivariogram
  ([`vgemp()`](https://rootcoder007.github.io/crimlab/reference/vgemp.md)),
  variogram models fitted by maximum likelihood
  ([`vgfit()`](https://rootcoder007.github.io/crimlab/reference/vgfit.md)),
  ordinary kriging
  ([`okrge()`](https://rootcoder007.github.io/crimlab/reference/okrge.md)),
  block kriging
  ([`bkrig()`](https://rootcoder007.github.io/crimlab/reference/bkrig.md))
  and its leave-one-out cross-validation
  ([`krigcv()`](https://rootcoder007.github.io/crimlab/reference/krigcv.md)),
  polynomial trend surfaces
  ([`trsurf()`](https://rootcoder007.github.io/crimlab/reference/trsurf.md)),
  the spatial linear model by profile likelihood
  ([`sglmx()`](https://rootcoder007.github.io/crimlab/reference/sglmx.md))
  and the spatial linear mixed model by REML
  ([`smixm()`](https://rootcoder007.github.io/crimlab/reference/smixm.md)),
  with a spatial data object
  ([`spobj()`](https://rootcoder007.github.io/crimlab/reference/spobj.md),
  [`spxy()`](https://rootcoder007.github.io/crimlab/reference/spxy.md),
  [`crsof()`](https://rootcoder007.github.io/crimlab/reference/crsof.md)),
  the specification of a web map
  ([`lfspec()`](https://rootcoder007.github.io/crimlab/reference/lfspec.md))
  and density-weighted sampling of points
  ([`spsamp()`](https://rootcoder007.github.io/crimlab/reference/spsamp.md)).
  They are in `clab_jrun()`, the command line and Python.

- The energy and carbon footprint of a computation
  ([`co2fp()`](https://rootcoder007.github.io/crimlab/reference/co2fp.md)),
  modelled from running time, utilisation and memory (Green Algorithms)
  or measured from the CPU’s RAPL counters
  ([`raplok()`](https://rootcoder007.github.io/crimlab/reference/raplok.md)),
  with the measured energy of other devices added from a table; the
  carbon intensity of electricity by location, offline
  ([`co2int()`](https://rootcoder007.github.io/crimlab/reference/co2int.md),
  [`co2inttab()`](https://rootcoder007.github.io/crimlab/reference/co2int.md)),
  the location found without network access
  ([`dtctloc()`](https://rootcoder007.github.io/crimlab/reference/dtctloc.md))
  and everyday equivalents
  ([`fpeqv()`](https://rootcoder007.github.io/crimlab/reference/fpeqv.md)).
  All but
  [`co2fp()`](https://rootcoder007.github.io/crimlab/reference/co2fp.md),
  which evaluates an R expression, are in `clab_jrun()`, the command
  line and Python.

- Air pollution, for environmental criminology: the exposure-response
  estimate with a bootstrap sensitivity interval
  ([`exprspplr()`](https://rootcoder007.github.io/crimlab/reference/exprspplr.md)),
  by the cross-fitted partially linear regression in the compiled core
  or any estimator with its interface, and the whole pollution-to-health
  pipeline from demo data, a (compressed) CSV or scalars to a report and
  its text
  ([`vrfpol()`](https://rootcoder007.github.io/crimlab/reference/vrfpol.md),
  [`polrpttxt()`](https://rootcoder007.github.io/crimlab/reference/vrfpol.md)).
  [`exprspplr()`](https://rootcoder007.github.io/crimlab/reference/exprspplr.md)
  with its built-in estimator is in `clab_jrun()`, the command line and
  Python; the other two read files and write text in R.

- Scaling and ideal points, for judges, courts, legislators and survey
  respondents: vote agreement
  ([`votagr()`](https://rootcoder007.github.io/crimlab/reference/votagr.md)),
  Aldrich-McKelvey scaling
  ([`amscal()`](https://rootcoder007.github.io/crimlab/reference/amscal.md))
  and its Bayesian form
  ([`bamscl()`](https://rootcoder007.github.io/crimlab/reference/bamscl.md)),
  Basic Space scaling
  ([`bbscal()`](https://rootcoder007.github.io/crimlab/reference/bbscal.md)),
  classical, SMACOF and nonmetric MDS
  ([`cmdsf()`](https://rootcoder007.github.io/crimlab/reference/cmdsf.md),
  [`smacf()`](https://rootcoder007.github.io/crimlab/reference/smacf.md),
  [`nmdsf()`](https://rootcoder007.github.io/crimlab/reference/nmdsf.md),
  [`dblctr()`](https://rootcoder007.github.io/crimlab/reference/dblctr.md),
  [`mdsfit()`](https://rootcoder007.github.io/crimlab/reference/mdsfit.md)),
  Bayesian MDS and unfolding
  ([`bmdsf()`](https://rootcoder007.github.io/crimlab/reference/bmdsf.md),
  [`bunfld()`](https://rootcoder007.github.io/crimlab/reference/bunfld.md)),
  unfolding by least squares and by SMACOF
  ([`mlsmu()`](https://rootcoder007.github.io/crimlab/reference/mlsmu.md),
  [`smunf()`](https://rootcoder007.github.io/crimlab/reference/smunf.md),
  [`unfstr()`](https://rootcoder007.github.io/crimlab/reference/unfstr.md),
  [`ipsrec()`](https://rootcoder007.github.io/crimlab/reference/ipsrec.md)),
  INDSCAL
  ([`indscl()`](https://rootcoder007.github.io/crimlab/reference/indscl.md)),
  Procrustes rotation
  ([`procrs()`](https://rootcoder007.github.io/crimlab/reference/procrs.md)),
  NOMINATE utilities, likelihood, fit and bootstrap
  ([`nomutl()`](https://rootcoder007.github.io/crimlab/reference/nomutl.md),
  [`nompr()`](https://rootcoder007.github.io/crimlab/reference/nompr.md),
  [`nomll()`](https://rootcoder007.github.io/crimlab/reference/nomll.md),
  [`dwnom()`](https://rootcoder007.github.io/crimlab/reference/dwnom.md),
  [`nombt()`](https://rootcoder007.github.io/crimlab/reference/nombt.md)),
  alpha-NOMINATE
  ([`anomin()`](https://rootcoder007.github.io/crimlab/reference/anomin.md)),
  Optimal Classification and its ordered form
  ([`optcls()`](https://rootcoder007.github.io/crimlab/reference/optcls.md),
  [`ordocl()`](https://rootcoder007.github.io/crimlab/reference/ordocl.md)),
  binary IRT by EM
  ([`irtem()`](https://rootcoder007.github.io/crimlab/reference/irtem.md))
  and by Gibbs sampling
  ([`cjrirt()`](https://rootcoder007.github.io/crimlab/reference/cjrirt.md),
  [`irtlik()`](https://rootcoder007.github.io/crimlab/reference/irtlik.md),
  [`irtpst()`](https://rootcoder007.github.io/crimlab/reference/irtpst.md)),
  ordinal and dynamic IRT
  ([`ordirt()`](https://rootcoder007.github.io/crimlab/reference/ordirt.md),
  [`dynirt()`](https://rootcoder007.github.io/crimlab/reference/dynirt.md)),
  anchoring vignettes
  ([`anchv()`](https://rootcoder007.github.io/crimlab/reference/anchv.md)),
  the bootstrap of scaling positions
  ([`scboot()`](https://rootcoder007.github.io/crimlab/reference/scboot.md)),
  normal vectors and cutting lines
  ([`nrmvec()`](https://rootcoder007.github.io/crimlab/reference/nrmvec.md),
  [`cutlns()`](https://rootcoder007.github.io/crimlab/reference/cutlns.md))
  and Wordfish
  ([`wrdfsh()`](https://rootcoder007.github.io/crimlab/reference/wrdfsh.md)).
  The samplers draw from R’s generator seeded as
  [`set.seed()`](https://rdrr.io/r/base/Random.html)
  ([`cjrirt()`](https://rootcoder007.github.io/crimlab/reference/cjrirt.md)
  from Philox), so a chain is the same in every front end. All are in
  `clab_jrun()`, the command line and Python.

- Counts over time and across categories: ARIMA and seasonal ARIMA
  forecasts by exact maximum likelihood
  ([`arimfc()`](https://rootcoder007.github.io/crimlab/reference/arimfc.md),
  [`sarfc()`](https://rootcoder007.github.io/crimlab/reference/sarfc.md)),
  the Ornstein-Uhlenbeck fit, simulation and Fokker-Planck density of a
  count series
  ([`ousim()`](https://rootcoder007.github.io/crimlab/reference/ousim.md),
  [`fpdens()`](https://rootcoder007.github.io/crimlab/reference/fpdens.md)),
  Lotka-Volterra rates of a yearly series
  ([`lvfit()`](https://rootcoder007.github.io/crimlab/reference/lvfit.md))
  and the correlation of counts per unit between categories
  ([`catcor()`](https://rootcoder007.github.io/crimlab/reference/catcor.md)).
  They are in `clab_jrun()`, the command line and Python.

- Regression discontinuity: local-linear sharp and fuzzy estimates with
  the bandwidth of Imbens and Kalyanaraman (2012) or one given, three
  kernels, conventional and robust intervals (Calonico, Cattaneo and
  Titiunik 2014, with the pilot bandwidth equal to the main one),
  heteroskedasticity-robust or clustered errors and placebo cutoffs
  ([`rdloc()`](https://rootcoder007.github.io/crimlab/reference/rdloc.md));
  the density test of McCrary (2008)
  ([`rddens()`](https://rootcoder007.github.io/crimlab/reference/rddens.md)).

- Exposure and crime, checked against the papers: the Newey-West lag of
  `se = "nw"` when `lag` is not given is now the automatic bandwidth of
  Newey and West (1994, equation 2.2) instead of their lag-selection
  parameter `n`, so results with that default change; two-way clustering
  gains the factor of each component (`twc = "each"`) and the eigenvalue
  fix (`psd = "eig"`) of Cameron, Gelbach and Miller (2011) in
  [`ppmlfe()`](https://rootcoder007.github.io/crimlab/reference/ppmlfe.md)
  and
  [`ivfe()`](https://rootcoder007.github.io/crimlab/reference/ivfe.md).
  The first-stage table of
  [`ivfe()`](https://rootcoder007.github.io/crimlab/reference/ivfe.md)
  gains the Kleibergen-Paap rk statistic for several endogenous columns
  (it was `NA`) and the effective degrees of freedom and 5% critical
  value of the simplified test of Montiel Olea and Pflueger (2013); the
  effective F itself was checked against their equation 3 and is
  unchanged.

- [`ppmlfe()`](https://rootcoder007.github.io/crimlab/reference/ppmlfe.md)
  and
  [`ivfe()`](https://rootcoder007.github.io/crimlab/reference/ivfe.md)
  absorb any number of sets of fixed effects (a third set such as hour
  or region-by-year, which several of the papers use); one or two sets
  are computed exactly as before.

- [`ccross()`](https://rootcoder007.github.io/crimlab/reference/ccross.md)
  gains single-day lags (`lagv`, `lag`) and natural-spline controls
  (`ns`), the specification of the nationwide case-crossover study of
  Han et al. (2026), with a worked example of its main table.

- `smkiv(cf = "childs")`: smoke PM2.5 as Childs et al. (2022) define it,
  PM2.5 above the three-year median of the same place and month on
  smoke-free days, on smoke days.

- `ppmlfe(se = "quasi")`, the quasi-Poisson variance with the Pearson
  dispersion, the overdispersion adjustment Armstrong, Gasparrini and
  Tobias (2014) give for the case-crossover design of
  [`ccross()`](https://rootcoder007.github.io/crimlab/reference/ccross.md).

- [`ivfe()`](https://rootcoder007.github.io/crimlab/reference/ivfe.md)
  reports the Sargan statistic and the cluster-robust Hansen J of the
  two-step GMM estimate when there are more instruments than endogenous
  columns (`overid`, `gmm`), the cross-definition over-identification
  test the review of Yamada (2026) recommends.

- `ppmlfe(sep = "sst")`: the check of Santos Silva and Tenreyro (2010)
  for Poisson estimates that do not exist, dropping the regressors that
  are collinear on the rows with positive counts. The iterative
  rectifier of Correia, Guimaraes and Zylkin, which drops rows instead,
  is not built: their 2020 paper names it without stating it.

- Exposure and crime, a count with an endogenous exposure by the
  exponential-mean generalised method of moments of Mullahy (1997) and
  Windmeijer and Santos Silva (1997): multiplicative or additive
  residual, one-step, two-step or iterated weighting, cluster-robust
  errors and Hansen’s J
  ([`expgmm()`](https://rootcoder007.github.io/crimlab/reference/expgmm.md)).

- Exposure and crime, the designs of 2019-2026: smoke instruments from
  plume data, raw or adjusted to the plumes that reached the ground
  ([`smkiv()`](https://rootcoder007.github.io/crimlab/reference/smkiv.md));
  runs of exposed days and the effect by day in the run
  ([`exprun()`](https://rootcoder007.github.io/crimlab/reference/exprun.md),
  [`runfx()`](https://rootcoder007.github.io/crimlab/reference/exprun.md));
  effects by a moderator with the test of equality
  ([`hetfx()`](https://rootcoder007.github.io/crimlab/reference/hetfx.md));
  the time-stratified case-crossover design
  ([`ccross()`](https://rootcoder007.github.io/crimlab/reference/ccross.md));
  two exposures together as a surface
  ([`jntx()`](https://rootcoder007.github.io/crimlab/reference/jntx.md));
  exposure in bins with tests of non-linearity
  ([`dosebin()`](https://rootcoder007.github.io/crimlab/reference/dosebin.md));
  and effects by offence type with a multiple-testing correction
  ([`typefx()`](https://rootcoder007.github.io/crimlab/reference/typefx.md)).
  Every choice the papers leave open is an option of the estimators,
  with the standard errors of each kind, the three first-stage
  statistics and the plug-in of the count instrument.

- Exposure and crime, for counts by place and day against a daily
  exposure: Poisson pseudo-maximum likelihood with one or two sets of
  absorbed fixed effects, an offset and one- or two-way clustered errors
  ([`ppmlfe()`](https://rootcoder007.github.io/crimlab/reference/ppmlfe.md));
  two-stage least squares with the same effects and the first-stage Wald
  statistic
  ([`ivfe()`](https://rootcoder007.github.io/crimlab/reference/ivfe.md));
  the Poisson control function with a cluster bootstrap
  ([`ppmlcf()`](https://rootcoder007.github.io/crimlab/reference/ppmlcf.md));
  wind-direction and inversion instruments
  ([`windiv()`](https://rootcoder007.github.io/crimlab/reference/windiv.md),
  [`invsn()`](https://rootcoder007.github.io/crimlab/reference/invsn.md));
  the irrelevant-day placebo
  ([`plcday()`](https://rootcoder007.github.io/crimlab/reference/plcday.md));
  the upwind and downwind design around a road or a point source
  ([`updwn()`](https://rootcoder007.github.io/crimlab/reference/updwn.md));
  and the join of exposure to counts
  ([`expjn()`](https://rootcoder007.github.io/crimlab/reference/expjn.md)).
  The methods are those of Bondy, Roth and Sager (2020) and of
  Herrnstadt, Heyes, Muehlegger and Saberian (2019, 2021).

- Air pollution, for environmental criminology: Pasquill-Gifford
  dispersion coefficients
  ([`pgsig()`](https://rootcoder007.github.io/crimlab/reference/pgsig.md)),
  Briggs plume rise
  ([`briggs()`](https://rootcoder007.github.io/crimlab/reference/pgsig.md)),
  the Gaussian plume and puff
  ([`gplume()`](https://rootcoder007.github.io/crimlab/reference/pgsig.md),
  [`gspuff()`](https://rootcoder007.github.io/crimlab/reference/pgsig.md),
  the field
  [`plmfld()`](https://rootcoder007.github.io/crimlab/reference/plmfld.md)),
  an advection-diffusion grid
  ([`advdif2d()`](https://rootcoder007.github.io/crimlab/reference/pgsig.md))
  and a particle walk
  ([`lagrprt()`](https://rootcoder007.github.io/crimlab/reference/pgsig.md));
  the concentration-response functions of PM2.5 and NO2
  ([`crfpm25()`](https://rootcoder007.github.io/crimlab/reference/crfpm25.md),
  [`crfno2()`](https://rootcoder007.github.io/crimlab/reference/crfpm25.md)),
  the attributable fraction
  ([`attrfrac()`](https://rootcoder007.github.io/crimlab/reference/attrfrac.md)),
  deaths avoided
  ([`mortdisp()`](https://rootcoder007.github.io/crimlab/reference/mortdisp.md)),
  the burden of a population and of areas
  ([`polbrdn()`](https://rootcoder007.github.io/crimlab/reference/polbrdn.md),
  [`polbrdarea()`](https://rootcoder007.github.io/crimlab/reference/polbrdarea.md))
  and the concentration index of exposure by income
  ([`expconcidx()`](https://rootcoder007.github.io/crimlab/reference/expconcidx.md)).

- Describing a table before trusting it: inline histograms
  ([`inlhist()`](https://rootcoder007.github.io/crimlab/reference/inlhist.md)),
  frequency tables
  ([`freqtbl()`](https://rootcoder007.github.io/crimlab/reference/freqtbl.md)),
  pairwise correlations
  ([`cortbl()`](https://rootcoder007.github.io/crimlab/reference/cortbl.md),
  [`topcors()`](https://rootcoder007.github.io/crimlab/reference/topcors.md)),
  empty and constant rows and columns
  ([`drpempty()`](https://rootcoder007.github.io/crimlab/reference/drp.md),
  [`drpconst()`](https://rootcoder007.github.io/crimlab/reference/drp.md)),
  clean column names
  ([`clncolnms()`](https://rootcoder007.github.io/crimlab/reference/clncolnms.md)),
  multivariate outliers
  ([`mahaoutl()`](https://rootcoder007.github.io/crimlab/reference/mahaoutl.md)),
  the shape of missingness
  ([`missruns()`](https://rootcoder007.github.io/crimlab/reference/missruns.md),
  [`missgrid()`](https://rootcoder007.github.io/crimlab/reference/missgrid.md),
  [`misspat()`](https://rootcoder007.github.io/crimlab/reference/misspat.md),
  [`misssmry()`](https://rootcoder007.github.io/crimlab/reference/misssmry.md))
  and Little’s test of missing completely at random
  ([`mcartst()`](https://rootcoder007.github.io/crimlab/reference/mcartst.md)),
  duplicated rows
  ([`duprows()`](https://rootcoder007.github.io/crimlab/reference/duprows.md)),
  a column report
  ([`profcols()`](https://rootcoder007.github.io/crimlab/reference/profcols.md)),
  candidate distributions fitted by maximum likelihood and ranked by AIC
  ([`dstfit()`](https://rootcoder007.github.io/crimlab/reference/dstfit.md))
  and Cochran’s Q for distinct groups before pooling
  ([`dstntst()`](https://rootcoder007.github.io/crimlab/reference/dstntst.md)).
  They are in `clab_jrun()`, the command line and Python.

- One-pass summaries of data larger than memory: moment accumulators
  ([`onlsmry()`](https://rootcoder007.github.io/crimlab/reference/onlsmry.md),
  [`smryupd()`](https://rootcoder007.github.io/crimlab/reference/onlsmry.md),
  [`smrymrg()`](https://rootcoder007.github.io/crimlab/reference/onlsmry.md),
  [`smrystat()`](https://rootcoder007.github.io/crimlab/reference/onlsmry.md)),
  reservoir sampling
  ([`rsvidx()`](https://rootcoder007.github.io/crimlab/reference/rsvidx.md),
  [`rsvsmp()`](https://rootcoder007.github.io/crimlab/reference/rsvidx.md))
  and the HyperLogLog distinct count
  ([`dstnskch()`](https://rootcoder007.github.io/crimlab/reference/dstnskch.md),
  [`dstncnt()`](https://rootcoder007.github.io/crimlab/reference/dstnskch.md),
  [`skchmrg()`](https://rootcoder007.github.io/crimlab/reference/dstnskch.md)).

- Search theory for search and rescue planning: lateral range curves
  ([`ltrlrng()`](https://rootcoder007.github.io/crimlab/reference/ltrlrng.md))
  and sweep width
  ([`swpwdth()`](https://rootcoder007.github.io/crimlab/reference/ltrlrng.md)),
  the probability of detection from coverage
  ([`srchpod()`](https://rootcoder007.github.io/crimlab/reference/ltrlrng.md))
  and of a parallel sweep with navigation error
  ([`pswppod()`](https://rootcoder007.github.io/crimlab/reference/ltrlrng.md)),
  the probability of success with Bayesian updating of containment
  ([`srchscs()`](https://rootcoder007.github.io/crimlab/reference/ltrlrng.md)),
  datum probability maps
  ([`datumpmap()`](https://rootcoder007.github.io/crimlab/reference/ltrlrng.md)),
  the optimal allocation of effort
  ([`opteffort()`](https://rootcoder007.github.io/crimlab/reference/ltrlrng.md),
  [`optcrcsrch()`](https://rootcoder007.github.io/crimlab/reference/ltrlrng.md)),
  Frost’s optimal search squares
  ([`optsqr()`](https://rootcoder007.github.io/crimlab/reference/optsqr.md))
  and the list of his book’s figures
  ([`srchfig()`](https://rootcoder007.github.io/crimlab/reference/srchfig.md)).
  They are in `clab_jrun()`, the command line and Python.

- First Nations, Metis and Inuit health and wellbeing, a core part of
  the package beside the justice system it concerns: Statistics Canada’s
  published tables read with their quality flags
  ([`sctidy()`](https://rootcoder007.github.io/crimlab/reference/sctidy.md),
  [`scests()`](https://rootcoder007.github.io/crimlab/reference/scests.md),
  [`qltyrcd()`](https://rootcoder007.github.io/crimlab/reference/qltyrcd.md),
  [`limfrom()`](https://rootcoder007.github.io/crimlab/reference/limfrom.md)),
  compared group by group and as whole rated scales
  ([`indgap()`](https://rootcoder007.github.io/crimlab/reference/indgap.md),
  [`ordcmp()`](https://rootcoder007.github.io/crimlab/reference/ordcmp.md)),
  standardised by age
  ([`stdprev()`](https://rootcoder007.github.io/crimlab/reference/stdprev.md)),
  wellness beside distress
  ([`welprof()`](https://rootcoder007.github.io/crimlab/reference/welprof.md),
  [`dualcont()`](https://rootcoder007.github.io/crimlab/reference/dualcont.md),
  [`holbal()`](https://rootcoder007.github.io/crimlab/reference/holbal.md),
  [`frmaud()`](https://rootcoder007.github.io/crimlab/reference/frmaud.md)),
  the First Nations Mental Wellness Continuum
  ([`mhcont()`](https://rootcoder007.github.io/crimlab/reference/mhcont.md)),
  healing as change
  ([`healchg()`](https://rootcoder007.github.io/crimlab/reference/healchg.md)),
  connection across places
  ([`connassoc()`](https://rootcoder007.github.io/crimlab/reference/connassoc.md)),
  community-weighted indices
  ([`commidx()`](https://rootcoder007.github.io/crimlab/reference/commidx.md))
  and the Community Well-Being index
  ([`cwbscr()`](https://rootcoder007.github.io/crimlab/reference/cwbscr.md));
  the generations of residential school attendance and their
  dose-response
  ([`genexpo()`](https://rootcoder007.github.io/crimlab/reference/genexpo.md),
  [`exptrnd()`](https://rootcoder007.github.io/crimlab/reference/exptrnd.md));
  the 2021 Census Indigenous Population Profile
  ([`cnsprof()`](https://rootcoder007.github.io/crimlab/reference/cnsprof.md),
  [`profshr()`](https://rootcoder007.github.io/crimlab/reference/profshr.md),
  [`cnsstd()`](https://rootcoder007.github.io/crimlab/reference/cnsstd.md),
  [`cnscwb()`](https://rootcoder007.github.io/crimlab/reference/cnscwb.md));
  and the Calls to Action
  ([`trcind()`](https://rootcoder007.github.io/crimlab/reference/trcind.md),
  [`trchlthgap()`](https://rootcoder007.github.io/crimlab/reference/trchlthgap.md),
  [`trccmpl()`](https://rootcoder007.github.io/crimlab/reference/trccmpl.md),
  [`trcprog()`](https://rootcoder007.github.io/crimlab/reference/trcprog.md)).
  They are in `clab_jrun()`, the command line and Python.

- [`polex()`](https://rootcoder007.github.io/crimlab/reference/polex.md)
  makes the simulated policy panel the examples of the policy functions
  use: twenty districts, 36 months and a staged reform with a known
  effect. The same seed gives the same panel in every front end.

- [`thrtst()`](https://rootcoder007.github.io/crimlab/reference/thrtst.md):
  when the quasi-Newton steps of the maximum-likelihood fit end short of
  the gradient criterion, up to 20 Newton steps now follow, so the fit
  converges on flat likelihoods on every architecture (arm64 builds
  reported the self-test’s fit as not converged). Fits that met the
  criterion give the same results as before.

- [`thrtst()`](https://rootcoder007.github.io/crimlab/reference/thrtst.md)
  gains `fit = "bayes"`: the threshold test fitted by Bayesian
  inference, as Simoiu, Corbett-Davies and Goel (2017) and Pierson,
  Corbett-Davies and Goel (2017) fit it, with a threshold for every
  group and area and the hierarchical priors that Simoiu et al. state,
  on the discriminant distributions. The posterior is sampled in C++ by
  the No-U-Turn sampler (`chains`, `iter`, `seed`), starting near the
  maximum-likelihood fit. `thr` gives the posterior means and intervals
  of the thresholds and of their differences from the reference group,
  and `post` the summaries, effective sample size and R-hat of every
  parameter. Chains with an R-hat of 1.05 or more, or fewer than 100
  effective draws of a threshold, are refused. The fit agrees with
  Stan’s sampler on the same model. `fit = "ml"` stays the default. The
  two fits answer under different models and should be reported as such,
  not as checks of one another: with a threshold for every group and
  area under a hierarchical prior, on data made with one threshold per
  group the Bayesian fit can report thresholds far from the
  maximum-likelihood ones and from the generating values (three groups
  in ten areas, 20,000 stops a cell: about 0.13, 0.07 and 0.14 against
  0.27, 0.20 and 0.31), which Stan reproduces on the same model.

- [`thrtst()`](https://rootcoder007.github.io/crimlab/reference/thrtst.md)
  gains `rank = "joint"`, the rank-order test of Anwar and Fang (2006)
  as the paper states it: the ranking of all officer groups is tested at
  once by their one-sided z statistics, and the null of no relative
  prejudice is rejected when the significant orders form a cycle; the
  common ranking is given otherwise. The pairwise form stays the
  default. With `off`, the new element `mono` holds their test of
  monolithic behaviour (Pearson’s chi-square of equal rates across
  officer groups, by group of the people stopped and measure).

- [`ibench()`](https://rootcoder007.github.io/crimlab/reference/ibench.md)
  gains the two methods of Ridgeway and MacDonald (2009) it left out:
  `dr = TRUE` gives the doubly robust benchmark (the propensity-weighted
  logistic regression of the outcome on the officer’s indicator and the
  circumstances, with a sandwich standard error), and `local = TRUE`
  Efron’s local false discovery rate of each officer, with the empirical
  null fitted as the package locfdr does by default (column `lfdr`,
  element `null`), flagging by it. Benjamini and Hochberg’s `q` stays.
  The defaults give the results as before. The tests check the doubly
  robust benchmark against [`glm()`](https://rdrr.io/r/stats/glm.html)
  and a sandwich by hand, and the local rate against locfdr (reference
  values from `dev/ref/lfdr.R`).

- [`lnsize()`](https://rootcoder007.github.io/crimlab/reference/lnsize.md)
  follows Malpass (1981) for `esize`: members nobody chose (null foils)
  leave the nominal size and the chance expectation, as Tredoux (1996,
  Table 4.2) shows. Before, `esize` did not adjust; that value is now
  `esizeb`. The two differ only when a member was never chosen. The
  interval of Tredoux’s `E'` (`etrlo`, `etrhi`) now takes the ends of
  the interval of `I = 1 - sum p^2` to `1 / (1 - I)`, as Tredoux does,
  in place of a symmetric delta-method interval around `E'`; the ends
  move for every lineup (for 40 mock witnesses choosing 15, 5, 6, 4, 7
  and 3 of six, E’ 4.44: from 2.98 to 5.90 before, 3.35 to 6.62 now). A
  choice of 0 records a mock witness who chose no one: it counts for
  `psusp` and `fsize` (as in Wells, Leippe and Ostrom 1979) and not for
  the spread of choices; `nm` is the number who chose a member. The
  tests reproduce the worked examples of Tredoux (1996, 1999).

- [`lnroc()`](https://rootcoder007.github.io/crimlab/reference/lnroc.md)
  continues a curve that ends before `far` by the straight line to the
  point where every lineup counts as an identification, as pROC does, in
  place of a flat line; this changes `pauc` only when `far` is given
  above a procedure’s largest false alarm rate (the default never is).
  The tests reproduce Table 3 and the partial areas of Mickes, Flowe and
  Wixted (2012).

- [`wdqx()`](https://rootcoder007.github.io/crimlab/reference/wdqx.md)
  now names the crimes prevented in the treated area and the buffer
  `tne`, the total net effect of Guerette (2009, Appendix B, equation
  4), in place of `net` (same value), and adds the gross effect `ge` and
  the net effect `ne` of the same appendix. Its help page gives the
  formulas and Guerette’s worked example; the tests reproduce it.

- Every result that holds something to draw has a
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) method on
  base graphics: estimates with intervals as dot-and-interval charts,
  effects by time since adoption, paths, survival and ROC curves, Lorenz
  curves, bars, matrices with their numbers in the cells, and surfaces.
  Each returns, invisibly, the data it drew.
  [`blpal()`](https://rootcoder007.github.io/crimlab/reference/blpal.md)
  gives the colour-blind-safe palettes they share,
  [`plotopt()`](https://rootcoder007.github.io/crimlab/reference/blpal.md)
  their session look and
  [`yoypals()`](https://rootcoder007.github.io/crimlab/reference/blpal.md)
  the palettes of change tables; series differ in line type or point
  shape as well as colour. The general plots come with them: Lorenz and
  funnel plots
  ([`plotlrnz()`](https://rootcoder007.github.io/crimlab/reference/plotlrnz.md),
  [`plotfnl()`](https://rootcoder007.github.io/crimlab/reference/plotlrnz.md)),
  distributions by group
  ([`plotrdg()`](https://rootcoder007.github.io/crimlab/reference/plotrdg.md),
  [`plotcdfs()`](https://rootcoder007.github.io/crimlab/reference/plotrdg.md),
  [`plotvln()`](https://rootcoder007.github.io/crimlab/reference/plotrdg.md),
  [`plothex()`](https://rootcoder007.github.io/crimlab/reference/plotrdg.md),
  [`plotgain()`](https://rootcoder007.github.io/crimlab/reference/plotrdg.md)),
  series over time
  ([`plotcal()`](https://rootcoder007.github.io/crimlab/reference/plotcal.md),
  [`plothrz()`](https://rootcoder007.github.io/crimlab/reference/plotcal.md),
  [`plotmult()`](https://rootcoder007.github.io/crimlab/reference/plotcal.md),
  [`plotbump()`](https://rootcoder007.github.io/crimlab/reference/plotcal.md))
  and event studies in a grid
  ([`plotevgrid()`](https://rootcoder007.github.io/crimlab/reference/plotevgrid.md)).
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) of an
  `hwkres` result now returns the quantiles it drew.

- Change tables from
  [`yoypx()`](https://rootcoder007.github.io/crimlab/reference/yoypx.md)
  (or any table with its columns) can be labelled
  ([`yoylbl()`](https://rootcoder007.github.io/crimlab/reference/yoylbl.md),
  [`fylbl()`](https://rootcoder007.github.io/crimlab/reference/yoylbl.md)),
  summarised
  ([`yoysmry()`](https://rootcoder007.github.io/crimlab/reference/yoysmry.md))
  and written: CSV, TSV and JSON with every digit and every code as it
  is
  ([`yoycsv()`](https://rootcoder007.github.io/crimlab/reference/yoycsv.md),
  [`yoytsv()`](https://rootcoder007.github.io/crimlab/reference/yoycsv.md),
  [`yoyjs()`](https://rootcoder007.github.io/crimlab/reference/yoycsv.md)),
  Markdown
  ([`yoymd()`](https://rootcoder007.github.io/crimlab/reference/yoycsv.md)),
  a self-contained HTML page
  ([`yoyhtml()`](https://rootcoder007.github.io/crimlab/reference/yoyhtml.md))
  and a PDF written by the package itself
  ([`yoypdf()`](https://rootcoder007.github.io/crimlab/reference/yoyhtml.md)),
  the format picked from the file name by
  [`yoywr()`](https://rootcoder007.github.io/crimlab/reference/yoywr.md).

- The drift battery: the two-sample Kolmogorov-Smirnov test
  ([`drftks()`](https://rootcoder007.github.io/crimlab/reference/drftks.md)),
  the population stability index and Jensen-Shannon divergence
  ([`drftpsi()`](https://rootcoder007.github.io/crimlab/reference/drftpsi.md))
  and the chi-square tests of a categorical column against a known
  distribution and of two samples’ homogeneity
  ([`drftchisq()`](https://rootcoder007.github.io/crimlab/reference/drftchisq.md),
  [`drfthomog()`](https://rootcoder007.github.io/crimlab/reference/drfthomog.md)),
  each result keeping its inputs in the attribute `lakner`. They check a
  new release of a published table against the last one before
  year-over-year change is computed from it. They are in `clab_jrun()`,
  the command line and Python (there without the Monte Carlo branch of
  [`drfthomog()`](https://rootcoder007.github.io/crimlab/reference/drfthomog.md)).

- [`rgnmapintg()`](https://rootcoder007.github.io/crimlab/reference/rgnmapintg.md),
  [`rgnmapcmp()`](https://rootcoder007.github.io/crimlab/reference/rgnmapcmp.md)
  and
  [`rgnmapalt()`](https://rootcoder007.github.io/crimlab/reference/rgnmapalt.md)
  check a crosswalk from units to regions: each unit once and with a
  known region, a rebuilt map against the published one, and the map
  against an assignment by another route with the known disagreements
  named. They are in `clab_jrun()`, the command line and Python.

- The categorical-integrity checks: codes decoded by an explicit
  dictionary or by their value labels
  ([`deccodes()`](https://rootcoder007.github.io/crimlab/reference/grdrcd.md),
  [`declbld()`](https://rootcoder007.github.io/crimlab/reference/declbld.md)),
  recodes and relabels by name with every value mapped
  ([`grdrcd()`](https://rootcoder007.github.io/crimlab/reference/grdrcd.md),
  [`relbl()`](https://rootcoder007.github.io/crimlab/reference/grdrcd.md)),
  declared levels
  ([`grdlvls()`](https://rootcoder007.github.io/crimlab/reference/grdlvls.md)),
  a 0/1 indicator that refuses a factor
  ([`grdbin()`](https://rootcoder007.github.io/crimlab/reference/grdbin.md)),
  a recode proved by its cross-tabulation
  ([`vrfrcd()`](https://rootcoder007.github.io/crimlab/reference/vrfrcd.md)),
  counts checked against those a release published, with the label
  permutation that would explain a mismatch
  ([`vrfmrg()`](https://rootcoder007.github.io/crimlab/reference/vrfmrg.md)),
  and a variable checked after it crossed from one program to another
  ([`xfrvrf()`](https://rootcoder007.github.io/crimlab/reference/xfrvrf.md)).
  They are in `clab_jrun()`, the command line and Python.

- [`shrs()`](https://rootcoder007.github.io/crimlab/reference/shrs.md)
  gives each count’s share of a total in percent with Wilson’s score
  interval, from a vector or from a table summed by groups. It is in
  `clab_jrun()`, the command line and Python.

- [`toascii()`](https://rootcoder007.github.io/crimlab/reference/toascii.md),
  [`asciifb()`](https://rootcoder007.github.io/crimlab/reference/asciifb.md)
  and
  [`wrtxtfb()`](https://rootcoder007.github.io/crimlab/reference/wrtxtfb.md)
  transliterate text to plain ASCII by a fixed table, keep valid UTF-8
  as it is, and write text as UTF-8 bytes whatever the locale. They are
  in `clab_jrun()`, the command line and Python.

- The summary statistics of the compiled core are exported: the mean,
  variance, correlation and standard deviation
  ([`cmn()`](https://rootcoder007.github.io/crimlab/reference/cstat.md),
  [`cvari()`](https://rootcoder007.github.io/crimlab/reference/cstat.md),
  [`ccorr()`](https://rootcoder007.github.io/crimlab/reference/cstat.md),
  [`csdev()`](https://rootcoder007.github.io/crimlab/reference/cspread.md),
  [`cdistm()`](https://rootcoder007.github.io/crimlab/reference/cspread.md)),
  the normal density
  ([`cnormpdf()`](https://rootcoder007.github.io/crimlab/reference/cnorm.md),
  [`cnormlpdf()`](https://rootcoder007.github.io/crimlab/reference/cnorm.md)),
  moments
  ([`cmom()`](https://rootcoder007.github.io/crimlab/reference/cmom.md)),
  quantiles and robust spread
  ([`cqnt()`](https://rootcoder007.github.io/crimlab/reference/crob.md),
  [`cmed()`](https://rootcoder007.github.io/crimlab/reference/crob.md),
  [`cmad()`](https://rootcoder007.github.io/crimlab/reference/crob.md),
  [`ciqr()`](https://rootcoder007.github.io/crimlab/reference/crob.md),
  [`ctkyfnc()`](https://rootcoder007.github.io/crimlab/reference/crob.md)),
  trimmed and winsorized means
  ([`ctrmmean()`](https://rootcoder007.github.io/crimlab/reference/ctrm.md),
  [`cwinsmean()`](https://rootcoder007.github.io/crimlab/reference/ctrm.md)),
  weighted moments
  ([`cwtd()`](https://rootcoder007.github.io/crimlab/reference/cwtd.md)),
  ranks
  ([`cspr()`](https://rootcoder007.github.io/crimlab/reference/crank.md),
  [`cmidrk()`](https://rootcoder007.github.io/crimlab/reference/crank.md)),
  the covariance matrix
  ([`ccovm()`](https://rootcoder007.github.io/crimlab/reference/ccovm.md)),
  bootstrap means
  ([`cbootmean()`](https://rootcoder007.github.io/crimlab/reference/cbootmean.md)),
  trimmed inverse- probability weights
  ([`cipw()`](https://rootcoder007.github.io/crimlab/reference/cipw.md)),
  the incomplete gamma function
  ([`cgamcdf()`](https://rootcoder007.github.io/crimlab/reference/cgamcdf.md))
  and splitmix64 uniforms
  ([`cunif()`](https://rootcoder007.github.io/crimlab/reference/cunif.md)).
  They are in `clab_jrun()`, the command line and Python.

- [`prechk()`](https://rootcoder007.github.io/crimlab/reference/prechk.md)
  checks a table against a preset before
  [`clprep()`](https://rootcoder007.github.io/crimlab/reference/clprep.md)
  reads it, and names in one error every column the preset reads
  (directly, in a filter or in a recipe) that the table lacks, every
  label outside the codes the publisher lists for its column, and every
  label a mapping recode without a default does not cover. The codes of
  the Ontario segregation, restrictive confinement and deaths-in-custody
  tables are `inst/presets/codes.tsv`, from the ministry’s data
  dictionary; a preset of one’s own takes its codes as a data frame. The
  presets describe the layouts of published tables, and crimlab ships
  none of the tables.

- The OTIS treatment-outcome presets of
  [`cbatt()`](https://rootcoder007.github.io/crimlab/reference/cbatt.md)
  (`otis-a01-cbatt`, `otis-a01n-cbatt`, `otis-pa-cbatt`,
  `otis-pb-cbatt`, `otis-pc-cbatt`) are tested against rmorie’s pair
  builders on a simulated placement table, with the values stored in
  `tests/testthat/ref/preset.txt` by `dev/ref/preset.R`.

- [`hwpwr()`](https://rootcoder007.github.io/crimlab/reference/hwpwr.md)
  reads the power and energy of the machine’s devices over an interval
  from the operating system’s own counters: RAPL on Linux, the NVIDIA
  management library, the amdgpu and Intel GPU hwmon files, the IOReport
  energy counters of Apple silicon, the Energy Meter Interface on
  Windows, and the battery while it discharges. Each figure says how it
  was obtained; an estimate carries its range, and a device that cannot
  be measured is listed with the reason.

- [`mtrbnd()`](https://rootcoder007.github.io/crimlab/reference/mtrbnd.md)
  bounds the mean outcome under each of ordered sentences and the effect
  of each against the mildest, under the monotone treatment response and
  selection assumptions of Manski and Pepper. It is in `clab_jrun()`,
  the command line and Python.

- [`hsacc()`](https://rootcoder007.github.io/crimlab/reference/hsacc.md)
  scores a hot-spot map on later crimes: the hit rate, the predictive
  accuracy index, the predictive efficiency index and the recapture rate
  index. It is in `clab_jrun()`, the command line and Python.

- [`apcie()`](https://rootcoder007.github.io/crimlab/reference/apcie.md)
  fits the age-period-cohort model of a table of counts by age and
  period with the intrinsic estimator of Yang, Fu and Land: the Poisson
  log-linear fit projected off the null vector of the design. It is in
  `clab_jrun()`, the command line and Python.

- [`spcure()`](https://rootcoder007.github.io/crimlab/reference/spcure.md)
  fits the split-population (cure) model of Schmidt and Witte: a
  logistic share who would ever fail and a Weibull, exponential or
  lognormal time to failure among them, with covariates in both parts.
  It is in `clab_jrun()`, the command line and Python.

- [`lnkpr()`](https://rootcoder007.github.io/crimlab/reference/lnkpr.md)
  links crimes into series: the distance, time and Jaccard similarity of
  behaviour of every pair, a logistic regression of being linked on them
  over the solved pairs, the area under the ROC curve of each, and the
  chance of a link for every pair. It is in `clab_jrun()`, the command
  line and Python.

- [`prohs()`](https://rootcoder007.github.io/crimlab/reference/prohs.md)
  forecasts the risk of each grid cell from recent nearby incidents,
  weighted down with distance and age (Bowers, Johnson and Pease), and
  scores its hot cells on later incidents. It is in `clab_jrun()`, the
  command line and Python.

- [`wdqx()`](https://rootcoder007.github.io/crimlab/reference/wdqx.md)
  gives the weighted displacement quotient of Bowers and Johnson, with
  the counts expected after and the crimes prevented in the treated area
  and its buffer. It is in `clab_jrun()`, the command line and Python.

- [`rptvic()`](https://rootcoder007.github.io/crimlab/reference/rptvic.md)
  measures repeat victimisation: incidence, prevalence and
  concentration, the victims by number of victimisations against a
  Poisson count over the targets at risk, and the time between a
  target’s successive incidents. It is in `clab_jrun()`, the command
  line and Python.

- [`lnroc()`](https://rootcoder007.github.io/crimlab/reference/lnroc.md)
  gives the ROC curve of eyewitness identifications by confidence, the
  partial area with a bootstrap comparison of procedures, the
  diagnosticity ratio and the confidence-accuracy characteristic;
  [`lnsize()`](https://rootcoder007.github.io/crimlab/reference/lnsize.md)
  the fairness of a lineup from mock witnesses (functional size,
  Malpass’s and Tredoux’s effective sizes, the suspect’s share). Both
  are in `clab_jrun()`, the command line and Python.

- [`ibench()`](https://rootcoder007.github.io/crimlab/reference/ibench.md)
  benchmarks each officer’s stops against other officers’ stops in the
  same circumstances (Ridgeway and MacDonald), by propensity weights,
  with the Benjamini-Hochberg false discovery rate over the officers. It
  is in `clab_jrun()`, the command line and Python.

- [`thrtst()`](https://rootcoder007.github.io/crimlab/reference/thrtst.md)
  tests discrimination in searches three ways: the hit-rate test of
  Knowles, Persico and Todd, the threshold test with the discriminant
  distributions of Pierson, Corbett-Davies and Goel fitted by maximum
  likelihood, and a pairwise form of the rank-order test of Anwar and
  Fang. It is in `clab_jrun()`, the command line and Python.

- [`gmixlr()`](https://rootcoder007.github.io/crimlab/reference/gmixlr.md)
  now follows EuroForMix’s model where they differed: only the alleles
  seen are kept apart, every other allele (those of the reference
  profiles not seen among them) is one allele that does not stutter,
  sized as the largest size listed at the marker, and the degradation
  slope may exceed 1. Its log likelihood equals EuroForMix’s to 1e-6 at
  given parameters on eight cases and at the maximum on seven (one and
  two contributors, drop-out, drop-in, stutter, degradation, coancestry;
  `dev/ref/efm.R`); the rest is EuroForMix’s single precision.

- [`cmpsc()`](https://rootcoder007.github.io/crimlab/reference/cmpsc.md)
  now reproduces cmpsR exactly: a segment widened at the ends of the
  signature is cut, not moved; a lag counts when enough points overlap
  (so a segment may hang over the end of the reference); every confirmed
  peak is a candidate; ties are broken as cmpsR breaks them; and lags
  may fall on half points. `full = TRUE` keeps the earlier rule of lags
  wholly inside the reference. The scores, segments, lags and refusals
  equal cmpsR’s on 16 stored cases, edge cases among them.

- [`pedlr()`](https://rootcoder007.github.io/crimlab/reference/pedlr.md):
  the likelihood ratio of two pedigrees, given as tables of people and
  their parents, from DNA profiles at autosomal markers. The people not
  typed are summed over exactly by variable elimination on the alleles
  each received from each parent, so loops, inbreeding and any number of
  generations are allowed; mutation follows the equal or the stepwise
  model, with one rate or separate maternal and paternal rates. It
  equals
  [`kinidx()`](https://rootcoder007.github.io/crimlab/reference/kinidx.md)
  and
  [`patidx()`](https://rootcoder007.github.io/crimlab/reference/patidx.md)
  where they apply, the enumeration of every allele in its tests, and
  pedprobr’s likelihoods.

- [`gmixlr()`](https://rootcoder007.github.io/crimlab/reference/gmixlr.md):
  the likelihood ratio of two accounts of a DNA mixture by the gamma
  model of peak heights, with drop-out, drop-in, backward stutter,
  degradation and coancestry, the unknown contributors summed over and
  the parameters fitted by maximum likelihood under each account, or
  fixed with `par`. Its likelihood is checked against enumeration in R;
  the help page states the model’s assumptions and limits.

- [`cmpsc()`](https://rootcoder007.github.io/crimlab/reference/cmpsc.md):
  the congruent matching profile segments score of two bullet
  signatures, with the multi-segment-length peaks of Chen et al. (2019).
  It follows the algorithm written out in R in its tests and is within
  one segment of cmpsR on simulated signatures.

- [`clprep()`](https://rootcoder007.github.io/crimlab/reference/clprep.md)
  reaches the command line, the Python package and the bindings through
  `clab_jrun()`, which does its recodes, filters and recipes in C++ with
  R’s messages and returns the generic’s arguments as `args` with the
  attributes of the R result beside them. Its preset table is
  `cli/pre.inc`, made from `inst/presets/presets.tsv` by `cli/pre.sh`;
  CI fails when the two differ. `cli/test.tsv` holds a case for every
  preset. Outside R, text is ordered by its bytes (R’s order under
  `LC_COLLATE=C`) and lowered as ASCII.

- `clab_jrun()`, and with it the command-line program, the Python
  package and the bindings, now reaches every exported function: counts,
  rates and tables, the audits of risk scores, judges’ leniency, long
  stays, published figures and bands, stocks and flows, the Hawkes fits
  and other events in time, difference in differences, synthetic
  controls and the event study, surveys, few-cluster inference, the
  double machine learner and the super learner, and the spatial methods
  of near repeats, scans, densities, Moran’s I and spatial regression. A
  warning R gives is returned in the result as `warnings`, an array of
  its messages.
  [`lrpost()`](https://rootcoder007.github.io/crimlab/reference/lrpost.md),
  [`impfpr()`](https://rootcoder007.github.io/crimlab/reference/impfpr.md)
  and
  [`lrcal()`](https://rootcoder007.github.io/crimlab/reference/lrcal.md)
  there now give one value as a number, not an array of one, as R does.
  `src/dst.cpp` adds the chi-square (central and noncentral), t, F,
  gamma, beta, Poisson and binomial distribution functions, upper tails
  and quantiles the front ends need; the R functions keep calling R’s
  own. The test of Ctrl-C in a running session measures the stop from
  the signal and sets the signal only once the call’s handler is in
  place, so a loaded machine no longer fails it.

- The command-line program, the Python package and the Go, Rust, Java
  and JavaScript bindings now reach most of the package’s functions
  through `clab_jrun()`: fairness audits, trace evidence, aoristic
  weights and digit tests, sensitivity bounds, trajectory models,
  networks, the reporting checks, the spatial and hot-spot methods,
  spatial weights, toxicology, deterrence and severity, concentration
  and the dark figure, crosswalks and taphonomy, the learners, risk
  terrain and the life course, covariate balance, judge designs and
  Hawkes processes. Each reads its arguments with the R function’s
  checks and words and returns R’s result as JSON; `cli/test.tsv` holds
  the values of the R package for them (`dev/clref.R`). The normal
  quantile and distribution function the front ends need are kernels of
  their own (`src/dst.cpp`).

- The tests no longer call other packages: the values of circular,
  DescTools, geosphere, geepack, igraph, MASS, sandwich, sf, spatstat,
  spdep, rmorie and rmoriebricklayer they compare with are stored in
  `tests/testthat/ref`, with the versions that computed them, by the
  scripts in `dev/ref`. Suggests now holds only testthat, knitr and
  rmarkdown. The `ref` workflow runs those scripts again every week on
  Linux (x86-64 and arm64), macOS (arm64 and Intel) and Windows, and
  fails when a value its platform’s packages give differs from the
  stored one by more than the tolerance of the test that uses it.

- [`suplrn()`](https://rootcoder007.github.io/crimlab/reference/suplrn.md)
  stacks the learners of the package (least squares or logistic
  regression, the lasso, ridge and elastic net, the random forest) into
  a super learner: K-fold cross-fitted predictions, weights by
  non-negative least squares that sum to one, or the discrete super
  learner (the learner of least cross-validated risk), for numeric and
  0/1 outcomes, the folds drawn from a seed and returned. With one
  learner the stack is that learner.
  [`dmlx()`](https://rootcoder007.github.io/crimlab/reference/dmlx.md)
  takes it as a nuisance learner (`lrn = "stack"`, with `stk`, `nstk`
  and `disc`).

- Ctrl-C (Esc in the R GUIs) now stops every long computation: the
  resampling, permutation, bootstrap and simulation loops, the iterative
  fits (elastic net, logistic and count regressions, EM, quasi-Newton,
  Weber point, k-means, power iterations, Louvain, synthetic control
  weights, fixed-effects sweeps) and the scans over pairs check for an
  interrupt every few milliseconds of work, free what they hold and end
  with R’s interrupt, never with a half-made result. In ‘Python’ the
  same loops raise `KeyboardInterrupt`.

- [`etasf()`](https://rootcoder007.github.io/crimlab/reference/etasf.md)
  fits the temporal ETAS model (marks and the modified Omori law),
  [`mvhwk()`](https://rootcoder007.github.io/crimlab/reference/mvhwk.md)
  the multivariate Hawkes process of several types that excite each
  other, with its excitation matrix and spectral radius, and
  [`sthwk()`](https://rootcoder007.github.io/crimlab/reference/sthwk.md)
  the space-time Hawkes process of crime, with intensities at query
  points;
  [`hwksim()`](https://rootcoder007.github.io/crimlab/reference/hwksim.md)
  simulates from a space-time fit. `proof("etasf")` names the theorem
  that ties the Omori kernel to the Lomax kernel of
  [`hwkfit()`](https://rootcoder007.github.io/crimlab/reference/hwkfit.md).

- [`sdbsim()`](https://rootcoder007.github.io/crimlab/reference/sdbsim.md)
  simulates the Short-D’Orsogna-Brantingham model of burglary hot spots,
  as agents on a lattice or as its reaction-diffusion limit with
  suppressed sites, and
  [`sdbthr()`](https://rootcoder007.github.io/crimlab/reference/sdbthr.md)
  gives the linear stability of its uniform state: the threshold beyond
  which hot spots form and the fastest-growing wavelength.
  `proof("sdbthr")` and `proof("sdbsim")` name the Lean theorems on the
  steady state, the trace and the decay.

- [`hypq()`](https://rootcoder007.github.io/crimlab/reference/hypq.md)
  solves Larson’s hypercube queue of patrol units exactly (workloads,
  dispatch shares, lost or waiting calls, travel times) and
  [`sqrtlw()`](https://rootcoder007.github.io/crimlab/reference/sqrtlw.md)
  gives Kolesar and Blum’s square-root law of response distance;
  `proof("sqrtlw")` names its scaling theorems.

- [`kmrec()`](https://rootcoder007.github.io/crimlab/reference/kmrec.md)
  gives Kaplan-Meier curves by group with Greenwood’s standard errors,
  `survfit()`’s log-scale intervals and medians, and the log-rank test;
  with `unit` it takes event times and studies the gaps between a unit’s
  events (repeat incidents at a place), the last one censored.

- [`trndrr()`](https://rootcoder007.github.io/crimlab/reference/trndrr.md)
  measures the trend in a series of counts as a Poisson rate ratio per
  period (quasi-Poisson when overdispersed), by Mann-Kendall’s test
  (exact up to 8 periods) and the Theil-Sen slope, with the change on
  the period before and a test of equal seasonal totals;
  [`stpcp()`](https://rootcoder007.github.io/crimlab/reference/stpcp.md)
  finds a step change with its permutation p-value and Pettitt’s test;
  [`cusrv()`](https://rootcoder007.github.io/crimlab/reference/cusrv.md)
  watches counts by CUSUM;
  [`xcser()`](https://rootcoder007.github.io/crimlab/reference/xcser.md)
  correlates two series, matched by period name, at lags as
  [`ccf()`](https://rdrr.io/r/stats/acf.html) does.

- [`hwkfit()`](https://rootcoder007.github.io/crimlab/reference/hwkfit.md)
  fits a Hawkes (self-exciting) process to event times by maximum
  likelihood with the analytic gradient: exponential, Weibull or Lomax
  kernels, a constant baseline or a trend with a cycle, several of them
  compared by AIC, and the branching arithmetic (cluster size,
  stationary rate, share triggered) that `proof("hwkfit")` names.
  [`hwkres()`](https://rootcoder007.github.io/crimlab/reference/hwkres.md)
  gives the time-rescaling residuals with the Kolmogorov-Smirnov test of
  [`ks.test()`](https://rdrr.io/r/stats/ks.test.html), and
  [`hwksim()`](https://rootcoder007.github.io/crimlab/reference/hwksim.md)
  simulates the process, in time or in space and time, by its branching
  construction.

- [`crsev()`](https://rootcoder007.github.io/crimlab/reference/crsev.md)
  builds a severity-weighted crime index from counts by offence (the
  Crime Severity Index of Statistics Canada: weighted counts per
  population against a base, the weights given or made from
  incarceration rates and mean sentences);
  [`zcomp()`](https://rootcoder007.github.io/crimlab/reference/zcomp.md)
  ranks units on a composite of standardised counts across categories.

- [`cconc()`](https://rootcoder007.github.io/crimlab/reference/cconc.md)
  measures how concentrated a total is across units: the Gini
  coefficient and its exact split into the share of units at zero and
  the Gini of the rest, the Lorenz curve, top shares, dispersion against
  the Poisson, the bound chance alone allows and a simulated Poisson
  null, the Gini within groups, the urban-scaling exponent, and for the
  places of events in order the growth of distinct places.
  [`hilltl()`](https://rootcoder007.github.io/crimlab/reference/hilltl.md)
  estimates a power-law tail index: the discrete maximum likelihood
  estimate through the Hurwitz zeta function, or the Hill estimators,
  with the Kolmogorov-Smirnov distance of the fit. `proof("cconc")`
  names the Lean theorems on the split at zero.

- [`crcap()`](https://rootcoder007.github.io/crimlab/reference/crcap.md)
  estimates a hidden population from two lists (Lincoln-Petersen with
  its bounds over a box of list dependence, Chapman’s estimate with
  Seber’s standard error) or three (the never-listed cell under no
  three-way interaction, its sensitivity to that interaction, and the
  pairwise estimates);
  [`dkfig()`](https://rootcoder007.github.io/crimlab/reference/dkfig.md)
  bounds the dark figure of crime: the true victimisation rate under
  limits on a survey’s false positives and negatives with the breakdown
  point of a conclusion, the total when a survey covers only some
  offences, and the offences behind incidents counted under the
  hierarchy rule. `proof("crcap")` and `proof("dkfig")` name the Lean
  theorems.

- [`bandx()`](https://rootcoder007.github.io/crimlab/reference/bandx.md)
  reads band labels (“1-5”, “Over 60”, “Under 10”) into bounds, places a
  value in each band, expands a banded frequency table and shows how
  much a statistic depends on the cap assumed for an open band;
  [`pbbnd()`](https://rootcoder007.github.io/crimlab/reference/pbbnd.md)
  gives the bounds a rounded or suppressed published cell allows and the
  envelope of the change between two published columns;
  [`yoypx()`](https://rootcoder007.github.io/crimlab/reference/yoypx.md)
  gives year-over-year (or any period) change within groups with the
  exact interval of the percent change, exact p-values adjusted for
  multiplicity, and the envelope that rounding allows. `proof("pbbnd")`
  names the Lean theorems on the envelope.

- [`jdgiv()`](https://rootcoder007.github.io/crimlab/reference/jdgiv.md)
  gives the judge-leniency instrument’s first stage, intention-to- treat
  effect and Wald ratio with the compliers’ effect over a grid of defier
  shares and effects, or the exact decomposition by type on a known
  population;
  [`jmono()`](https://rootcoder007.github.io/crimlab/reference/jmono.md)
  gives each judge’s decision rate with a chi-square test of equal
  rates, the many-judge slope test of nested judges, and the comparison
  of judges within groups of cases with adjusted p-values and slopes;
  [`mmshr()`](https://rootcoder007.github.io/crimlab/reference/mmshr.md)
  gives the shares of sentences at, below and above a mandatory minimum.
  `proof("jdgiv")` and `proof("jmono")` name the Lean theorems.

- [`agemix()`](https://rootcoder007.github.io/crimlab/reference/agemix.md)
  gives the aggregate age-crime curve of a mixture of latent types and
  the covariance across types between ages that a single type forces to
  0, with its permutation test on panel data;
  [`cumrsk()`](https://rootcoder007.github.io/crimlab/reference/cumrsk.md)
  gives the cumulative risk of a first arrest, conviction or admission
  by age from a life table of first events, with Greenwood’s interval or
  with deaths competing;
  [`jpipe()`](https://rootcoder007.github.io/crimlab/reference/jpipe.md)
  gives rates between stages of the justice pipeline from window sums
  lagged by the time between the stages. `proof("agemix")` names the
  Lean theorem.

- [`mndla()`](https://rootcoder007.github.io/crimlab/reference/mndla.md)
  classifies segregation placements under the Mandela Rules (more than
  15 days, or Rules 43 and 44 with hours out of cell) and gives the
  qualifying share by group over placements, people with any qualifying
  placement and people by their cumulative days, with exact intervals.

- [`stkflw()`](https://rootcoder007.github.io/crimlab/reference/stkflw.md)
  relates person-days, the average daily population, admissions and the
  length of stay (any two give the rest) with changes, rates and the
  stock an earlier release removes;
  [`lostay()`](https://rootcoder007.github.io/crimlab/reference/lostay.md)
  summarises lengths of stay, their bands and thresholds and the
  lognormal, exponential and Pareto fits;
  [`bklog()`](https://rootcoder007.github.io/crimlab/reference/bklog.md)
  applies Little’s law to a docket;
  [`dktflw()`](https://rootcoder007.github.io/crimlab/reference/dktflw.md)
  gives clearance, rolling clearance, the pending caseload, Little’s law
  on published figures and the trend of the outcome mix;
  [`lftab()`](https://rootcoder007.github.io/crimlab/reference/lftab.md)
  builds the actuarial life table;
  [`trnmat()`](https://rootcoder007.github.io/crimlab/reference/trnmat.md)
  gives the transition matrix between states with its stationary
  distribution. `proof("stkflw")` and `proof("bklog")` name the Lean
  theorems.

- [`cntreg()`](https://rootcoder007.github.io/crimlab/reference/cntreg.md)
  fits a count on a group by Poisson and negative binomial regression
  (the iterations of [`glm()`](https://rdrr.io/r/stats/glm.html) and
  [`MASS::glm.nb()`](https://rdrr.io/pkg/MASS/man/glm.nb.html)), with
  adjustment columns, an exposure offset and clusters, and reports the
  rate ratios with Wald intervals: model-based, cluster-robust (the
  sandwich of `sandwich::vcovCL()`), and from an exchangeable GEE (as
  ‘geepack’ estimates it). `proof("cntreg")` names the Lean theorems on
  swapping the groups.

- [`grprr()`](https://rootcoder007.github.io/crimlab/reference/grprr.md)
  gives rates or proportions by group and their ratios and differences
  against a reference group: Wilson, Clopper-Pearson and exact Poisson
  intervals, log-normal and exact conditional intervals of the ratio,
  Newcombe’s interval of a difference of proportions, and each group’s
  over-representation among the events.
  [`dastd()`](https://rootcoder007.github.io/crimlab/reference/dastd.md)
  gives directly standardised rates with Fay and Feuer’s interval, and
  their ratios and differences;
  [`sirex()`](https://rootcoder007.github.io/crimlab/reference/sirex.md)
  gives standardised incidence ratios with exact intervals, funnel
  limits and Marshall’s empirical Bayes shrinkage.

- [`ctabx()`](https://rootcoder007.github.io/crimlab/reference/ctabx.md)
  cross-tabulates labels (counting rows, summing a count column, taking
  the largest or smallest value, or counting distinct ids per cell) and
  tests the table: Pearson’s chi-square (with Yates’ correction on
  request), the likelihood-ratio test, Fisher’s exact test with the
  conditional odds ratio of a 2 x 2 table, Cramer’s V with its
  noncentral chi-square interval and Bergsma’s bias correction, the
  contingency coefficient, phi and the diagonal share. `proof("ctabx")`
  names the Lean theorems on the 2 x 2 statistic.

- [`clprep()`](https://rootcoder007.github.io/crimlab/reference/clprep.md)
  maps a published dataset’s columns onto a generic function’s arguments
  from `inst/presets/presets.tsv` (one row per preset and argument:
  column, recode, filter, units, note, source), with recipes for derived
  columns, so that `generic(clprep(data, preset))` gives the published
  analysis. The presets cover the Ontario segregation and
  deaths-in-custody tables, the race-based use-of-force files, the
  Special Investigations Unit cases, the Structured Intervention Unit
  tables and the Toronto incident layers. Presets also feed the
  risk-tool audits:
  [`fairdf()`](https://rootcoder007.github.io/crimlab/reference/fairdf.md),
  [`tmpaud()`](https://rootcoder007.github.io/crimlab/reference/tmpaud.md),
  [`calaud()`](https://rootcoder007.github.io/crimlab/reference/calaud.md)
  and
  [`scrdsp()`](https://rootcoder007.github.io/crimlab/reference/scrdsp.md)
  take a
  [`clprep()`](https://rootcoder007.github.io/crimlab/reference/clprep.md)
  result as their first argument, for a generic file of area, risk,
  outcome and group, for
  [`fairsim()`](https://rootcoder007.github.io/crimlab/reference/fairsim.md)
  records, and for the layouts of two published studies of risk
  classification.

- Audits of risk tools and predictive policing.
  [`fairdf()`](https://rootcoder007.github.io/crimlab/reference/fairdf.md)
  gives the parity gap and disparate impact ratio between groups with
  Newcombe and Katz intervals, the gaps in true and false positive rates
  and the average odds difference with their intervals, and the bias
  amplification score with a bootstrap interval;
  [`tmpaud()`](https://rootcoder007.github.io/crimlab/reference/tmpaud.md)
  the same by city and period with each city’s range.
  [`calaud()`](https://rootcoder007.github.io/crimlab/reference/calaud.md)
  rolls records up to areas and asks whether the order of predicted risk
  matches the order of recorded outcomes (Spearman’s rho with the AS 89
  and large-sample p-values) and whether the mean rank gap of each
  group’s areas departs from chance (a permutation test);
  [`scrdsp()`](https://rootcoder007.github.io/crimlab/reference/scrdsp.md)
  a score’s spread across groups with the one-way analysis of variance
  and Welch’s test.
  [`lipaud()`](https://rootcoder007.github.io/crimlab/reference/lipaud.md)
  is the Lipschitz audit of individual fairness.
  [`nsbnd()`](https://rootcoder007.github.io/crimlab/reference/nsbnd.md)
  bounds a true base rate behind a noisily recorded one for noise rates
  in boxes, and says which groups’ order survives every admissible
  noise;
  [`impfpr()`](https://rootcoder007.github.io/crimlab/reference/impfpr.md)
  is Chouldechova’s identity;
  [`rnkres()`](https://rootcoder007.github.io/crimlab/reference/rnkres.md)
  the pairs a noisy ranking orders.
  [`oaxbd()`](https://rootcoder007.github.io/crimlab/reference/oaxbd.md)
  is the Oaxaca-Blinder decomposition of a gap at either group’s
  coefficients and the threefold one, with delta-method standard errors.
  [`fairsim()`](https://rootcoder007.github.io/crimlab/reference/fairsim.md)
  simulates records with a known disparity and
  [`nordet()`](https://rootcoder007.github.io/crimlab/reference/nordet.md)
  the noisy-OR chance of detection by patrols.
  [`proof()`](https://rootcoder007.github.io/crimlab/reference/proof.md)
  names the Lean theorems behind
  [`nsbnd()`](https://rootcoder007.github.io/crimlab/reference/nsbnd.md),
  [`impfpr()`](https://rootcoder007.github.io/crimlab/reference/impfpr.md),
  [`rnkres()`](https://rootcoder007.github.io/crimlab/reference/rnkres.md)
  and
  [`oaxbd()`](https://rootcoder007.github.io/crimlab/reference/oaxbd.md).

- [`relchk()`](https://rootcoder007.github.io/crimlab/reference/relchk.md)
  recomputes a reported odds ratio, risk ratio or risk difference from
  its table under every labelling (each reference group, each outcome as
  the event, groups in rows or in columns) and says which readings
  reproduce the value as rounded: the labelling the report states,
  another one, or none. Zero cells give `Inf` or `NaN`, never a
  correction. `proof("relchk")` names the Lean theorems on how the
  contrasts change under relabelling.

- [`catchk()`](https://rootcoder007.github.io/crimlab/reference/catchk.md)
  audits categorical inputs before an analysis: storage type, levels and
  counts, missing values, unused and rare levels, labels that differ
  only by case or white space, 0/1 and logical codings, numbers that
  look like category codes, value labels that disagree with the values,
  and the reference level a default would take and why. It can check a
  stated reference level, and changes nothing.

- Disparity tests:
  [`vodtst()`](https://rootcoder007.github.io/crimlab/reference/vodtst.md),
  [`orrisk()`](https://rootcoder007.github.io/crimlab/reference/orrisk.md),
  [`outtst()`](https://rootcoder007.github.io/crimlab/reference/outtst.md),
  [`dspbm()`](https://rootcoder007.github.io/crimlab/reference/dspbm.md),
  [`dyadrt()`](https://rootcoder007.github.io/crimlab/reference/dyadrt.md).

- Forensic statistics:
  [`gtmp()`](https://rootcoder007.github.io/crimlab/reference/gtmp.md),
  [`lrpost()`](https://rootcoder007.github.io/crimlab/reference/lrpost.md),
  [`cllr()`](https://rootcoder007.github.io/crimlab/reference/cllr.md),
  [`cllrmin()`](https://rootcoder007.github.io/crimlab/reference/cllrmin.md),
  [`lrcal()`](https://rootcoder007.github.io/crimlab/reference/lrcal.md),
  [`mixlr()`](https://rootcoder007.github.io/crimlab/reference/mixlr.md),
  [`kinidx()`](https://rootcoder007.github.io/crimlab/reference/kinidx.md),
  [`patidx()`](https://rootcoder007.github.io/crimlab/reference/patidx.md),
  [`dbsrch()`](https://rootcoder007.github.io/crimlab/reference/dbsrch.md),
  [`tipplt()`](https://rootcoder007.github.io/crimlab/reference/tipplt.md),
  [`eceplt()`](https://rootcoder007.github.io/crimlab/reference/eceplt.md).

- [`clrsmp()`](https://rootcoder007.github.io/crimlab/reference/clrsmp.md)
  splits a change in a clearance rate into rate and mix effects and
  flags Simpson’s paradox.

- [`expbnd()`](https://rootcoder007.github.io/crimlab/reference/expbnd.md)
  bounds rates and disparities when exposure is known only through a
  proxy.

- [`misrd()`](https://rootcoder007.github.io/crimlab/reference/misrd.md)
  gives the risk difference when group membership is misrecorded.

- [`rtmhs()`](https://rootcoder007.github.io/crimlab/reference/rtmhs.md)
  measures regression to the mean at selected hot spots.

- [`incap()`](https://rootcoder007.github.io/crimlab/reference/incap.md)
  gives the crime rate and share prevented under incapacitation.

- [`incapr()`](https://rootcoder007.github.io/crimlab/reference/incapr.md)
  gives crimes prevented under desistance and replacement.

- [`sellab()`](https://rootcoder007.github.io/crimlab/reference/sellab.md)
  bounds the failure rate of a release rule from released defendants
  alone.

- [`losbnd()`](https://rootcoder007.github.io/crimlab/reference/losbnd.md)
  bounds the mean time in custody from completed and open stays.

- [`sntbnd()`](https://rootcoder007.github.io/crimlab/reference/sntbnd.md)
  bounds the effect of a sentence on a binary outcome without
  assumptions.

- [`hzdsel()`](https://rootcoder007.github.io/crimlab/reference/hzdsel.md)
  shows how period-two hazards differ after selective depletion.

- Networks:
  [`coofg()`](https://rootcoder007.github.io/crimlab/reference/coofg.md)
  builds the co-offending graph of an incident table;
  [`ntdeg()`](https://rootcoder007.github.io/crimlab/reference/ntdeg.md),
  [`ntbtw()`](https://rootcoder007.github.io/crimlab/reference/ntbtw.md),
  [`ntcls()`](https://rootcoder007.github.io/crimlab/reference/ntcls.md)
  and
  [`ntevc()`](https://rootcoder007.github.io/crimlab/reference/ntevc.md)
  give degree, betweenness, closeness and eigenvector centrality;
  [`ntcore()`](https://rootcoder007.github.io/crimlab/reference/ntcore.md)
  cores,
  [`ntcmp()`](https://rootcoder007.github.io/crimlab/reference/ntcmp.md)
  components,
  [`ntlvn()`](https://rootcoder007.github.io/crimlab/reference/ntlvn.md)
  and
  [`ntmod()`](https://rootcoder007.github.io/crimlab/reference/ntmod.md)
  Louvain communities and modularity,
  [`ntbrk()`](https://rootcoder007.github.io/crimlab/reference/ntbrk.md)
  Gould-Fernandez brokerage and
  [`ntchg()`](https://rootcoder007.github.io/crimlab/reference/ntchg.md)
  the Cheeger bounds. Results are by node label in order of first
  appearance.

- Spatial:
  [`hvdist()`](https://rootcoder007.github.io/crimlab/reference/hvdist.md)
  and
  [`eqproj()`](https://rootcoder007.github.io/crimlab/reference/eqproj.md)/[`eqinv()`](https://rootcoder007.github.io/crimlab/reference/eqproj.md)
  for longitude and latitude;
  [`cgstat()`](https://rootcoder007.github.io/crimlab/reference/cgstat.md),
  [`cgmedn()`](https://rootcoder007.github.io/crimlab/reference/cgmedn.md),
  [`webpt()`](https://rootcoder007.github.io/crimlab/reference/webpt.md),
  [`sdell()`](https://rootcoder007.github.io/crimlab/reference/sdell.md)
  and
  [`cvhull()`](https://rootcoder007.github.io/crimlab/reference/cvhull.md)
  for centres, spread and hulls;
  [`nnidx()`](https://rootcoder007.github.io/crimlab/reference/nnidx.md),
  [`ripk()`](https://rootcoder007.github.io/crimlab/reference/ripk.md)
  and
  [`ripenv()`](https://rootcoder007.github.io/crimlab/reference/ripenv.md)
  for nearest neighbours and K functions;
  [`fzmode()`](https://rootcoder007.github.io/crimlab/reference/fzmode.md),
  [`kmpart()`](https://rootcoder007.github.io/crimlab/reference/kmpart.md),
  [`nnhclu()`](https://rootcoder007.github.io/crimlab/reference/nnhclu.md)
  and
  [`stacel()`](https://rootcoder007.github.io/crimlab/reference/stacel.md)
  for hot spots;
  [`mantst()`](https://rootcoder007.github.io/crimlab/reference/mantst.md)
  and
  [`stmavg()`](https://rootcoder007.github.io/crimlab/reference/stmavg.md)
  in space and time;
  [`jtdecay()`](https://rootcoder007.github.io/crimlab/reference/jtdecay.md),
  [`jtsurf()`](https://rootcoder007.github.io/crimlab/reference/jtsurf.md),
  [`jtcal()`](https://rootcoder007.github.io/crimlab/reference/jtcal.md),
  [`jtacc()`](https://rootcoder007.github.io/crimlab/reference/jtacc.md)
  and
  [`bjtc()`](https://rootcoder007.github.io/crimlab/reference/bjtc.md)
  for journey to crime. Points come as vectors, tables or sf points;
  longitude and latitude only with `lonlat = TRUE`.

- Spatial weights and autocorrelation:
  [`spwt()`](https://rootcoder007.github.io/crimlab/reference/spwt.md)
  (k nearest, distance band, contiguity; binary or inverse distance),
  [`gearc()`](https://rootcoder007.github.io/crimlab/reference/gearc.md)
  (Geary’s C),
  [`gorg()`](https://rootcoder007.github.io/crimlab/reference/gorg.md)
  (the Getis-Ord G),
  [`lmorn()`](https://rootcoder007.github.io/crimlab/reference/lmorn.md)
  (local Moran with conditional permutations),
  [`locgi()`](https://rootcoder007.github.io/crimlab/reference/locgi.md)
  (local G and G\*) and
  [`dirmn()`](https://rootcoder007.github.io/crimlab/reference/dirmn.md)
  (directional mean).

- [`hdbang()`](https://rootcoder007.github.io/crimlab/reference/hdbang.md)
  (head-bang smoothing, weighted or not),
  [`crwalk()`](https://rootcoder007.github.io/crimlab/reference/crwalk.md)
  (a correlated random walk of a series: fit, expected displacement and
  simulation) and
  [`rnnhcl()`](https://rootcoder007.github.io/crimlab/reference/rnnhcl.md)
  (nearest-neighbour clustering against a population at risk).
  [`nnidx()`](https://rootcoder007.github.io/crimlab/reference/nnidx.md),
  [`ripk()`](https://rootcoder007.github.io/crimlab/reference/ripk.md),
  [`fzmode()`](https://rootcoder007.github.io/crimlab/reference/fzmode.md)
  and
  [`mantst()`](https://rootcoder007.github.io/crimlab/reference/mantst.md)
  take `metric = "manhattan"`;
  [`fzmode()`](https://rootcoder007.github.io/crimlab/reference/fzmode.md),
  [`kmpart()`](https://rootcoder007.github.io/crimlab/reference/kmpart.md),
  [`nnhclu()`](https://rootcoder007.github.io/crimlab/reference/nnhclu.md)
  and
  [`stacel()`](https://rootcoder007.github.io/crimlab/reference/stacel.md)
  take zones as counts at centroids (`count`).

- [`fair()`](https://rootcoder007.github.io/crimlab/reference/fair.md)
  (fairness of a risk tool by group),
  [`tlvc()`](https://rootcoder007.github.io/crimlab/reference/tlvc.md)
  and
  [`tlvlr()`](https://rootcoder007.github.io/crimlab/reference/tlvc.md)
  (trace evidence),
  [`aorwt()`](https://rootcoder007.github.io/crimlab/reference/aorwt.md)
  (aoristic weights),
  [`bdig()`](https://rootcoder007.github.io/crimlab/reference/bdig.md)
  and
  [`bnft()`](https://rootcoder007.github.io/crimlab/reference/bdig.md)
  (Benford screens),
  [`skp()`](https://rootcoder007.github.io/crimlab/reference/skp.md)
  (Scott-Knott grouping),
  [`rptc()`](https://rootcoder007.github.io/crimlab/reference/rptc.md)
  (constant reporters),
  [`rswp()`](https://rootcoder007.github.io/crimlab/reference/rswp.md)
  and
  [`rshl()`](https://rootcoder007.github.io/crimlab/reference/rswp.md)
  (Rosenbaum bounds),
  [`zgll()`](https://rootcoder007.github.io/crimlab/reference/zgll.md),
  [`zgem()`](https://rootcoder007.github.io/crimlab/reference/zgll.md),
  [`mvtll()`](https://rootcoder007.github.io/crimlab/reference/mvtll.md)
  and
  [`mvtem()`](https://rootcoder007.github.io/crimlab/reference/mvtll.md)
  (group-based trajectories),
  [`tfrp()`](https://rootcoder007.github.io/crimlab/reference/tfrp.md)
  (glass transfer),
  [`lwss()`](https://rootcoder007.github.io/crimlab/reference/lwss.md)
  (lowess),
  [`chmb()`](https://rootcoder007.github.io/crimlab/reference/chmb.md)
  (tool marks),
  [`gstr()`](https://rootcoder007.github.io/crimlab/reference/gstr.md)
  (grid Gi\*) and
  [`sptst()`](https://rootcoder007.github.io/crimlab/reference/sptst.md)
  (Andresen’s point pattern test).

- [`proof()`](https://rootcoder007.github.io/crimlab/reference/proof.md)
  names the Lean theorem behind each function; the proofs ship in
  `inst/lean`.

- [`vrfpol()`](https://rootcoder007.github.io/crimlab/reference/vrfpol.md)
  refuses a CSV with a quote left open in its first rows as a file that
  “could not be read cleanly”; it used to call the file empty. A file
  without a newline at its end no longer lets a warning escape from the
  reading of its header.

- [`vrfpol()`](https://rootcoder007.github.io/crimlab/reference/vrfpol.md)
  ends its refusal of negative exposure values with the word it was
  missing: “a concentration cannot be negative”.

- [`vrfpol()`](https://rootcoder007.github.io/crimlab/reference/vrfpol.md)
  refuses a gzip file cut short inside its data as “truncated or
  damaged”; it used to read the part before the cut without a word, so
  the report rested on some of the rows only. The data read are now
  checked against the length and CRC-32 at the end of the file.

- [`missgrid()`](https://rootcoder007.github.io/crimlab/reference/missgrid.md)
  keeps each letter of the header under its own column when the names
  have different lengths; the letters of a longer name used to slide
  left under the column of a shorter one. The command line had the same
  fault and is fixed with it.

- [`sarfc()`](https://rootcoder007.github.io/crimlab/reference/sarfc.md)
  refuses an AR(1) fit whose coefficient reaches 1 or beyond with “the
  fitted ARMA part is not stationary.”, as it does for higher orders; it
  used to go on with an infinite or negative starting variance.

- A number with no bounds given badly is refused as “must be one
  number.” (`beta` of
  [`nomutl()`](https://rootcoder007.github.io/crimlab/reference/nomutl.md),
  [`nompr()`](https://rootcoder007.github.io/crimlab/reference/nompr.md)
  and
  [`nomll()`](https://rootcoder007.github.io/crimlab/reference/nomll.md);
  `c0`, `d0`, `e0`, `a0` and `b0` of
  [`dynirt()`](https://rootcoder007.github.io/crimlab/reference/dynirt.md))
  or “must be one number, neither infinite nor missing.” (`rho` of
  [`dtrid()`](https://rootcoder007.github.io/crimlab/reference/dtrid.md),
  `a` of
  [`inspg()`](https://rootcoder007.github.io/crimlab/reference/inspg.md),
  `cap` and `floor` of
  [`bandx()`](https://rootcoder007.github.io/crimlab/reference/bandx.md));
  the messages used to name a bound of “-inf” or “-Inf” that does not
  exist. The command line gives the same messages.

- [`pedlr()`](https://rootcoder007.github.io/crimlab/reference/pedlr.md)
  refuses a pedigree whose tables would pass its size bound before it
  builds them: an untyped child of untyped parents at a locus of 2000
  alleles used to try to allocate 8e9 cells and abort R. The mutation
  matrices are made only with a mutation model, and refused past the
  same bound (more than 8192 alleles); they were made even with
  `mut = "none"`.
  [`gmixlr()`](https://rootcoder007.github.io/crimlab/reference/gmixlr.md)
  no longer lists the genotypes of unknown contributors when there are
  none, and
  [`ibench()`](https://rootcoder007.github.io/crimlab/reference/ibench.md)
  refuses more than 8190 columns of `x`, whose work arrays grow with the
  square of their number.

- The Bayesian samplers
  [`bamscl()`](https://rootcoder007.github.io/crimlab/reference/bamscl.md),
  [`bmdsf()`](https://rootcoder007.github.io/crimlab/reference/bmdsf.md),
  [`bunfld()`](https://rootcoder007.github.io/crimlab/reference/bunfld.md),
  [`cjrirt()`](https://rootcoder007.github.io/crimlab/reference/cjrirt.md),
  [`anomin()`](https://rootcoder007.github.io/crimlab/reference/anomin.md)
  and
  [`ordirt()`](https://rootcoder007.github.io/crimlab/reference/ordirt.md)
  refuse an `nsamp` whose draws would pass 2^26 values before any is
  kept, and all seven, with
  [`dynirt()`](https://rootcoder007.github.io/crimlab/reference/dynirt.md),
  refuse a `burn` plus `nsamp` (times `thin`) past the largest integer;
  a large `nsamp` used to abort R, and the sweep count overflowed.
  [`optcls()`](https://rootcoder007.github.io/crimlab/reference/optcls.md),
  [`smacf()`](https://rootcoder007.github.io/crimlab/reference/smacf.md),
  [`nmdsf()`](https://rootcoder007.github.io/crimlab/reference/nmdsf.md),
  [`mlsmu()`](https://rootcoder007.github.io/crimlab/reference/mlsmu.md),
  [`smunf()`](https://rootcoder007.github.io/crimlab/reference/smunf.md),
  [`ordocl()`](https://rootcoder007.github.io/crimlab/reference/ordocl.md),
  [`indscl()`](https://rootcoder007.github.io/crimlab/reference/indscl.md),
  [`dwnom()`](https://rootcoder007.github.io/crimlab/reference/dwnom.md)
  and
  [`irtem()`](https://rootcoder007.github.io/crimlab/reference/irtem.md)
  refuse an `ndim` whose configurations would pass 2^26 values,
  [`anomin()`](https://rootcoder007.github.io/crimlab/reference/anomin.md)
  more dimensions than legislators,
  [`scboot()`](https://rootcoder007.github.io/crimlab/reference/scboot.md)
  too many replicates and
  [`anchv()`](https://rootcoder007.github.io/crimlab/reference/anchv.md)
  too many categories, all before allocating;
  [`nombt()`](https://rootcoder007.github.io/crimlab/reference/nombt.md)
  no longer keeps its replicates (it draws them twice from the seed, for
  the means and then the deviations), so any `nboot` is only long;
  [`smacf()`](https://rootcoder007.github.io/crimlab/reference/smacf.md)
  can now be interrupted. The command line gives the same messages.

- [`arimfc()`](https://rootcoder007.github.io/crimlab/reference/arimfc.md)
  refuses a horizon `h` past 2^26 and
  [`fpdens()`](https://rootcoder007.github.io/crimlab/reference/fpdens.md)
  a grid past 2^26 points before making them (both used to abort R); the
  forecast and the steps of
  [`fpdens()`](https://rootcoder007.github.io/crimlab/reference/fpdens.md)
  can now be interrupted. The command line gives the same messages.

- [`bkrig()`](https://rootcoder007.github.io/crimlab/reference/bkrig.md)
  counts the points of its blocks before it lays them out and refuses
  more than 2^26: `nq = .Machine$integer.max` overflowed the count and
  crashed R. The block integrals can now be interrupted within a block.
  The command line gives the same message.

- [`evtst()`](https://rootcoder007.github.io/crimlab/reference/evtst.md)
  refuses `leads` plus `lags` past the number of rows, which cannot be
  estimated (each event time needs a row), before it builds the
  indicators; a large window used to abort R.
  [`didfe()`](https://rootcoder007.github.io/crimlab/reference/didfe.md)
  with an `mtch` larger than the number of comparison units matches as
  that many does, instead of sizing its tables by `mtch`. The command
  line does the same.

- [`hwksim()`](https://rootcoder007.github.io/crimlab/reference/hwksim.md)
  refuses an `nmax` past 2^26 and
  [`sdbsim()`](https://rootcoder007.github.io/crimlab/reference/sdbsim.md)
  more than 2^26 `steps`, before the arrays they size are made (both
  used to abort R).
  [`kscan()`](https://rootcoder007.github.io/crimlab/reference/kscan.md)
  compares each simulated maximum as it is drawn instead of keeping all
  `nsim` of them, so a large `nsim` is only long, and can be
  interrupted. The command line gives the same messages.

- [`lnroc()`](https://rootcoder007.github.io/crimlab/reference/lnroc.md)
  no longer keeps its bootstrap replicates: it draws them twice from the
  seed, summing the areas and then their squared deviations, so the
  errors are those of the kept replicates and a large `nboot` (which
  used to abort R) is only long.

- [`inlhist()`](https://rootcoder007.github.io/crimlab/reference/inlhist.md)
  refuses more than 2^26 `bins`; the command line gives the same
  message.

- [`bayout()`](https://rootcoder007.github.io/crimlab/reference/bayout.md)
  gives the negative binomial bound for large counts (more than about
  750 a period in the reference window): the search started where the
  probability underflows to 0 and never ended. Counts so large that no
  bound can be found are refused.
  [`evfilt()`](https://rootcoder007.github.io/crimlab/reference/evfilt.md)
  stops selecting when no eigenvector has a finite criterion (values
  whose sums overflow); it used to add one that does not exist and abort
  R.

- [`dualcont()`](https://rootcoder007.github.io/crimlab/reference/dualcont.md),
  [`frmaud()`](https://rootcoder007.github.io/crimlab/reference/frmaud.md)
  and the readers of
  [`cnsprof()`](https://rootcoder007.github.io/crimlab/reference/cnsprof.md)
  results check the columns they read even when the class says where the
  object came from, once their other arguments are checked; an object of
  that class with a column missing crashed R.

- [`tpdmc()`](https://rootcoder007.github.io/crimlab/reference/tpdmc.md)
  refuses more than 2^26 `steps` before it makes the path; the command
  line gives the same message.

- [`sirex()`](https://rootcoder007.github.io/crimlab/reference/sirex.md)
  checks `level` before it reads it; an empty `level` was read past its
  end and crashed R.

- [`tfrp()`](https://rootcoder007.github.io/crimlab/reference/tfrp.md)
  refuses a `ymax` of 2^26 or more and
  [`aorwt()`](https://rootcoder007.github.io/crimlab/reference/aorwt.md)
  more than 2^26 bins, before anything is made;
  [`fairsim()`](https://rootcoder007.github.io/crimlab/reference/fairsim.md)
  makes as many records as asked, or stops with “fairsim: not enough
  memory for `n` values.” The command line gives the same messages.

- [`crwalk()`](https://rootcoder007.github.io/crimlab/reference/crwalk.md)
  makes its simulated paths once, as the matrices it returns (they were
  made twice), and stops with “not enough memory for `h` times `nsim`
  values.” when they cannot be made;
  [`vgemp()`](https://rootcoder007.github.io/crimlab/reference/vgemp.md)
  refuses more than 2^26 distance bins. The command line does the same.

- [`lnsize()`](https://rootcoder007.github.io/crimlab/reference/lnsize.md)
  refuses a lineup size `k` past 2^26; the command line gives the same
  message.

- [`evtst()`](https://rootcoder007.github.io/crimlab/reference/evtst.md)
  refuses more than 2^26 `draws` for the sensitivity interval, and
  [`wcbx()`](https://rootcoder007.github.io/crimlab/reference/wcbx.md) a
  `reps` whose draws (one value per cluster and outcome) would pass
  2^26, in R and in the command line. The draws of
  [`evtst()`](https://rootcoder007.github.io/crimlab/reference/evtst.md),
  the bootstrap of
  [`cbatt()`](https://rootcoder007.github.io/crimlab/reference/cbatt.md),
  the placebo replicates of
  [`sdidx()`](https://rootcoder007.github.io/crimlab/reference/sdidx.md)
  and the permutation and power replicates of
  [`wcbx()`](https://rootcoder007.github.io/crimlab/reference/wcbx.md)
  can now be interrupted.

- [`enpath()`](https://rootcoder007.github.io/crimlab/reference/enpath.md),
  [`dmlx()`](https://rootcoder007.github.io/crimlab/reference/dmlx.md)
  and
  [`suplrn()`](https://rootcoder007.github.io/crimlab/reference/suplrn.md)
  refuse an `nlam` past 2^26, in R and in the command line.

- [`windiv()`](https://rootcoder007.github.io/crimlab/reference/windiv.md)
  refuses a `width` that divides 360 into more than 2^26 sectors, or
  into more columns (areas times sectors) than an integer counts; a tiny
  `width` used to overflow the count of columns. The command line gives
  the same messages.

- The robustness iterations of
  [`lwss()`](https://rootcoder007.github.io/crimlab/reference/lwss.md),
  the replicator steps of
  [`insphs()`](https://rootcoder007.github.io/crimlab/reference/insphs.md),
  the cells of
  [`jtsurf()`](https://rootcoder007.github.io/crimlab/reference/jtsurf.md),
  the EM steps of
  [`mcartst()`](https://rootcoder007.github.io/crimlab/reference/mcartst.md)
  and the bootstrap refits of
  [`dstfit()`](https://rootcoder007.github.io/crimlab/reference/dstfit.md)
  can now be interrupted. Loops and sizes that multiplied two integer
  counts are counted in a wide type.

- [`exprun()`](https://rootcoder007.github.io/crimlab/reference/exprun.md)
  and
  [`runfx()`](https://rootcoder007.github.io/crimlab/reference/exprun.md)
  refuse a `cap` past 2^26,
  [`jntx()`](https://rootcoder007.github.io/crimlab/reference/jntx.md)
  an `ngrid` past 8192 (its grid has `ngrid` squared points) and
  [`dosebin()`](https://rootcoder007.github.io/crimlab/reference/dosebin.md)
  an `nq` past 2^26. These used to stop with R’s own “cannot allocate
  vector” error. The command line gives the same messages where it has
  the function. The cluster bootstrap of
  [`ppmlfe()`](https://rootcoder007.github.io/crimlab/reference/ppmlfe.md),
  [`ivfe()`](https://rootcoder007.github.io/crimlab/reference/ivfe.md)
  and
  [`ppmlcf()`](https://rootcoder007.github.io/crimlab/reference/ppmlcf.md)
  makes its draws a block at a time instead of holding the clusters by
  `nboot` counts at once, with the same draws in the same order, so any
  number of clusters and draws fits.

- [`dmlx()`](https://rootcoder007.github.io/crimlab/reference/dmlx.md)
  and
  [`suplrn()`](https://rootcoder007.github.io/crimlab/reference/suplrn.md)
  refuse more inner folds (`nfin`) than rows of `x`, before their work
  arrays are sized by it; the command line gives the same message.

- [`cconc()`](https://rootcoder007.github.io/crimlab/reference/cconc.md)
  refuses an `nsim` past 2^26,
  [`fairdf()`](https://rootcoder007.github.io/crimlab/reference/fairdf.md)
  an `nboot` past 2^25 and
  [`blpal()`](https://rootcoder007.github.io/crimlab/reference/blpal.md)
  more than 2^26 colours, instead of R’s “cannot allocate vector” error;
  [`cbootmean()`](https://rootcoder007.github.io/crimlab/reference/cbootmean.md)
  and
  [`cunif()`](https://rootcoder007.github.io/crimlab/reference/cunif.md)
  make results of any length R can hold, and stop with “not enough
  memory for `B` values.” (or `n`) when it cannot. The command line
  gives the same messages.

- [`stacel()`](https://rootcoder007.github.io/crimlab/reference/stacel.md)
  with a `top` above the cells of its grid keeps them all, as that many
  does, instead of sizing its work arrays by `top`.

- No exception leaves a C entry point of the library: every `clab_*`
  function returns `CLAB_ENOMEM` (new, 4) when an allocation fails in
  it, `clab_jrun()` then answers “fn: not enough memory for this size.”,
  and the command-line program prints that and exits with status 1 for a
  failed allocation anywhere, never aborting. Python raises a
  `MemoryError` with the message. The WebAssembly build, which has no
  exceptions, stops the module and the JavaScript binding reports the
  same words (`clab_oomed()`, new) and asks for the module to be loaded
  again. In R the entry points still give the function’s name.

- Sizes and products of sizes are 64-bit everywhere they were `long`,
  which is 32 bits on Windows: the work arrays of the learners
  ([`enpath()`](https://rootcoder007.github.io/crimlab/reference/enpath.md),
  [`dmlx()`](https://rootcoder007.github.io/crimlab/reference/dmlx.md),
  [`suplrn()`](https://rootcoder007.github.io/crimlab/reference/suplrn.md),
  [`rfor()`](https://rootcoder007.github.io/crimlab/reference/rfor.md)),
  the neighbour tables, the bins of
  [`rddens()`](https://rootcoder007.github.io/crimlab/reference/rddens.md)
  and others. `clab_dmlxsz()` and `clab_stksz()` now return `int64_t`
  and take an `int64_t *`.

- The quantile functions of the command line, the JSON entry and Python
  give R’s answers at a point mass: the beta quantile with both shapes 0
  is 1/2 at p = 1/2 (it was 1) and compares p itself in the upper tail
  as R’s [`qbeta()`](https://rdrr.io/r/stats/Beta.html) does; the gamma
  and chi-square quantiles with shape or degrees of freedom 0 are
  infinite at p = 1 (they were 0).

- A vector longer than the largest integer is refused with an error, by
  the exported functions and by the compiled entry points alike; the
  compiled code used to truncate its length.

- [`eceplt()`](https://rootcoder007.github.io/crimlab/reference/eceplt.md)
  gives the calibrated curve its limits at extreme prior odds: a
  calibrated ratio of 0 or infinity used to give `NaN`, or an error.

- [`incapr()`](https://rootcoder007.github.io/crimlab/reference/incapr.md)
  refuses a `t0 + s` beyond the length of `lam` however large the two
  are; past the largest integer it used to warn of an integer overflow
  and stop with an unrelated error.

- [`sntbnd()`](https://rootcoder007.github.io/crimlab/reference/sntbnd.md)
  orders the two values of `z` by Unicode code point, so the default
  `treat` and the order of the terms are the same on every machine and
  in every locale (`"B"` sorts before `"a"`).

- Every error message starts with the name of the function that raised
  it (`` "outtst: `q` must be at most 1." ``); the words after it are
  unchanged.

- A matrix with more than one row and column is refused where a vector
  is expected, naming the argument; it used to be read as one long
  vector.

- [`eceplt()`](https://rootcoder007.github.io/crimlab/reference/eceplt.md)
  labels its vertical axis in bits.

- [`proof()`](https://rootcoder007.github.io/crimlab/reference/proof.md)
  names the theorems now proved for
  [`gtmp()`](https://rootcoder007.github.io/crimlab/reference/gtmp.md),
  [`cllr()`](https://rootcoder007.github.io/crimlab/reference/cllr.md),
  [`dbsrch()`](https://rootcoder007.github.io/crimlab/reference/dbsrch.md),
  [`mixlr()`](https://rootcoder007.github.io/crimlab/reference/mixlr.md),
  [`kinidx()`](https://rootcoder007.github.io/crimlab/reference/kinidx.md),
  [`patidx()`](https://rootcoder007.github.io/crimlab/reference/patidx.md),
  [`misrd()`](https://rootcoder007.github.io/crimlab/reference/misrd.md),
  [`incap()`](https://rootcoder007.github.io/crimlab/reference/incap.md),
  [`lrcal()`](https://rootcoder007.github.io/crimlab/reference/lrcal.md)
  and
  [`cllrmin()`](https://rootcoder007.github.io/crimlab/reference/cllrmin.md).
  The help pages of
  [`misrd()`](https://rootcoder007.github.io/crimlab/reference/misrd.md),
  [`cllr()`](https://rootcoder007.github.io/crimlab/reference/cllr.md)
  and
  [`cllrmin()`](https://rootcoder007.github.io/crimlab/reference/cllrmin.md)
  say what is proved and what is not.

- [`vignette("crimlab")`](https://rootcoder007.github.io/crimlab/articles/crimlab.md)
  walks through one example per family.

- Arguments that hold one value per group are matched by name. Named
  inputs whose names come in another order were read by position, a
  wrong answer:
  `vodtst(c(white = 600, black = 400), c(black = 300, white = 700))`
  read 300 as the white night count. Now every later argument is put in
  the order of the first by name; names that differ, or a name given
  twice, are an error that lists them. Unnamed inputs are still matched
  by position. This holds in
  [`vodtst()`](https://rootcoder007.github.io/crimlab/reference/vodtst.md),
  [`dspbm()`](https://rootcoder007.github.io/crimlab/reference/dspbm.md),
  [`dyadrt()`](https://rootcoder007.github.io/crimlab/reference/dyadrt.md)
  (the row and column names of `count` too),
  [`clrsmp()`](https://rootcoder007.github.io/crimlab/reference/clrsmp.md),
  [`expbnd()`](https://rootcoder007.github.io/crimlab/reference/expbnd.md),
  [`incap()`](https://rootcoder007.github.io/crimlab/reference/incap.md),
  [`gtmp()`](https://rootcoder007.github.io/crimlab/reference/gtmp.md),
  [`hzdsel()`](https://rootcoder007.github.io/crimlab/reference/hzdsel.md),
  and for loci in
  [`kinidx()`](https://rootcoder007.github.io/crimlab/reference/kinidx.md)
  and
  [`patidx()`](https://rootcoder007.github.io/crimlab/reference/patidx.md);
  per-unit arguments of
  [`outtst()`](https://rootcoder007.github.io/crimlab/reference/outtst.md),
  [`rtmhs()`](https://rootcoder007.github.io/crimlab/reference/rtmhs.md),
  [`lrpost()`](https://rootcoder007.github.io/crimlab/reference/lrpost.md),
  [`sellab()`](https://rootcoder007.github.io/crimlab/reference/sellab.md)
  and
  [`sntbnd()`](https://rootcoder007.github.io/crimlab/reference/sntbnd.md)
  are matched by name when every one has unique names.

- Per-group arguments also accept a list of single numbers and a one-row
  data frame; a one-row or one-column matrix gives its names.

- [`vodtst()`](https://rootcoder007.github.io/crimlab/reference/vodtst.md)
  takes one table of groups by day and night (a matrix, 2-d table or
  data frame with columns named `day` and `night`) with `night` left
  out.

- [`vodtst()`](https://rootcoder007.github.io/crimlab/reference/vodtst.md),
  [`dspbm()`](https://rootcoder007.github.io/crimlab/reference/dspbm.md)
  and
  [`expbnd()`](https://rootcoder007.github.io/crimlab/reference/expbnd.md)
  return a `ref` column marking the reference group; a factor `ref` is
  read by its label.

- [`sntbnd()`](https://rootcoder007.github.io/crimlab/reference/sntbnd.md)
  no longer picks the treatment by sorting the values of `z`: `treat` is
  required unless `z` is logical (`TRUE` is the treatment) or 0 and 1 (1
  is).

- A labelled vector (with a `labels` attribute, as haven makes) is
  refused with a request to decode it first: its numbers are category
  codes.

- Learning:
  [`enpath()`](https://rootcoder007.github.io/crimlab/reference/enpath.md),
  the elastic net path by coordinate descent with cross-validation over
  given folds (the objective and scale of glmnet);
  [`lgtreg()`](https://rootcoder007.github.io/crimlab/reference/lgtreg.md),
  logistic regression;
  [`rfor()`](https://rootcoder007.github.io/crimlab/reference/rfor.md),
  random forests for regression and probabilities.

- Causal estimates:
  [`dmlx()`](https://rootcoder007.github.io/crimlab/reference/dmlx.md),
  double machine learning by cross-fitting for the partially linear,
  interactive, IV, difference-in-differences and sample-selection
  models, with AIPW and TMLE from the same nuisances.

- [`enpath()`](https://rootcoder007.github.io/crimlab/reference/enpath.md)
  screens binomial paths by the sequential strong rule (`scr`);
  [`rfor()`](https://rootcoder007.github.io/crimlab/reference/rfor.md)
  grows honest trees (`hon`), limits split imbalance (`imb`) and takes
  `mtry` by the rule of grf by default;
  [`dmlx()`](https://rootcoder007.github.io/crimlab/reference/dmlx.md)
  adds two-way clusters, the experimental DiD scores (`score = "exp"`)
  and passes `tol`, `scr` and `hon` to its learners.

- Policy evaluation on unit-by-period panels.
  [`didfe()`](https://rootcoder007.github.io/crimlab/reference/didfe.md)
  is the two-way fixed-effects difference in differences by least
  squares (alternating projections, weights, one-way or two-way
  cluster-robust errors with the small-sample factor of ‘fixest’), or by
  Poisson or negative binomial regression for counts, with the estimate
  leaving out each treated unit, the Goodman-Bacon decomposition, and
  matching on the outcomes before treatment.
  [`evtst()`](https://rootcoder007.github.io/crimlab/reference/evtst.md)
  is the event study with the joint test of the leads and the raw trends
  of each adoption cohort.
  [`stgdid()`](https://rootcoder007.github.io/crimlab/reference/stgdid.md)
  gives the group-time effects of Callaway and Sant’Anna, with the
  doubly robust, IPW and regression estimators for covariates,
  Wooldridge’s regression on cohort-period cells, and de Chaisemartin
  and D’Haultfoeuille’s estimator for treatments that switch on and off,
  with cluster-bootstrap errors.
  [`synthc()`](https://rootcoder007.github.io/crimlab/reference/synthc.md)
  is the synthetic control of one treated unit with the placebo test,
  and
  [`sdidx()`](https://rootcoder007.github.io/crimlab/reference/sdidx.md)
  the synthetic difference in differences with placebo or jackknife
  errors; both solve their weights exactly (Wolfe’s minimum-norm point).
  [`evtst()`](https://rootcoder007.github.io/crimlab/reference/evtst.md)
  bounds the effects under departures from parallel trends (Rambachan
  and Roth’s relative magnitudes) with a breakdown value.
  [`wcbx()`](https://rootcoder007.github.io/crimlab/reference/wcbx.md)
  gives the restricted wild cluster bootstrap (every sign pattern when
  few), permutation of adoption dates across clusters, and simulated
  power with the minimum detectable effect;
  [`wystep()`](https://rootcoder007.github.io/crimlab/reference/wystep.md)
  the Westfall-Young stepdown p-values.

- Spatial crime analysis.
  [`knxnr()`](https://rootcoder007.github.io/crimlab/reference/knxnr.md)
  is the Knox test of near repeats: pairs by band of distance and time
  against their exact expectation under exchangeable times, with
  permutation and Poisson p-values.
  [`kdsurf()`](https://rootcoder007.github.io/crimlab/reference/kdsurf.md)
  gives kernel intensity surfaces (the bandwidth and values of
  [`MASS::kde2d()`](https://rdrr.io/pkg/MASS/man/kde2d.html), the edge
  corrections of `spatstat.explore::density.ppp()`) with the smallest
  areas holding each share of the incidents;
  [`dbscn()`](https://rootcoder007.github.io/crimlab/reference/dbscn.md)
  DBSCAN clusters as `dbscan::dbscan()` numbers them;
  [`hsper()`](https://rootcoder007.github.io/crimlab/reference/hsper.md)
  hot grid cells per period, their overlap and how long each stays hot;
  [`ebshr()`](https://rootcoder007.github.io/crimlab/reference/ebshr.md)
  the empirical-Bayes shrinkage of hot-spot counts and the fall to
  expect without any programme;
  [`kscan()`](https://rootcoder007.github.io/crimlab/reference/kscan.md)
  Kulldorff’s space-time permutation scan with secondary clusters.
  [`gmoran()`](https://rootcoder007.github.io/crimlab/reference/gmoran.md)
  and
  [`bvmor()`](https://rootcoder007.github.io/crimlab/reference/bvmor.md)
  give global and bivariate Moran’s I with their inference
  (`spdep::moran.test()`, `spdep::moran_bv()`), one variable or a sweep
  of columns;
  [`sarml()`](https://rootcoder007.github.io/crimlab/reference/sarml.md)
  fits the spatial lag, error and combined models by maximum likelihood,
  and the lag model by two-stage least squares, with Durbin terms and
  the OLS fit beside (`spatialreg::lagsarlm()`, `errorsarlm()`,
  `sacsarlm()`, `stsls()`);
  [`spill()`](https://rootcoder007.github.io/crimlab/reference/spill.md)
  gives direct, indirect and total effects with delta-method standard
  errors (`spatialreg::impacts()`).
  [`crossk()`](https://rootcoder007.github.io/crimlab/reference/crossk.md)
  gives the cross-type K function and the kernel segregation test,
  [`qdrtst()`](https://rootcoder007.github.io/crimlab/reference/qdrtst.md)
  the quadrat test,
  [`morsta()`](https://rootcoder007.github.io/crimlab/reference/morsta.md)
  Morisita’s index,
  [`dissix()`](https://rootcoder007.github.io/crimlab/reference/dissix.md)
  the dissimilarity, entropy, Atkinson and Gini indices with Morrill’s
  adjustment.
  [`pinpl()`](https://rootcoder007.github.io/crimlab/reference/pinpl.md)
  puts points in polygons and reports the population their regions
  cover,
  [`arwt()`](https://rootcoder007.github.io/crimlab/reference/arwt.md)
  moves counts between two sets of areal units, and
  [`bufas()`](https://rootcoder007.github.io/crimlab/reference/bufas.md)
  assigns treated, comparison and excluded places around sites.
  `proof("ebshr")`, `proof("kscan")`, `proof("dissix")`,
  `proof("spill")` and `proof("bvmor")` name the Lean theorems in
  `inst/lean/Hotspot.lean`.

- Design-based causal effects of a 0/1 treatment.
  [`cbatt()`](https://rootcoder007.github.io/crimlab/reference/cbatt.md)
  gives Hajek-normalised inverse probability weighting, g-computation,
  subclassification and caliper matching on the propensity (ATE, ATT or
  ATC), and entropy balancing for the ATT, with bootstrap errors;
  [`smdbal()`](https://rootcoder007.github.io/crimlab/reference/smdbal.md)
  the standardised mean differences and variance ratios before and after
  weighting with the overlap of the propensity;
  [`evlx()`](https://rootcoder007.github.io/crimlab/reference/evlx.md)
  the E-value of a risk, odds or hazard ratio or a standardised
  difference.

- [`svymx()`](https://rootcoder007.github.io/crimlab/reference/svymx.md)
  gives design-based means, totals, proportions, ratios and variances
  from stratified, clustered and weighted samples, by domain and with
  differences between domains, with linearisation errors, the
  finite-population correction and a description of the design.
