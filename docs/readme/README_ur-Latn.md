# crimlab <img src="https://raw.githubusercontent.com/rootcoder007/crimlab/main/man/figures/logo.png" align="right" height="139" alt="crimlab hex logo" />

<div align="center">

[![Website](https://img.shields.io/badge/website-crimlab.dev-b8432a)](https://crimlab.dev/)
[![check](https://github.com/rootcoder007/crimlab/actions/workflows/check.yml/badge.svg)](https://github.com/rootcoder007/crimlab/actions/workflows/check.yml)
[![coverage](https://github.com/rootcoder007/crimlab/actions/workflows/coverage.yml/badge.svg)](https://github.com/rootcoder007/crimlab/actions/workflows/coverage.yml)
[![srr](https://github.com/rootcoder007/crimlab/actions/workflows/srr.yml/badge.svg)](https://github.com/rootcoder007/crimlab/actions/workflows/srr.yml)
[![pkgdown](https://github.com/rootcoder007/crimlab/actions/workflows/pkgdown.yml/badge.svg)](https://github.com/rootcoder007/crimlab/actions/workflows/pkgdown.yml)
[![OpenSSF Best Practices](https://www.bestpractices.dev/projects/16873/badge)](https://www.bestpractices.dev/projects/16873)
[![Release](https://img.shields.io/github/v/release/rootcoder007/crimlab?label=release&color=2ea44f)](https://github.com/rootcoder007/crimlab/releases/latest)
[![PyPI](https://img.shields.io/pypi/v/crimlab?label=PyPI&color=3775a9)](https://pypi.org/project/crimlab/)
[![npm](https://img.shields.io/npm/v/crimlab?label=npm&color=cb3837)](https://www.npmjs.com/package/crimlab)
[![crates.io](https://img.shields.io/crates/v/crimlab?label=crates.io&color=f0b400)](https://docs.rs/crimlab/latest/crimlab/)
[![Maven Central](https://img.shields.io/maven-central/v/io.github.rootcoder007/crimlab?label=Maven%20Central&color=6f42c1)](https://central.sonatype.com/artifact/io.github.rootcoder007/crimlab)
[![Go Reference](https://pkg.go.dev/badge/github.com/rootcoder007/crimlab/bindings/go.svg)](https://pkg.go.dev/github.com/rootcoder007/crimlab/bindings/go)
[![COPR](https://img.shields.io/badge/dynamic/json?url=https%3A%2F%2Fcopr.fedorainfracloud.org%2Fapi_3%2Fpackage%2F%3Fownername%3Drootcoder007%26projectname%3Dcrimlab%26packagename%3Dcrimlab%26with_latest_build%3Dtrue&query=%24.builds.latest.state&label=COPR%20build&color=2ea44f)](https://copr.fedorainfracloud.org/coprs/rootcoder007/crimlab/)
[![OBS](https://build.opensuse.org/projects/home:rootcoder007/packages/crimlab/badge.svg?type=default)](https://build.opensuse.org/package/show/home:rootcoder007/crimlab)
[![r-universe](https://rootcoder007.r-universe.dev/badges/crimlab)](https://rootcoder007.r-universe.dev/crimlab)

<div align="center">

[English](https://github.com/rootcoder007/crimlab/blob/main/README.md) · [简体中文](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_zh.md) · [繁體中文](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_zh-TW.md) · [日本語](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ja.md) · [한국어](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ko.md) · [Türkçe](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_tr.md) · [Русский](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ru.md) · [Tiếng Việt](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_vi.md) · [ไทย](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_th.md) · [Deutsch](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_de.md) · [Español](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_es.md) · [Français](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_fr.md) · [Українська](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_uk.md) · [Polski](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_pl.md) · [Português (Brasil)](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_pt-BR.md) · [العربية](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ar.md) · [فارسی](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_fa.md) · [Bahasa Indonesia](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_id.md) · [Italiano](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_it.md)
· [Ελληνικά](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_el.md) · [മലയാളം](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ml.md) · **Roman Urdu** · [Română](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ro.md) · [Български](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_bg.md)

*Mumkin hai yeh tarjuma angrezi README se peeche ho; angrezi version hi mustanad hai.*

</div>

</div>

Police services, adalaton, jailon, victimisation surveys aur forensic
laboratories ke data ke liye estimators, tests aur checks. Hisaab ek
compiled C++17 core mein chalta hai jis ka C interface saada hai
(`src/crimlab.h`); R functions apne arguments check karte hain aur phir use
call karte hain. Jahan kisi identity ya bound ka Lean mein machine-checked
proof maujood hai, wahan `proof()` theorem ka naam batata hai.

![crimlab ek minute mein: ek veil-of-darkness table, ek reported odds ratio jise uske table ki har labelling ke muqable check kiya gaya, ek clearance paradox, ek categorical audit, ek cross-table jis ki association ke liye interval hai, placement volatility, likelihood ratio se posterior, hot spots, spatial autocorrelation, command-line program, aur ek function ke peeche ke theorems](https://raw.githubusercontent.com/rootcoder007/crimlab/main/man/figures/demo.svg)

Is ko istemal karein: kisi stop record mein disparity test karne, DNA aur
score-based evidence ka wazan karne, kisi policy ya trial ko evaluate
karne, kisi risk score ka audit karne, NCVS se victimisation estimate karne,
aur sentences, criminal careers, custody aur jurm ki jagahon ko describe
karne ke liye. `vignette("crimlab")` kuch families ka jaiza leta hai
(disparities, forensics, policing, corrections, networks, places, risk
tools, presets, Indigenous health, plots aur proofs); website par baqi
guides har family ko baari baari lete hain.

## Input data

Zyada tar functions summary data par kaam karte hain; baaz records lete
hain (har shakhs, case, incident, transaction ya interview ki ek row):

* group ke hisaab se counts: stops, searches, uses of force, darj aur hal
  shuda jurm, residents, offenders aur victims;
* 0 ya 1 mein code kiye gaye individual outcomes, har shakhs ke liye ek
  group ya faisla ke saath: release, sentence, reconviction;
* ek ya zyada loci par allele frequencies aur genotypes;
* aise validation comparisons ke likelihood ratios jin ka source maloom ho;
* networks, labels ki edge lists ki shakal mein (kis ne kis ke saath jurm
  kiya, kis ne kis ko kya diya), ya incident tables jo har incident ke
  offenders list karti hain;
* incidents ki point locations, planar ya longitude aur latitude mein
  (vectors, tables ya sf points), times, weights ya area ke hisaab se
  counts ke saath;
* outcomes aur groups ke saath risk scores, trace-evidence measurements,
  event time windows, reported figures, matched-pair differences aur waqt
  ke saath counts.

## Scope

Har guide functions ki ek family leti hai, un ki examples aur plots ke
saath; `vignette("crimlab")` mukammal walk-through hai. Neeche har guide,
un pehle functions ke saath jo woh dikhati hai.
* Disparities, benchmarks aur reported number ke checks: stops aur
  outcomes mein disparity ke tests, aur yeh check ke koi published ratio ya
  table wahi kehta hai jo us se samjha jata hai (`vodtst()`, `orrisk()`,
  `outtst()`, `thrtst()`, `ibench()` aur 6 mazeed).
* Forensic evidence aur forensic accounting: forensic comparisons ke
  likelihood ratios, unhein report karne wala system kitna achha calibrated
  hai, woh plots jo yeh dikhate hain, aur financial statements aur ledgers
  ke tests (`gtmp()`, `lrpost()`, `cllr()`, `cllrmin()`, `lrcal()` aur 55
  mazeed).
* Forensic statistics: *Handbook of Forensic Statistics* (Banks, Kafadar,
  Kaye aur Tackett, eds., 2020, CRC) ke methods, us ke chapters ki tarteeb
  mein, jaise crimlab unhein compute karta hai (`smlci()`, `bbxerr()`,
  `rndtst()`, `lrdec()`, `scrlr()` aur 6 mazeed).
* Eyewitness identification, toxicology aur taphonomy: lineup ki
  performance, toxicology method ka calibration, post-mortem redistribution
  aur maut ke baad ka waqt, aur alcohol aur drugs ka istemal (`lnroc()`,
  `lnsize()`, `txcal()`, `lodimp()`, `pmrrat()` aur 10 mazeed).
* Policing, police-reported crime aur deterrence: clearance rates, exposure
  bounds, jurm ki shiddat aur reporting, aur inspection ya arrest ka khatra
  kaise rokta hai (`clrsmp()`, `expbnd()`, `misrd()`, `rtmhs()`, `crsev()`
  aur 8 mazeed).
* Queues, staffing aur patrol allocation: kisi demand curve ko kitne
  call-takers, dispatchers aur patrol officers chahiye (`erlq()`,
  `erlstf()`, `erlpri()`, `ptstaf()`, `shmin()` aur 2 mazeed).
* Road safety: exposure, screening aur before-after: traffic enforcement
  aur road-safety analysis jaise AASHTO ke *Highway Safety Manual* (1st ed.,
  2010) mein (`trfx()`, `trfgr()`, `crtrt()`, `crsev()`, `nbreg()` aur 3
  mazeed).
* Corrections, custody aur court flow: incapacitation, sentence ke asraat
  par bounds, custody aur court backlogs mein stock aur flow, aur Mandela
  Rules ke muqable segregation (`incap()`, `incapr()`, `sellab()`,
  `losbnd()`, `sntbnd()` aur 12 mazeed).
* Placement volatility aur alert complexity: custody mein koi shakhs ek
  saal mein kitni baar muntaqil hota hai, ek record mein kitne alerts hote
  hain, aur dono se kya nateeja nikalta hai (`plcvol()`, `alrtcx()`,
  `otpyr()`, `cntmix()`, `cxvol()` aur 3 mazeed).
* Mixed models: continuous outcome ke liye random intercept, count aur
  binary models ke saath (`hlmfit()`, `cntmix()`, `mlvlgt()`).
* Courts, sentencing aur life course: judge-leniency designs, sentencing
  models, age-crime curve, cumulative risk aur justice pipeline (`jdgiv()`,
  `jmono()`, `mmshr()`, `pscred()`, `gologt()` aur 21 mazeed).
* Co-offending ke networks: co-offending network banana aur napna ke us
  mein kaun markazi hai (`coofg()`, `ntdeg()`, `ntbtw()`, `ntcls()`,
  `ntevc()` aur 6 mazeed).
* Spatial geometry aur centrography: distances, projections, centres,
  ellipses aur woh baqi geometry jis se jurm ka spatial analysis shuru hota
  hai (`hvdist()`, `cgstat()`, `cgmedn()`, `webpt()`, `sdell()` aur 29
  mazeed).
* Point geometry aur maps: WKT mein likhe coordinates, aur map
  specification jo ek self-contained HTML file ki shakal mein draw hoti hai
  aur kisi network ke baghair khulti hai (`ptwkt()`, `svgmap()`,
  `lfspec()`).
* Spatial crime analysis: hot spots, clusters aur near repeats: hot spots,
  clustering, scan statistics, near-repeat tests aur crime density ki
  surfaces (`knxnr()`, `kdsurf()`, `dbscn()`, `hsper()`, `ebshr()` aur 33
  mazeed).
* CrimeStat-style spatial analysis: Levine ke *CrimeStat IV* manual
  (version 4.02, National Institute of Justice) ke routines, chapter ba
  chapter, ek simulated incident pattern par (`cgstat()`, `gmoran()`,
  `nnidx()`, `fzmode()`, `nnhclu()` aur 5 mazeed).
* Geostatistics aur spatial epidemiology: variograms aur kriging, aur
  spatial dependence ke saath area-level rates ke models (`vgemp()`,
  `vgfit()`, `okrge()`, `bkrig()`, `krigcv()` aur 19 mazeed).
* Risk tools aur predictive policing: groups ke darmiyan risk score ki
  fairness, us ka calibration, aur predictive-policing rule ke audits
  (`fairdf()`, `tmpaud()`, `calaud()`, `scrdsp()`, `lipaud()` aur 32
  mazeed).
* Statistical learning ke saath risk forecasts: Berk (2016) ke procedures
  se criminal-history predictors ki madad se binary outcome (release ke
  baad failure) ka forecast (`cartr()`, `rfcls()`, `cnftab()`, `sgbst()`,
  `xpimp()` aur 1 mazeed).
* Counts, rates, concentration aur published tables: count regression,
  standardised rates, cross-tables, jurm ka concentration, dark figure, aur
  bands mein published tables (`cntreg()`, `grprr()`, `dastd()`,
  `sirex()`, `ctabx()` aur 11 mazeed).
* Change tables, releases ke darmiyan drift aur region maps: kai formats
  mein year-over-year tables, yeh tests ke data ka naya release ab bhi
  pichhle jaisa lagta hai, aur region map ke checks (`yoysmry()`,
  `yoywr()`, `drftks()`, `drftpsi()`, `drftchisq()` aur 4 mazeed).
* Table describe karna aur us ki categories ko salamat rakhna: data frame
  ke profiles, frequency aur correlation tables, aur khamoshi se badalne
  wali categories ke khilaf guards (`profcols()`, `inlhist()`, `freqtbl()`,
  `cortbl()`, `topcors()` aur 20 mazeed).
* Learners, presets aur memory se bara data: package mein likhe gaye
  penalised regression aur forests, model fit karne se pehle ke checks, aur
  ek pass mein parhe gaye data ke summaries (`enpath()`, `lgtreg()`,
  `rfor()`, `suplrn()`, `cartr()` aur 31 mazeed).
* Causal estimates aur regression discontinuity: double machine learning,
  balance, jo napa nahin gaya us ke liye estimate ki sensitivity, aur
  regression discontinuity (`dmlx()`, `ulcate()`, `cbatt()`, `smdbal()`,
  `evlx()` aur 22 mazeed).
* Experiments aur policy evaluation: randomisation, power, falsification
  tests, difference-in-differences, event studies aur synthetic controls
  (`rndalc()`, `blkprm()`, `pwranv()`, `pwrsim()`, `falsctl()` aur 16
  mazeed).
* Waqt mein events: contagion, trends aur operations: self-exciting
  processes, trends, change points, survival, forecasts aur waqt mein events
  ke baqi methods (`hwkfit()`, `hwkres()`, `hwksim()`, `trndrr()`,
  `stpcp()` aur 29 mazeed).
* Bahar se tables: crimedata table ke gyarah columns package ki apni
  shakal mein parhe jate hain, aur koi bhi ghayab column error mein naam se
  bataya jata hai (`crimesch()`, `clncolnms()`).
* Surveys aur summary statistics: design ke saath survey estimates, aur
  woh summary statistics jin par baqi package bana hai (`svymx()`,
  `svypci()`, `svyqual()`, `rscchi()`, `strsmp()` aur 21 mazeed).
* Indigenous health aur wellbeing: First Nations, Inuit aur Métis ki
  health aur wellbeing ki tables (`sctidy()`, `scests()`, `qltyrcd()`,
  `limfrom()`, `indgap()` aur 21 mazeed).
* Air pollution aur computation ka footprint: kisi pollutant ka phailao,
  us se mansoob health burden, aur analysis chalane ki energy aur carbon
  cost (`plmfld()`, `attrfrac()`, `mortdisp()`, `polbrdn()`,
  `polbrdarea()` aur 6 mazeed).
* Environmental exposure aur crime: woh designs jo jurm par environmental
  exposure ka asar estimate karte hain (`ppmlfe()`, `ivfe()`, `ppmlcf()`,
  `expgmm()`, `windiv()` aur 19 mazeed).
* Environmental crime, panels aur search and rescue: environmental crime
  ke liye istemal hone wale panel models aur tests, aur search-and-rescue
  plan ke peeche ki search theory (`lmdix()`, `fepnl()`, `pcdtst()`,
  `gmmpnl()`, `wsctst()` aur 3 mazeed).
* Scaling aur ideal points: agreement scores aur woh scaling methods jo
  voters, judges ya items ko ek line par ya plane mein rakhte hain
  (`votagr()`, `amscal()`, `bbscal()`, `optcls()`, `ordocl()` aur 58
  mazeed).
* Multidimensional scaling aur us ki uncertainty: classical, metric aur
  ordinal scaling, Procrustes comparison, individual differences aur
  bootstrap uncertainty (`procrs()`, `indscl()`, `scboot()`).
* Police oversight reports aur open data: police oversight reports ka text
  fields mein parhna, aur project ki open data service ki tables load karna
  (`ovrtxt()`, `ovrdte()`, `ovrsch()`, `ovrpar()`, `ovrsoc()` aur 8
  mazeed).
* Shoeprints, images aur voice comparison: shoeprint aur image comparison,
  aur forensic voice comparison ke likelihood ratios (`pngrd()`,
  `svgpng()`, `pnmrd()`, `shprep()`, `thrbin()` aur 11 mazeed).
* Police operations, traffic aur crash models: kisi police service ka
  operations aur traffic data, road safety screening, aur crash counts aur
  severity ke models (`erlq()`, `erlcmp()`, `erlcyc()`, `erlinf()`,
  `erlrel()` aur 46 mazeed).
* Plot helpers, proofs aur baqi: package ke shared plot helpers, kisi
  function ke peeche ke theorems, aur woh functions jo kisi aur guide mein
  nahin (`plotevgrid()`, `plotcoh()`, `proof()`, `updchk()`, `hwpwr()`).

## Algorithms

Yahan har method published hai aur apne help page par cite kiya gaya hai.
Package jo izafa karta hai woh har ek ki ehtiyat se ki gayi implementation
hai: arguments R mein aur phir compiled kernels mein check hote hain, jo
quantities seedhe formula mein overflow ya cancel ho jati hain unhein
stable shakal mein compute kiya jata hai, aur zyada tar functions Lean mein
prove kiye gaye identities ya bounds par tike hain, jin ka naam `proof()`
batata hai.

## Speed

`dev/bench.R` har function ka waqt har us doosre package ke muqable napta
hai jo milta hai aur wahi quantity compute karta hai, fixed seeded inputs
par aur amal mein aane wale sizes par, yeh check karne ke baad ke dono
wahi values dete hain; `dev/bench-net.R` network functions ke liye yahi
karta hai. In packages ki talash, is wajah ke saath ke har candidate wahi
quantity compute karta hai ya nahin,
[inst/bench/counterparts.csv](https://github.com/rootcoder007/crimlab/blob/main/inst/bench/counterparts.csv) hai
(`dev/cpart.R` ki likhi hui). Jahan koi package kisi quantity ko compute
nahin karta, wahan function ka waqt rmorie ya formula ki base-R
implementation ke muqable napa jata hai. Tables, machine, har run ke
dauran us ke load aur teen runs ke spread ke saath,
[inst/bench/bench.md](https://github.com/rootcoder007/crimlab/blob/main/inst/bench/bench.md) (aur `bench.csv`) aur
`inst/bench/net.csv` hain. Neeche ki lists unhi scripts ne in tables se
likhi hain. Spatial functions aur learners ki apni speed tables hain,
`inst/bench/sp.csv` (`dev/bench-sp.R`) aur `inst/bench/dml.csv`; teeno
apne columns ke naam ek jaise rakhti hain.

<!-- bench start: written by dev/bench.R -->
Har us doosre package se kam az kam das fisad tez jo milta hai aur wahi quantity compute karta hai, har napay gaye size par: `gtmp()`, `mixlr()`, `cllr()`, `cllrmin()`, `eceplt()`, `clrsmp()`.

Kisi napay gaye size par kisi doosre package se tez nahin: `kinidx()`, `patidx()`, `lrcal()`.

Wahi quantity compute karne wala koi doosra package nahin mila, is liye field ke muqable speed ka koi daawa nahin: `vodtst()`, `orrisk()`, `outtst()`, `dspbm()`, `dyadrt()`, `expbnd()`, `misrd()`, `rtmhs()`, `incap()`, `incapr()`, `sellab()`, `losbnd()`, `sntbnd()`, `hzdsel()`, `lrpost()`, `dbsrch()`, `tipplt()`, `proof()`. In mein se, rmorie ke muqable: har napay gaye size par tez: `vodtst()`, `orrisk()`, `outtst()`, `dspbm()`, `dyadrt()`, `expbnd()`, `misrd()`, `rtmhs()`, `incapr()`, `sellab()`, `losbnd()`, `sntbnd()`, `hzdsel()`; kisi size par tez nahin: `incap()`. Formula ki base-R implementation ke muqable: har napay gaye size par tez: `dbsrch()`, `proof()`; kisi size par tez nahin: `lrpost()`, `tipplt()`.
<!-- bench end -->

<!-- netbench start: written by dev/bench-net.R -->
Networks, igraph, sna, tnet aur netmem ke muqable: har us package se kam az kam das fisad tez jo wahi measure compute karta hai, har napay gaye size par, sirf us graph par measure ko ginte hue jo doosra package pehle hi bana chuka ho: `ntcls()`, `ntevc()`, `ntcmp()`, `ntlvn()`, `ntmod()`, `ntbrk()`, `coofg()`. Is hisaab se kisi size par tez nahin: `ntdeg()`, `ntbtw()`, `ntcore()`; in mein se, wahi labels se doosre package ka graph banane ko bhi ginte hue, jo crimlab ke waqt mein shamil hai, har size par tez: `ntcore()`. Koi doosra package nahin mila: `ntchg()`.
<!-- netbench end -->

## Life cycle

Experimental: version 1.0 se pehle function names, arguments aur results
badal sakte hain. `NEWS.md` har tabdeeli darj karta hai.

## Installation

```bash
Rscript -e 'install.packages("crimlab",
  repos = "https://rootcoder007.r-universe.dev")'                     # R
pip install crimlab                                                   # Python
brew install rootcoder007/crimlab/crimlab                             # macOS/Linux
curl -fsSL https://github.com/rootcoder007/crimlab/releases/latest/download/install.sh | sh
sudo dnf copr enable rootcoder007/crimlab && sudo dnf install crimlab # Fedora, EPEL
docker run --rm ghcr.io/rootcoder007/crimlab crimlab -l               # container (Wolfi)
npm install crimlab                                                   # JavaScript (WebAssembly)
cargo add crimlab                                                     # Rust
go get github.com/rootcoder007/crimlab/bindings/go@latest             # Go
```

```powershell
irm https://github.com/rootcoder007/crimlab/releases/latest/download/install.ps1 | iex   # Windows
scoop bucket add crimlab https://github.com/rootcoder007/scoop-crimlab                   # Windows, Scoop
scoop install crimlab/crimlab
```

Baad mein command update karne ke liye `crimlab update` chalayein: yeh
Homebrew copy ko brew se upgrade karta hai, kisi bhi doosri packaged copy
ke maalik package manager ka naam batata hai, aur install scripts ki banayi
hui copy ko newest release se badal deta hai, jo us ke signed
`SHA256SUMS` ke muqable check ki jati hai. Jab GitHub tak pohanch na ho,
release files `https://crimlab.dev/rel` par bhi milti hain (latest release
ki rozana copy); `CRIMLAB_BASE=https://crimlab.dev/rel` install scripts ko
wahan bhejta hai.

Java (Maven Central): `io.github.rootcoder007:crimlab`. Debian, Ubuntu aur openSUSE: [openSUSE Build Service repositories](https://build.opensuse.org/package/show/home:rootcoder007/crimlab) (commands `crimlab.dev` par).

R package ko C++17 compiler chahiye aur R ke saath aane wale packages ke
ilawa koi R package nahin.

C aur C++ programs seedhe unhi kernels ko link karte hain — neeche
[C aur C++ se istemal](#using-it-from-c-and-c) dekhein.

<a id="using-it-from-c-and-c"></a>

## C aur C++ se istemal

R kernels tak pohanchne ka ek front end hai, un ki shart nahin. Har
statistic `src/crimlab.h` mein ek saada C function hai — koi exception
boundary paar nahin karti, aap ki taraf se koi memory allocate nahin hoti,
aur is mein kuch bhi R ke baare mein nahin janta. Command-line program aur
R package dono wahi functions call karte hain.

Ise istemal karne ke do tareeqe:

```bash
# CMake
find_package(crimlab REQUIRED)
target_link_libraries(app PRIVATE crimlab::crimlab)
```

```sh
# pkg-config
cc $(pkg-config --cflags crimlab) app.c $(pkg-config --libs crimlab) -o app
```

Dono ke liye library ko ek baar build aur install karna zaroori hai:

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
sudo cmake --install build            # lib, header, .pc and CMake config
```

`make -C cli install` CMake ke baghair yahi kaam karta hai aur distribution
packages yahi istemal karte hain. Dono `crimlab.h` ko `include/crimlab/` ke
neeche install karte hain, is liye include line `#include <crimlab.h>` hai.

Ek mukammal program, installed library ke muqable check kiya hua:

```c
#include <stdio.h>
#include <crimlab.h>

int main(void) {
  double a = 0, b = 0;
  /* odds ratio 2, overall rate 0.3, exposed share 0.4: the risks among the
     exposed and the unexposed, written into memory the caller owns */
  int rc = clab_orrisk(2.0, 0.3, 0.4, &a, &b);
  if (rc != CLAB_OK) {
    fprintf(stderr, "clab_orrisk: %s\n", clab_strerror(rc));
    return 1;
  }
  printf("exposed %.6f, unexposed %.6f\n", a, b);
  return 0;
}
```

Interface ki teen khususiyat, jo sab header bayan karta hai aur `tests/`
ka test chala kar dekhta hai:

- **Return codes, exceptions nahin.** `CLAB_OK` aur `CLAB_EARG`,
  `CLAB_EDOM`, `CLAB_EINTR`, `CLAB_ENOMEM`; `clab_strerror(code)` alfaaz
  mein wazahat deta hai. Ghalat argument ek value hai jo aap check karte
  hain, kabhi longjmp ya throw nahin.
- **Har array caller ki milkiyat hai.** Inputs woh pointers hain jo aap
  dete hain, outputs woh pointers hain jo aap allocate karte hain. Library
  aisi koi cheez allocate nahin karti jise aap ko free karna pare.
- **Interrupts aap ke haath mein hain.** `clab_onintr(f, ev)` ek predicate
  leta hai jise lambe loops poll karte hain; isi tarah R ka Ctrl-C kisi
  resampling kernel tak pohanchta hai. C ya C++ host apna predicate deta
  hai, ya kabhi na rukne ke liye NULL.

`clab_jrun(name, json)` doosra entry point hai: poori command-line surface
ek call mein, jo `jrun.h` mein us ke saath declare hai aur JSON jawab
lautata hai. Jab aap ko `crimlab` ki argument handling aur presets chahiye
hon to ise istemal karein; jab numbers chahiye hon to `clab_*` functions
istemal karein.

## Examples

### Policing mein disparities

```r
library(crimlab)

# veil of darkness: does visibility change who is stopped?
vodtst(day = c(white = 600, black = 400), night = c(white = 700, black = 300))

# the same counts from a data frame: groups are matched by name, never by
# position, and a table with day and night columns can be given whole
stops <- data.frame(race = c("white", "black", "white", "black"),
                    light = c("day", "day", "night", "night"),
                    n = c(600, 400, 700, 300))
vodtst(xtabs(n ~ race + light, stops), ref = "white")

# the risks, and the relative risk, behind an odds ratio
orrisk(or = 3, rate = 0.4, share = 0.5)

# outcome test: stop and hit rates at a search threshold
outtst(q = c(0.1, 0.5, 0.9), t = 0.3)

# force per resident = contact per resident x force per contact
dspbm(pop = c(a = 9000, b = 1000), contact = c(a = 900, b = 300),
      force = c(a = 9, b = 6))

# offending rates per offender and per offender-victim pair
pop <- c(a = 800, b = 200)
dyadrt(count = outer(pop, pop) / 1000, pop = pop)
```

### Clearance rates

```r
# both offence types clear better in B, yet B's aggregate rate is lower
clrsmp(clra = c(minor = 90, serious = 20), reca = c(minor = 100, serious = 50),
       clrb = c(minor = 19, serious = 60), recb = c(minor = 20, serious = 140))
```

### Corrections

```r
# custody against a community sentence, with no assumption about who got which
y <- c(1, 0, 1, 1, 0, 0, 1, 0)
z <- c("community", "community", "custody", "custody", "custody",
       "community", "custody", "community")
sntbnd(y, z, treat = "custody")

# a release rule scored from the outcomes of those the judge released
sellab(y = c(0, 1, 0, NA, NA), rel = c(TRUE, TRUE, TRUE, FALSE, FALSE),
       rule = c(TRUE, FALSE, TRUE, TRUE, FALSE))
```

### DNA match statistics

```r
# match probability with the Balding-Nichols correction
gtmp(p = c(D3 = 0.1, vWA = 0.2), q = c(0.3, NA), hom = c(FALSE, TRUE),
     theta = 0.03)

# a likelihood ratio needs a prior before it is a probability
lrpost(lr = 1e6, prior = 1 / 5e6)

# a match found by searching a database
dbsrch(mp = 1e-9, n = 5e6, pop = 3e7)
```

### Kinship, paternity aur mixtures

```r
kinidx(g1 = c(12, 14), g2 = c(12, 14), freq = c(0.1, 0.2), rel = "sibling")
patidx(child = c(12, 14), father = c(14, 15), freq = c(0.1, 0.2),
       mother = c(12, 12))

p <- c(a = 0.1, b = 0.2, c = 0.05, d = 0.15)
mixlr(p, np = character(0), xp = 0, nd = c("c", "d"), xd = 1)

# a family tree with mutation: is AF the father of C?
trio <- data.frame(id = c("AF", "M", "C"), fid = c(NA, NA, "AF"),
                   mid = c(NA, NA, "M"))
alt <- data.frame(id = c("AF", "M", "C", "X"), fid = c(NA, NA, "X", NA),
                  mid = c(NA, NA, "M", NA))
geno <- data.frame(id = c("AF", "M", "C"), locus = "D3", a1 = c(14, 15, 15),
                   a2 = c(16, 17, 16))
freq <- data.frame(locus = "D3", allele = 14:17,
                   freq = c(0.1, 0.25, 0.25, 0.2))
pedlr(trio, geno, freq, alt, mut = "equal", rate = 0.002)

# a mixture by its peak heights: the victim and the suspect, or the victim
# and an unknown person
peaks <- data.frame(locus = "D3", allele = 14:17,
                    height = c(1210, 380, 1150, 420))
ref <- data.frame(id = c("V", "S"), locus = "D3", a1 = c(14, 15),
                  a2 = c(16, 17))
gmixlr(peaks, freq, ref, hp = c("V", "S"), nc = 2, hd = "V")
```

### Likelihood ratios ki performance

```r
same <- c(50, 200, 8, 0.5)
diff <- c(0.01, 0.2, 1.5, 0.001)
cllr(same, diff)
cllrmin(same, diff)
lrcal(same, diff)
tipplt(same, diff)
eceplt(same, diff)
```

### Co-offending networks

```r
# offenders recorded together in an incident are tied, weighted by the
# number of incidents they share
inc <- c(1, 1, 1, 2, 2, 3, 3, 4, 4, 5)
off <- c("ana", "ben", "cy", "ana", "ben", "cy", "dee", "dee", "eli", "fay")
g <- coofg(inc, off)
e <- g$edges
ntdeg(e$from, e$to, w = e$w, nodes = g$nodes)
ntbtw(e$from, e$to, nodes = g$nodes)
ntlvn(e$from, e$to, w = e$w, nodes = g$nodes)
ntbrk(e$from, e$to, grp = c(ana = "x", ben = "x", cy = "x", dee = "y",
                            eli = "y", fay = "z"), nodes = g$nodes)
```

### Spatial input

```r
# planar coordinates (metres, say): two vectors, a matrix or a data frame
# with columns x and y; longitude and latitude only with lonlat = TRUE
set.seed(1)
p <- data.frame(x = rnorm(100, 500, 50), y = rnorm(100, 800, 30))
cgstat(p)
sdell(p, c = 2)

ll <- data.frame(lon = c(-79.40, -79.38, -79.35), lat = c(43.64, 43.66, 43.65))
webpt(ll, lonlat = TRUE)          # the centre comes back in degrees
hvdist(ll, c(-79.38, 43.65))      # great-circle metres
eqproj(ll)                        # equal-area metres for the planar functions

# sf points go in directly; their CRS must agree with lonlat
s <- sf::st_as_sf(ll, coords = c("lon", "lat"), crs = 4326)
cgstat(s, lonlat = TRUE)
# and plain results go back to sf
sf::st_as_sf(eqproj(ll), coords = c("x", "y"))
```

Planar functions ek length unit mein Cartesian coordinates farz karte hain
aur lengths usi unit mein lautate hain; jin functions mein `lonlat`
argument hai woh longitude aur latitude ko khud meters mein project karte
hain (points ke markaz ke gird equal-area projection) aur centres degrees
mein lautate hain; jo functions study rectangle (`win`) lete hain woh sirf
planar coordinates lete hain. Sab two-dimensional hain.

### Hot spots, space-time aur journey to crime

```r
set.seed(2)
x <- c(rnorm(40, 0, 0.3), rnorm(40, 6, 0.3), runif(40, -5, 10))
y <- c(rnorm(40, 0, 0.3), rnorm(40, 6, 0.3), runif(40, -5, 10))
fzmode(x, y, r = 0.5)                               # points within 0.5 of each
nnhclu(x, y, area = 225, p = 0.05, minpts = 5)$clusters
kmpart(x, y, k = 3, seed = 1)$cen
stacel(x, y, win = c(-5, 10, -5, 10), r = 0.75, top = 10, minpts = 5)$clusters
mantst(x, y, t = seq_along(x), nsim = 199, seed = 1)
mantst(x, y, t = seq_along(x), nsim = 199, seed = 1, metric = "manhattan")
hdbang(x, y, v = fzmode(x, y, r = 0.5))      # head-bang smoothing
crwalk(cbind(x = x[1:10], y = y[1:10]), h = 2, seed = 1)$msd
# clusters relative to a population at risk; zones as counts at centroids
rnnhcl(x, y, base = cbind(x = runif(500, -5, 10), y = runif(500, -5, 10)),
       h = 1, minpts = 5)$clusters
fzmode(x[1:20], y[1:20], r = 1, count = rpois(20, 3))

# a search priority over a grid, not evidence about any person
s <- jtsurf(c(2, 3, 4), c(2, 4, 3), win = c(0, 6, 0, 6), nx = 30, ny = 30,
            type = "negexp", par = c(1, 1), mode = "lik")
jtacc(s$prob, win = c(0, 6, 0, 6), base = c(3.2, 2.9))
```


### Spatial weights aur autocorrelation

```r
set.seed(4)
p <- cbind(x = runif(60), y = runif(60))
v <- ifelse(p[, 1] > 0.7 & p[, 2] > 0.7, 5, 1) + rnorm(60, sd = 0.3)
w <- spwt(p, k = 5)                    # or type = "band", or "contig"
gearc(v, w)                            # Geary's C
gorg(v, spwt(p, type = "band", d = 0.2, style = "raw"))   # global G
head(lmorn(v, w, nsim = 199, seed = 1))                    # local Moran
locgi(v, spwt(p, type = "band", d = 0.2, style = "raw"))  # local G*
dirmn(p, origin = c(0.5, 0.5))         # directional mean from an origin
```
### Near repeats, hot spots, scans aur spatial regression

```r
set.seed(5)
p <- cbind(x = runif(300, 0, 3000), y = runif(300, 0, 3000))
t <- runif(300, 0, 365)
knxnr(p, t = t, ds = c(100, 200), dt = c(7, 14), nsim = 99, seed = 1)
k <- kdsurf(p, nx = 40)                # intensity surface, MASS::kde2d() x n
k$regions                              # smallest areas holding 50%, 90%
dbscn(p, eps = 150, minpts = 4)$sizes
hsper(p, prd = rep(2021:2023, 100), cell = 500, top = 0.1)$periods
ebshr(c(40, 12, 9, 25, 7, 31, 5, 18))$est     # the expected fall of hot spots
kscan(p, t = t, r = c(150, 300), tw = c(14, 30), nsim = 49, seed = 1)$cl
w <- spwt(p, k = 5)
gmoran(p[, 1] + rnorm(300, sd = 500), w, nsim = 99, seed = 1)
bvmor(p[, 1], p[, 2], w, nsim = 99, seed = 1)
f <- sarml(p[, 1] / 1000 + rnorm(300), p[, 2] / 1000, w, durbin = TRUE)
spill(f)                               # direct, indirect and total effects
crossk(p, marks = rep(c("a", "b"), 150), i = "a", j = "b",
       win = c(0, 3000, 0, 3000), r = c(100, 200))$k
qdrtst(p, win = c(0, 3000, 0, 3000), nx = 3)
dissix(cbind(a = c(90, 80, 10, 5), b = c(10, 20, 85, 95)))$d
bufas(p, site = cbind(1000, 1000), comp = cbind(2500, 2500), r = 300)$n
```

### Risk tools, trace evidence, waqt aur data screens

```r
set.seed(3)
g <- rep(c("a", "b"), each = 100)
y <- rbinom(200, 1, ifelse(g == "a", 0.3, 0.5))
s <- plogis(rnorm(200, ifelse(y == 1, 0.8, -0.8)))
fair(s, y, g)$met                     # error rates and predictive values by group

rswp(rnorm(50, 0.5), gam = c(1, 1.5, 2))   # how much hidden bias explains it away
bnft(bdig(exp(runif(500, 0, 10)))$dig)$stat
gstr(matrix(rpois(100, 2), 10))[1:3, ]
sptst(rpois(30, 10), rpois(30, 10), nboot = 199, seed = 1)$glob
```

### Risk tools aur predictive policing ke audits

```r
d <- fairsim(4000, nareas = 24, bias = 0.5, seed = 1)  # a known disparity
fairdf(d$det, d$group, base = "A")$tab[, c("group", "dp", "di", "dilo", "dihi")]
calaud(d$area, d$risk, d$det, d$group, nperm = 499, seed = 1)$groups
scrdsp(d$risk, d$group)$anova
nsbnd(c(a = 0.35, b = 0.55), a = 0.1, b = 0.2)$pairs   # ordered under noise?
impfpr(p = c(a = 0.3, b = 0.5), ppv = 0.6, fnr = 0.25)  # Chouldechova
oaxbd(d$risk, d$truth, d$group, ref = "A")$dec
```

### Reports aur inputs ki jaanch

```r
# which reference group and event give a reported odds ratio of 0.44?
tab <- matrix(c(20, 10, 80, 90), 2,
              dimnames = list(c("A", "B"), c("yes", "no")))
relchk(tab, 0.44, ref = "B", event = "yes")

# missing values, unused and rare levels, labels that differ by case, and
# the reference level a default would take
d <- data.frame(sex = c("Male", "male", "Female", "Female", NA),
                custody = c(TRUE, FALSE, TRUE, TRUE, FALSE))
catchk(d, nmin = 2)

# rules a table must satisfy, and the rows that break them
d <- data.frame(year = c(2019, 2020, 2021, 2021),
                div = c("11", "14", "14", "5X"))
valrules(d, list(rulebtw("year", 2000, 2020),
                 rulerx("div", "^[0-9]{2}$")))
```

### Proofs

```r
proof("vodtst")
```

## Proofs ki jaanch

Lean 4 files `inst/lean` mein hain (`system.file("lean", package = "crimlab")`
ke neeche install hoti hain).
[elan](https://github.com/leanprover/elan) install ho to:

```sh
cd inst/lean
lake exe cache get   # prebuilt Mathlib, about 5 GB
lake build
```

Koi error aur koi `sorry` na hone wala build hi jaanch hai.

## Shukriya

crimlab un researchers ke kandhon par khara hai jinhon ne bohat pehle is
maidan ka naqsha banaya. Methods unhi ke hain, har help page source ka naam
leta hai, aur jahan un ke kaam ne package ko us se zyada shakal di jitni
ek citation utha sakti hai, wahan un ka zikr neeche hai.

* Indigenous mental wellness ke estimators Professor Suzanne Stewart
  (Yellowknives Dene First Nation) aur Professor Angela Mashford-Pringle
  (Timiskaming First Nation) ke frameworks ki pairvi karte hain, jo
  University of Toronto ke Dalla Lana School of Public Health ke
  Waakebiness-Bryce Institute for Indigenous Health se hain. Un ke
  frameworks ko estimators mein badalne mein koi bhi ghalti package ki hai,
  un ki nahin.
* Policy-evaluation functions aur un ke plots (event studies, staggered
  adoption, Goodman-Bacon panel, cohort outcomes, leave-one-out aur
  permutation checks) Professor Ángela Zorro Medina ki criminal procedure
  reform par studies ke designs ki pairvi karte hain (Zorro Medina 2020;
  Acosta, Mejia aur Zorro Medina 2023).
* `gologt()` aise ordinal logits fit karta hai jin ke slopes threshold ke
  hisaab se mukhtalif ho sakte hain, cumulative ya adjacent-category.
  `acatlg()` aur `bayord()` (aur `gologt(fam = "acat")`) adjacent-category
  form fit karte hain, maximum likelihood se aur posterior draws se; yeh
  woh form hai jis ki predicted probabilities wahi deti hain jo O'Connell
  aur Laniyonu (2025) Canada ki federal jailon mein risk-assessment levels
  ke liye publish karte hain. Areal residuals mein spatial dependence ke
  tests (`gmoran()`, `lmspd()`) us istemal ki pairvi karte hain jo
  Professor Ayobami Laniyonu (2018) ne Moran's I aur Lagrange multiplier
  tests ka kiya.
* Custodial population ke stock aur flow measures (`stkflw()`: average
  daily population, average length of stay aur woh identity jo unhein
  jorti hai) Lakner ki *A Manual of Statistical Sampling Methods for
  Corrections Planners* (1976) ke hain.
* `mndla()` segregation placements ko Mandela Rules ke muqable parhta hai.
  Jahan cell se bahar ke ghante darj hon, yeh woh operational definition
  pesh karta hai jo Professor Jane B. Sprott aur Professor Emeritus Anthony
  N. Doob ne Canada ke Structured Intervention Units mein qiyam par lagayi
  ([Sprott and
  Doob 2021](https://www.crimsl.utoronto.ca/sites/www.crimsl.utoronto.ca/files/TortureSolitarySIUsSprottDoob23Feb2021_0.pdf));
  Ontario ki segregation tables ki reading, jo durations aur alerts publish
  karti hain, package ki apni hai. Un ki reports ne, aur Structured
  Intervention Unit Implementation Advisory Panel ke kaam ne jis ki sadarat
  Professor Doob ne ki, yahan Ontario ki tables ke analyses ko rahnumai di.
  *Canadian Civil Liberties Association et al. v. The Attorney General of
  Canada* (Federal Court file T-539-20, 2020) mein Professor Doob ke
  affidavit ki tables par presets un ke releases, qaidiyon ke flow aur umar
  ke analyses dohrate hain (`grprr()`, `stkflw()`); un ka sawal, ke kya
  qaid jurm ke peeche chalti hai, `xcser()` aur `stpcp()` do series se
  poochte hain. `rvwtim()`, `entcmp()` aur `dmvar()` Sprott aur Doob (2021)
  aur Sprott, Doob aur Iftene (2021) ke reviews, cell se bahar ke ghanton
  aur Independent External Decision Makers ke faislon ke analyses ko aam
  functions banate hain.
* Presets woh tables parhte hain jo sarkari idare publish karte hain:
  Ontario ki Ministry of the Solicitor General (segregation aur custody
  mein amwat, Offender Tracking Information System se), Special
  Investigations Unit, Toronto Police Service, Correctional Service of
  Canada aur Statistics Canada. Kisi reported contrast ko us ke table ki
  har labelling ke muqable check karna (`relchk()`) apna case us correction
  se leta hai jo Ontario Human Rights Commission ne 2023 mein publish ki.
* Results in R packages ke muqable check kiye gaye, aur speed un se
  compare ki gayi: bacondecomp, cobalt, DasGuptR, data.table, ddml,
  DemoDecomp, did, DRDID, EValue, Familias, fixest, forensim, forrel,
  geosphere, glmnet, grf, igraph, MatchIt, mlr3, netmem, paramlink,
  pedtools, ranger, relSim, sna, spatstat, spdep, SuperLearner, survey,
  tmle, tnet aur WeightIt.

Un logon ka bhi shukriya jinhon ne apna waqt diya: CRAN par Uwe Ligges aur
un ke saathi; R-universe ke liye Jeroen Ooms; rOpenSci ke review mein Mark
Padgham aur Mauro Lepore, jin ke reviews aur tools ne yahan ke checks ko
shakal di; Fedora community, khaas taur par us ke system administrators,
COPR mein madad ke liye; CRAN Task Views aur distributions ke package
collections ke maintainers jinhon ne requests ka jawab diya aur unhein
review kiya; aur har woh shakhs jis ne is kaam ko package banne se pehle
review kiya.

University of Toronto Libraries ka shukriya, us literature tak rasai ke
liye jis par yeh package mabni hai.

Aur Thomas (Tom) Buckley-Houston ka shukriya, jis ka Tattoy text-based interface ko us se aage le jata hai jitna hum mein se aksar koshish karte hain; René Rebe ka, jis ka T2 SDE ek azad distribution ko zinda rakhta hai; aur Frank Lemanschik ka, jis ka Awesome-OS is kaam ko package karne mein dilchaspi le chuka hai: is ecosystem ke mushkil, azad sire ko chalta rakhne ke liye, aur un baaton ke liye jo us waqt shuru hoti hain jab library wahan aa jati hai.


## Citation

> Ruhela, V. S. *crimlab: Statistical Toolkit for Criminology and Sociolegal Research.*
> R package. <https://github.com/rootcoder007/crimlab>

`citation("crimlab")` yeh entry installed package ke saal aur version ke
saath deta hai.

## Licence

Copyright 2026 Vansh Singh Ruhela (`rootcoder007`). GNU General Public
License, version 3 or later; `COPYING` dekhein. SPDX identifier
`GPL-3.0-or-later` hai.

## Python aur doosri languages

`py/` mein ek Python package hai, jis ka naam bhi crimlab hai, jo `src/` se
wahi kernels compile karta hai aur wahi functions, argument names aur
results deta hai, siwaye chaar functions ke jo sirf R mein hain:
`frmdl()`, `lrmdl()`, `gaopt()` aur `rfimp()`. Is ke tests har number ko R
package ke muqable check karte hain. Is ki koi runtime dependency nahin.
Ise `pip install crimlab` se install karein, ya clone se
`pip install ./py` se; inputs naam se kaise match hote hain aur R se chand
farq jaanne ke liye `py/README.md` dekhein.

Har language mein har function ki documentation us ka R help page hai:
Python mein `help(crimlab.vodtst)` (formulas LaTeX mein, `.. math::`),
`go doc crimlab.Vodtst`, `Fns.vodtst(json)` ka Javadoc, npm package ka
typed default export aur Rust documentation (docs.rs par KaTeX ke set kiye
formulas) us ki notation, formulas, variance, algorithm, assumptions aur
references rakhte hain; `crimlab help FN` unhein command line ke liye print
karta hai, aur `man crimlab-fn` mein yeh sab hain.

`cli/` command-line program `crimlab` aur library libcrimlab build karta
hai, jis ka wahid entry point `clab_jrun()` (`cli/jrun.h`) package ke kisi
function ko us ke R naam se, us ke arguments ko JSON object ki shakal mein
le kar, chalata hai aur nateeja JSON mein lautata hai, R ke checks aur
messages ke saath. `bindings/` ke neeche Go, Rust, Java aur JavaScript
packages ise call karte hain, aur Python package ke zyada tar functions
bhi. Is mein R package ka har exported function hai siwaye saat ke jo sirf
R mein hain: `frmdl()`, `lrmdl()`, `gaopt()`, `rfimp()` aur operations
presets ki session registry (`opsreg()`, `opsdel()`, `opswr()`). Kisi
result ka `plot()` bhi sirf R ka hai; baqi plot functions har language mein
woh data lautate hain jo woh draw karte hain. `plotsvg` unhein SVG aur
`plotpng` PNG (`scale`, `dpi`, `file`) ki shakal mein draw karta hai,
package ke apne rasteriser aur stroke font se; `svgpng` in plots ke SVG
text ko PNG mein badalta hai. `crimlab -l` apne functions aur un ke
arguments list karta hai, aur `cli/test.tsv` mein woh values hain jo R
package un ke liye deta hai (`dev/clref.R`), jin ke muqable har front end
test hota hai. Jo warning R deta, woh result mein `warnings` ki shakal mein
lautayi jati hai, us ke messages ki ek array. R se bahar matrix us ki rows
ki array hoti hai, row ya column names ke baghair, is liye result apne
columns ke naam waise rakhta hai jaise R unnamed matrix ke liye rakhta hai;
aur jo argument R function ki shakal mein leta hai (`bandx()` ka `stat`)
us ka koi muqabil nahin.

    crimlab orrisk --or 2 --rate 0.1 --share 0.3
    echo '{"from": ["a", "a", "b"], "to": ["b", "c", "c"]}' | crimlab ntdeg -j

Jis function ka nateeja random ho woh R se bahar `seed` leta hai, kyunke
wahan R ka koi generator nahin jis se ise liya ja sake.

<!-- source: README.md SHA256 4bd7302bcbdd3f507002e010dbe43d7d60b5bb97c26eb599228d1018b0031e0b -->
