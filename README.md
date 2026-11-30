# crimlab <img src="man/figures/logo.png" align="right" height="139" alt="crimlab hex logo" />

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

Estimators, tests and checks for data from police services, courts,
prisons, victimisation surveys and forensic laboratories. The
computations run in a compiled C++17 core with a plain C interface
(`src/crimlab.h`); the R functions check their arguments and call it.
Where an identity or a bound has a machine-checked proof in Lean,
`proof()` names the theorem.

![crimlab in one minute: a veil-of-darkness table, a reported odds ratio checked against every labelling of its table, a clearance paradox, a categorical audit, a cross-table with an interval for its association, placement volatility, a posterior from a likelihood ratio, hot spots, spatial autocorrelation, the command-line program, and the theorems behind a function](man/figures/demo.svg)

Use it to test a stop record for disparity, weigh DNA and score-based
evidence, evaluate a policy or a trial, audit a risk score, estimate
victimisation from the NCVS, and describe sentences, careers, custody and
crime places. `vignette("crimlab")` walks through a few of the families
(disparities, forensics, policing, corrections, networks, places, risk
tools, presets, Indigenous health, plots and proofs); the other guides,
on the website, take each family in turn.

## Input data

Most functions work on summary data; others take records (one row per
person, case, incident, transaction or interview):

* counts by group: stops, searches, uses of force, offences recorded and
  cleared, residents, offenders and victims;
* individual outcomes coded 0 or 1, with a group or a decision for each
  person: release, sentence, reconviction;
* allele frequencies and genotypes at one or more loci;
* likelihood ratios from validation comparisons whose source is known;
* networks as edge lists of labels (who offended with whom, who passed
  what to whom), or incident tables that list the offenders of each
  incident;
* point locations of incidents, planar or longitude and latitude (vectors,
  tables or sf points), with times, weights or counts by area;
* risk scores with outcomes and groups, trace-evidence measurements,
  event time windows, reported figures, matched-pair differences and
  counts over time.

## Scope

* Disparities: does visibility change who is stopped, what an odds ratio
  says about risk, whether hit rates can show bias, how a disparity per
  resident splits into contact and force.
* Forensics: how rare a DNA profile is, what a likelihood ratio is worth
  and what it is not, how well a system's ratios are calibrated, kinship,
  paternity, pedigrees with mutation, mixtures from the alleles seen and
  from their peak heights, database searches, and how well two bullet
  signatures line up.
* Forensics, from the *Handbook of Forensic Statistics*: the weight of a
  match with a laboratory error rate (`lrfpp()`), lineage-marker and
  sampling uncertainty in match probabilities (`hapmp()`, `alfreq()`),
  drop-out and drop-in in mixtures, the number of contributors and
  non-contributor tests (`semilr()`, `ncpost()`, `ncntst()`), database
  checks and kinship screens (`hwex()`, `betaw()`, `dviscr()`),
  specific-source and score-based ratios (`sslr()`, `scrlr()`), the
  validation of ratio systems and examiners (`lrperf()`, `bbxerr()`), and
  verbal scales and decisions (`lrverb()`, `lrdec()`).
* Policing: why an aggregate clearance rate can fall while every offence
  type clears better, what a proxy for exposure allows, what
  misrecorded group membership does, regression to the mean at hot spots.
* Corrections: what incapacitation prevents, what a release rule's
  failure rate can be when only the released are seen, mean time in
  custody from current stays, and what observational data alone say about
  a sentence's effect.
* Networks: who co-offends with whom, who sits between groups, which
  offenders form the core and the communities of a network, and how
  cleanly it splits in two.
* Places: where incidents centre and how far they spread, whether they
  cluster more than chance, where the hot spots are, whether places close
  together have similar rates (Geary's C, the Getis-Ord G, local Moran),
  whether incidents close in space are close in time, where to search
  first for the base of a series, and which spatial model the residuals
  of a regression call for, by Moran's I and the Lagrange multiplier
  tests (`lmspd()`).
* Methods from the forensic and sociolegal literature: the fairness of a
  risk tool by group, the weight of glass and other trace evidence, when
  an event known only within a window happened, whether reported figures
  follow Benford's law, how strong hidden bias must be to explain a
  matched result away, and group-based trajectories of offending.
* Counts and rates: rate ratios between groups from Poisson and negative
  binomial regression with an exposure, adjustment and cluster-robust or
  GEE standard errors (`cntreg()`); rates and proportions by group with
  their ratios and differences, exact and approximate intervals and
  over-representation (`grprr()`); directly standardised rates
  (`dastd()`); observed over expected counts with funnel limits and
  empirical Bayes shrinkage (`sirex()`); negative binomial regression of
  a count on covariates with an exposure, its rate ratios and the test
  against Poisson (`nbreg()`).
* Tables: cross-tabulation of records or of an aggregate table's counts,
  with chi-square and likelihood-ratio tests, Fisher's exact test,
  Cramer's V with its interval, and the share on the diagonal (`ctabx()`);
  Cramer's V alone, bias-corrected, from a table of counts (`cramerv()`).
* Time and contagion: Hawkes processes fitted to event times with a
  choice of kernels and baselines, their residuals and simulation
  (`hwkfit()`, `hwkres()`, `hwksim()`).
* Marked, mutual and space-time contagion: ETAS (`etasf()`),
  multivariate Hawkes processes (`mvhwk()`) and the space-time Hawkes
  process of crime (`sthwk()`).
* Series: the trend in a count series as a rate ratio, by Mann-Kendall
  and Theil-Sen, by period and season (`trndrr()`); step changes and
  Pettitt's test (`stpcp()`); CUSUM surveillance (`cusrv()`); the
  correlation of two series at lags (`xcser()`); the level and slope of
  a noisy series by the Kalman filter and smoother, gaps allowed, with
  forecasts (`kalfl()`); and a smooth curve by a natural or a penalised
  spline (`splfit()`).
* Durations: Kaplan-Meier curves, medians and the log-rank test, of
  durations or of the gaps between repeat events (`kmrec()`).
* Durations, continued: Cox regression with its diagnostics, absolute
  risks and published models applied as given (`coxphr()`); cumulative
  incidence when a case can end in several ways, with Gray's test
  (`cmprk()`); and state dependence against heterogeneity in person-period
  data (`dynprb()`).
* Police operations and traffic: Larson's hypercube queue (`hypq()`) and
  the square-root law of response distance (`sqrtlw()`); call-taking and
  dispatch queues and staffing to an answering standard (`erlq()`,
  `erlstf()`, `erlpri()`), relief factors and workload staffing
  (`srfac()`, `ptstaf()`), shift rotations and the fewest shifts for an
  hourly demand curve (`rotcov()`, `shmin()`), demand profiles and
  forecasts with backtests (`howprf()`, `hwfc()`, `fcacc()`, `fcroll()`),
  and road-section exposure, growth, critical rates and empirical Bayes
  safety evaluation (`trfx()`, `trfgr()`, `crtrt()`, `ebsafe()`), with a
  reader for the Ontario Ministry of Transportation's traffic volumes
  (`mtord()`). `erlcyc()` reproduces Green, Kolesar and Soares (2001) on
  cyclic demand. Staffing can be checked by simulation when call lengths
  are not exponential (`qdes()`, `erlisa(eval = "sim")`).
* Hot spots: the Short-D'Orsogna-Brantingham model of repeat burglary,
  simulated as agents or as its continuum limit (`sdbsim()`), and the
  threshold at which hot spots form (`sdbthr()`).
* Presets: how the columns of a published dataset (Ontario segregation and
  deaths-in-custody tables, use-of-force files, Special Investigations
  Unit cases, Structured Intervention Unit tables, Toronto incident
  layers) feed these functions, so that `cntreg(clprep(data,
  "otis-c01-cnt"))` gives the published analysis (`clprep()`). The risk-tool
  audits (`fairdf()`, `tmpaud()`, `calaud()`, `scrdsp()`) take presets the
  same way. Presets describe layouts and ship no data.
* Audits of risk tools and predictive policing: how a tool's decisions
  differ between groups, with intervals (`fairdf()`), over time and place
  (`tmpaud()`); whether an algorithm ranks areas in the order of what was
  then recorded there, and whether the disagreement follows the areas'
  groups (`calaud()`, `scrdsp()`); whether similar people get similar
  scores (`lipaud()`); what a noisily recorded base rate says about the
  true one (`nsbnd()`); the false positive rate the other rates force
  (`impfpr()`); which pairs a noisy ranking orders (`rnkres()`); the
  Oaxaca-Blinder split of a gap (`oaxbd()`); and simulated records with a
  known disparity to try them on (`fairsim()`, `nordet()`). They describe
  what a tool or an agency did, not why.
* Risk tools, continued: how well a score discriminates and is calibrated,
  overall and by group, at cuts, by a time horizon, and against a second
  label or measure (`rskval()`); a tool's errors read both ways, its cut
  for a cost ratio, and what each fairness remedy (reweighting, cut-offs
  by group, equalised odds) costs in accuracy (`cnftab()`, `cstcut()`,
  `eqbase()`, `eqthr()`, `fairfr()`); integer point scores (`rskslm()`);
  and validation and comparison of models without letting tuning see the
  cases they are judged on (`optbs()`, `lrncmp()`).
* Learning: trees, classification forests with bags drawn by class (how
  Berk (2019) sets the relative cost of false negatives and false
  positives), boosted trees, support vector machines and perceptrons
  (`cartr()`, `rfcls()`, `sgbst()`, `svmfit()`, `mlpfit()`), checked
  against 'rpart', 'randomForest', 'gbm', 'e1071' and 'nnet'; Bayesian
  additive regression trees (`bartfx()`), not compared with another
  implementation.
* Checks: which labelling of a table reproduces a reported odds ratio,
  risk ratio or risk difference (`relchk()`), and what the functions here
  would make of categorical inputs before an analysis (`catchk()`); rules
  a table must satisfy, declared once and run before an analysis, with the
  rows that break them: a value in a set, a number in a range, no missing
  value, no repeated identifier, a pattern, an order, an outlier, complete
  and distinct rows (`valrules()`, `rul()`, `ruleinset()` and the other
  rule functions).
* Police-reported crime: a severity-weighted index of counts by offence, per
  population and against a base period (`crsev()`), and a composite of
  standardised counts that ranks areas on several kinds of crime at once
  (`zcomp()`).
* Police and places: stop records prepared for the veil-of-darkness test
  with twilight computed per stop (`vodprp()`), interrupted time series
  with level and slope changes (`itsreg()`), seasonal decomposition
  including STL (`sndcmp()`), location quotients (`locqt()`) and incidents
  snapped to street segments (`snapln()`).
* Concentration: how unequally incidents or placements fall across places
  and people, how much of a Gini coefficient comes from units with none,
  what chance alone would show and how distinct places grow (`cconc()`), and
  the tail index of a heavy-tailed count (`hilltl()`).
* The dark figure: how many offenders or incidents no list records, from two
  or three overlapping lists (`crcap()`), and what a victimisation survey
  and recorded crime together say about the crime that is never recorded
  (`dkfig()`).
* Published tables: what a banded category, a rounded or suppressed cell, or
  a change between two published years can and cannot say (`bandx()`,
  `pbbnd()`, `yoypx()`).
* Courts: what a judge-leniency design identifies and how far it rests on
  monotonicity (`jdgiv()`), whether judges' leniency rankings hold across
  pairs and groups of cases (`jmono()`), and how sentences sit against a
  mandatory minimum (`mmshr()`); how far judges who receive comparable
  cases differ in a decision, and whether a gap between two groups of
  defendants differs across judges (`jdgdsp()`); and ordered outcomes
  such as risk levels, by the cumulative or the adjacent-category logit,
  by maximum likelihood or by posterior draws, with predicted
  probabilities at chosen profiles (`gologt()`, `acatlg()`, `bayord()`,
  `goprob()`).
* Courts, continued: unordered outcomes, decisions nested in decision
  makers and the quantiles of a sentence (`mnlogt()`, multinomial logit
  with marginal effects; `mlvlgt()`, random-intercept logistic regression
  with the intraclass correlation and the median odds ratio; `qntreg()`,
  exact quantile regression with bootstrap or sandwich errors); and a
  release rule against the decision makers it would replace when outcomes
  are seen only for the people they released (Kleinberg et al. 2018), by
  detaining more of the most lenient group's released and by reranking
  everyone under an imputation whose sensitivity bound runs to the worst
  case (`cntrct()`, `rernkr()`).
* Life course and the pipeline: what an aggregate age-crime curve can and
  cannot say about types of offenders (`agemix()`), the cumulative risk of a
  first arrest or admission by age (`cumrsk()`), and rates between stages of
  the justice system with a lag (`jpipe()`); a panel released wide
  turned into one row per person and period (`wdlng()`), criminal
  careers (participation, frequency, onset, career length, and
  desistance by a stated rule; `crcar()`) and group-based trajectories
  (`gbtrj()`).
* Segregation: how many placements, and how many people, meet the Mandela
  Rules' definitions of solitary confinement and prolonged solitary
  confinement, by year or region and under each denominator (`mndla()`).
* Review of restrictive confinement: whether the review a rule sets a day
  for was held, and the stays past that day never reviewed (`rvwtim()`);
  on how many days of a stay an entitlement, hours out of the cell or human
  contact, was missed, and what refusals account for (`entcmp()`); and
  whether decision makers decide alike (`dmvar()`).
* Custody and courts as stocks and flows: how the population held,
  admissions and the length of stay determine each other (`stkflw()`), how
  long stays are (`lostay()`), what a backlog implies about the time cases
  take (`bklog()`, `dktflw()`), how long cases take from grouped times
  (`lftab()`), and how people move between states (`trnmat()`).
* Searches: whether the police search one group on less evidence than
  another, by hit rates, by the thresholds of a model of the search
  decision, and by the rank order of officers' groups (`thrtst()`).
* Search and rescue: how likely a search is to detect a missing person or
  object at each distance and coverage, where the person is likely to be,
  how a fixed effort is best spread over the search area, and what is left
  after a search that found nothing (`ltrlrng()`, `swpwdth()`, `srchpod()`,
  `pswppod()`, `srchscs()`, `datumpmap()`, `optcrcsrch()`, `opteffort()`,
  `optsqr()`, `srchfig()`).
* Air pollution, as environmental criminology: who bears the exposure
  from an emitting site and the burden it causes, by area and income, and
  exposure series to join to crime counts by place and day (`pgsig()`,
  `briggs()`, `gplume()`, `gspuff()`, `plmfld()`, `advdif2d()`,
  `lagrprt()`, `crfpm25()`, `crfno2()`, `attrfrac()`, `mortdisp()`,
  `polbrdn()`, `polbrdarea()`, `expconcidx()`), the exposure-response
  estimate with a bootstrap check (`exprspplr()`) and the whole pipeline
  as one report (`vrfpol()`, `polrpttxt()`).
* Data larger than memory: moments, samples and distinct counts in one
  pass (`onlsmry()`, `smryupd()`, `smrymrg()`, `smrystat()`, `rsvidx()`,
  `rsvsmp()`, `dstnskch()`, `dstncnt()`, `skchmrg()`).
* Describing a table before trusting it: its columns, gaps, outliers,
  duplicates and whether its values are missing at random (`profcols()`,
  `inlhist()`, `freqtbl()`, `cortbl()`, `topcors()`, `drpempty()`,
  `drpconst()`, `clncolnms()`, `mahaoutl()`, `missruns()`, `missgrid()`,
  `misspat()`, `misssmry()`, `mcartst()`, `duprows()`), which
  distribution describes a variable (`dstfit()`), and whether
  distinct groups differ before their figures are pooled (`dstntst()`).
* Survey proportions: an interval that holds near 0 and 1 (modified
  Clopper-Pearson, modified Wilson or logit, `svypci()`), and the release
  quality of an estimate by its counts and coefficient of variation
  (`svyqual()`), beside the design-based estimates of `svymx()`.
* Surveys with replicate weights instead of strata (`svyrep()`: bootstrap,
  mean bootstrap, BRR, Fay, jackknife), regressions and standardised rates
  with design-based errors (`svyglr()`, `svystd()`), and panel attrition
  weights with worst-case bounds (`panatt()`).
* Small counts and missing outcomes: intervals for a proportion, a count
  or a rate when the counts are small, exact (Clopper-Pearson, Garwood)
  and approximate (Wilson, Agresti-Coull, Jeffreys, mid-p, Byar)
  (`smlci()`), and how far outcomes lost to follow-up would have to differ
  from those observed before a mean, or a difference between two arms,
  changes its conclusion (`mnarsn()`).
* Effects from given propensity scores: the Horvitz-Thompson and Hajek
  weighting estimates side by side (`hjkipw()`), augmented inverse
  probability weighting (`aipwx()`) and nearest-neighbour matching on the
  score with the standard error of Abadie and Imbens (`psmtch()`), beside
  `cbatt()` and `dmlx()`.
* Policy evaluation and heterogeneous effects: treatment rules valued,
  learned and ranked from doubly robust scores (`polval()`, `poltr()`,
  `ratetc()`, `cstcrv()`), heterogeneity estimated and checked (`cfrst()`,
  `ctrhon()`, `cateq()`, `catcal()`, `blproj()`), and matrix completion
  for panels (`mcnnm()`).
* Samples: a sample shared among strata and drawn from a seed
  (`strsmp()`), and clusters drawn with equal chance or in proportion to
  size, then units within them, with the design effect (`clssmp()`); both
  return the weights `svymx()` takes.
* The National Crime Victimization Survey, as the Bureau of Justice
  Statistics estimates it: the household, person and incident files
  joined with the series count (`ncvjn()`); rates, numbers of
  victimisations and of incidents, and the share of people victimised,
  by year, pooled years and group, with Taylor or replication standard
  errors, intervals and BJS's reliability flag (`ncvrt()`); the
  percentage of victimisations with a characteristic (`ncvpc()`); tests
  of the difference between years or groups (`ncvdf()`); standard errors
  from the published generalised variance functions (`ncvgvf()`); rates,
  totals and percentages for states or any area, with BJS's state-level
  evaluation criteria and tests (`ncvst()`); and the
  trend figure of BJS's bulletins and the comparison of two methods
  (`ncvplt()`).
* Experiments and trials: the randomisation test with the interval it
  gives when inverted (`rndtst()`), Latin and Graeco-Latin squares
  (`ltnsq()`), two-level factorials and their fractions (`fct2k()`), the
  blinding indices of James and of Bang (`blndix()`), and a trial's effect
  adjusted for baseline covariates by Lin's regression (`rctanc()`).
* Forensic accounting: Altman's Z and Beneish's M scores of financial
  statements (`altz()`, `benm()`), Nigrini's digit tests beside the
  Benford screens (`nigtst()`, `bdig()`, `bnft()`), the relative size
  factor (`rsfac()`), round amounts and amounts just under a limit
  (`rndnum()`) and duplicate payments (`ssdup()`): screens that say which
  records to read, not findings.
* Alcohol and drug use: a blood alcohol concentration from what was
  drunk, by Widmark's formula with fixed factors or the body-water
  factors the Canadian surveys use (`ebac()`), standard drinks by country
  (`stddrk()`), heavy drinking and the low-risk guideline (`hvydrk()`,
  `lrdg()`), and the scores of the AUDIT, the DAST-10, the CUDIT-R and
  the ASSIST (`auditc()`, `dast10()`, `cudit()`, `canast()`); and the
  average course of a substance in plasma after one or more doses by the
  one-compartment model, with published parameters for psilocin, LSD,
  MDMA and ketamine (`pkconc()`, an estimate, not a measurement of a
  person), and the doses of published studies (`psydose()`).
* Drift between releases: whether a new release of a published table
  still looks like the last, column by column (`drfttab()`; `drftks()`,
  `drftpsi()`, `drfthomog()`, `drftchisq()` for one column), and how often
  such a screen fires on a table that has not changed (`drftcal()`).
* Data from its publisher: where a dataset is now on the portal of a
  police service, a statistical agency or a government (`ckanres()`,
  `ckanls()`, `socres()`, `arcres()`, `scres()`), a list of sources in
  Canada, the United States, the United Kingdom, Europe and Australia
  (`srcls()`, `srcurl()`), a download that reports the SHA-256 of what it
  wrote (`srcget()`), a director's report of Ontario's Special
  Investigations Unit by its number (`ovrget()`), and the Indigenous
  health and census tables of the open data service (`indtabs()`,
  `indiex()`), and the FBI's Crime Data Explorer, by its interface with a
  free key (`fbiget()`) and its bulk files (`fbiblk()`), with the
  segments of a NIBRS file joined (`nibjn()`). The command line and the
  Python, Go, Rust, Java and JavaScript packages run the same network
  clients.
* The footprint of the analysis itself: the energy a computation used and
  its emissions on the local grid, offline, with what was assumed rather
  than measured (`co2fp()`, `raplok()`, `co2int()`, `co2inttab()`,
  `dtctloc()`, `fpeqv()`).
* Officers: whether an officer's stops differ from those other officers
  make in the same circumstances, with a false discovery rate over the
  officers (`ibench()`).
* Eyewitnesses: how well a lineup procedure separates culprits from
  innocent suspects, as ROC curves, partial areas, diagnosticity and the
  confidence-accuracy characteristic (`lnroc()`), and how fair a lineup is
  from mock witnesses' choices (`lnsize()`).
* Repeat victimisation: incidence, prevalence and concentration, victims
  by number of victimisations against a Poisson count, and the time to a
  repeat (`rptvic()`).
* Displacement: whether crime moved from a treated area into the area
  around it, by the weighted displacement quotient (`wdqx()`).
* Forecasts: the risk of each cell of a grid from recent nearby incidents,
  and how many later incidents its hot cells caught (`prohs()`).
* Linkage: how far apart in space, time and behaviour two crimes are, and
  the chance that they belong to one series (`lnkpr()`).
* Recidivism that levels off: the share of people who would ever fail and
  how soon those who fail do, by the split-population model (`spcure()`).
* Age, period and cohort: the parts of a change in a rate that belong to
  age, to the period and to the cohort, by the intrinsic estimator
  (`apcie()`).
* Scaling and ideal points of judges, courts, legislators and survey
  respondents: Aldrich-McKelvey and Basic Space scaling, MDS and
  unfolding, NOMINATE, Optimal Classification, IRT by EM and MCMC,
  dynamic and ordinal IRT, Wordfish (`amscal()`, `bbscal()`, `cmdsf()`,
  `dwnom()`, `optcls()`, `irtem()`, `cjrirt()`, `dynirt()`, `wrdfsh()` and
  more).
* Counts over time: ARIMA forecasts, Ornstein-Uhlenbeck and
  Lotka-Volterra descriptions of a series, correlations of counts by
  place between categories (`arimfc()`, `sarfc()`, `ousim()`, `lvfit()`,
  `catcor()`).
* Hot-spot maps: how many later crimes a map's hot spots caught, by the
  hit rate, the predictive accuracy and efficiency indices and the
  recapture rate index (`hsacc()`).
* Ordered sentences: bounds on the outcome under each sentence and on its
  effect, with no assumption, under monotone treatment response, under
  monotone treatment selection and under both (`mtrbnd()`).
* Indigenous health and wellbeing, the context of the justice system's
  over-representation of First Nations, Metis and Inuit people: published
  tables read with their quality flags and compared group by group
  (`sctidy()`, `scests()`, `indgap()`, `ordcmp()`, `stdprev()`), wellness
  beside distress and its balance (`welprof()`, `dualcont()`, `holbal()`,
  `mhcont()`, `healchg()`, `frmaud()`), community indices (`commidx()`,
  `cwbscr()`), the census profile (`cnsprof()`, `profshr()`, `cnsstd()`,
  `cnscwb()`), exposure to residential schools (`genexpo()`, `exptrnd()`),
  and the Calls to Action (`trcind()`, `trchlthgap()`, `trccmpl()`,
  `trcprog()`), under OCAP(R) and the CARE Principles.
* A simulated policy panel with a known effect, for the examples
  (`polex()`).
* Forensic statistics: black-box error rates with examiner effects, conjugate
  posteriors, cartridge-case cell matching, DET curves, image registration and
  correlation, meta-analysis, power, runs tests and SNP kinship.
* Shoeprints and images: reading images, preprocessing and thresholding a
  shoeprint, its regions and the candidates for accidentals and wear.
* Voice comparison: reading a recording, voice activity, spectrograms,
  cepstral features, i-vectors and the PLDA likelihood ratio.
* Learning, continued: penalised, additive, spline, kernel, neighbour,
  discriminant, Bayes, forest, boosting, network and support-vector learners,
  conformal intervals, recalibration and inference after selection.
* Spatial crime analysis: location choice, gravity models, dual kernel
  density, network nearest neighbours, multiscale GWR, correlograms, field
  simulation and a Poisson-lognormal CAR model.
* Scaling: the additive constant, asymmetric proximities, correspondence
  analysis, Procrustes, bootstrap regions, unidimensional scaling, unfolding
  and biplots; Minkowski and dominance SMACOF with distance smoothing
  (`smacf()`), shapes fitted to points (`shpfit()`) and the
  line-of-sight ordering of pairs (`losord()`), with the papers'
  perspective surfaces (`srf3d()`); the tunnelling method of Groenen and
  Heiser (1996) for the global minimum of Minkowski stress (`smxtnl()`).
* Queues and operations: finite and state-dependent queues, cost-optimal
  staffing, the transient queue, fluid and Jackson networks, general service,
  priorities and queues estimated from records.
* Forecasts and change points: intermittent demand, exponential smoothing,
  transfer-function ARIMA, change points and extreme values.
* Road safety and crash models: crash-frequency and severity models, the
  predictive method, network screening, before-after evaluation, CURE plots,
  economic appraisal and surrogate safety measures.
* Surveys and causal estimates: PPS, balanced and spread samples, ratio
  estimators, entropy balancing, evidence factors and the g-formula.
* Toxicology and taphonomy: calibration lines and values below the limit
  of detection, postmortem redistribution, ethanol in a decomposed body,
  the reliability of specimen matrices, the decay chain of a body and a
  Bayesian preservation model (`txcal()`, `lodimp()`, `pmrrat()`,
  `etohlr()`, `mtxrel()`, `tpdmc()`, `tpbhm()`).
* Deterrence: offending under the certainty and severity of sanction, what
  a design identifies, the inspection game and the collider bias of arrest
  data (`detrsp()`, `dtrid()`, `inspg()`, `colarr()`).
* Exposure and crime: the effect of a daily exposure such as air pollution
  on counts by place and day, with fixed effects, wind and inversion
  instruments, placebo days and the upwind and downwind design (`ppmlfe()`,
  `ivfe()`, `ppmlcf()`, `windiv()`, `updwn()` and more).
* Regression discontinuity: local polynomial fits at a cutoff, robust
  intervals, placebo cutoffs and McCrary's density test (`rdloc()`,
  `rddens()`).
* Environmental crime: the LMDI decomposition of a count, panel fixed
  effects, Pesaran's CD test, difference and system GMM and common
  correlated effects (`lmdix()`, `fepnl()`, `pcdtst()`, `gmmpnl()`,
  `ccepnl()`).
* Geostatistics and spatial epidemiology: semivariograms, point and block
  kriging, trend surfaces and spatial mixed models (`vgfit()`, `okrge()`,
  `bkrig()`, `smixm()`); outbreak detection, exposure assessment,
  ecological regression, eigenvector filtering and spatial frailty models
  (`bayout()`, `ecolrg()`, `evfilt()`, `sfrail()`).
* Placement volatility and alert complexity: regional moves and alert
  configurations per person-year of a restrictive confinement release,
  and the analysis of one on the other (`plcvol()`, `alrtcx()`, `otpyr()`,
  `cxdml()`).
* Police oversight reports: reports of oversight bodies coded into fields
  by rules any agency's layout can be written in (`ovrtxt()`, `ovrsch()`,
  `ovrpar()`).
* Tables in and out: category codes recoded by name and checked against
  published counts (`grdrcd()`, `vrfrcd()`), crosswalks from units to
  regions checked three ways (`rgnmapintg()`, `rgnmapcmp()`,
  `rgnmapalt()`), shares with Wilson intervals (`shrs()`), change tables
  written to CSV, TSV, JSON, Markdown, HTML and PDF (`yoywr()`), and text
  transliterated to ASCII (`toascii()`).
* Summary statistics computed by the compiled core, the same in every
  language: means, spreads, quantiles, ranks, weights and draws (`cmn()`,
  `cqnt()`, `cspr()` and more).
* Plots: a `plot()` method for every result with something to draw, shared
  palettes and look (`plotopt()`, `blpal()`), and general plots of
  distributions, concentration and series over time (`plotlrnz()`,
  `plotrdg()`, `plotcal()`).

## Algorithms

Every method is a published one, cited on its help page; none is new, and
the package does not claim to be the first implementation of any of them in
R. It gives one checked implementation of each: arguments are checked
in R and again in the compiled kernels, quantities that overflow or cancel
in the obvious formula are computed in a stable form, and most functions
rest on identities or bounds proved in Lean, which `proof()` names.

## Speed

`dev/bench.R` times each function against every other package found that
computes the same quantity, on fixed seeded inputs and at sizes met in
practice, after checking that the two give the same values;
`dev/bench-net.R` does the same for the network functions. The search for
those packages, with the reason each candidate does or does not compute the
same quantity, is [inst/bench/counterparts.csv](inst/bench/counterparts.csv)
(written by `dev/cpart.R`). Where no package computes a quantity, the
function is timed against rmorie or a base-R implementation of the formula,
and no claim is made against the field. The
tables, with the machine, its load during each run and the spread over
three runs, are [inst/bench/bench.md](inst/bench/bench.md) (and
`bench.csv`) and `inst/bench/net.csv`. The lists below are written by the
same scripts from those tables. The spatial functions and the learners
have speed tables of their own, `inst/bench/sp.csv` (`dev/bench-sp.R`) and
`inst/bench/dml.csv`; the three name their columns alike.

<!-- bench start: written by dev/bench.R -->
Faster, by at least a tenth, than every other package found that computes the same quantity, at every size timed: `gtmp()`, `mixlr()`, `cllr()`, `cllrmin()`, `eceplt()`, `clrsmp()`.

Not faster than another package at some size timed: `kinidx()`, `patidx()`, `lrcal()`.

No other package found that computes the same quantity, so no claim of speed against the field: `vodtst()`, `orrisk()`, `outtst()`, `dspbm()`, `dyadrt()`, `expbnd()`, `misrd()`, `rtmhs()`, `incap()`, `incapr()`, `sellab()`, `losbnd()`, `sntbnd()`, `hzdsel()`, `lrpost()`, `dbsrch()`, `tipplt()`, `proof()`. Of these, compared with rmorie: faster at every size timed: `vodtst()`, `orrisk()`, `outtst()`, `dspbm()`, `dyadrt()`, `expbnd()`, `misrd()`, `rtmhs()`, `incapr()`, `sellab()`, `losbnd()`, `sntbnd()`, `hzdsel()`; not faster at some size: `incap()`. Compared with a base-R implementation of the formula: faster at every size timed: `dbsrch()`, `proof()`; not faster at some size: `lrpost()`, `tipplt()`.
<!-- bench end -->

<!-- netbench start: written by dev/bench-net.R -->
Networks, against igraph, sna, tnet and netmem: faster, by at least a tenth, than every package that computes the same measure, at every size timed, counting only the measure on a graph the other package has already built: `ntcls()`, `ntevc()`, `ntcmp()`, `ntlvn()`, `ntmod()`, `ntbrk()`, `coofg()`. Not faster at some size by that count: `ntdeg()`, `ntbtw()`, `ntcore()`; of these, counting the building of the other package's graph from the same labels, which crimlab's time includes, faster at every size: `ntcore()`. No other package found: `ntchg()`.
<!-- netbench end -->

## Life cycle

Experimental: function names, arguments and results may change before
version 1.0. `NEWS.md` records each change.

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

Java (Maven Central): `io.github.rootcoder007:crimlab`. Debian, Ubuntu and openSUSE: the [openSUSE Build Service repositories](https://build.opensuse.org/package/show/home:rootcoder007/crimlab) (commands on [crimlab.dev](https://crimlab.dev/)).

The R package needs a C++17 compiler and no R package beyond those that ship
with R.

## Examples

### Disparities in policing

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

### Kinship, paternity and mixtures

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

### Performance of likelihood ratios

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

The planar functions assume Cartesian coordinates in one length unit and
return lengths in that unit; functions with a `lonlat` argument project
longitude and latitude to metres themselves (an equal-area projection about
the points' centre) and return centres in degrees; functions that take a
study rectangle (`win`) take planar coordinates only. All are
two-dimensional.

### Hot spots, space-time and journey to crime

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


### Spatial weights and autocorrelation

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
### Near repeats, hot spots, scans and spatial regression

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

### Risk tools, trace evidence, time and data screens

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

### Audits of risk tools and predictive policing

```r
d <- fairsim(4000, nareas = 24, bias = 0.5, seed = 1)  # a known disparity
fairdf(d$det, d$group, base = "A")$tab[, c("group", "dp", "di", "dilo", "dihi")]
calaud(d$area, d$risk, d$det, d$group, nperm = 499, seed = 1)$groups
scrdsp(d$risk, d$group)$anova
nsbnd(c(a = 0.35, b = 0.55), a = 0.1, b = 0.2)$pairs   # ordered under noise?
impfpr(p = c(a = 0.3, b = 0.5), ppv = 0.6, fnr = 0.25)  # Chouldechova
oaxbd(d$risk, d$truth, d$group, ref = "A")$dec
```

### Checking reports and inputs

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

## Checking the proofs

The Lean 4 files are in `inst/lean` (installed under
`system.file("lean", package = "crimlab")`). With
[elan](https://github.com/leanprover/elan) installed:

```sh
cd inst/lean
lake exe cache get   # prebuilt Mathlib, about 5 GB
lake build
```

A build with no error and no `sorry` is the check.

## Acknowledgements

crimlab rests on other people's published work. The help page of each
function cites what it implements; some of that work shaped the package
more than a citation shows.

* The estimators of Indigenous mental wellness follow the frameworks of
  Professor Suzanne Stewart (Yellowknives Dene First Nation) and Professor
  Angela Mashford-Pringle (Timiskaming First Nation), of the
  Waakebiness-Bryce Institute for Indigenous Health at the University of
  Toronto's Dalla Lana School of Public Health. Any error in turning their
  frameworks into estimators is the package's, not theirs.
* The policy-evaluation functions and their plots (event studies,
  staggered adoption, the Goodman-Bacon panel, cohort outcomes,
  leave-one-out and permutation checks) follow the designs of Professor
  Ángela Zorro Medina's studies of criminal procedure reform (Zorro Medina
  2020; Acosta, Mejia and Zorro Medina 2023).
* `gologt()` fits ordinal logits whose slopes may differ by threshold,
  cumulative or adjacent-category. `acatlg()` and `bayord()` (and
  `gologt(fam = "acat")`) fit the adjacent-category form, by maximum
  likelihood and by posterior draws; it is the form whose predicted
  probabilities reproduce those O'Connell and Laniyonu (2025) publish for
  risk-assessment levels in Canadian federal prisons. The tests of spatial
  dependence in areal residuals (`gmoran()`, `lmspd()`) follow the use
  Professor Ayobami
  Laniyonu (2018) made of Moran's I and of Lagrange multiplier tests.
* The stock and flow measures of a custodial population (`stkflw()`:
  average daily population, average length of stay and the identity that
  ties them) are those of Lakner's *A Manual of Statistical Sampling
  Methods for Corrections Planners* (1976).
* `mndla()` reads segregation placements against the Mandela Rules. Where
  the hours out of cell are recorded it offers the operational definition
  that Professor Jane B. Sprott and Professor Emeritus Anthony N. Doob
  applied to stays in Canada's Structured Intervention Units ([Sprott and
  Doob 2021](https://www.crimsl.utoronto.ca/sites/www.crimsl.utoronto.ca/files/TortureSolitarySIUsSprottDoob23Feb2021_0.pdf));
  the reading of Ontario's segregation tables, which publish durations
  and alerts, is the package's own. Their reports, and the work of the
  Structured Intervention Unit Implementation Advisory Panel that
  Professor Doob chaired, informed the analyses of Ontario's tables here.
  The presets on the tables of Professor Doob's affidavit in *Canadian
  Civil Liberties Association et al. v. The Attorney General of Canada*
  (Federal Court file T-539-20, 2020) reproduce its analyses of releases,
  of the flow of prisoners and of age (`grprr()`, `stkflw()`); its
  question, whether imprisonment follows crime, is put to two series by
  `xcser()` and `stpcp()`. `rvwtim()`, `entcmp()` and `dmvar()` make
  general functions of the analyses in Sprott and Doob (2021) and in
  Sprott, Doob and Iftene (2021) of reviews, of hours out of cell and of
  the decisions of Independent External Decision Makers.
* The presets read tables that public bodies publish: Ontario's Ministry
  of the Solicitor General (segregation and deaths in custody, from the
  Offender Tracking Information System), the Special Investigations Unit,
  the Toronto Police Service, the Correctional Service of Canada and
  Statistics Canada. The check of a reported contrast against every
  labelling of its table (`relchk()`) takes its case from the correction
  the Ontario Human Rights Commission published in 2023.
* Results were checked against these R packages, and speed compared with
  them: bacondecomp, cobalt, DasGuptR, data.table, ddml, DemoDecomp, did,
  DRDID, EValue, Familias, fixest, forensim, forrel, geosphere, glmnet,
  grf, igraph, MatchIt, mlr3, netmem, paramlink, pedtools, ranger, relSim,
  sna, spatstat, spdep, SuperLearner, survey, tmle, tnet and WeightIt.

Thanks, too, to the people who gave their time: Uwe Ligges and his
colleagues at CRAN; Jeroen Ooms, for R-universe; Mark Padgham and Mauro
Lepore, in rOpenSci's review, whose reviews and tools shaped the checks
here; the Fedora community, and especially its system administrators,
for their help with COPR; the maintainers of the CRAN Task Views and of
the distributions' package collections who answered and reviewed the
requests; and everyone who reviewed this work before it was a package.

## Citation

> Ruhela, V. S. *crimlab: Statistical Toolkit for Criminology and Sociolegal Research.*
> R package. <https://github.com/rootcoder007/crimlab>

`citation("crimlab")` gives this entry with the year and version of the
installed package.

## Licence

Apache License 2.0 with LLVM Exceptions; see `LICENSE`. The SPDX identifier is
`Apache-2.0 WITH LLVM-exception`. The exception lets compiled code that embeds
the kernels be redistributed without the attribution conditions, and settles
linking with GPL-2 software.

## Python and other languages

`py/` holds a Python package, also named crimlab, that compiles the same
kernels from `src/` and gives the same functions, argument names and
results, but for four functions that are in R only: `frmdl()`, `lrmdl()`,
`gaopt()` and `rfimp()`. Its tests check every number against the R
package. It has no runtime dependencies. Install it with `pip install
crimlab`, or from a clone with `pip install ./py`; see `py/README.md` for
how inputs are matched by name and the few differences from R.

Each function's documentation in every language is its R help page:
`help(crimlab.vodtst)` in Python (formulas in LaTeX, `.. math::`), `go doc
crimlab.Vodtst`, the Javadoc of `Fns.vodtst(json)`, the typed default
export of the npm package and the Rust documentation (formulas set by
KaTeX on docs.rs) carry its notation, formulas, variance, algorithm,
assumptions and references; `crimlab help FN` prints them for the command
line, and `man crimlab-fn` holds them all.

`cli/` builds the command-line program `crimlab` and the library
libcrimlab, whose one entry point `clab_jrun()` (`cli/jrun.h`) runs a
function of the package by its R name with its arguments as a JSON object
and returns its result as JSON, with R's checks and messages. The Go,
Rust, Java and JavaScript packages under `bindings/` call it, and so do
most functions of the Python package. It holds every exported function
of the R package but seven that are in R only: `frmdl()`, `lrmdl()`,
`gaopt()`, `rfimp()` and the session registry of operations presets
(`opsreg()`, `opsdel()`, `opswr()`). `plot()` of a result is R's as
well; the other plot
functions return the data they draw in every language. `plotsvg` draws
them as SVG and `plotpng` as PNG (`scale`, `dpi`, `file`), in the
package's own rasteriser and stroke font; `svgpng` turns SVG text of
these plots into PNG. `crimlab -l` lists the functions it holds and
their arguments, and `cli/test.tsv` holds the values the R package gives
for them (`dev/clref.R`), which every front end is tested against. A
warning R would give is returned in the result as `warnings`, an array of
its messages. Outside R a matrix is an array of its rows, without row or
column names, so a result names its columns as R does for an unnamed
matrix; and an argument that R takes as a function (the `stat` of
`bandx()`) has no counterpart.

    crimlab orrisk --or 2 --rate 0.1 --share 0.3
    echo '{"from": ["a", "a", "b"], "to": ["b", "c", "c"]}' | crimlab ntdeg -j

A function whose result is random takes `seed` outside R, where there is
no generator of R's to draw it from.
