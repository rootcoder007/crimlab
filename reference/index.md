# Package index

## Disparities

Veil of darkness, odds ratios and risks, the outcome test, benchmarks
and dyadic rates.

- [`vodtst()`](https://rootcoder007.github.io/crimlab/reference/vodtst.md)
  : Veil-of-darkness test
- [`orrisk()`](https://rootcoder007.github.io/crimlab/reference/orrisk.md)
  : Risks behind an odds ratio
- [`outtst()`](https://rootcoder007.github.io/crimlab/reference/outtst.md)
  : Outcome test
- [`thrtst()`](https://rootcoder007.github.io/crimlab/reference/thrtst.md)
  : Tests of discrimination in searches: hit rates, thresholds, rank
  order
- [`ibench()`](https://rootcoder007.github.io/crimlab/reference/ibench.md)
  : Internal benchmarking of officers
- [`dspbm()`](https://rootcoder007.github.io/crimlab/reference/dspbm.md)
  : Benchmark decomposition of a disparity
- [`dyadrt()`](https://rootcoder007.github.io/crimlab/reference/dyadrt.md)
  : Dyadic offending rates
- [`vodprp()`](https://rootcoder007.github.io/crimlab/reference/vodprp.md)
  : Veil of darkness from stop records

## Reading files

A table or a spectrum read from a file, carrying the record of the bytes
it came from.

- [`ingcsv()`](https://rootcoder007.github.io/crimlab/reference/ingcsv.md)
  : Read a delimited table from a file, with its record
- [`ingjdx()`](https://rootcoder007.github.io/crimlab/reference/ingjdx.md)
  : Read a JCAMP-DX spectrum, with the record of what was read

## Case folders

Seal the files of a case with a signature, and check them.

- [`custkey()`](https://rootcoder007.github.io/crimlab/reference/custkey.md)
  [`custseal()`](https://rootcoder007.github.io/crimlab/reference/custkey.md)
  [`custchk()`](https://rootcoder007.github.io/crimlab/reference/custkey.md)
  [`custrep()`](https://rootcoder007.github.io/crimlab/reference/custkey.md)
  : Seal the folder of a case and check it

## Forensics

DNA match statistics, the weight and calibration of likelihood ratios,
kinship, paternity, pedigrees with mutation, mixtures (by the alleles
seen and by the gamma model of peak heights) and database searches;
trace evidence by the two-level model, glass grouping and transfer, and
tool marks (lowess profiles, the Chumbley score and the CMPS score of
bullet signatures).

- [`gtmp()`](https://rootcoder007.github.io/crimlab/reference/gtmp.md) :
  Genotype match probability
- [`lrpost()`](https://rootcoder007.github.io/crimlab/reference/lrpost.md)
  : Posterior probability from a likelihood ratio
- [`cllr()`](https://rootcoder007.github.io/crimlab/reference/cllr.md) :
  Log-likelihood-ratio cost
- [`cllrmin()`](https://rootcoder007.github.io/crimlab/reference/cllrmin.md)
  : Log-likelihood-ratio cost after recalibration
- [`lrcal()`](https://rootcoder007.github.io/crimlab/reference/lrcal.md)
  : Calibrated likelihood ratios
- [`tipplt()`](https://rootcoder007.github.io/crimlab/reference/tipplt.md)
  : Tippett plot
- [`eceplt()`](https://rootcoder007.github.io/crimlab/reference/eceplt.md)
  : Empirical cross-entropy plot
- [`mixlr()`](https://rootcoder007.github.io/crimlab/reference/mixlr.md)
  : Mixture likelihood ratio
- [`gmixlr()`](https://rootcoder007.github.io/crimlab/reference/gmixlr.md)
  : Continuous DNA mixture likelihood ratio (gamma model)
- [`kinidx()`](https://rootcoder007.github.io/crimlab/reference/kinidx.md)
  : Kinship index
- [`patidx()`](https://rootcoder007.github.io/crimlab/reference/patidx.md)
  : Paternity index
- [`pedlr()`](https://rootcoder007.github.io/crimlab/reference/pedlr.md)
  : Pedigree likelihood ratio
- [`dbsrch()`](https://rootcoder007.github.io/crimlab/reference/dbsrch.md)
  : Database search
- [`preslr()`](https://rootcoder007.github.io/crimlab/reference/preslr.md)
  : Likelihood ratio of measured evidence
- [`tlvc()`](https://rootcoder007.github.io/crimlab/reference/tlvc.md)
  [`tlvlr()`](https://rootcoder007.github.io/crimlab/reference/tlvc.md)
  : Two-level model for multivariate trace evidence
- [`skp()`](https://rootcoder007.github.io/crimlab/reference/skp.md) :
  Scott-Knott grouping of measurements
- [`tfrp()`](https://rootcoder007.github.io/crimlab/reference/tfrp.md) :
  Glass fragments recovered under transfer and persistence
- [`lwss()`](https://rootcoder007.github.io/crimlab/reference/lwss.md) :
  Lowess smoothing
- [`chmb()`](https://rootcoder007.github.io/crimlab/reference/chmb.md) :
  The Chumbley score for two tool-mark profiles
- [`cmpsc()`](https://rootcoder007.github.io/crimlab/reference/cmpsc.md)
  : Congruent matching profile segments (CMPS) of two bullet signatures
- [`lrfpp()`](https://rootcoder007.github.io/crimlab/reference/lrfpp.md)
  : Likelihood ratio of a reported match with a laboratory error rate
- [`hapmp()`](https://rootcoder007.github.io/crimlab/reference/hapmp.md)
  : Match probability of a Y-STR or mitochondrial haplotype
- [`alfreq()`](https://rootcoder007.github.io/crimlab/reference/alfreq.md)
  : Sampling uncertainty of a profile match probability
- [`hwex()`](https://rootcoder007.github.io/crimlab/reference/hwex.md) :
  Exact test of Hardy-Weinberg proportions
- [`betaw()`](https://rootcoder007.github.io/crimlab/reference/betaw.md)
  : Allele-matching estimates of population structure and kinship
- [`semilr()`](https://rootcoder007.github.io/crimlab/reference/semilr.md)
  : Semi-continuous DNA mixture likelihood ratio (drop-out and drop-in)
- [`ncpost()`](https://rootcoder007.github.io/crimlab/reference/ncpost.md)
  : Posterior on the number of contributors to a DNA mixture
- [`ncntst()`](https://rootcoder007.github.io/crimlab/reference/ncntst.md)
  : Non-contributor test of a mixture likelihood ratio
- [`dviscr()`](https://rootcoder007.github.io/crimlab/reference/dviscr.md)
  : Screen unidentified remains against relatives' reference profiles
- [`sslr()`](https://rootcoder007.github.io/crimlab/reference/sslr.md) :
  Specific-source likelihood ratio of a normal measurement
- [`scrlr()`](https://rootcoder007.github.io/crimlab/reference/scrlr.md)
  : Likelihood ratios from comparison scores
- [`lrperf()`](https://rootcoder007.github.io/crimlab/reference/lrperf.md)
  : Validation metrics of a set of likelihood ratios
- [`bbxerr()`](https://rootcoder007.github.io/crimlab/reference/bbxerr.md)
  : Error rates of a black-box study, with inconclusives
- [`lrverb()`](https://rootcoder007.github.io/crimlab/reference/lrverb.md)
  : Verbal equivalents of likelihood ratios
- [`lrdec()`](https://rootcoder007.github.io/crimlab/reference/lrdec.md)
  : Decision analysis for a likelihood ratio
- [`blfeat()`](https://rootcoder007.github.io/crimlab/reference/blfeat.md)
  : Bullet signatures: cross-correlation, distance and the sequence
  average maximum
- [`glsmch()`](https://rootcoder007.github.io/crimlab/reference/glsmch.md)
  : Glass elemental comparison: match intervals, t intervals,
  Hotelling's T2 and simulated match rates
- [`gmmubm()`](https://rootcoder007.github.io/crimlab/reference/gmmubm.md)
  : GMM-UBM score for forensic voice comparison
- [`adhpmi()`](https://rootcoder007.github.io/crimlab/reference/adhpmi.md)
  : Insect age for a minimum post-mortem interval: degree hours and
  growth curves
- [`cnsamp()`](https://rootcoder007.github.io/crimlab/reference/cnsamp.md)
  : Bayesian inspection of a consignment
- [`ewacc()`](https://rootcoder007.github.io/crimlab/reference/ewacc.md)
  : Probability that an eyewitness identification is accurate
- [`dtamet()`](https://rootcoder007.github.io/crimlab/reference/dtamet.md)
  : Meta-analysis of sensitivity and specificity
- [`bnet()`](https://rootcoder007.github.io/crimlab/reference/bnet.md) :
  Exact inference in a small discrete Bayesian network
- [`abcbf()`](https://rootcoder007.github.io/crimlab/reference/abcbf.md)
  : Bayes factor by approximate Bayesian computation
- [`bbxbay()`](https://rootcoder007.github.io/crimlab/reference/bbxbay.md)
  : Bayesian population rates of a black-box study with examiner effects
- [`cjpost()`](https://rootcoder007.github.io/crimlab/reference/cjpost.md)
  [`plot(`*`<cjpost>`*`)`](https://rootcoder007.github.io/crimlab/reference/cjpost.md)
  [`print(`*`<cjpost>`*`)`](https://rootcoder007.github.io/crimlab/reference/cjpost.md)
  : Conjugate posterior of a proportion or a rate
- [`cmcnt()`](https://rootcoder007.github.io/crimlab/reference/cmcnt.md)
  [`plot(`*`<cmcnt>`*`)`](https://rootcoder007.github.io/crimlab/reference/cmcnt.md)
  : Congruent matching cells of two cartridge-case surfaces
- [`detcrv()`](https://rootcoder007.github.io/crimlab/reference/detcrv.md)
  [`plot(`*`<detcrv>`*`)`](https://rootcoder007.github.io/crimlab/reference/detcrv.md)
  : Detection error trade-off (DET) curve and equal error rate
- [`fmreg()`](https://rootcoder007.github.io/crimlab/reference/fmreg.md)
  [`print(`*`<fmreg>`*`)`](https://rootcoder007.github.io/crimlab/reference/fmreg.md)
  [`plot(`*`<fmreg>`*`)`](https://rootcoder007.github.io/crimlab/reference/fmreg.md)
  : Rotation- and scale-invariant registration (Fourier-Mellin)
- [`frstat()`](https://rootcoder007.github.io/crimlab/reference/frstat.md)
  : FRStat: the ratio of the two error rates at an observed score
- [`phcorr()`](https://rootcoder007.github.io/crimlab/reference/phcorr.md)
  [`print(`*`<phcorr>`*`)`](https://rootcoder007.github.io/crimlab/reference/phcorr.md)
  [`plot(`*`<phcorr>`*`)`](https://rootcoder007.github.io/crimlab/reference/phcorr.md)
  : Phase-only and normalised cross-correlation of two images
- [`pmeta()`](https://rootcoder007.github.io/crimlab/reference/pmeta.md)
  [`plot(`*`<pmeta>`*`)`](https://rootcoder007.github.io/crimlab/reference/pmeta.md)
  : Inverse-variance meta-analysis and weighted analysis of variance
- [`pwr2s()`](https://rootcoder007.github.io/crimlab/reference/pwr2s.md)
  [`plot(`*`<pwr2s>`*`)`](https://rootcoder007.github.io/crimlab/reference/pwr2s.md)
  : Power and sample size of a two-sample comparison of means
- [`runtst()`](https://rootcoder007.github.io/crimlab/reference/runtst.md)
  : Runs test of randomness: above and below, or up and down
- [`snpkin()`](https://rootcoder007.github.io/crimlab/reference/snpkin.md)
  : Kinship of pairs of individuals from SNP genotypes

## Forensic accounting

Scores of financial statements (Altman’s Z and Beneish’s M) and tests of
the digits and amounts in ledgers and invoices; the first digits by
Benford’s law are bdig() and bnft().

- [`altz()`](https://rootcoder007.github.io/crimlab/reference/altz.md) :
  Altman Z-score of financial distress
- [`benm()`](https://rootcoder007.github.io/crimlab/reference/benm.md) :
  Beneish M-score of earnings manipulation
- [`nigtst()`](https://rootcoder007.github.io/crimlab/reference/nigtst.md)
  : Nigrini's digit tests of amounts
- [`rsfac()`](https://rootcoder007.github.io/crimlab/reference/rsfac.md)
  : Relative size factor of the largest amount in each subset
- [`rndnum()`](https://rootcoder007.github.io/crimlab/reference/rndnum.md)
  : Round amounts and amounts just under a limit
- [`ssdup()`](https://rootcoder007.github.io/crimlab/reference/ssdup.md)
  : Same-same-same and same-same-different duplicate transactions

## Eyewitness identification

ROC curves of lineup procedures, partial areas, diagnosticity and
confidence-accuracy, and the fairness of a lineup.

- [`lnroc()`](https://rootcoder007.github.io/crimlab/reference/lnroc.md)
  : Eyewitness lineups: ROC curves, partial areas and
  confidence-accuracy
- [`lnsize()`](https://rootcoder007.github.io/crimlab/reference/lnsize.md)
  : Fairness of a lineup from mock witnesses

## Toxicology and taphonomy

Calibration lines and values below the limit of detection, postmortem
redistribution, ethanol in a decomposed body and the reliability of
specimen matrices; the decay chain of a body, a Bayesian preservation
model and log-ratio transforms of element shares.

- [`txcal()`](https://rootcoder007.github.io/crimlab/reference/txcal.md)
  : Calibration line of an assay
- [`lodimp()`](https://rootcoder007.github.io/crimlab/reference/lodimp.md)
  : Values below the limit of detection
- [`pmrrat()`](https://rootcoder007.github.io/crimlab/reference/pmrrat.md)
  : Postmortem redistribution ratio
- [`etohlr()`](https://rootcoder007.github.io/crimlab/reference/etohlr.md)
  : Ethanol in a decomposed body: drunk before death or made after
- [`mtxrel()`](https://rootcoder007.github.io/crimlab/reference/mtxrel.md)
  : Reliability of specimen matrices in a submerged or decomposed body
- [`tpdmc()`](https://rootcoder007.github.io/crimlab/reference/tpdmc.md)
  : Decay chain of a body
- [`tpbhm()`](https://rootcoder007.github.io/crimlab/reference/tpbhm.md)
  : Bayesian preservation model
- [`clrilr()`](https://rootcoder007.github.io/crimlab/reference/clrilr.md)
  : Log-ratio transforms of compositions
- [`dirsim()`](https://rootcoder007.github.io/crimlab/reference/dirsim.md)
  : Simulated compositions from a Dirichlet distribution

## Shoeprints and images

Reading PNG, PGM and PPM images, preprocessing and thresholding a
shoeprint, its connected and clustered regions, and the candidates for
accidentals and wear.

- [`pngrd()`](https://rootcoder007.github.io/crimlab/reference/pngrd.md)
  [`print(`*`<pngrd>`*`)`](https://rootcoder007.github.io/crimlab/reference/pngrd.md)
  [`plot(`*`<pngrd>`*`)`](https://rootcoder007.github.io/crimlab/reference/pngrd.md)
  : Read a PNG image
- [`svgpng()`](https://rootcoder007.github.io/crimlab/reference/svgpng.md)
  : Draw an SVG plot as a PNG image
- [`pnmrd()`](https://rootcoder007.github.io/crimlab/reference/pnmrd.md)
  [`print(`*`<pnmrd>`*`)`](https://rootcoder007.github.io/crimlab/reference/pnmrd.md)
  [`plot(`*`<pnmrd>`*`)`](https://rootcoder007.github.io/crimlab/reference/pnmrd.md)
  : Read a PGM or PPM image
- [`shprep()`](https://rootcoder007.github.io/crimlab/reference/shprep.md)
  [`print(`*`<shprep>`*`)`](https://rootcoder007.github.io/crimlab/reference/shprep.md)
  [`plot(`*`<shprep>`*`)`](https://rootcoder007.github.io/crimlab/reference/shprep.md)
  : Preprocessing of shoeprint images: contrast and filters
- [`thrbin()`](https://rootcoder007.github.io/crimlab/reference/thrbin.md)
  [`print(`*`<thrbin>`*`)`](https://rootcoder007.github.io/crimlab/reference/thrbin.md)
  [`plot(`*`<thrbin>`*`)`](https://rootcoder007.github.io/crimlab/reference/thrbin.md)
  : Binarisation by minimum cross entropy or Otsu thresholds
- [`cclab()`](https://rootcoder007.github.io/crimlab/reference/cclab.md)
  [`print(`*`<cclab>`*`)`](https://rootcoder007.github.io/crimlab/reference/cclab.md)
  [`plot(`*`<cclab>`*`)`](https://rootcoder007.github.io/crimlab/reference/cclab.md)
  : Connected regions of a binary shoeprint image
- [`rgsl()`](https://rootcoder007.github.io/crimlab/reference/rgsl.md)
  [`print(`*`<rgsl>`*`)`](https://rootcoder007.github.io/crimlab/reference/rgsl.md)
  [`plot(`*`<rgsl>`*`)`](https://rootcoder007.github.io/crimlab/reference/rgsl.md)
  : Single-linkage clusters of image regions ("cluster elements")
- [`shacc()`](https://rootcoder007.github.io/crimlab/reference/shacc.md)
  [`print(`*`<shacc>`*`)`](https://rootcoder007.github.io/crimlab/reference/shacc.md)
  [`plot(`*`<shacc>`*`)`](https://rootcoder007.github.io/crimlab/reference/shacc.md)
  : Candidates for accidentals and wear on a shoeprint

## Voice comparison

Reading a WAV recording, voice activity, spectrograms, mel-frequency
cepstra and their normalisation, i-vectors, discriminant functions and
the PLDA likelihood ratio of a pair.

- [`wavrd()`](https://rootcoder007.github.io/crimlab/reference/wavrd.md)
  [`print(`*`<wavrd>`*`)`](https://rootcoder007.github.io/crimlab/reference/wavrd.md)
  [`plot(`*`<wavrd>`*`)`](https://rootcoder007.github.io/crimlab/reference/wavrd.md)
  : Read a PCM WAV recording
- [`vadrm()`](https://rootcoder007.github.io/crimlab/reference/vadrm.md)
  [`print(`*`<vadrm>`*`)`](https://rootcoder007.github.io/crimlab/reference/vadrm.md)
  [`plot(`*`<vadrm>`*`)`](https://rootcoder007.github.io/crimlab/reference/vadrm.md)
  : Voice activity detection by RMS amplitude
- [`spgrm()`](https://rootcoder007.github.io/crimlab/reference/spgrm.md)
  [`print(`*`<spgrm>`*`)`](https://rootcoder007.github.io/crimlab/reference/spgrm.md)
  [`plot(`*`<spgrm>`*`)`](https://rootcoder007.github.io/crimlab/reference/spgrm.md)
  : Framed power spectra (spectrogram) of a recording
- [`mfccx()`](https://rootcoder007.github.io/crimlab/reference/mfccx.md)
  [`print(`*`<mfccx>`*`)`](https://rootcoder007.github.io/crimlab/reference/mfccx.md)
  [`plot(`*`<mfccx>`*`)`](https://rootcoder007.github.io/crimlab/reference/mfccx.md)
  : Mel-frequency cepstral coefficients with deltas
- [`cepnm()`](https://rootcoder007.github.io/crimlab/reference/cepnm.md)
  [`print(`*`<cepnm>`*`)`](https://rootcoder007.github.io/crimlab/reference/cepnm.md)
  [`plot(`*`<cepnm>`*`)`](https://rootcoder007.github.io/crimlab/reference/cepnm.md)
  : Cepstral mean and variance normalisation and feature warping
- [`ivtrn()`](https://rootcoder007.github.io/crimlab/reference/ivtrn.md)
  [`print(`*`<ivtrn>`*`)`](https://rootcoder007.github.io/crimlab/reference/ivtrn.md)
  [`plot(`*`<ivtrn>`*`)`](https://rootcoder007.github.io/crimlab/reference/ivtrn.md)
  : i-vectors: total variability matrix and extraction
- [`cldfr()`](https://rootcoder007.github.io/crimlab/reference/cldfr.md)
  [`print(`*`<cldfr>`*`)`](https://rootcoder007.github.io/crimlab/reference/cldfr.md)
  [`plot(`*`<cldfr>`*`)`](https://rootcoder007.github.io/crimlab/reference/cldfr.md)
  : Canonical linear discriminant functions for i-vectors
- [`pldalr()`](https://rootcoder007.github.io/crimlab/reference/pldalr.md)
  [`print(`*`<pldalr>`*`)`](https://rootcoder007.github.io/crimlab/reference/pldalr.md)
  [`plot(`*`<pldalr>`*`)`](https://rootcoder007.github.io/crimlab/reference/pldalr.md)
  : Two-covariance PLDA likelihood ratio for pairs of i-vectors

## Policing

Clearance rates, exposure proxies, misrecorded groups and regression to
the mean.

- [`clrsmp()`](https://rootcoder007.github.io/crimlab/reference/clrsmp.md)
  : Clearance-rate decomposition and Simpson's paradox
- [`expbnd()`](https://rootcoder007.github.io/crimlab/reference/expbnd.md)
  : Rates and disparities when exposure is measured by a proxy
- [`misrd()`](https://rootcoder007.github.io/crimlab/reference/misrd.md)
  : Risk difference when group membership is misrecorded
- [`rtmhs()`](https://rootcoder007.github.io/crimlab/reference/rtmhs.md)
  : Regression to the mean at selected hot spots

## Corrections

Incapacitation, release rules, time in custody, sentence effects and
hazards after selection.

- [`incap()`](https://rootcoder007.github.io/crimlab/reference/incap.md)
  : Incapacitation: crime rate, share prevented and the marginal year
- [`incapr()`](https://rootcoder007.github.io/crimlab/reference/incapr.md)
  : Incapacitation under desistance and replacement
- [`sellab()`](https://rootcoder007.github.io/crimlab/reference/sellab.md)
  : Evaluating a release rule from the released alone
- [`losbnd()`](https://rootcoder007.github.io/crimlab/reference/losbnd.md)
  : Mean time in custody from completed and current stays
- [`sntbnd()`](https://rootcoder007.github.io/crimlab/reference/sntbnd.md)
  : Bounds on a sentence's effect without assumptions
- [`mtrbnd()`](https://rootcoder007.github.io/crimlab/reference/mtrbnd.md)
  : Bounds on sentence effects under monotone response and selection
- [`hzdsel()`](https://rootcoder007.github.io/crimlab/reference/hzdsel.md)
  : Period-two hazards after selective depletion

## Networks

Co-offending graphs, centrality, cores, components, communities,
brokerage and the Cheeger bounds.

- [`coofg()`](https://rootcoder007.github.io/crimlab/reference/coofg.md)
  : Co-offending graph from an incident table
- [`ntdeg()`](https://rootcoder007.github.io/crimlab/reference/ntdeg.md)
  : Degree and strength of each node
- [`ntbtw()`](https://rootcoder007.github.io/crimlab/reference/ntbtw.md)
  : Betweenness of each node
- [`ntcls()`](https://rootcoder007.github.io/crimlab/reference/ntcls.md)
  : Closeness of each node
- [`ntevc()`](https://rootcoder007.github.io/crimlab/reference/ntevc.md)
  : Eigenvector centrality of each node
- [`ntcore()`](https://rootcoder007.github.io/crimlab/reference/ntcore.md)
  : k-core of each node
- [`ntcmp()`](https://rootcoder007.github.io/crimlab/reference/ntcmp.md)
  : Connected components
- [`ntlvn()`](https://rootcoder007.github.io/crimlab/reference/ntlvn.md)
  : Communities by the Louvain method
- [`ntmod()`](https://rootcoder007.github.io/crimlab/reference/ntmod.md)
  : Modularity of a partition
- [`ntbrk()`](https://rootcoder007.github.io/crimlab/reference/ntbrk.md)
  : Brokerage roles
- [`ntchg()`](https://rootcoder007.github.io/crimlab/reference/ntchg.md)
  : Cheeger bounds on a network's bottleneck

## Spatial

Distances and projection, centrography, nearest neighbours and K
functions, hot spots, space-time tests, journey to crime and the
geographic profile of a series; the Gi\* statistic on a grid and the
point pattern test of two sets of counts.

- [`ptwkt()`](https://rootcoder007.github.io/crimlab/reference/ptwkt.md)
  : Points from longitude and latitude
- [`hvdist()`](https://rootcoder007.github.io/crimlab/reference/hvdist.md)
  : Great-circle distance
- [`eqproj()`](https://rootcoder007.github.io/crimlab/reference/eqproj.md)
  [`eqinv()`](https://rootcoder007.github.io/crimlab/reference/eqproj.md)
  : Equal-area projection of longitude and latitude, and its inverse
- [`cgstat()`](https://rootcoder007.github.io/crimlab/reference/cgstat.md)
  [`print(`*`<cgstat>`*`)`](https://rootcoder007.github.io/crimlab/reference/cgstat.md)
  [`plot(`*`<cgstat>`*`)`](https://rootcoder007.github.io/crimlab/reference/cgstat.md)
  : Mean centre and dispersion of points
- [`cgmedn()`](https://rootcoder007.github.io/crimlab/reference/cgmedn.md)
  : Median centre of points
- [`webpt()`](https://rootcoder007.github.io/crimlab/reference/webpt.md)
  : Centre of minimum distance
- [`sdell()`](https://rootcoder007.github.io/crimlab/reference/sdell.md)
  [`print(`*`<sdell>`*`)`](https://rootcoder007.github.io/crimlab/reference/sdell.md)
  [`plot(`*`<sdell>`*`)`](https://rootcoder007.github.io/crimlab/reference/sdell.md)
  : Standard deviational ellipse
- [`cvhull()`](https://rootcoder007.github.io/crimlab/reference/cvhull.md)
  : Convex hull of points
- [`nnidx()`](https://rootcoder007.github.io/crimlab/reference/nnidx.md)
  [`print(`*`<nnidx>`*`)`](https://rootcoder007.github.io/crimlab/reference/nnidx.md)
  [`plot(`*`<nnidx>`*`)`](https://rootcoder007.github.io/crimlab/reference/nnidx.md)
  : Nearest-neighbour index
- [`ripk()`](https://rootcoder007.github.io/crimlab/reference/ripk.md) :
  Ripley's K function
- [`ripenv()`](https://rootcoder007.github.io/crimlab/reference/ripenv.md)
  [`print(`*`<ripenv>`*`)`](https://rootcoder007.github.io/crimlab/reference/ripenv.md)
  [`plot(`*`<ripenv>`*`)`](https://rootcoder007.github.io/crimlab/reference/ripenv.md)
  : Envelopes of Ripley's L function and a test of complete spatial
  randomness
- [`fzmode()`](https://rootcoder007.github.io/crimlab/reference/fzmode.md)
  : Fuzzy mode
- [`kmpart()`](https://rootcoder007.github.io/crimlab/reference/kmpart.md)
  [`print(`*`<kmpart>`*`)`](https://rootcoder007.github.io/crimlab/reference/kmpart.md)
  [`plot(`*`<kmpart>`*`)`](https://rootcoder007.github.io/crimlab/reference/kmpart.md)
  : K-means partition of points
- [`nnhclu()`](https://rootcoder007.github.io/crimlab/reference/nnhclu.md)
  [`print(`*`<nnhclu>`*`)`](https://rootcoder007.github.io/crimlab/reference/nnhclu.md)
  [`plot(`*`<nnhclu>`*`)`](https://rootcoder007.github.io/crimlab/reference/nnhclu.md)
  : Nearest-neighbour hierarchical clustering
- [`stacel()`](https://rootcoder007.github.io/crimlab/reference/stacel.md)
  [`print(`*`<stacel>`*`)`](https://rootcoder007.github.io/crimlab/reference/stacel.md)
  [`plot(`*`<stacel>`*`)`](https://rootcoder007.github.io/crimlab/reference/stacel.md)
  : Search-circle hot-spot areas
- [`rnnhcl()`](https://rootcoder007.github.io/crimlab/reference/rnnhcl.md)
  : Risk-adjusted nearest-neighbour hierarchical clustering
- [`hdbang()`](https://rootcoder007.github.io/crimlab/reference/hdbang.md)
  : Head-bang smoothing
- [`crwalk()`](https://rootcoder007.github.io/crimlab/reference/crwalk.md)
  : Correlated random walk of a series of events
- [`mantst()`](https://rootcoder007.github.io/crimlab/reference/mantst.md)
  : Mantel's space-time test
- [`stmavg()`](https://rootcoder007.github.io/crimlab/reference/stmavg.md)
  : Spatial-temporal moving average
- [`jtdecay()`](https://rootcoder007.github.io/crimlab/reference/jtdecay.md)
  : Distance-decay functions for journey to crime
- [`jtsurf()`](https://rootcoder007.github.io/crimlab/reference/jtsurf.md)
  : Journey-to-crime surface
- [`jtcal()`](https://rootcoder007.github.io/crimlab/reference/jtcal.md)
  : Empirical distance decay from solved trips
- [`jtacc()`](https://rootcoder007.github.io/crimlab/reference/jtacc.md)
  : Accuracy of a journey-to-crime surface on a solved series
- [`bjtc()`](https://rootcoder007.github.io/crimlab/reference/bjtc.md) :
  Bayesian journey to crime
- [`crchyp()`](https://rootcoder007.github.io/crimlab/reference/crchyp.md)
  : Circle hypothesis of a crime series
- [`hitscr()`](https://rootcoder007.github.io/crimlab/reference/hitscr.md)
  : Hit score of a geographic profile
- [`spwt()`](https://rootcoder007.github.io/crimlab/reference/spwt.md) :
  Spatial weights
- [`gearc()`](https://rootcoder007.github.io/crimlab/reference/gearc.md)
  : Geary's C
- [`gorg()`](https://rootcoder007.github.io/crimlab/reference/gorg.md) :
  The general G of Getis and Ord
- [`lmorn()`](https://rootcoder007.github.io/crimlab/reference/lmorn.md)
  : Local Moran (LISA)
- [`locgi()`](https://rootcoder007.github.io/crimlab/reference/locgi.md)
  : Local G and G\* of Getis and Ord
- [`dirmn()`](https://rootcoder007.github.io/crimlab/reference/dirmn.md)
  : Directional mean and circular variance
- [`gstr()`](https://rootcoder007.github.io/crimlab/reference/gstr.md) :
  Local Getis-Ord Gi\* on a grid of counts
- [`sptst()`](https://rootcoder007.github.io/crimlab/reference/sptst.md)
  : Andresen's spatial point pattern test
- [`lmspd()`](https://rootcoder007.github.io/crimlab/reference/lmspd.md)
  : Tests of spatial dependence after least squares

## Risk tools and predictive policing

Fairness metrics of a binary risk tool by group; differences between
groups with intervals, over time and place; calibration of an area
ranking and a score’s spread across groups; individual fairness; bounds
under label noise, Chouldechova’s identity and the resolution of a
ranking; the Oaxaca-Blinder decomposition; simulated records with a
known disparity.

- [`fairdf()`](https://rootcoder007.github.io/crimlab/reference/fairdf.md)
  : Differences between groups in a risk tool's decisions
- [`tmpaud()`](https://rootcoder007.github.io/crimlab/reference/tmpaud.md)
  : Disparity metrics over time and place
- [`calaud()`](https://rootcoder007.github.io/crimlab/reference/calaud.md)
  : Calibration audit of a predictive-policing ranking
- [`scrdsp()`](https://rootcoder007.github.io/crimlab/reference/scrdsp.md)
  : A risk score's spread across groups
- [`lipaud()`](https://rootcoder007.github.io/crimlab/reference/lipaud.md)
  : Individual fairness: a Lipschitz audit
- [`nsbnd()`](https://rootcoder007.github.io/crimlab/reference/nsbnd.md)
  : A true base rate behind a noisily recorded one
- [`impfpr()`](https://rootcoder007.github.io/crimlab/reference/impfpr.md)
  : The false positive rate the other rates imply
- [`rnkres()`](https://rootcoder007.github.io/crimlab/reference/rnkres.md)
  : Which pairs a noisy ranking orders
- [`oaxbd()`](https://rootcoder007.github.io/crimlab/reference/oaxbd.md)
  : Oaxaca-Blinder decomposition of a gap between two groups
- [`fairsim()`](https://rootcoder007.github.io/crimlab/reference/fairsim.md)
  : Simulated records with a known disparity
- [`nordet()`](https://rootcoder007.github.io/crimlab/reference/nordet.md)
  : Noisy-OR detection by patrols
- [`fair()`](https://rootcoder007.github.io/crimlab/reference/fair.md) :
  Fairness metrics of a binary risk tool by group
- [`xpshap()`](https://rootcoder007.github.io/crimlab/reference/xpshap.md)
  [`print(`*`<xpshap>`*`)`](https://rootcoder007.github.io/crimlab/reference/xpshap.md)
  : Sampling Shapley values of single predictions
- [`xpale()`](https://rootcoder007.github.io/crimlab/reference/xpale.md)
  [`print(`*`<xpale>`*`)`](https://rootcoder007.github.io/crimlab/reference/xpale.md)
  : Accumulated local effects of one input
- [`xpcp()`](https://rootcoder007.github.io/crimlab/reference/xpcp.md)
  [`print(`*`<xpcp>`*`)`](https://rootcoder007.github.io/crimlab/reference/xpcp.md)
  : Ceteris paribus profiles of single rows
- [`xppdp()`](https://rootcoder007.github.io/crimlab/reference/xppdp.md)
  [`print(`*`<xppdp>`*`)`](https://rootcoder007.github.io/crimlab/reference/xppdp.md)
  : Partial dependence of a prediction function on one input
- [`xpimp()`](https://rootcoder007.github.io/crimlab/reference/xpimp.md)
  [`print(`*`<xpimp>`*`)`](https://rootcoder007.github.io/crimlab/reference/xpimp.md)
  : Permutation importance of a prediction function
- [`rskval()`](https://rootcoder007.github.io/crimlab/reference/rskval.md)
  [`print(`*`<rskval>`*`)`](https://rootcoder007.github.io/crimlab/reference/rskval.md)
  [`plot(`*`<rskval>`*`)`](https://rootcoder007.github.io/crimlab/reference/rskval.md)
  : Validation of a risk score: discrimination, Brier score, calibration
- [`cnftab()`](https://rootcoder007.github.io/crimlab/reference/cnftab.md)
  [`print(`*`<cnftab>`*`)`](https://rootcoder007.github.io/crimlab/reference/cnftab.md)
  : Confusion table read by row and by column, for K classes
- [`cstcut()`](https://rootcoder007.github.io/crimlab/reference/cstcut.md)
  [`print(`*`<cstcut>`*`)`](https://rootcoder007.github.io/crimlab/reference/cstcut.md)
  : Cut-off for a target cost ratio or a cap on the share flagged
- [`eqbase()`](https://rootcoder007.github.io/crimlab/reference/eqbase.md)
  [`print(`*`<eqbase>`*`)`](https://rootcoder007.github.io/crimlab/reference/eqbase.md)
  : Case weights that give every group the same base rate
- [`eqthr()`](https://rootcoder007.github.io/crimlab/reference/eqthr.md)
  [`print(`*`<eqthr>`*`)`](https://rootcoder007.github.io/crimlab/reference/eqthr.md)
  : Cut-offs by group for a common error rate or stated detention rates
- [`fairfr()`](https://rootcoder007.github.io/crimlab/reference/fairfr.md)
  [`print(`*`<fairfr>`*`)`](https://rootcoder007.github.io/crimlab/reference/fairfr.md)
  : The accuracy and fairness trade-off of cut-offs by group
- [`rskslm()`](https://rootcoder007.github.io/crimlab/reference/rskslm.md)
  [`print(`*`<rskslm>`*`)`](https://rootcoder007.github.io/crimlab/reference/rskslm.md)
  : Integer risk scores
- [`tripod()`](https://rootcoder007.github.io/crimlab/reference/tripod.md)
  [`print(`*`<tripod>`*`)`](https://rootcoder007.github.io/crimlab/reference/tripod.md)
  : The TRIPOD checklist for a risk tool
- [`flgcmp()`](https://rootcoder007.github.io/crimlab/reference/flgcmp.md)
  : Do two scores flag the same cases?
- [`prxaud()`](https://rootcoder007.github.io/crimlab/reference/prxaud.md)
  : Proxy audit: how far the predictors stand in for a protected
  attribute
- [`gelbd()`](https://rootcoder007.github.io/crimlab/reference/gelbd.md)
  : Gelbach decomposition of a group coefficient
- [`medpth()`](https://rootcoder007.github.io/crimlab/reference/medpth.md)
  : Controlled and natural direct and indirect effects of a group
- [`cfair()`](https://rootcoder007.github.io/crimlab/reference/cfair.md)
  [`print(`*`<cfair>`*`)`](https://rootcoder007.github.io/crimlab/reference/cfair.md)
  : Counterfactual fairness of a score under a linear causal model
- [`ldasrc()`](https://rootcoder007.github.io/crimlab/reference/ldasrc.md)
  : Search for a less discriminatory alternative among candidate models
- [`rcours()`](https://rootcoder007.github.io/crimlab/reference/rcours.md)
  : Recourse for a linear or points score
- [`roemer()`](https://rootcoder007.github.io/crimlab/reference/roemer.md)
  : Roemer's equality of opportunity
- [`fdrep()`](https://rootcoder007.github.io/crimlab/reference/fdrep.md)
  : Repair of features so that groups share one distribution
- [`ladrbd()`](https://rootcoder007.github.io/crimlab/reference/ladrbd.md)
  : The Ladder leaderboard
- [`fbloop()`](https://rootcoder007.github.io/crimlab/reference/fbloop.md)
  : Runaway feedback in predictive policing: the urn model
- [`gpdmle()`](https://rootcoder007.github.io/crimlab/reference/gpdmle.md)
  : Generalised Pareto and extreme-value fits with return levels

## Plots

A plot() method for every result with something to draw, the palettes
and session look they share, and general plots of distributions,
concentration and series over time.

- [`svgmap()`](https://rootcoder007.github.io/crimlab/reference/svgmap.md)
  : A map as one self-contained HTML file
- [`plot(`*`<indgap>`*`)`](https://rootcoder007.github.io/crimlab/reference/plotm.md)
  [`plot(`*`<dualcont>`*`)`](https://rootcoder007.github.io/crimlab/reference/plotm.md)
  [`plot(`*`<commidx>`*`)`](https://rootcoder007.github.io/crimlab/reference/plotm.md)
  [`plot(`*`<stdprev>`*`)`](https://rootcoder007.github.io/crimlab/reference/plotm.md)
  [`plot(`*`<ordcmp>`*`)`](https://rootcoder007.github.io/crimlab/reference/plotm.md)
  [`plot(`*`<welprof>`*`)`](https://rootcoder007.github.io/crimlab/reference/plotm.md)
  [`plot(`*`<holbal>`*`)`](https://rootcoder007.github.io/crimlab/reference/plotm.md)
  [`plot(`*`<healchg>`*`)`](https://rootcoder007.github.io/crimlab/reference/plotm.md)
  [`plot(`*`<trchlthgap>`*`)`](https://rootcoder007.github.io/crimlab/reference/plotm.md)
  [`plot(`*`<cnscwb>`*`)`](https://rootcoder007.github.io/crimlab/reference/plotm.md)
  [`plot(`*`<cwbscr>`*`)`](https://rootcoder007.github.io/crimlab/reference/plotm.md)
  [`plot(`*`<cntreg>`*`)`](https://rootcoder007.github.io/crimlab/reference/plotm.md)
  [`plot(`*`<dastd>`*`)`](https://rootcoder007.github.io/crimlab/reference/plotm.md)
  [`plot(`*`<grprr>`*`)`](https://rootcoder007.github.io/crimlab/reference/plotm.md)
  [`plot(`*`<sirex>`*`)`](https://rootcoder007.github.io/crimlab/reference/plotm.md)
  [`plot(`*`<svymx>`*`)`](https://rootcoder007.github.io/crimlab/reference/plotm.md)
  [`plot(`*`<mndla>`*`)`](https://rootcoder007.github.io/crimlab/reference/plotm.md)
  [`plot(`*`<thrtst>`*`)`](https://rootcoder007.github.io/crimlab/reference/plotm.md)
  [`plot(`*`<sarml>`*`)`](https://rootcoder007.github.io/crimlab/reference/plotm.md)
  [`plot(`*`<spcure>`*`)`](https://rootcoder007.github.io/crimlab/reference/plotm.md)
  [`plot(`*`<mtrbnd>`*`)`](https://rootcoder007.github.io/crimlab/reference/plotm.md)
  [`plot(`*`<pbbnd>`*`)`](https://rootcoder007.github.io/crimlab/reference/plotm.md)
  [`plot(`*`<dkfig>`*`)`](https://rootcoder007.github.io/crimlab/reference/plotm.md)
  [`plot(`*`<smdbal>`*`)`](https://rootcoder007.github.io/crimlab/reference/plotm.md)
  [`plot(`*`<jmono>`*`)`](https://rootcoder007.github.io/crimlab/reference/plotm.md)
  [`plot(`*`<relchk>`*`)`](https://rootcoder007.github.io/crimlab/reference/plotm.md)
  [`plot(`*`<dissix>`*`)`](https://rootcoder007.github.io/crimlab/reference/plotm.md)
  [`plot(`*`<didfe>`*`)`](https://rootcoder007.github.io/crimlab/reference/plotm.md)
  [`plot(`*`<evtst>`*`)`](https://rootcoder007.github.io/crimlab/reference/plotm.md)
  [`plot(`*`<stgdid>`*`)`](https://rootcoder007.github.io/crimlab/reference/plotm.md)
  [`plot(`*`<synthc>`*`)`](https://rootcoder007.github.io/crimlab/reference/plotm.md)
  [`plot(`*`<sdidx>`*`)`](https://rootcoder007.github.io/crimlab/reference/plotm.md)
  [`plot(`*`<wcbx>`*`)`](https://rootcoder007.github.io/crimlab/reference/plotm.md)
  [`plot(`*`<trndrr>`*`)`](https://rootcoder007.github.io/crimlab/reference/plotm.md)
  [`plot(`*`<stkflw>`*`)`](https://rootcoder007.github.io/crimlab/reference/plotm.md)
  [`plot(`*`<dktflw>`*`)`](https://rootcoder007.github.io/crimlab/reference/plotm.md)
  [`plot(`*`<jpipe>`*`)`](https://rootcoder007.github.io/crimlab/reference/plotm.md)
  [`plot(`*`<hsper>`*`)`](https://rootcoder007.github.io/crimlab/reference/plotm.md)
  [`plot(`*`<yoypx>`*`)`](https://rootcoder007.github.io/crimlab/reference/plotm.md)
  [`plot(`*`<cumrsk>`*`)`](https://rootcoder007.github.io/crimlab/reference/plotm.md)
  [`plot(`*`<crcar>`*`)`](https://rootcoder007.github.io/crimlab/reference/plotm.md)
  [`plot(`*`<gbtrj>`*`)`](https://rootcoder007.github.io/crimlab/reference/plotm.md)
  [`plot(`*`<agemix>`*`)`](https://rootcoder007.github.io/crimlab/reference/plotm.md)
  [`plot(`*`<apcie>`*`)`](https://rootcoder007.github.io/crimlab/reference/plotm.md)
  [`plot(`*`<kmrec>`*`)`](https://rootcoder007.github.io/crimlab/reference/plotm.md)
  [`plot(`*`<lftab>`*`)`](https://rootcoder007.github.io/crimlab/reference/plotm.md)
  [`plot(`*`<lnroc>`*`)`](https://rootcoder007.github.io/crimlab/reference/plotm.md)
  [`plot(`*`<lnkpr>`*`)`](https://rootcoder007.github.io/crimlab/reference/plotm.md)
  [`plot(`*`<cconc>`*`)`](https://rootcoder007.github.io/crimlab/reference/plotm.md)
  [`plot(`*`<crossk>`*`)`](https://rootcoder007.github.io/crimlab/reference/plotm.md)
  [`plot(`*`<bandx>`*`)`](https://rootcoder007.github.io/crimlab/reference/plotm.md)
  [`plot(`*`<jdgiv>`*`)`](https://rootcoder007.github.io/crimlab/reference/plotm.md)
  [`plot(`*`<xcser>`*`)`](https://rootcoder007.github.io/crimlab/reference/plotm.md)
  [`plot(`*`<hwkres>`*`)`](https://rootcoder007.github.io/crimlab/reference/plotm.md)
  [`plot(`*`<arwt>`*`)`](https://rootcoder007.github.io/crimlab/reference/plotm.md)
  [`plot(`*`<crsev>`*`)`](https://rootcoder007.github.io/crimlab/reference/plotm.md)
  [`plot(`*`<gmixlr>`*`)`](https://rootcoder007.github.io/crimlab/reference/plotm.md)
  [`plot(`*`<pedlr>`*`)`](https://rootcoder007.github.io/crimlab/reference/plotm.md)
  [`plot(`*`<hypq>`*`)`](https://rootcoder007.github.io/crimlab/reference/plotm.md)
  [`plot(`*`<lnsize>`*`)`](https://rootcoder007.github.io/crimlab/reference/plotm.md)
  [`plot(`*`<lostay>`*`)`](https://rootcoder007.github.io/crimlab/reference/plotm.md)
  [`plot(`*`<pinpl>`*`)`](https://rootcoder007.github.io/crimlab/reference/plotm.md)
  [`plot(`*`<mmshr>`*`)`](https://rootcoder007.github.io/crimlab/reference/plotm.md)
  [`plot(`*`<rptvic>`*`)`](https://rootcoder007.github.io/crimlab/reference/plotm.md)
  [`plot(`*`<ctabx>`*`)`](https://rootcoder007.github.io/crimlab/reference/plotm.md)
  [`plot(`*`<knxnr>`*`)`](https://rootcoder007.github.io/crimlab/reference/plotm.md)
  [`plot(`*`<qdrtst>`*`)`](https://rootcoder007.github.io/crimlab/reference/plotm.md)
  [`plot(`*`<trnmat>`*`)`](https://rootcoder007.github.io/crimlab/reference/plotm.md)
  [`plot(`*`<zcomp>`*`)`](https://rootcoder007.github.io/crimlab/reference/plotm.md)
  [`plot(`*`<kdsurf>`*`)`](https://rootcoder007.github.io/crimlab/reference/plotm.md)
  [`plot(`*`<prohs>`*`)`](https://rootcoder007.github.io/crimlab/reference/plotm.md)
  [`plot(`*`<sdbsim>`*`)`](https://rootcoder007.github.io/crimlab/reference/plotm.md)
  [`plot(`*`<bufas>`*`)`](https://rootcoder007.github.io/crimlab/reference/plotm.md)
  [`plot(`*`<cmpsc>`*`)`](https://rootcoder007.github.io/crimlab/reference/plotm.md)
  [`plot(`*`<ebshr>`*`)`](https://rootcoder007.github.io/crimlab/reference/plotm.md)
  [`plot(`*`<ibench>`*`)`](https://rootcoder007.github.io/crimlab/reference/plotm.md)
  [`plot(`*`<kscan>`*`)`](https://rootcoder007.github.io/crimlab/reference/plotm.md)
  [`plot(`*`<xpimp>`*`)`](https://rootcoder007.github.io/crimlab/reference/plotm.md)
  [`plot(`*`<xppdp>`*`)`](https://rootcoder007.github.io/crimlab/reference/plotm.md)
  [`plot(`*`<xpale>`*`)`](https://rootcoder007.github.io/crimlab/reference/plotm.md)
  [`plot(`*`<xpcp>`*`)`](https://rootcoder007.github.io/crimlab/reference/plotm.md)
  [`plot(`*`<xpshap>`*`)`](https://rootcoder007.github.io/crimlab/reference/plotm.md)
  [`plot(`*`<enpath>`*`)`](https://rootcoder007.github.io/crimlab/reference/plotm.md)
  : Plot methods for the package's results
- [`blpal()`](https://rootcoder007.github.io/crimlab/reference/blpal.md)
  [`plotopt()`](https://rootcoder007.github.io/crimlab/reference/blpal.md)
  [`yoypals()`](https://rootcoder007.github.io/crimlab/reference/blpal.md)
  : Plot styling: palettes and session options
- [`plotlrnz()`](https://rootcoder007.github.io/crimlab/reference/plotlrnz.md)
  [`plotfnl()`](https://rootcoder007.github.io/crimlab/reference/plotlrnz.md)
  : Lorenz and funnel plots
- [`plotrdg()`](https://rootcoder007.github.io/crimlab/reference/plotrdg.md)
  [`plotcdfs()`](https://rootcoder007.github.io/crimlab/reference/plotrdg.md)
  [`plotvln()`](https://rootcoder007.github.io/crimlab/reference/plotrdg.md)
  [`plothex()`](https://rootcoder007.github.io/crimlab/reference/plotrdg.md)
  [`plotgain()`](https://rootcoder007.github.io/crimlab/reference/plotrdg.md)
  : Distributions by group: ridgelines, distribution functions, violins,
  hexagonal bins and concentration curves
- [`plotcal()`](https://rootcoder007.github.io/crimlab/reference/plotcal.md)
  [`plothrz()`](https://rootcoder007.github.io/crimlab/reference/plotcal.md)
  [`plotmult()`](https://rootcoder007.github.io/crimlab/reference/plotcal.md)
  [`plotbump()`](https://rootcoder007.github.io/crimlab/reference/plotcal.md)
  : Many series over time: calendar, horizon, small-multiple and bump
  charts
- [`plotevgrid()`](https://rootcoder007.github.io/crimlab/reference/plotevgrid.md)
  : Event studies for several outcomes in one grid
- [`plotcoh()`](https://rootcoder007.github.io/crimlab/reference/plotcoh.md)
  : Outcome by adoption cohort
- [`plot(`*`<cmdsf>`*`)`](https://rootcoder007.github.io/crimlab/reference/plotmds.md)
  [`plot(`*`<smacf>`*`)`](https://rootcoder007.github.io/crimlab/reference/plotmds.md)
  [`plot(`*`<nmdsf>`*`)`](https://rootcoder007.github.io/crimlab/reference/plotmds.md)
  [`plot(`*`<procrs>`*`)`](https://rootcoder007.github.io/crimlab/reference/plotmds.md)
  [`plot(`*`<indscl>`*`)`](https://rootcoder007.github.io/crimlab/reference/plotmds.md)
  [`plot(`*`<gproc>`*`)`](https://rootcoder007.github.io/crimlab/reference/plotmds.md)
  [`plot(`*`<scboot>`*`)`](https://rootcoder007.github.io/crimlab/reference/plotmds.md)
  [`plot(`*`<mdsbt>`*`)`](https://rootcoder007.github.io/crimlab/reference/plotmds.md)
  [`plot(`*`<corran>`*`)`](https://rootcoder007.github.io/crimlab/reference/plotmds.md)
  [`plot(`*`<webip>`*`)`](https://rootcoder007.github.io/crimlab/reference/plotmds.md)
  [`plot(`*`<vecunf>`*`)`](https://rootcoder007.github.io/crimlab/reference/plotmds.md)
  [`plot(`*`<udscl>`*`)`](https://rootcoder007.github.io/crimlab/reference/plotmds.md)
  [`plot(`*`<asymds>`*`)`](https://rootcoder007.github.io/crimlab/reference/plotmds.md)
  : Plot methods for scaling results
- [`plot(`*`<erlcyc>`*`)`](https://rootcoder007.github.io/crimlab/reference/erlcycp.md)
  [`plot(`*`<erlinf>`*`)`](https://rootcoder007.github.io/crimlab/reference/erlcycp.md)
  [`plot(`*`<erlisa>`*`)`](https://rootcoder007.github.io/crimlab/reference/erlcycp.md)
  : Plots of cyclic staffing: the figures of Green, Kolesar and Soares
- [`plot(`*`<erlq>`*`)`](https://rootcoder007.github.io/crimlab/reference/opsplot.md)
  [`plot(`*`<erlstf>`*`)`](https://rootcoder007.github.io/crimlab/reference/opsplot.md)
  [`plot(`*`<erlcmp>`*`)`](https://rootcoder007.github.io/crimlab/reference/opsplot.md)
  [`plot(`*`<rotcov>`*`)`](https://rootcoder007.github.io/crimlab/reference/opsplot.md)
  [`plot(`*`<shmin>`*`)`](https://rootcoder007.github.io/crimlab/reference/opsplot.md)
  [`plot(`*`<howprf>`*`)`](https://rootcoder007.github.io/crimlab/reference/opsplot.md)
  [`plot(`*`<hwfc>`*`)`](https://rootcoder007.github.io/crimlab/reference/opsplot.md)
  [`plot(`*`<fcroll>`*`)`](https://rootcoder007.github.io/crimlab/reference/opsplot.md)
  [`plot(`*`<trfgr>`*`)`](https://rootcoder007.github.io/crimlab/reference/opsplot.md)
  [`plot(`*`<crtrt>`*`)`](https://rootcoder007.github.io/crimlab/reference/opsplot.md)
  [`plot(`*`<ebsafe>`*`)`](https://rootcoder007.github.io/crimlab/reference/opsplot.md)
  : Plots of the police operations and traffic results
- [`plot(`*`<glsmch>`*`)`](https://rootcoder007.github.io/crimlab/reference/frplot.md)
  [`plot(`*`<adhpmi>`*`)`](https://rootcoder007.github.io/crimlab/reference/frplot.md)
  [`plot(`*`<lrdec>`*`)`](https://rootcoder007.github.io/crimlab/reference/frplot.md)
  [`plot(`*`<bnet>`*`)`](https://rootcoder007.github.io/crimlab/reference/frplot.md)
  [`print(`*`<glsmch>`*`)`](https://rootcoder007.github.io/crimlab/reference/frplot.md)
  [`print(`*`<adhpmi>`*`)`](https://rootcoder007.github.io/crimlab/reference/frplot.md)
  [`print(`*`<lrdec>`*`)`](https://rootcoder007.github.io/crimlab/reference/frplot.md)
  [`print(`*`<bnet>`*`)`](https://rootcoder007.github.io/crimlab/reference/frplot.md)
  : Plots of glass, entomology, decision and Bayesian-network results

## Checks

Which labelling of a table reproduces a reported contrast, an audit of
categorical inputs, and rules a table must satisfy, declared once and
run before an analysis.

- [`relchk()`](https://rootcoder007.github.io/crimlab/reference/relchk.md)
  : Which labelling reproduces a reported contrast?
- [`catchk()`](https://rootcoder007.github.io/crimlab/reference/catchk.md)
  : Audit categorical inputs before an analysis
- [`rul()`](https://rootcoder007.github.io/crimlab/reference/rul.md)
  [`valrules()`](https://rootcoder007.github.io/crimlab/reference/rul.md)
  : Declare rules a table must satisfy, and check them
- [`ruleinset()`](https://rootcoder007.github.io/crimlab/reference/ruleinset.md)
  [`rulebtw()`](https://rootcoder007.github.io/crimlab/reference/ruleinset.md)
  [`rulenull()`](https://rootcoder007.github.io/crimlab/reference/ruleinset.md)
  [`ruleuniq()`](https://rootcoder007.github.io/crimlab/reference/ruleinset.md)
  [`rulerx()`](https://rootcoder007.github.io/crimlab/reference/ruleinset.md)
  [`ruleincr()`](https://rootcoder007.github.io/crimlab/reference/ruleinset.md)
  [`rulemad()`](https://rootcoder007.github.io/crimlab/reference/ruleinset.md)
  [`rulecmpl()`](https://rootcoder007.github.io/crimlab/reference/ruleinset.md)
  [`ruledstn()`](https://rootcoder007.github.io/crimlab/reference/ruleinset.md)
  [`rulecolcnt()`](https://rootcoder007.github.io/crimlab/reference/ruleinset.md)
  : Ready-made rules

## Counts, rates and tables

Rate ratios from count regression with exposure and clusters; negative
binomial regression on covariates; rates and proportions by group with
exact and approximate intervals; small-count intervals for proportions,
counts and rates; direct and indirect standardisation; cross-tabulation
with tests and measures of association.

- [`cntreg()`](https://rootcoder007.github.io/crimlab/reference/cntreg.md)
  : Count regression: rate ratios between groups
- [`grprr()`](https://rootcoder007.github.io/crimlab/reference/grprr.md)
  : Rates and proportions by group: ratios and differences
- [`dastd()`](https://rootcoder007.github.io/crimlab/reference/dastd.md)
  : Directly standardised rates
- [`sirex()`](https://rootcoder007.github.io/crimlab/reference/sirex.md)
  : Indirect standardisation: standardised ratios with shrinkage
- [`ctabx()`](https://rootcoder007.github.io/crimlab/reference/ctabx.md)
  : Cross-tabulation with tests and measures of association
- [`cramerv()`](https://rootcoder007.github.io/crimlab/reference/cramerv.md)
  : Cramer's V of a two-way table
- [`smlci()`](https://rootcoder007.github.io/crimlab/reference/smlci.md)
  : Small-sample intervals for a proportion, a count or a rate
- [`nbreg()`](https://rootcoder007.github.io/crimlab/reference/nbreg.md)
  : Negative binomial regression

## Mixed models

A random intercept by restricted maximum likelihood, with the variance
components profiled onto a single ratio so the likelihood is maximised
exactly rather than iterated towards.

- [`hlmfit()`](https://rootcoder007.github.io/crimlab/reference/hlmfit.md)
  : Linear mixed model with a random intercept

## Police-reported crime

Severity-weighted crime indices and composite indices of standardised
counts; Benford screens of reported figures and agencies that report the
same count every month.

- [`crsev()`](https://rootcoder007.github.io/crimlab/reference/crsev.md)
  : Severity-weighted crime index
- [`zcomp()`](https://rootcoder007.github.io/crimlab/reference/zcomp.md)
  : Composite index of standardised counts
- [`rptvic()`](https://rootcoder007.github.io/crimlab/reference/rptvic.md)
  : Repeat victimisation: how often the same targets are victimised
  again
- [`bdig()`](https://rootcoder007.github.io/crimlab/reference/bdig.md)
  [`bnft()`](https://rootcoder007.github.io/crimlab/reference/bdig.md) :
  Benford digit screens
- [`rptc()`](https://rootcoder007.github.io/crimlab/reference/rptc.md) :
  Constant reporters of a reporting panel

## Concentration

How unequally crime is spread across places, people or units, what
chance alone would show, and the tail of a heavy-tailed count.

- [`cconc()`](https://rootcoder007.github.io/crimlab/reference/cconc.md)
  : Concentration of crime across places, people or units
- [`hilltl()`](https://rootcoder007.github.io/crimlab/reference/hilltl.md)
  : Tail index of a heavy-tailed count

## Dark figure

Capture-recapture from two or three lists, and bounds on the crime that
is never recorded.

- [`crcap()`](https://rootcoder007.github.io/crimlab/reference/crcap.md)
  : Capture-recapture estimates of a hidden population
- [`dkfig()`](https://rootcoder007.github.io/crimlab/reference/dkfig.md)
  : The dark figure of crime: bounds instead of a point

## Published tables

Banded categories, the bounds that rounding and suppression leave, and
period-over-period change with exact tests.

- [`bandx()`](https://rootcoder007.github.io/crimlab/reference/bandx.md)
  : Banded categories: bounds, values and what the open band costs
- [`pbbnd()`](https://rootcoder007.github.io/crimlab/reference/pbbnd.md)
  : Bounds implied by rounding and suppression in a published table
- [`yoypx()`](https://rootcoder007.github.io/crimlab/reference/yoypx.md)
  : Year-over-year change in a published series
- [`tabrpt()`](https://rootcoder007.github.io/crimlab/reference/tabrpt.md)
  [`print(`*`<tabrpt>`*`)`](https://rootcoder007.github.io/crimlab/reference/tabrpt.md)
  : One call on a published table: check, change, rates and trend

## Courts and sentencing

The judge-leniency instrument and its monotonicity, the dispersion of
decisions across judges, sentences against a mandatory minimum, and
ordered outcomes (cumulative and adjacent-category logits, Bayesian or
by maximum likelihood, with predicted probabilities).

- [`jdgiv()`](https://rootcoder007.github.io/crimlab/reference/jdgiv.md)
  : The judge-leniency instrument
- [`jmono()`](https://rootcoder007.github.io/crimlab/reference/jmono.md)
  : Do judges' leniency rankings hold? Monotonicity checks
- [`mmshr()`](https://rootcoder007.github.io/crimlab/reference/mmshr.md)
  : Sentences at, below and above a mandatory minimum
- [`pscred()`](https://rootcoder007.github.io/crimlab/reference/pscred.md)
  : Credit for pre-sentence custody
- [`gologt()`](https://rootcoder007.github.io/crimlab/reference/gologt.md)
  [`print(`*`<gologt>`*`)`](https://rootcoder007.github.io/crimlab/reference/gologt.md)
  : The generalised ordered logit
- [`gocoef()`](https://rootcoder007.github.io/crimlab/reference/gocoef.md)
  : The slopes of a generalised ordered logit by threshold
- [`jdgdsp()`](https://rootcoder007.github.io/crimlab/reference/jdgdsp.md)
  : Disparity between decision-makers assigned cases as if at random
- [`acatlg()`](https://rootcoder007.github.io/crimlab/reference/acatlg.md)
  : The adjacent-category logit model
- [`goprob()`](https://rootcoder007.github.io/crimlab/reference/goprob.md)
  : Predicted probabilities of an ordered outcome at profiles
- [`bayord()`](https://rootcoder007.github.io/crimlab/reference/bayord.md)
  : Bayesian ordinal regression with threshold-varying effects
- [`mnlogt()`](https://rootcoder007.github.io/crimlab/reference/mnlogt.md)
  [`print(`*`<mnlogt>`*`)`](https://rootcoder007.github.io/crimlab/reference/mnlogt.md)
  : Multinomial logit
- [`mlvlgt()`](https://rootcoder007.github.io/crimlab/reference/mlvlgt.md)
  [`print(`*`<mlvlgt>`*`)`](https://rootcoder007.github.io/crimlab/reference/mlvlgt.md)
  [`plot(`*`<mlvlgt>`*`)`](https://rootcoder007.github.io/crimlab/reference/mlvlgt.md)
  : Logistic regression with a random intercept per group
- [`qntreg()`](https://rootcoder007.github.io/crimlab/reference/qntreg.md)
  [`print(`*`<qntreg>`*`)`](https://rootcoder007.github.io/crimlab/reference/qntreg.md)
  [`plot(`*`<qntreg>`*`)`](https://rootcoder007.github.io/crimlab/reference/qntreg.md)
  : Quantile regression
- [`jdgbal()`](https://rootcoder007.github.io/crimlab/reference/jdgbal.md)
  : Balance of cases across leniency groups within cells
- [`cntrct()`](https://rootcoder007.github.io/crimlab/reference/cntrct.md)
  : Contraction of a lenient decision-maker's released set
- [`rernkr()`](https://rootcoder007.github.io/crimlab/reference/rernkr.md)
  : A release rule that reranks everyone, with imputation and a bound
- [`jdgdm()`](https://rootcoder007.github.io/crimlab/reference/jdgdm.md)
  : The predicted decision-maker and a decomposition of the gap
- [`lckbox()`](https://rootcoder007.github.io/crimlab/reference/lckbox.md)
  : A lock-box hold-out by decision-maker and time, and a random split

## Life course and the justice pipeline

Age-crime curves of a mixture of types, the cumulative risk of a first
event by age, and lagged rates between stages; wide panels to
person-period form, criminal careers, and group-based trajectory models
(Poisson, zero-inflated Poisson, logit and censored normal by
[`gbtrj()`](https://rootcoder007.github.io/crimlab/reference/gbtrj.md);
zero-inflated Poisson and multivariate normal by
[`zgll()`](https://rootcoder007.github.io/crimlab/reference/zgll.md) and
[`mvtll()`](https://rootcoder007.github.io/crimlab/reference/mvtll.md)).

- [`agemix()`](https://rootcoder007.github.io/crimlab/reference/agemix.md)
  : The age-crime curve of a mixture of offender types
- [`cumrsk()`](https://rootcoder007.github.io/crimlab/reference/cumrsk.md)
  : Cumulative risk of a first event by age
- [`apcie()`](https://rootcoder007.github.io/crimlab/reference/apcie.md)
  : Age-period-cohort model by the intrinsic estimator
- [`jpipe()`](https://rootcoder007.github.io/crimlab/reference/jpipe.md)
  : Rates between stages of the justice pipeline
- [`zgll()`](https://rootcoder007.github.io/crimlab/reference/zgll.md)
  [`zgem()`](https://rootcoder007.github.io/crimlab/reference/zgll.md) :
  Group-based trajectory model for counts
- [`mvtll()`](https://rootcoder007.github.io/crimlab/reference/mvtll.md)
  [`mvtem()`](https://rootcoder007.github.io/crimlab/reference/mvtll.md)
  : Group-based multivariate trajectories
- [`wdlng()`](https://rootcoder007.github.io/crimlab/reference/wdlng.md)
  : Reshape a wide panel to one row per person and period, and back
- [`crcar()`](https://rootcoder007.github.io/crimlab/reference/crcar.md)
  : Criminal careers from a person-period table
- [`gbtrj()`](https://rootcoder007.github.io/crimlab/reference/gbtrj.md)
  : Group-based trajectory model
- [`dynprb()`](https://rootcoder007.github.io/crimlab/reference/dynprb.md)
  : Dynamic random-effects probit: state dependence against
  heterogeneity

## Segregation and the Mandela Rules

Placements that meet the Mandela Rules’ limits on solitary confinement,
by group and denominator; whether a review due by a set day was held;
the days on which an entitlement was missed; and whether decision makers
decide alike.

- [`mndla()`](https://rootcoder007.github.io/crimlab/reference/mndla.md)
  : Segregation placements under the Mandela Rules
- [`rvwtim()`](https://rootcoder007.github.io/crimlab/reference/rvwtim.md)
  : Was the review held, and in time?
- [`entcmp()`](https://rootcoder007.github.io/crimlab/reference/entcmp.md)
  : Days on which an entitlement was missed
- [`dmvar()`](https://rootcoder007.github.io/crimlab/reference/dmvar.md)
  : Do decision makers decide alike?

## Custody and court flow

Stocks and flows of people held, lengths of stay, Little’s law on a
docket, case flow and outcome mix, life tables of grouped times, and
moves between states.

- [`stkflw()`](https://rootcoder007.github.io/crimlab/reference/stkflw.md)
  : Stock and flow of a population held over time
- [`lostay()`](https://rootcoder007.github.io/crimlab/reference/lostay.md)
  : Lengths of stay: their distribution and its fit
- [`bklog()`](https://rootcoder007.github.io/crimlab/reference/bklog.md)
  : Little's law on a court docket
- [`dktflw()`](https://rootcoder007.github.io/crimlab/reference/dktflw.md)
  : Case flow through a court
- [`lftab()`](https://rootcoder007.github.io/crimlab/reference/lftab.md)
  : Actuarial life table of grouped times
- [`trnmat()`](https://rootcoder007.github.io/crimlab/reference/trnmat.md)
  : Transition matrix between states

## Presets

A published dataset’s columns onto a generic function’s arguments.

- [`clprep()`](https://rootcoder007.github.io/crimlab/reference/clprep.md)
  : Presets: a published dataset's columns onto a generic function's
  arguments
- [`prechk()`](https://rootcoder007.github.io/crimlab/reference/prechk.md)
  : Check a table against a preset before use
- [`synfix()`](https://rootcoder007.github.io/crimlab/reference/synfix.md)
  : Synthetic example data in the shape of published tables

## Learning

The elastic net with cross-validation, logistic regression, random
forests and their stack, the super learner; the learners of the
cross-fitted estimators.

- [`enpath()`](https://rootcoder007.github.io/crimlab/reference/enpath.md)
  : Elastic net by coordinate descent, with cross-validation
- [`lgtreg()`](https://rootcoder007.github.io/crimlab/reference/lgtreg.md)
  : Logistic regression
- [`rfor()`](https://rootcoder007.github.io/crimlab/reference/rfor.md)
  [`predict(`*`<rfor>`*`)`](https://rootcoder007.github.io/crimlab/reference/rfor.md)
  : Random forest for regression and probabilities
- [`suplrn()`](https://rootcoder007.github.io/crimlab/reference/suplrn.md)
  : Stacking: the super learner
- [`cartr()`](https://rootcoder007.github.io/crimlab/reference/cartr.md)
  [`predict(`*`<cartr>`*`)`](https://rootcoder007.github.io/crimlab/reference/cartr.md)
  [`print(`*`<cartr>`*`)`](https://rootcoder007.github.io/crimlab/reference/cartr.md)
  [`plot(`*`<cartr>`*`)`](https://rootcoder007.github.io/crimlab/reference/cartr.md)
  : Classification and regression tree
- [`rfcls()`](https://rootcoder007.github.io/crimlab/reference/rfcls.md)
  [`predict(`*`<rfcls>`*`)`](https://rootcoder007.github.io/crimlab/reference/rfcls.md)
  [`print(`*`<rfcls>`*`)`](https://rootcoder007.github.io/crimlab/reference/rfcls.md)
  [`plot(`*`<rfcls>`*`)`](https://rootcoder007.github.io/crimlab/reference/rfcls.md)
  : Classification forest with bags stratified by class
- [`rfprd()`](https://rootcoder007.github.io/crimlab/reference/rfprd.md)
  [`frmdl()`](https://rootcoder007.github.io/crimlab/reference/rfprd.md)
  : Forecasts from a kept forest, in R and outside it
- [`lrprd()`](https://rootcoder007.github.io/crimlab/reference/lrprd.md)
  [`lrmdl()`](https://rootcoder007.github.io/crimlab/reference/lrprd.md)
  : Forecasts from a kept learner, in R and outside it
- [`predict(`*`<adbm1>`*`)`](https://rootcoder007.github.io/crimlab/reference/sgbst.md)
  [`print(`*`<adbm1>`*`)`](https://rootcoder007.github.io/crimlab/reference/sgbst.md)
  [`sgbst()`](https://rootcoder007.github.io/crimlab/reference/sgbst.md)
  [`predict(`*`<sgbst>`*`)`](https://rootcoder007.github.io/crimlab/reference/sgbst.md)
  [`print(`*`<sgbst>`*`)`](https://rootcoder007.github.io/crimlab/reference/sgbst.md)
  [`plot(`*`<sgbst>`*`)`](https://rootcoder007.github.io/crimlab/reference/sgbst.md)
  : Stochastic gradient boosting of regression trees
- [`svmfit()`](https://rootcoder007.github.io/crimlab/reference/svmfit.md)
  [`predict(`*`<svmfit>`*`)`](https://rootcoder007.github.io/crimlab/reference/svmfit.md)
  [`print(`*`<svmfit>`*`)`](https://rootcoder007.github.io/crimlab/reference/svmfit.md)
  : Support vector machine with the radial kernel
- [`mlpfit()`](https://rootcoder007.github.io/crimlab/reference/mlpfit.md)
  [`predict(`*`<mlpfit>`*`)`](https://rootcoder007.github.io/crimlab/reference/mlpfit.md)
  [`print(`*`<mlpfit>`*`)`](https://rootcoder007.github.io/crimlab/reference/mlpfit.md)
  : Perceptron of one hidden layer
- [`predict(`*`<bartfx>`*`)`](https://rootcoder007.github.io/crimlab/reference/bartfx.md)
  [`bartfx()`](https://rootcoder007.github.io/crimlab/reference/bartfx.md)
  [`print(`*`<bartfx>`*`)`](https://rootcoder007.github.io/crimlab/reference/bartfx.md)
  : Bayesian additive regression trees
- [`lrncmp()`](https://rootcoder007.github.io/crimlab/reference/lrncmp.md)
  [`print(`*`<lrncmp>`*`)`](https://rootcoder007.github.io/crimlab/reference/lrncmp.md)
  : Comparison of learners by held-out cases and nested cross-validation
- [`optbs()`](https://rootcoder007.github.io/crimlab/reference/optbs.md)
  [`print(`*`<optbs>`*`)`](https://rootcoder007.github.io/crimlab/reference/optbs.md)
  : Bootstrap internal validation: optimism-corrected performance
- [`adlas()`](https://rootcoder007.github.io/crimlab/reference/adlas.md)
  [`coef(`*`<adlas>`*`)`](https://rootcoder007.github.io/crimlab/reference/adlas.md)
  [`predict(`*`<adlas>`*`)`](https://rootcoder007.github.io/crimlab/reference/adlas.md)
  [`print(`*`<adlas>`*`)`](https://rootcoder007.github.io/crimlab/reference/adlas.md)
  [`plot(`*`<adlas>`*`)`](https://rootcoder007.github.io/crimlab/reference/adlas.md)
  : Adaptive lasso and lasso with penalty factors
- [`cnfprd()`](https://rootcoder007.github.io/crimlab/reference/cnfprd.md)
  [`print(`*`<cnfprd>`*`)`](https://rootcoder007.github.io/crimlab/reference/cnfprd.md)
  [`plot(`*`<cnfprd>`*`)`](https://rootcoder007.github.io/crimlab/reference/cnfprd.md)
  : Conformal prediction intervals and sets for risk forecasts
- [`dnnfit()`](https://rootcoder007.github.io/crimlab/reference/dnnfit.md)
  [`predict(`*`<dnnfit>`*`)`](https://rootcoder007.github.io/crimlab/reference/dnnfit.md)
  [`print(`*`<dnnfit>`*`)`](https://rootcoder007.github.io/crimlab/reference/dnnfit.md)
  : Feed-forward neural network with several hidden layers
- [`gamfit()`](https://rootcoder007.github.io/crimlab/reference/gamfit.md)
  [`predict(`*`<gamfit>`*`)`](https://rootcoder007.github.io/crimlab/reference/gamfit.md)
  [`print(`*`<gamfit>`*`)`](https://rootcoder007.github.io/crimlab/reference/gamfit.md)
  [`plot(`*`<gamfit>`*`)`](https://rootcoder007.github.io/crimlab/reference/gamfit.md)
  : Generalised additive model with a penalised spline for every column
- [`gaopt()`](https://rootcoder007.github.io/crimlab/reference/gaopt.md)
  [`gasel()`](https://rootcoder007.github.io/crimlab/reference/gaopt.md)
  [`print(`*`<gasel>`*`)`](https://rootcoder007.github.io/crimlab/reference/gaopt.md)
  [`print(`*`<gaopt>`*`)`](https://rootcoder007.github.io/crimlab/reference/gaopt.md)
  : Genetic algorithm: a general maximiser and predictor selection
- [`knnfit()`](https://rootcoder007.github.io/crimlab/reference/knnfit.md)
  [`predict(`*`<knnfit>`*`)`](https://rootcoder007.github.io/crimlab/reference/knnfit.md)
  [`print(`*`<knnfit>`*`)`](https://rootcoder007.github.io/crimlab/reference/knnfit.md)
  : k-nearest-neighbour classification and regression
- [`knnsm()`](https://rootcoder007.github.io/crimlab/reference/knnsm.md)
  [`print(`*`<knnsm>`*`)`](https://rootcoder007.github.io/crimlab/reference/knnsm.md)
  [`plot(`*`<knnsm>`*`)`](https://rootcoder007.github.io/crimlab/reference/knnsm.md)
  : Nearest-neighbour smoother
- [`krrfit()`](https://rootcoder007.github.io/crimlab/reference/krrfit.md)
  [`predict(`*`<krrfit>`*`)`](https://rootcoder007.github.io/crimlab/reference/krrfit.md)
  [`print(`*`<krrfit>`*`)`](https://rootcoder007.github.io/crimlab/reference/krrfit.md)
  : Kernelised regression with radial and ANOVA kernels
- [`ldafit()`](https://rootcoder007.github.io/crimlab/reference/ldafit.md)
  [`predict(`*`<ldafit>`*`)`](https://rootcoder007.github.io/crimlab/reference/ldafit.md)
  [`print(`*`<ldafit>`*`)`](https://rootcoder007.github.io/crimlab/reference/ldafit.md)
  [`plot(`*`<ldafit>`*`)`](https://rootcoder007.github.io/crimlab/reference/ldafit.md)
  : Linear and quadratic discriminant analysis
- [`marsfit()`](https://rootcoder007.github.io/crimlab/reference/marsfit.md)
  [`predict(`*`<marsfit>`*`)`](https://rootcoder007.github.io/crimlab/reference/marsfit.md)
  [`print(`*`<marsfit>`*`)`](https://rootcoder007.github.io/crimlab/reference/marsfit.md)
  : Multivariate adaptive regression splines (MARS)
- [`nbfit()`](https://rootcoder007.github.io/crimlab/reference/nbfit.md)
  [`predict(`*`<nbfit>`*`)`](https://rootcoder007.github.io/crimlab/reference/nbfit.md)
  [`print(`*`<nbfit>`*`)`](https://rootcoder007.github.io/crimlab/reference/nbfit.md)
  : Naive Bayes classifier
- [`qrfor()`](https://rootcoder007.github.io/crimlab/reference/qrfor.md)
  [`predict(`*`<qrfor>`*`)`](https://rootcoder007.github.io/crimlab/reference/qrfor.md)
  [`plot(`*`<qrfor>`*`)`](https://rootcoder007.github.io/crimlab/reference/qrfor.md)
  : Quantile regression forests
- [`rcalib()`](https://rootcoder007.github.io/crimlab/reference/rcalib.md)
  [`predict(`*`<rcalib>`*`)`](https://rootcoder007.github.io/crimlab/reference/rcalib.md)
  [`print(`*`<rcalib>`*`)`](https://rootcoder007.github.io/crimlab/reference/rcalib.md)
  [`plot(`*`<rcalib>`*`)`](https://rootcoder007.github.io/crimlab/reference/rcalib.md)
  : Recalibrate a risk score: logistic (Platt), isotonic or beta
- [`rfimp()`](https://rootcoder007.github.io/crimlab/reference/rfimp.md)
  : Impute missing predictors with a classification forest's proximities
- [`rsfor()`](https://rootcoder007.github.io/crimlab/reference/rsfor.md)
  [`predict(`*`<rsfor>`*`)`](https://rootcoder007.github.io/crimlab/reference/rsfor.md)
  [`print(`*`<rsfor>`*`)`](https://rootcoder007.github.io/crimlab/reference/rsfor.md)
  [`plot(`*`<rsfor>`*`)`](https://rootcoder007.github.io/crimlab/reference/rsfor.md)
  : Random survival forests
- [`rspfit()`](https://rootcoder007.github.io/crimlab/reference/rspfit.md)
  [`print(`*`<rspfit>`*`)`](https://rootcoder007.github.io/crimlab/reference/rspfit.md)
  [`plot(`*`<rspfit>`*`)`](https://rootcoder007.github.io/crimlab/reference/rspfit.md)
  : Regression splines of several predictors
- [`ssinf()`](https://rootcoder007.github.io/crimlab/reference/ssinf.md)
  [`print(`*`<ssinf>`*`)`](https://rootcoder007.github.io/crimlab/reference/ssinf.md)
  : Inference after model selection by sample splitting
- [`svmkr()`](https://rootcoder007.github.io/crimlab/reference/svmkr.md)
  [`predict(`*`<svmkr>`*`)`](https://rootcoder007.github.io/crimlab/reference/svmkr.md)
  [`print(`*`<svmkr>`*`)`](https://rootcoder007.github.io/crimlab/reference/svmkr.md)
  : Support vector machines with a choice of kernel and several classes
- [`svrfit()`](https://rootcoder007.github.io/crimlab/reference/svrfit.md)
  [`predict(`*`<svrfit>`*`)`](https://rootcoder007.github.io/crimlab/reference/svrfit.md)
  [`print(`*`<svrfit>`*`)`](https://rootcoder007.github.io/crimlab/reference/svrfit.md)
  : Support vector regression
- [`tpsreg()`](https://rootcoder007.github.io/crimlab/reference/tpsreg.md)
  [`print(`*`<tpsreg>`*`)`](https://rootcoder007.github.io/crimlab/reference/tpsreg.md)
  [`plot(`*`<tpsreg>`*`)`](https://rootcoder007.github.io/crimlab/reference/tpsreg.md)
  : Thin-plate spline regression surface of two predictors
- [`tvtspl()`](https://rootcoder007.github.io/crimlab/reference/tvtspl.md)
  [`print(`*`<tvtspl>`*`)`](https://rootcoder007.github.io/crimlab/reference/tvtspl.md)
  : Training, evaluation and test sets
- [`xgbst()`](https://rootcoder007.github.io/crimlab/reference/xgbst.md)
  [`predict(`*`<xgbst>`*`)`](https://rootcoder007.github.io/crimlab/reference/xgbst.md)
  [`print(`*`<xgbst>`*`)`](https://rootcoder007.github.io/crimlab/reference/xgbst.md)
  [`plot(`*`<xgbst>`*`)`](https://rootcoder007.github.io/crimlab/reference/xgbst.md)
  : Second-order (XGBoost-style) gradient boosting, two or more classes

## Causal estimates

Double machine learning by cross-fitting, with the learners above;
augmented inverse probability weighting and targeted maximum likelihood
from the same nuisances; weighting, augmented weighting and matching
from given propensity scores; sensitivity to outcomes missing not at
random; Rosenbaum bounds on the sensitivity of a matched comparison.

- [`dmlx()`](https://rootcoder007.github.io/crimlab/reference/dmlx.md) :
  Double machine learning by cross-fitting
- [`ulcate()`](https://rootcoder007.github.io/crimlab/reference/ulcate.md)
  [`print(`*`<ulcate>`*`)`](https://rootcoder007.github.io/crimlab/reference/ulcate.md)
  : The U-learner of conditional average treatment effects
- [`cbatt()`](https://rootcoder007.github.io/crimlab/reference/cbatt.md)
  : Design-based causal effects of a 0/1 treatment
- [`smdbal()`](https://rootcoder007.github.io/crimlab/reference/smdbal.md)
  : Covariate balance and overlap
- [`evlx()`](https://rootcoder007.github.io/crimlab/reference/evlx.md) :
  E-values: how strong an unmeasured confounder must be
- [`rswp()`](https://rootcoder007.github.io/crimlab/reference/rswp.md)
  [`rshl()`](https://rootcoder007.github.io/crimlab/reference/rswp.md) :
  Rosenbaum sensitivity bounds for matched pairs
- [`dagcol()`](https://rootcoder007.github.io/crimlab/reference/dagcol.md)
  [`print(`*`<dagcol>`*`)`](https://rootcoder007.github.io/crimlab/reference/dagcol.md)
  : Colliders of a directed acyclic graph
- [`gensw()`](https://rootcoder007.github.io/crimlab/reference/gensw.md)
  [`print(`*`<gensw>`*`)`](https://rootcoder007.github.io/crimlab/reference/gensw.md)
  : Generalisability weights for a trial
- [`trnsp()`](https://rootcoder007.github.io/crimlab/reference/trnsp.md)
  [`print(`*`<trnsp>`*`)`](https://rootcoder007.github.io/crimlab/reference/trnsp.md)
  : Transport a trial's effect to a target population
- [`rcttml()`](https://rootcoder007.github.io/crimlab/reference/rcttml.md)
  [`print(`*`<rcttml>`*`)`](https://rootcoder007.github.io/crimlab/reference/rcttml.md)
  : Targeted maximum likelihood for a randomised trial
- [`hjkipw()`](https://rootcoder007.github.io/crimlab/reference/hjkipw.md)
  : Horvitz-Thompson and Hajek weighting estimators side by side
- [`aipwx()`](https://rootcoder007.github.io/crimlab/reference/aipwx.md)
  : Augmented inverse probability weighting without cross-fitting
- [`psmtch()`](https://rootcoder007.github.io/crimlab/reference/psmtch.md)
  : Propensity-score matching with replacement
- [`mnarsn()`](https://rootcoder007.github.io/crimlab/reference/mnarsn.md)
  : Sensitivity of a mean to outcomes missing not at random
- [`polval()`](https://rootcoder007.github.io/crimlab/reference/polval.md)
  [`print(`*`<polval>`*`)`](https://rootcoder007.github.io/crimlab/reference/polval.md)
  : Value of a treatment policy
- [`poltr()`](https://rootcoder007.github.io/crimlab/reference/poltr.md)
  [`predict(`*`<poltr>`*`)`](https://rootcoder007.github.io/crimlab/reference/poltr.md)
  [`print(`*`<poltr>`*`)`](https://rootcoder007.github.io/crimlab/reference/poltr.md)
  : Policy tree
- [`cstcrv()`](https://rootcoder007.github.io/crimlab/reference/cstcrv.md)
  [`print(`*`<cstcrv>`*`)`](https://rootcoder007.github.io/crimlab/reference/cstcrv.md)
  [`plot(`*`<cstcrv>`*`)`](https://rootcoder007.github.io/crimlab/reference/cstcrv.md)
  : Budget and cost curves of a treatment rule
- [`ratetc()`](https://rootcoder007.github.io/crimlab/reference/ratetc.md)
  [`print(`*`<ratetc>`*`)`](https://rootcoder007.github.io/crimlab/reference/ratetc.md)
  [`plot(`*`<ratetc>`*`)`](https://rootcoder007.github.io/crimlab/reference/ratetc.md)
  : Rank-weighted average treatment effects: TOC, AUTOC and Qini
- [`cateq()`](https://rootcoder007.github.io/crimlab/reference/cateq.md)
  [`print(`*`<cateq>`*`)`](https://rootcoder007.github.io/crimlab/reference/cateq.md)
  [`plot(`*`<cateq>`*`)`](https://rootcoder007.github.io/crimlab/reference/cateq.md)
  : Average treatment effects by ranked predicted effect
- [`catcal()`](https://rootcoder007.github.io/crimlab/reference/catcal.md)
  [`print(`*`<catcal>`*`)`](https://rootcoder007.github.io/crimlab/reference/catcal.md)
  : Calibration test of predicted treatment effects
- [`blproj()`](https://rootcoder007.github.io/crimlab/reference/blproj.md)
  [`print(`*`<blproj>`*`)`](https://rootcoder007.github.io/crimlab/reference/blproj.md)
  : Best linear projection of the conditional average treatment effect
- [`cfrst()`](https://rootcoder007.github.io/crimlab/reference/cfrst.md)
  [`print(`*`<cfrst>`*`)`](https://rootcoder007.github.io/crimlab/reference/cfrst.md)
  : Causal forest with cross-fitted effects
- [`ctrhon()`](https://rootcoder007.github.io/crimlab/reference/ctrhon.md)
  [`predict(`*`<ctrhon>`*`)`](https://rootcoder007.github.io/crimlab/reference/ctrhon.md)
  [`print(`*`<ctrhon>`*`)`](https://rootcoder007.github.io/crimlab/reference/ctrhon.md)
  : Honest causal tree
- [`ebwt()`](https://rootcoder007.github.io/crimlab/reference/ebwt.md) :
  Entropy balancing weights
- [`evfac()`](https://rootcoder007.github.io/crimlab/reference/evfac.md)
  : Evidence factors: combine independent tests, with partial-rank
  factors
- [`gform()`](https://rootcoder007.github.io/crimlab/reference/gform.md)
  : Parametric g-formula and g-estimation for a point treatment

## Indigenous health and wellbeing

First Nations, Metis and Inuit health, mental health and wellbeing from
Statistics Canada’s published tables, read as published and compared
distinction by distinction, the frameworks for wellness put to work on
them, the 2021 Census Indigenous Population Profile, and the Truth and
Reconciliation Commission’s Calls to Action.

- [`sctidy()`](https://rootcoder007.github.io/crimlab/reference/sctidy.md)
  : Read a Statistics Canada table as published
- [`scests()`](https://rootcoder007.github.io/crimlab/reference/scests.md)
  : The estimates of a Statistics Canada table, with their confidence
  limits
- [`qltyrcd()`](https://rootcoder007.github.io/crimlab/reference/qltyrcd.md)
  : Recode another agency's quality flags to the package's
- [`limfrom()`](https://rootcoder007.github.io/crimlab/reference/limfrom.md)
  : Confidence limits from a standard error, a coefficient of variation
  or a margin of error
- [`indgap()`](https://rootcoder007.github.io/crimlab/reference/indgap.md)
  : Compare published group estimates with a reference group
- [`ordcmp()`](https://rootcoder007.github.io/crimlab/reference/ordcmp.md)
  : Compare rated scales (perceived mental health, life satisfaction)
  between groups
- [`stdprev()`](https://rootcoder007.github.io/crimlab/reference/stdprev.md)
  : Age-standardise survey percentages
- [`welprof()`](https://rootcoder007.github.io/crimlab/reference/welprof.md)
  : Wellness beside distress: a strengths-first profile of published
  indicators
- [`dualcont()`](https://rootcoder007.github.io/crimlab/reference/dualcont.md)
  : Wellness and distress as two continua
- [`holbal()`](https://rootcoder007.github.io/crimlab/reference/holbal.md)
  : Holistic balance: how evenly wellness is held across the domains of
  a whole person
- [`mhcont()`](https://rootcoder007.github.io/crimlab/reference/mhcont.md)
  : The four directions of the First Nations Mental Wellness Continuum,
  from published indicators
- [`healchg()`](https://rootcoder007.github.io/crimlab/reference/healchg.md)
  : Healing as a process: change in published indicators between two
  periods
- [`connassoc()`](https://rootcoder007.github.io/crimlab/reference/connassoc.md)
  : Connection across places: does one indicator rise where another
  does?
- [`commidx()`](https://rootcoder007.github.io/crimlab/reference/commidx.md)
  : A community-weighted index of protective and risk factors
- [`frmaud()`](https://rootcoder007.github.io/crimlab/reference/frmaud.md)
  : How deficit-framed is a set of results?
- [`cwbscr()`](https://rootcoder007.github.io/crimlab/reference/cwbscr.md)
  : The Community Well-Being index of a community
- [`genexpo()`](https://rootcoder007.github.io/crimlab/reference/genexpo.md)
  : Generations of residential school attendance in a family
- [`exptrnd()`](https://rootcoder007.github.io/crimlab/reference/exptrnd.md)
  : The Cochran-Armitage trend test and odds ratios across ordered
  levels
- [`cnsprof()`](https://rootcoder007.github.io/crimlab/reference/cnsprof.md)
  : Read the 2021 Census Indigenous Population Profile
- [`profshr()`](https://rootcoder007.github.io/crimlab/reference/profshr.md)
  : The share of a population with a characteristic, from the census
  profile
- [`cnsstd()`](https://rootcoder007.github.io/crimlab/reference/cnsstd.md)
  : An Indigenous standard population from the census
- [`cnscwb()`](https://rootcoder007.github.io/crimlab/reference/cnscwb.md)
  : A Community Well-Being score from the census profile
- [`trcind()`](https://rootcoder007.github.io/crimlab/reference/trcind.md)
  : The indicators of Calls to Action 19 and 55, and the tables that
  measure them
- [`trchlthgap()`](https://rootcoder007.github.io/crimlab/reference/trchlthgap.md)
  : The Call to Action 19 health gaps, in one place
- [`trccmpl()`](https://rootcoder007.github.io/crimlab/reference/trccmpl.md)
  : Calls to Action completed, year by year
- [`trcprog()`](https://rootcoder007.github.io/crimlab/reference/trcprog.md)
  : How fast the Calls to Action are being completed

## Experiments

Randomisation tests and their intervals, Latin squares, two-level
factorials, blinding indices, covariate adjustment of a trial,
randomisation lists, permutation tests within blocks, power by formula
and by simulation, falsification with negative-control outcomes, the
recovery of planted effects and the specification curve.

- [`rndalc()`](https://rootcoder007.github.io/crimlab/reference/rndalc.md)
  [`print(`*`<rndalc>`*`)`](https://rootcoder007.github.io/crimlab/reference/rndalc.md)
  : Randomisation lists for a trial
- [`blkprm()`](https://rootcoder007.github.io/crimlab/reference/blkprm.md)
  [`print(`*`<blkprm>`*`)`](https://rootcoder007.github.io/crimlab/reference/blkprm.md)
  : Permutation test within blocks
- [`pwranv()`](https://rootcoder007.github.io/crimlab/reference/pwranv.md)
  : Power of the one-way analysis of variance
- [`pwrsim()`](https://rootcoder007.github.io/crimlab/reference/pwrsim.md)
  [`print(`*`<pwrsim>`*`)`](https://rootcoder007.github.io/crimlab/reference/pwrsim.md)
  : Power by simulation
- [`falsctl()`](https://rootcoder007.github.io/crimlab/reference/falsctl.md)
  [`print(`*`<falsctl>`*`)`](https://rootcoder007.github.io/crimlab/reference/falsctl.md)
  : Falsification with negative-control outcomes
- [`plntfx()`](https://rootcoder007.github.io/crimlab/reference/plntfx.md)
  [`print(`*`<plntfx>`*`)`](https://rootcoder007.github.io/crimlab/reference/plntfx.md)
  : Does the analysis recover a planted effect?
- [`specrv()`](https://rootcoder007.github.io/crimlab/reference/specrv.md)
  [`print(`*`<specrv>`*`)`](https://rootcoder007.github.io/crimlab/reference/specrv.md)
  : Specification curve
- [`rndtst()`](https://rootcoder007.github.io/crimlab/reference/rndtst.md)
  : Randomisation test and interval for two arms
- [`ltnsq()`](https://rootcoder007.github.io/crimlab/reference/ltnsq.md)
  : Latin and Graeco-Latin squares
- [`fct2k()`](https://rootcoder007.github.io/crimlab/reference/fct2k.md)
  : Two-level factorial designs and their effects
- [`blndix()`](https://rootcoder007.github.io/crimlab/reference/blndix.md)
  : Blinding indices of a blinded trial
- [`rctanc()`](https://rootcoder007.github.io/crimlab/reference/rctanc.md)
  : Covariate-adjusted effect of a randomised trial

## Policy evaluation

Difference in differences with fixed effects, event studies, staggered
adoption, synthetic controls and synthetic difference in differences.

- [`polex()`](https://rootcoder007.github.io/crimlab/reference/polex.md)
  : A simulated policy panel for the examples
- [`didfe()`](https://rootcoder007.github.io/crimlab/reference/didfe.md)
  : Difference in differences with two-way fixed effects
- [`evtst()`](https://rootcoder007.github.io/crimlab/reference/evtst.md)
  : An event study: the effect period by period around adoption
- [`stgdid()`](https://rootcoder007.github.io/crimlab/reference/stgdid.md)
  : Effects of a policy adopted at different times
- [`synthc()`](https://rootcoder007.github.io/crimlab/reference/synthc.md)
  : Synthetic control for one treated unit
- [`sdidx()`](https://rootcoder007.github.io/crimlab/reference/sdidx.md)
  : Synthetic difference in differences
- [`wcbx()`](https://rootcoder007.github.io/crimlab/reference/wcbx.md) :
  Inference for a difference in differences with few clusters
- [`wystep()`](https://rootcoder007.github.io/crimlab/reference/wystep.md)
  : Westfall-Young stepdown p-values
- [`mcnnm()`](https://rootcoder007.github.io/crimlab/reference/mcnnm.md)
  [`print(`*`<mcnnm>`*`)`](https://rootcoder007.github.io/crimlab/reference/mcnnm.md)
  : Matrix completion with a nuclear-norm penalty for panel data

## Time, contagion and operations

Self-exciting processes, trends and change points in series, recurrence,
hot-spot dynamics and patrol queues; aoristic weights of events known
only within an interval; the Kalman filter and smoother of a local level
or trend, and spline regression.

- [`hwkfit()`](https://rootcoder007.github.io/crimlab/reference/hwkfit.md)
  : Hawkes process: self-exciting event times
- [`hwkres()`](https://rootcoder007.github.io/crimlab/reference/hwkres.md)
  : Hawkes process: time-rescaling residuals
- [`hwksim()`](https://rootcoder007.github.io/crimlab/reference/hwksim.md)
  : Hawkes process: simulation
- [`trndrr()`](https://rootcoder007.github.io/crimlab/reference/trndrr.md)
  : Trend in a series: rate ratio, Mann-Kendall and Theil-Sen
- [`stpcp()`](https://rootcoder007.github.io/crimlab/reference/stpcp.md)
  : Change point: a step in a series and Pettitt's test
- [`cusrv()`](https://rootcoder007.github.io/crimlab/reference/cusrv.md)
  : CUSUM surveillance of counts
- [`xcser()`](https://rootcoder007.github.io/crimlab/reference/xcser.md)
  : Correlation of two series, at lags
- [`kmrec()`](https://rootcoder007.github.io/crimlab/reference/kmrec.md)
  : Kaplan-Meier survival and recurrence
- [`spcure()`](https://rootcoder007.github.io/crimlab/reference/spcure.md)
  : Split-population (cure) model of recidivism
- [`hypq()`](https://rootcoder007.github.io/crimlab/reference/hypq.md) :
  Hypercube queue of patrol units
- [`sqrtlw()`](https://rootcoder007.github.io/crimlab/reference/sqrtlw.md)
  : Square-root law of response distance
- [`sdbsim()`](https://rootcoder007.github.io/crimlab/reference/sdbsim.md)
  : Hot-spot dynamics: the Short-D'Orsogna-Brantingham model
- [`sdbthr()`](https://rootcoder007.github.io/crimlab/reference/sdbthr.md)
  : Hot-spot threshold of the Short-D'Orsogna-Brantingham model
- [`etasf()`](https://rootcoder007.github.io/crimlab/reference/etasf.md)
  : ETAS: a self-exciting process with marks and the Omori law
- [`mvhwk()`](https://rootcoder007.github.io/crimlab/reference/mvhwk.md)
  : Multivariate Hawkes process: types that excite each other
- [`sthwk()`](https://rootcoder007.github.io/crimlab/reference/sthwk.md)
  : Space-time Hawkes process
- [`aorwt()`](https://rootcoder007.github.io/crimlab/reference/aorwt.md)
  : Aoristic weights
- [`kalfl()`](https://rootcoder007.github.io/crimlab/reference/kalfl.md)
  : Kalman filter and smoother of a local level or local linear trend
- [`splfit()`](https://rootcoder007.github.io/crimlab/reference/splfit.md)
  : Spline regression: natural cubic, penalised B- or smoothing spline
- [`coxphr()`](https://rootcoder007.github.io/crimlab/reference/coxphr.md)
  : Cox proportional-hazards regression
- [`cmprk()`](https://rootcoder007.github.io/crimlab/reference/cmprk.md)
  [`plot(`*`<cmprk>`*`)`](https://rootcoder007.github.io/crimlab/reference/cmprk.md)
  : Competing risks: cumulative incidence and Gray's test
- [`itsreg()`](https://rootcoder007.github.io/crimlab/reference/itsreg.md)
  [`plot(`*`<itsreg>`*`)`](https://rootcoder007.github.io/crimlab/reference/itsreg.md)
  : Interrupted time series: segmented regression
- [`sndcmp()`](https://rootcoder007.github.io/crimlab/reference/sndcmp.md)
  [`plot(`*`<sndcmp>`*`)`](https://rootcoder007.github.io/crimlab/reference/sndcmp.md)
  : Seasonal decomposition: classical and STL
- [`crstn()`](https://rootcoder007.github.io/crimlab/reference/crstn.md)
  : Intermittent-demand forecasts: Croston, SBA and TSB
- [`ediv()`](https://rootcoder007.github.io/crimlab/reference/ediv.md)
  [`plot(`*`<ediv>`*`)`](https://rootcoder007.github.io/crimlab/reference/ediv.md)
  : Multiple change points in distribution by energy statistics
- [`etsfit()`](https://rootcoder007.github.io/crimlab/reference/etsfit.md)
  [`plot(`*`<etsfit>`*`)`](https://rootcoder007.github.io/crimlab/reference/etsfit.md)
  : Exponential smoothing state-space models with automatic selection
- [`cpelt()`](https://rootcoder007.github.io/crimlab/reference/cpelt.md)
  [`plot(`*`<cpelt>`*`)`](https://rootcoder007.github.io/crimlab/reference/cpelt.md)
  : Multiple changes in mean by PELT
- [`tfarim()`](https://rootcoder007.github.io/crimlab/reference/tfarim.md)
  [`plot(`*`<tfarim>`*`)`](https://rootcoder007.github.io/crimlab/reference/tfarim.md)
  : Transfer-function and intervention ARIMA models

## Deterrence

Offending under the certainty and severity of sanction, what a design
identifies, the inspection game and its phases, and the collider bias of
arrest data.

- [`detrsp()`](https://rootcoder007.github.io/crimlab/reference/detrsp.md)
  : Offending chosen under certainty and severity of sanction
- [`dtrid()`](https://rootcoder007.github.io/crimlab/reference/dtrid.md)
  : Which deterrence effects a design identifies
- [`inspg()`](https://rootcoder007.github.io/crimlab/reference/inspg.md)
  : The criminal, citizen and inspector game
- [`insphs()`](https://rootcoder007.github.io/crimlab/reference/insphs.md)
  : Phase diagram of the inspection game
- [`colarr()`](https://rootcoder007.github.io/crimlab/reference/colarr.md)
  : Collider bias of arrest data

## Surveys

Design-based means, totals, proportions, ratios and variances by domain
from stratified, clustered and weighted samples; the same from replicate
weights (bootstrap, mean bootstrap, BRR, Fay, jackknife); regression and
directly standardised rates with design-based errors; attrition weights
and worst-case bounds for a panel; intervals for a proportion that hold
near 0 and 1; the release quality of an estimate; sample allocation and
drawing (stratified, clustered); and the National Crime Victimization
Survey (files joined, rates, totals, prevalence and incidents,
percentages, tests of differences, generalised variance functions and
plots).

- [`svymx()`](https://rootcoder007.github.io/crimlab/reference/svymx.md)
  : Design-based estimates from a complex survey
- [`svypci()`](https://rootcoder007.github.io/crimlab/reference/svypci.md)
  : Confidence interval of a survey proportion
- [`svyqual()`](https://rootcoder007.github.io/crimlab/reference/svyqual.md)
  : Release quality of a survey estimate
- [`rscchi()`](https://rootcoder007.github.io/crimlab/reference/rscchi.md)
  [`print(`*`<rscchi>`*`)`](https://rootcoder007.github.io/crimlab/reference/rscchi.md)
  : Rao-Scott chi-square test for a survey table
- [`strsmp()`](https://rootcoder007.github.io/crimlab/reference/strsmp.md)
  : Stratified random sample: allocation and draw
- [`clssmp()`](https://rootcoder007.github.io/crimlab/reference/clssmp.md)
  : Cluster and two-stage sample, with its design effect
- [`ncvjn()`](https://rootcoder007.github.io/crimlab/reference/ncvjn.md)
  : Join the household, person and incident files of the NCVS
- [`ncvrt()`](https://rootcoder007.github.io/crimlab/reference/ncvrt.md)
  : Victimisation rates and totals from the NCVS, the way BJS computes
  them
- [`ncvpc()`](https://rootcoder007.github.io/crimlab/reference/ncvpc.md)
  : Percentages of NCVS victimisations with a characteristic
- [`ncvdf()`](https://rootcoder007.github.io/crimlab/reference/ncvdf.md)
  : Test of the difference between two NCVS estimates
- [`ncvgvf()`](https://rootcoder007.github.io/crimlab/reference/ncvgvf.md)
  : NCVS standard errors from generalised variance functions
- [`ncvst()`](https://rootcoder007.github.io/crimlab/reference/ncvst.md)
  : NCVS estimates for states and other areas, with BJS's evaluation
  criteria
- [`ncvplt()`](https://rootcoder007.github.io/crimlab/reference/ncvplt.md)
  : Plots of NCVS estimates: trends and comparisons of methods
- [`svyrep()`](https://rootcoder007.github.io/crimlab/reference/svyrep.md)
  : Survey estimates and variances from replicate weights
- [`svyglr()`](https://rootcoder007.github.io/crimlab/reference/svyglr.md)
  : Regression with design-based standard errors
- [`svystd()`](https://rootcoder007.github.io/crimlab/reference/svystd.md)
  : Directly standardised rates from a survey
- [`panatt()`](https://rootcoder007.github.io/crimlab/reference/panatt.md)
  : Panel attrition: response model, weights and worst-case bounds
- [`ppssmp()`](https://rootcoder007.github.io/crimlab/reference/ppssmp.md)
  : Probability-proportional-to-size, balanced and spread samples
- [`svyrat()`](https://rootcoder007.github.io/crimlab/reference/svyrat.md)
  : Ratio and regression estimators, one- and two-phase
- [`print(`*`<svyrat>`*`)`](https://rootcoder007.github.io/crimlab/reference/svyratmth.md)
  [`plot(`*`<svyrat>`*`)`](https://rootcoder007.github.io/crimlab/reference/svyratmth.md)
  : Print and plot a ratio or regression estimate

## Proofs

- [`proof()`](https://rootcoder007.github.io/crimlab/reference/proof.md)
  : Machine-checked proofs behind the package

## Package

- [`crimlab`](https://rootcoder007.github.io/crimlab/reference/crimlab-package.md)
  [`crimlab-package`](https://rootcoder007.github.io/crimlab/reference/crimlab-package.md)
  : crimlab: Statistical Toolkit for Criminology and Sociolegal Research
- [`updchk()`](https://rootcoder007.github.io/crimlab/reference/updchk.md)
  : Ask whether a newer release exists
- [`hwpwr()`](https://rootcoder007.github.io/crimlab/reference/hwpwr.md)
  : Power and energy of the machine's devices

## Spatial crime analysis

Near repeats, kernel surfaces, DBSCAN and hot-spot persistence, the
space-time scan, global and bivariate Moran, spatial regression and its
effects, point patterns and segregation, points in polygons, areal and
boundary crosswalks, synthetic exposure from a survey, buffer designs
and the risk terrain model.

- [`knxnr()`](https://rootcoder007.github.io/crimlab/reference/knxnr.md)
  : Knox test of near repeats
- [`kdsurf()`](https://rootcoder007.github.io/crimlab/reference/kdsurf.md)
  : Kernel intensity surface of incidents
- [`dbscn()`](https://rootcoder007.github.io/crimlab/reference/dbscn.md)
  : DBSCAN clusters of incidents
- [`hsper()`](https://rootcoder007.github.io/crimlab/reference/hsper.md)
  : Hot spots and how long they last
- [`ebshr()`](https://rootcoder007.github.io/crimlab/reference/ebshr.md)
  : Empirical-Bayes shrinkage of hot-spot counts
- [`kscan()`](https://rootcoder007.github.io/crimlab/reference/kscan.md)
  : Space-time scan statistic of incidents
- [`gmoran()`](https://rootcoder007.github.io/crimlab/reference/gmoran.md)
  : Global Moran's I with its inference
- [`bvmor()`](https://rootcoder007.github.io/crimlab/reference/bvmor.md)
  : Bivariate Moran's I
- [`sarml()`](https://rootcoder007.github.io/crimlab/reference/sarml.md)
  : Spatial regression: lag, error and combined models
- [`spill()`](https://rootcoder007.github.io/crimlab/reference/spill.md)
  : Direct, indirect and total effects of a spatial lag model
- [`crossk()`](https://rootcoder007.github.io/crimlab/reference/crossk.md)
  : Cross-type K function and the segregation test
- [`qdrtst()`](https://rootcoder007.github.io/crimlab/reference/qdrtst.md)
  : Quadrat count test
- [`morsta()`](https://rootcoder007.github.io/crimlab/reference/morsta.md)
  : Morisita's index of dispersion
- [`dissix()`](https://rootcoder007.github.io/crimlab/reference/dissix.md)
  : Indices of residential segregation
- [`pinpl()`](https://rootcoder007.github.io/crimlab/reference/pinpl.md)
  : Points in polygons, and the population the units cover
- [`arwt()`](https://rootcoder007.github.io/crimlab/reference/arwt.md) :
  Crosswalk of counts between two sets of areal units
- [`bndxw()`](https://rootcoder007.github.io/crimlab/reference/bndxw.md)
  : Crosswalk between boundary versions
- [`synexp()`](https://rootcoder007.github.io/crimlab/reference/synexp.md)
  : Synthetic exposure of areas from a survey
- [`bufas()`](https://rootcoder007.github.io/crimlab/reference/bufas.md)
  : Treated, comparison and excluded places around sites
- [`wdqx()`](https://rootcoder007.github.io/crimlab/reference/wdqx.md) :
  Weighted displacement quotient: did crime move next door?
- [`prohs()`](https://rootcoder007.github.io/crimlab/reference/prohs.md)
  : Prospective hot-spotting: where the next burglaries are likely
- [`lnkpr()`](https://rootcoder007.github.io/crimlab/reference/lnkpr.md)
  : Crime linkage: which crimes belong to one series
- [`hsacc()`](https://rootcoder007.github.io/crimlab/reference/hsacc.md)
  : Accuracy of a hot-spot map
- [`rtmfit()`](https://rootcoder007.github.io/crimlab/reference/rtmfit.md)
  : Risk terrain model
- [`chomap()`](https://rootcoder007.github.io/crimlab/reference/chomap.md)
  : Choropleth maps in base graphics
- [`smmap()`](https://rootcoder007.github.io/crimlab/reference/smmap.md)
  : Small multiples of a choropleth map by period
- [`ptmap()`](https://rootcoder007.github.io/crimlab/reference/ptmap.md)
  [`plot(`*`<dbscn>`*`)`](https://rootcoder007.github.io/crimlab/reference/ptmap.md)
  : Point maps, with clusters
- [`prpmap()`](https://rootcoder007.github.io/crimlab/reference/prpmap.md)
  : Proportional symbol maps
- [`eofst()`](https://rootcoder007.github.io/crimlab/reference/eofst.md)
  [`print(`*`<eofst>`*`)`](https://rootcoder007.github.io/crimlab/reference/eofst.md)
  : Empirical orthogonal functions of a space-time matrix
- [`tpsurf()`](https://rootcoder007.github.io/crimlab/reference/tpsurf.md)
  [`print(`*`<tpsurf>`*`)`](https://rootcoder007.github.io/crimlab/reference/tpsurf.md)
  [`plot(`*`<tpsurf>`*`)`](https://rootcoder007.github.io/crimlab/reference/tpsurf.md)
  : Thin-plate spline surface
- [`locqt()`](https://rootcoder007.github.io/crimlab/reference/locqt.md)
  [`plot(`*`<locqt>`*`)`](https://rootcoder007.github.io/crimlab/reference/locqt.md)
  : Location quotient
- [`snapln()`](https://rootcoder007.github.io/crimlab/reference/snapln.md)
  : Snap points to street segments and count them per segment
- [`clgt()`](https://rootcoder007.github.io/crimlab/reference/clgt.md) :
  Conditional logit of crime location choice
- [`grvty()`](https://rootcoder007.github.io/crimlab/reference/grvty.md)
  [`plot(`*`<grvty>`*`)`](https://rootcoder007.github.io/crimlab/reference/grvty.md)
  : Gravity model of crime trip distribution
- [`kdsurf2()`](https://rootcoder007.github.io/crimlab/reference/kdsurf2.md)
  [`plot(`*`<kdsurf2>`*`)`](https://rootcoder007.github.io/crimlab/reference/kdsurf2.md)
  : Dual kernel density: ratio, log ratio, difference or sum of two
  surfaces
- [`lnnidx()`](https://rootcoder007.github.io/crimlab/reference/lnnidx.md)
  [`plot(`*`<lnnidx>`*`)`](https://rootcoder007.github.io/crimlab/reference/lnnidx.md)
  : Linear nearest-neighbour index along a street network
- [`mgwreg()`](https://rootcoder007.github.io/crimlab/reference/mgwreg.md)
  [`plot(`*`<mgwreg>`*`)`](https://rootcoder007.github.io/crimlab/reference/mgwreg.md)
  : Multiscale geographically weighted regression
- [`spcorr()`](https://rootcoder007.github.io/crimlab/reference/spcorr.md)
  [`plot(`*`<spcorr>`*`)`](https://rootcoder007.github.io/crimlab/reference/spcorr.md)
  : Moran, Geary and Getis-Ord correlograms by distance band

## Search and rescue

Koopman’s search theory as search and rescue planning uses it - lateral
range curves and sweep width, the probability of detection from coverage
and of parallel sweeps with navigation error, the probability of success
with Bayesian updating, datum probability maps, the optimal allocation
of effort, Frost’s optimal search squares and the figures of his book.

- [`ltrlrng()`](https://rootcoder007.github.io/crimlab/reference/ltrlrng.md)
  [`swpwdth()`](https://rootcoder007.github.io/crimlab/reference/ltrlrng.md)
  [`srchpod()`](https://rootcoder007.github.io/crimlab/reference/ltrlrng.md)
  [`pswppod()`](https://rootcoder007.github.io/crimlab/reference/ltrlrng.md)
  [`srchscs()`](https://rootcoder007.github.io/crimlab/reference/ltrlrng.md)
  [`datumpmap()`](https://rootcoder007.github.io/crimlab/reference/ltrlrng.md)
  [`optcrcsrch()`](https://rootcoder007.github.io/crimlab/reference/ltrlrng.md)
  [`opteffort()`](https://rootcoder007.github.io/crimlab/reference/ltrlrng.md)
  [`print(`*`<ltrlrng>`*`)`](https://rootcoder007.github.io/crimlab/reference/ltrlrng.md)
  [`print(`*`<srchpod>`*`)`](https://rootcoder007.github.io/crimlab/reference/ltrlrng.md)
  [`print(`*`<srchscs>`*`)`](https://rootcoder007.github.io/crimlab/reference/ltrlrng.md)
  [`print(`*`<datumpmap>`*`)`](https://rootcoder007.github.io/crimlab/reference/ltrlrng.md)
  [`print(`*`<optcrcsrch>`*`)`](https://rootcoder007.github.io/crimlab/reference/ltrlrng.md)
  [`print(`*`<opteffort>`*`)`](https://rootcoder007.github.io/crimlab/reference/ltrlrng.md)
  : Search theory for search and rescue planning
- [`optsqr()`](https://rootcoder007.github.io/crimlab/reference/optsqr.md)
  [`print(`*`<optsqr>`*`)`](https://rootcoder007.github.io/crimlab/reference/optsqr.md)
  : The optimal search square for a circular normal datum
- [`srchfig()`](https://rootcoder007.github.io/crimlab/reference/srchfig.md)
  : The figures of The Theory of Search

## Air pollution

Environmental criminology in its two senses. Pollution as harm and
offence (green criminology) - who bears the exposure from an emitting
site and the burden it causes, by area and by income; and the
environment as a driver of offending and victimisation, where exposure
series are joined to crime counts by place and day. Dispersion models
(Pasquill-Gifford sigmas, Briggs plume rise, the Gaussian plume and
puff, a grid and a particle model), the concentration-response functions
of PM2.5 and NO2, the attributable fraction, deaths avoided, the burden
by area and the concentration index of exposure by income.

- [`pgsig()`](https://rootcoder007.github.io/crimlab/reference/pgsig.md)
  [`briggs()`](https://rootcoder007.github.io/crimlab/reference/pgsig.md)
  [`gplume()`](https://rootcoder007.github.io/crimlab/reference/pgsig.md)
  [`gspuff()`](https://rootcoder007.github.io/crimlab/reference/pgsig.md)
  [`advdif2d()`](https://rootcoder007.github.io/crimlab/reference/pgsig.md)
  [`lagrprt()`](https://rootcoder007.github.io/crimlab/reference/pgsig.md)
  [`print(`*`<advdif2d>`*`)`](https://rootcoder007.github.io/crimlab/reference/pgsig.md)
  [`print(`*`<lagrprt>`*`)`](https://rootcoder007.github.io/crimlab/reference/pgsig.md)
  : Atmospheric dispersion: sigmas, plume rise, plume, puff, grid and
  particles
- [`plmfld()`](https://rootcoder007.github.io/crimlab/reference/plmfld.md)
  [`print(`*`<plmfld>`*`)`](https://rootcoder007.github.io/crimlab/reference/plmfld.md)
  : A Gaussian-plume concentration field on a grid
- [`crfpm25()`](https://rootcoder007.github.io/crimlab/reference/crfpm25.md)
  [`crfno2()`](https://rootcoder007.github.io/crimlab/reference/crfpm25.md)
  [`print(`*`<crf>`*`)`](https://rootcoder007.github.io/crimlab/reference/crfpm25.md)
  : Concentration-response functions for PM2.5 and NO2
- [`attrfrac()`](https://rootcoder007.github.io/crimlab/reference/attrfrac.md)
  [`print(`*`<attrfrac>`*`)`](https://rootcoder007.github.io/crimlab/reference/attrfrac.md)
  : Population attributable fraction
- [`mortdisp()`](https://rootcoder007.github.io/crimlab/reference/mortdisp.md)
  : Deaths avoided under a counterfactual exposure reduction
- [`polbrdn()`](https://rootcoder007.github.io/crimlab/reference/polbrdn.md)
  [`print(`*`<polbrdn>`*`)`](https://rootcoder007.github.io/crimlab/reference/polbrdn.md)
  : End-to-end pollution burden
- [`polbrdarea()`](https://rootcoder007.github.io/crimlab/reference/polbrdarea.md)
  [`print(`*`<polbrdarea>`*`)`](https://rootcoder007.github.io/crimlab/reference/polbrdarea.md)
  : Per-area pollution burden
- [`expconcidx()`](https://rootcoder007.github.io/crimlab/reference/expconcidx.md)
  [`print(`*`<expconcidx>`*`)`](https://rootcoder007.github.io/crimlab/reference/expconcidx.md)
  : Concentration index of exposure by income
- [`exprspplr()`](https://rootcoder007.github.io/crimlab/reference/exprspplr.md)
  [`print(`*`<exprspplr>`*`)`](https://rootcoder007.github.io/crimlab/reference/exprspplr.md)
  : Exposure-response estimate with a bootstrap sensitivity interval
- [`vrfpol()`](https://rootcoder007.github.io/crimlab/reference/vrfpol.md)
  [`polrpttxt()`](https://rootcoder007.github.io/crimlab/reference/vrfpol.md)
  [`print(`*`<vrfpol>`*`)`](https://rootcoder007.github.io/crimlab/reference/vrfpol.md)
  : Run the pollution-to-health pipeline and report it

## Exposure and crime

Environmental criminology asks how the places and conditions in which
people live and move shape offending and victimisation. These functions
estimate the effect of a daily exposure such as air pollution on counts
by place and day, with fixed effects, wind and inversion instruments, an
irrelevant-day placebo and the upwind and downwind design, after Bondy,
Roth and Sager (2020, Crime is in the air, Journal of the Association of
Environmental and Resource Economists 7(3), <doi:10.1086/707127>) and
Herrnstadt, Heyes, Muehlegger and Saberian (2019, Air pollution as a
cause of violent crime; 2021, Air pollution and criminal activity,
American Economic Journal - Applied Economics 13(4),
<doi:10.1257/app.20190091>).

- [`ppmlfe()`](https://rootcoder007.github.io/crimlab/reference/ppmlfe.md)
  [`print(`*`<ppmlfe>`*`)`](https://rootcoder007.github.io/crimlab/reference/ppmlfe.md)
  [`summary(`*`<ppmlfe>`*`)`](https://rootcoder007.github.io/crimlab/reference/ppmlfe.md)
  [`plot(`*`<ppmlfe>`*`)`](https://rootcoder007.github.io/crimlab/reference/ppmlfe.md)
  : Poisson pseudo-maximum likelihood with absorbed fixed effects
- [`ivfe()`](https://rootcoder007.github.io/crimlab/reference/ivfe.md)
  [`print(`*`<ivfe>`*`)`](https://rootcoder007.github.io/crimlab/reference/ivfe.md)
  [`summary(`*`<ivfe>`*`)`](https://rootcoder007.github.io/crimlab/reference/ivfe.md)
  [`plot(`*`<ivfe>`*`)`](https://rootcoder007.github.io/crimlab/reference/ivfe.md)
  : Two-stage least squares with absorbed fixed effects
- [`ppmlcf()`](https://rootcoder007.github.io/crimlab/reference/ppmlcf.md)
  [`print(`*`<ppmlcf>`*`)`](https://rootcoder007.github.io/crimlab/reference/ppmlcf.md)
  [`summary(`*`<ppmlcf>`*`)`](https://rootcoder007.github.io/crimlab/reference/ppmlcf.md)
  [`plot(`*`<ppmlcf>`*`)`](https://rootcoder007.github.io/crimlab/reference/ppmlcf.md)
  : Instrumental variables for a count outcome with fixed effects
- [`expgmm()`](https://rootcoder007.github.io/crimlab/reference/expgmm.md)
  [`print(`*`<expgmm>`*`)`](https://rootcoder007.github.io/crimlab/reference/expgmm.md)
  [`summary(`*`<expgmm>`*`)`](https://rootcoder007.github.io/crimlab/reference/expgmm.md)
  [`plot(`*`<expgmm>`*`)`](https://rootcoder007.github.io/crimlab/reference/expgmm.md)
  : Exponential-mean GMM for a count with an endogenous exposure
- [`coef(`*`<ppmlfe>`*`)`](https://rootcoder007.github.io/crimlab/reference/racc.md)
  [`coef(`*`<ivfe>`*`)`](https://rootcoder007.github.io/crimlab/reference/racc.md)
  [`coef(`*`<ppmlcf>`*`)`](https://rootcoder007.github.io/crimlab/reference/racc.md)
  [`coef(`*`<expgmm>`*`)`](https://rootcoder007.github.io/crimlab/reference/racc.md)
  [`coef(`*`<fepnl>`*`)`](https://rootcoder007.github.io/crimlab/reference/racc.md)
  [`coef(`*`<gmmpnl>`*`)`](https://rootcoder007.github.io/crimlab/reference/racc.md)
  [`coef(`*`<didfe>`*`)`](https://rootcoder007.github.io/crimlab/reference/racc.md)
  [`coef(`*`<rdloc>`*`)`](https://rootcoder007.github.io/crimlab/reference/racc.md)
  [`coef(`*`<sarml>`*`)`](https://rootcoder007.github.io/crimlab/reference/racc.md)
  [`confint(`*`<ppmlfe>`*`)`](https://rootcoder007.github.io/crimlab/reference/racc.md)
  [`confint(`*`<ivfe>`*`)`](https://rootcoder007.github.io/crimlab/reference/racc.md)
  [`confint(`*`<ppmlcf>`*`)`](https://rootcoder007.github.io/crimlab/reference/racc.md)
  [`confint(`*`<expgmm>`*`)`](https://rootcoder007.github.io/crimlab/reference/racc.md)
  [`confint(`*`<fepnl>`*`)`](https://rootcoder007.github.io/crimlab/reference/racc.md)
  [`confint(`*`<gmmpnl>`*`)`](https://rootcoder007.github.io/crimlab/reference/racc.md)
  [`confint(`*`<didfe>`*`)`](https://rootcoder007.github.io/crimlab/reference/racc.md)
  [`confint(`*`<rdloc>`*`)`](https://rootcoder007.github.io/crimlab/reference/racc.md)
  [`confint(`*`<sarml>`*`)`](https://rootcoder007.github.io/crimlab/reference/racc.md)
  [`vcov(`*`<ppmlfe>`*`)`](https://rootcoder007.github.io/crimlab/reference/racc.md)
  [`vcov(`*`<ivfe>`*`)`](https://rootcoder007.github.io/crimlab/reference/racc.md)
  [`vcov(`*`<expgmm>`*`)`](https://rootcoder007.github.io/crimlab/reference/racc.md)
  [`vcov(`*`<fepnl>`*`)`](https://rootcoder007.github.io/crimlab/reference/racc.md)
  [`vcov(`*`<gmmpnl>`*`)`](https://rootcoder007.github.io/crimlab/reference/racc.md)
  [`vcov(`*`<didfe>`*`)`](https://rootcoder007.github.io/crimlab/reference/racc.md)
  [`vcov(`*`<sarml>`*`)`](https://rootcoder007.github.io/crimlab/reference/racc.md)
  [`nobs(`*`<ppmlfe>`*`)`](https://rootcoder007.github.io/crimlab/reference/racc.md)
  [`nobs(`*`<ivfe>`*`)`](https://rootcoder007.github.io/crimlab/reference/racc.md)
  [`nobs(`*`<ppmlcf>`*`)`](https://rootcoder007.github.io/crimlab/reference/racc.md)
  [`nobs(`*`<expgmm>`*`)`](https://rootcoder007.github.io/crimlab/reference/racc.md)
  [`nobs(`*`<fepnl>`*`)`](https://rootcoder007.github.io/crimlab/reference/racc.md)
  [`nobs(`*`<gmmpnl>`*`)`](https://rootcoder007.github.io/crimlab/reference/racc.md)
  [`nobs(`*`<didfe>`*`)`](https://rootcoder007.github.io/crimlab/reference/racc.md)
  [`nobs(`*`<rdloc>`*`)`](https://rootcoder007.github.io/crimlab/reference/racc.md)
  [`nobs(`*`<sarml>`*`)`](https://rootcoder007.github.io/crimlab/reference/racc.md)
  : The parts of a fitted regression
- [`windiv()`](https://rootcoder007.github.io/crimlab/reference/windiv.md)
  : Wind-direction instruments
- [`invsn()`](https://rootcoder007.github.io/crimlab/reference/invsn.md)
  : Temperature inversions
- [`dwnexp()`](https://rootcoder007.github.io/crimlab/reference/dwnexp.md)
  : Downwind exposure: places downwind of sources of pollution
- [`tailwd()`](https://rootcoder007.github.io/crimlab/reference/tailwd.md)
  : The tailwind component of the wind along a flight course
- [`plcday()`](https://rootcoder007.github.io/crimlab/reference/plcday.md)
  [`print(`*`<plcday>`*`)`](https://rootcoder007.github.io/crimlab/reference/plcday.md)
  [`summary(`*`<plcday>`*`)`](https://rootcoder007.github.io/crimlab/reference/plcday.md)
  [`plot(`*`<plcday>`*`)`](https://rootcoder007.github.io/crimlab/reference/plcday.md)
  : Irrelevant-day placebo
- [`updwn()`](https://rootcoder007.github.io/crimlab/reference/updwn.md)
  [`print(`*`<updwn>`*`)`](https://rootcoder007.github.io/crimlab/reference/updwn.md)
  [`summary(`*`<updwn>`*`)`](https://rootcoder007.github.io/crimlab/reference/updwn.md)
  [`plot(`*`<updwn>`*`)`](https://rootcoder007.github.io/crimlab/reference/updwn.md)
  : The upwind and downwind design around a road or a point source
- [`expjn()`](https://rootcoder007.github.io/crimlab/reference/expjn.md)
  [`print(`*`<expjn>`*`)`](https://rootcoder007.github.io/crimlab/reference/expjn.md)
  [`summary(`*`<expjn>`*`)`](https://rootcoder007.github.io/crimlab/reference/expjn.md)
  : Join an exposure table to counts by place and day
- [`smkiv()`](https://rootcoder007.github.io/crimlab/reference/smkiv.md)
  : Smoke instruments from plume data
- [`exprun()`](https://rootcoder007.github.io/crimlab/reference/exprun.md)
  [`runfx()`](https://rootcoder007.github.io/crimlab/reference/exprun.md)
  [`print(`*`<runfx>`*`)`](https://rootcoder007.github.io/crimlab/reference/exprun.md)
  [`plot(`*`<runfx>`*`)`](https://rootcoder007.github.io/crimlab/reference/exprun.md)
  : Runs of exposed days
- [`hetfx()`](https://rootcoder007.github.io/crimlab/reference/hetfx.md)
  [`print(`*`<hetfx>`*`)`](https://rootcoder007.github.io/crimlab/reference/hetfx.md)
  [`plot(`*`<hetfx>`*`)`](https://rootcoder007.github.io/crimlab/reference/hetfx.md)
  : Effects by a moderator, with the joint test of equality
- [`ccross()`](https://rootcoder007.github.io/crimlab/reference/ccross.md)
  : The time-stratified case-crossover design
- [`jntx()`](https://rootcoder007.github.io/crimlab/reference/jntx.md)
  [`print(`*`<jntx>`*`)`](https://rootcoder007.github.io/crimlab/reference/jntx.md)
  [`plot(`*`<jntx>`*`)`](https://rootcoder007.github.io/crimlab/reference/jntx.md)
  : Two exposures together: their interaction and the surface of effects
- [`dosebin()`](https://rootcoder007.github.io/crimlab/reference/dosebin.md)
  [`print(`*`<dosebin>`*`)`](https://rootcoder007.github.io/crimlab/reference/dosebin.md)
  [`plot(`*`<dosebin>`*`)`](https://rootcoder007.github.io/crimlab/reference/dosebin.md)
  : Exposure in bins: dose-response and tests of non-linearity
- [`typefx()`](https://rootcoder007.github.io/crimlab/reference/typefx.md)
  [`print(`*`<typefx>`*`)`](https://rootcoder007.github.io/crimlab/reference/typefx.md)
  [`plot(`*`<typefx>`*`)`](https://rootcoder007.github.io/crimlab/reference/typefx.md)
  : Effects by offence type in one call, with a multiple-testing
  correction
- [`idwint()`](https://rootcoder007.github.io/crimlab/reference/idwint.md)
  : Inverse-distance-weighted interpolation, and zonal means
- [`gtwreg()`](https://rootcoder007.github.io/crimlab/reference/gtwreg.md)
  : Geographically and temporally weighted regression
- [`asrule()`](https://rootcoder007.github.io/crimlab/reference/asrule.md)
  : Association rules between two categorical variables
- [`ifesc()`](https://rootcoder007.github.io/crimlab/reference/ifesc.md)
  [`print(`*`<ifesc>`*`)`](https://rootcoder007.github.io/crimlab/reference/ifesc.md)
  [`summary(`*`<ifesc>`*`)`](https://rootcoder007.github.io/crimlab/reference/ifesc.md)
  : Generalized synthetic control with interactive fixed effects
- [`lrcce()`](https://rootcoder007.github.io/crimlab/reference/lrcce.md)
  : Long-run effects from a common correlated effects fit
- [`cemtch()`](https://rootcoder007.github.io/crimlab/reference/cemtch.md)
  [`print(`*`<cemtch>`*`)`](https://rootcoder007.github.io/crimlab/reference/cemtch.md)
  : Coarsened exact matching
- [`olsdx()`](https://rootcoder007.github.io/crimlab/reference/olsdx.md)
  [`print(`*`<olsdx>`*`)`](https://rootcoder007.github.io/crimlab/reference/olsdx.md)
  : Least squares with regression diagnostics and predictions

## Regression discontinuity

Local polynomial fits at a cutoff with the bandwidth of Imbens and
Kalyanaraman (2012), robust intervals after Calonico, Cattaneo and
Titiunik (2014), placebo cutoffs and the density test of McCrary (2008).

- [`rdloc()`](https://rootcoder007.github.io/crimlab/reference/rdloc.md)
  [`print(`*`<rdloc>`*`)`](https://rootcoder007.github.io/crimlab/reference/rdloc.md)
  [`summary(`*`<rdloc>`*`)`](https://rootcoder007.github.io/crimlab/reference/rdloc.md)
  [`plot(`*`<rdloc>`*`)`](https://rootcoder007.github.io/crimlab/reference/rdloc.md)
  : Regression discontinuity by local polynomials
- [`rddens()`](https://rootcoder007.github.io/crimlab/reference/rddens.md)
  [`print(`*`<rddens>`*`)`](https://rootcoder007.github.io/crimlab/reference/rddens.md)
  [`summary(`*`<rddens>`*`)`](https://rootcoder007.github.io/crimlab/reference/rddens.md)
  [`plot(`*`<rddens>`*`)`](https://rootcoder007.github.io/crimlab/reference/rddens.md)
  : The density test of McCrary at a cutoff

## Environmental crime

Offences against the environment as the outcome: where, when and why
pollution offences, illegal waste disposal and safety crimes are
recorded, and how enforcement shapes the counts. The LMDI decomposition
of a count over a Kaya identity, two-way fixed effects with an
interaction and its checks, Pesaran’s CD test of a panel, difference and
system GMM for dynamic panels, Wooldridge’s test of serial correlation
and common correlated effects.

- [`lmdix()`](https://rootcoder007.github.io/crimlab/reference/lmdix.md)
  [`plot(`*`<lmdix>`*`)`](https://rootcoder007.github.io/crimlab/reference/lmdix.md)
  : LMDI decomposition of a count over the factors of a Kaya identity
- [`fepnl()`](https://rootcoder007.github.io/crimlab/reference/fepnl.md)
  [`plot(`*`<fepnl>`*`)`](https://rootcoder007.github.io/crimlab/reference/fepnl.md)
  : Two-way fixed effects with an interaction, for counts of offences
- [`pcdtst()`](https://rootcoder007.github.io/crimlab/reference/pcdtst.md)
  : Pesaran's CD test of cross-sectional dependence in a panel
- [`gmmpnl()`](https://rootcoder007.github.io/crimlab/reference/gmmpnl.md)
  [`plot(`*`<gmmpnl>`*`)`](https://rootcoder007.github.io/crimlab/reference/gmmpnl.md)
  : Difference and system GMM for dynamic panels
- [`wsctst()`](https://rootcoder007.github.io/crimlab/reference/wsctst.md)
  : Wooldridge's test for serial correlation in a panel
- [`ccepnl()`](https://rootcoder007.github.io/crimlab/reference/ccepnl.md)
  [`plot(`*`<ccepnl>`*`)`](https://rootcoder007.github.io/crimlab/reference/ccepnl.md)
  : Common correlated effects for panels with unobserved common factors

## Data larger than memory

One-pass summaries for data that arrive in pieces or do not fit in
memory - moments accumulated and merged exactly, a uniform reservoir
sample of a stream, and the HyperLogLog count of distinct values in
fixed memory.

- [`onlsmry()`](https://rootcoder007.github.io/crimlab/reference/onlsmry.md)
  [`smryupd()`](https://rootcoder007.github.io/crimlab/reference/onlsmry.md)
  [`smrymrg()`](https://rootcoder007.github.io/crimlab/reference/onlsmry.md)
  [`smrystat()`](https://rootcoder007.github.io/crimlab/reference/onlsmry.md)
  [`print(`*`<onlsmry>`*`)`](https://rootcoder007.github.io/crimlab/reference/onlsmry.md)
  : Summary statistics accumulated in blocks
- [`rsvidx()`](https://rootcoder007.github.io/crimlab/reference/rsvidx.md)
  [`rsvsmp()`](https://rootcoder007.github.io/crimlab/reference/rsvidx.md)
  : Uniform sample of a stream in one pass
- [`dstnskch()`](https://rootcoder007.github.io/crimlab/reference/dstnskch.md)
  [`dstncnt()`](https://rootcoder007.github.io/crimlab/reference/dstnskch.md)
  [`skchmrg()`](https://rootcoder007.github.io/crimlab/reference/dstnskch.md)
  : Distinct-value count in fixed memory

## Geostatistics

Semivariograms and their models, point and block kriging with
cross-validation, trend surfaces, spatial linear and mixed models, and a
spatial data object.

- [`vgemp()`](https://rootcoder007.github.io/crimlab/reference/vgemp.md)
  : Empirical semivariogram
- [`vgfit()`](https://rootcoder007.github.io/crimlab/reference/vgfit.md)
  : Fit a variogram model by Gaussian maximum likelihood
- [`okrge()`](https://rootcoder007.github.io/crimlab/reference/okrge.md)
  : Ordinary kriging
- [`bkrig()`](https://rootcoder007.github.io/crimlab/reference/bkrig.md)
  : Ordinary block kriging
- [`krigcv()`](https://rootcoder007.github.io/crimlab/reference/krigcv.md)
  : Leave-one-out cross-validation of ordinary kriging
- [`trsurf()`](https://rootcoder007.github.io/crimlab/reference/trsurf.md)
  : Polynomial trend surface
- [`sglmx()`](https://rootcoder007.github.io/crimlab/reference/sglmx.md)
  : Spatial linear model by profile maximum likelihood
- [`smixm()`](https://rootcoder007.github.io/crimlab/reference/smixm.md)
  : Spatial linear mixed model by REML
- [`spobj()`](https://rootcoder007.github.io/crimlab/reference/spobj.md)
  : A spatial data object
- [`spxy()`](https://rootcoder007.github.io/crimlab/reference/spxy.md) :
  The coordinates of a spatial data object
- [`crsof()`](https://rootcoder007.github.io/crimlab/reference/crsof.md)
  : The coordinate reference system of a spatial data object
- [`lfspec()`](https://rootcoder007.github.io/crimlab/reference/lfspec.md)
  : The specification of a web map
- [`spsamp()`](https://rootcoder007.github.io/crimlab/reference/spsamp.md)
  : Sample points, by local density or uniformly
- [`grfsim()`](https://rootcoder007.github.io/crimlab/reference/grfsim.md)
  : Conditional simulation of a Gaussian random field

## Spatial epidemiology

Outbreak detection, exposure assessment, area structures, ecological
regression, eigenvector filtering, the metapopulation SIR model, spatial
frailty and cure models, and the spatial bias of graph attention.

- [`bayout()`](https://rootcoder007.github.io/crimlab/reference/bayout.md)
  : Bayes outbreak detection
- [`bufexp()`](https://rootcoder007.github.io/crimlab/reference/bufexp.md)
  : Exposure within a buffer
- [`kerexp()`](https://rootcoder007.github.io/crimlab/reference/kerexp.md)
  : Exposure by kernel
- [`lerprc()`](https://rootcoder007.github.io/crimlab/reference/lerprc.md)
  : The Leroux precision matrix
- [`bym2sc()`](https://rootcoder007.github.io/crimlab/reference/bym2sc.md)
  : The BYM2 area structure
- [`ecolrg()`](https://rootcoder007.github.io/crimlab/reference/ecolrg.md)
  : Ecological regression with expected counts
- [`evfilt()`](https://rootcoder007.github.io/crimlab/reference/evfilt.md)
  : Eigenvector spatial filtering
- [`spsir()`](https://rootcoder007.github.io/crimlab/reference/spsir.md)
  : The metapopulation SIR model
- [`sfrail()`](https://rootcoder007.github.io/crimlab/reference/sfrail.md)
  [`sfcure()`](https://rootcoder007.github.io/crimlab/reference/sfrail.md)
  : Spatial frailty and cure models
- [`spbias()`](https://rootcoder007.github.io/crimlab/reference/spbias.md)
  : The spatial encoding of graph attention
- [`plncar()`](https://rootcoder007.github.io/crimlab/reference/plncar.md)
  : Poisson-lognormal regression with a CAR area effect by MCMC

## Summary statistics

Means, spreads, quantiles, ranks, weights and draws computed by the
compiled core, the same in R and in every other front end.

- [`cmn()`](https://rootcoder007.github.io/crimlab/reference/cstat.md)
  [`cvari()`](https://rootcoder007.github.io/crimlab/reference/cstat.md)
  [`ccorr()`](https://rootcoder007.github.io/crimlab/reference/cstat.md)
  : Mean, variance and correlation (C backend)
- [`csdev()`](https://rootcoder007.github.io/crimlab/reference/cspread.md)
  [`cdistm()`](https://rootcoder007.github.io/crimlab/reference/cspread.md)
  : Standard deviation and Euclidean distance (C backend)
- [`cnormpdf()`](https://rootcoder007.github.io/crimlab/reference/cnorm.md)
  [`cnormlpdf()`](https://rootcoder007.github.io/crimlab/reference/cnorm.md)
  : Normal density and log-density (C backend)
- [`cmom()`](https://rootcoder007.github.io/crimlab/reference/cmom.md) :
  Mean, variance, skewness and kurtosis (C backend)
- [`cqnt()`](https://rootcoder007.github.io/crimlab/reference/crob.md)
  [`cmed()`](https://rootcoder007.github.io/crimlab/reference/crob.md)
  [`cmad()`](https://rootcoder007.github.io/crimlab/reference/crob.md)
  [`ciqr()`](https://rootcoder007.github.io/crimlab/reference/crob.md)
  [`ctkyfnc()`](https://rootcoder007.github.io/crimlab/reference/crob.md)
  : Quantiles, median and robust spread (C backend)
- [`ctrmmean()`](https://rootcoder007.github.io/crimlab/reference/ctrm.md)
  [`cwinsmean()`](https://rootcoder007.github.io/crimlab/reference/ctrm.md)
  : Trimmed and winsorized means (C backend)
- [`cwtd()`](https://rootcoder007.github.io/crimlab/reference/cwtd.md) :
  Weighted mean and variance (C backend)
- [`cspr()`](https://rootcoder007.github.io/crimlab/reference/crank.md)
  [`cmidrk()`](https://rootcoder007.github.io/crimlab/reference/crank.md)
  : Rank correlation and midranks (C backend)
- [`ccovm()`](https://rootcoder007.github.io/crimlab/reference/ccovm.md)
  : Covariance matrix (C backend)
- [`cbootmean()`](https://rootcoder007.github.io/crimlab/reference/cbootmean.md)
  : Bootstrap replicate means (C backend)
- [`cipw()`](https://rootcoder007.github.io/crimlab/reference/cipw.md) :
  Trimmed inverse-probability weights (C backend)
- [`cgamcdf()`](https://rootcoder007.github.io/crimlab/reference/cgamcdf.md)
  : Regularized incomplete gamma function (C backend)
- [`cunif()`](https://rootcoder007.github.io/crimlab/reference/cunif.md)
  : Reproducible uniforms (splitmix64)

## Text

Text written to files and fixed-width systems: an ASCII transliteration
that never depends on the locale, and a UTF-8 writer.

- [`toascii()`](https://rootcoder007.github.io/crimlab/reference/toascii.md)
  : Transliterate text to plain ASCII
- [`asciifb()`](https://rootcoder007.github.io/crimlab/reference/asciifb.md)
  : Use text as it is, falling back to ASCII when it is not valid UTF-8
- [`wrtxtfb()`](https://rootcoder007.github.io/crimlab/reference/wrtxtfb.md)
  : Write text as UTF-8, falling back to ASCII where it is not UTF-8

## Police oversight reports

Reports of police oversight bodies coded into fields by rules that any
agency’s layout can be written in, offline and the same on every run.

- [`ovrtxt()`](https://rootcoder007.github.io/crimlab/reference/ovrtxt.md)
  : Text of a police oversight report
- [`ovrdte()`](https://rootcoder007.github.io/crimlab/reference/ovrdte.md)
  : Dates written out in reports, as ISO dates
- [`ovrsch()`](https://rootcoder007.github.io/crimlab/reference/ovrsch.md)
  : Field schemas for coding police oversight reports
- [`ovrpar()`](https://rootcoder007.github.io/crimlab/reference/ovrpar.md)
  : Code police oversight reports into fields
- [`ovrsoc()`](https://rootcoder007.github.io/crimlab/reference/ovrsoc.md)
  : The number of subject officials in an oversight report
- [`ovrkwd()`](https://rootcoder007.github.io/crimlab/reference/ovrkwd.md)
  : Keyword indicators in oversight reports
- [`ovrchk()`](https://rootcoder007.github.io/crimlab/reference/ovrchk.md)
  : Check a coded table of oversight reports

## Alcohol and drug use

A blood alcohol concentration from what was drunk (Widmark, with the
body-water factors the Canadian surveys use), standard drinks by
country, heavy drinking and the low-risk guideline, and the scores of
the AUDIT, the DAST-10, the CUDIT-R and the ASSIST; plasma
concentrations by the one-compartment model and the doses of published
studies.

- [`ebac()`](https://rootcoder007.github.io/crimlab/reference/ebac.md) :
  Estimated blood alcohol concentration (Widmark)
- [`stddrk()`](https://rootcoder007.github.io/crimlab/reference/stddrk.md)
  : Standard drinks in a volume of a beverage
- [`hvydrk()`](https://rootcoder007.github.io/crimlab/reference/hvydrk.md)
  [`lrdg()`](https://rootcoder007.github.io/crimlab/reference/hvydrk.md)
  : Heavy drinking, and drinking above the low-risk guideline
- [`auditc()`](https://rootcoder007.github.io/crimlab/reference/auditc.md)
  [`dast10()`](https://rootcoder007.github.io/crimlab/reference/auditc.md)
  [`cudit()`](https://rootcoder007.github.io/crimlab/reference/auditc.md)
  [`canast()`](https://rootcoder007.github.io/crimlab/reference/auditc.md)
  : Scores of the AUDIT, the DAST-10, the CUDIT-R and the ASSIST
- [`pkconc()`](https://rootcoder007.github.io/crimlab/reference/pkconc.md)
  : Concentration of a substance in plasma over time
- [`psydose()`](https://rootcoder007.github.io/crimlab/reference/psydose.md)
  : Doses of classic psychedelics in clinical research

## Shares

Each count as a share of its total, with Wilson intervals that stay
inside 0 to 100.

- [`shrs()`](https://rootcoder007.github.io/crimlab/reference/shrs.md) :
  Share of a total, in percent

## Categorical integrity

Category codes decoded and recoded by name, never by position, each
recode proved by a cross-tabulation and checked against the counts a
release published.

- [`grdrcd()`](https://rootcoder007.github.io/crimlab/reference/grdrcd.md)
  [`deccodes()`](https://rootcoder007.github.io/crimlab/reference/grdrcd.md)
  [`relbl()`](https://rootcoder007.github.io/crimlab/reference/grdrcd.md)
  : Recode categories by name
- [`grdlvls()`](https://rootcoder007.github.io/crimlab/reference/grdlvls.md)
  : A factor with declared, verified levels
- [`declbld()`](https://rootcoder007.github.io/crimlab/reference/declbld.md)
  : Decode a labelled import by its value labels
- [`grdbin()`](https://rootcoder007.github.io/crimlab/reference/grdbin.md)
  : Refuse a categorical column where a 0/1 indicator is required
- [`vrfrcd()`](https://rootcoder007.github.io/crimlab/reference/vrfrcd.md)
  : Prove a recode with a before/after cross-tabulation
- [`vrfmrg()`](https://rootcoder007.github.io/crimlab/reference/vrfmrg.md)
  : Verify recoded counts against the counts a release published
- [`xfrvrf()`](https://rootcoder007.github.io/crimlab/reference/xfrvrf.md)
  : Verify a categorical variable that crossed from one program to
  another

## Region maps

Crosswalks from units (facilities, detachments, courts) to statistical
regions, checked for soundness, against a published map and against a
second route.

- [`rgnmapintg()`](https://rootcoder007.github.io/crimlab/reference/rgnmapintg.md)
  : Internal soundness of a region map
- [`rgnmapcmp()`](https://rootcoder007.github.io/crimlab/reference/rgnmapcmp.md)
  : Compare a recomputed region map against a published one
- [`rgnmapalt()`](https://rootcoder007.github.io/crimlab/reference/rgnmapalt.md)
  : Check a region map against an independently derived assignment

## Drift between releases

Has a table’s distribution moved between two periods or two releases?
Check a new release of an agency’s published table against the last one
before computing change from it.

- [`drftks()`](https://rootcoder007.github.io/crimlab/reference/drftks.md)
  : Two-sample Kolmogorov-Smirnov test (C backend)
- [`drftpsi()`](https://rootcoder007.github.io/crimlab/reference/drftpsi.md)
  : Population stability index and Jensen-Shannon divergence (C backend)
- [`drftchisq()`](https://rootcoder007.github.io/crimlab/reference/drftchisq.md)
  : Chi-square test of a categorical column against a known distribution
- [`drfthomog()`](https://rootcoder007.github.io/crimlab/reference/drfthomog.md)
  : Chi-square test of homogeneity of two categorical samples
- [`drfttab()`](https://rootcoder007.github.io/crimlab/reference/drfttab.md)
  [`drftcal()`](https://rootcoder007.github.io/crimlab/reference/drfttab.md)
  : Drift of a whole table between two releases

## Change tables out

Period-over-period change tables labelled, summarised and written to
CSV, TSV, JSON, Markdown, HTML and PDF for police services, corrections
and courts alike; the delimited and JSON writers keep every digit and
every code.

- [`yoylbl()`](https://rootcoder007.github.io/crimlab/reference/yoylbl.md)
  [`fylbl()`](https://rootcoder007.github.io/crimlab/reference/yoylbl.md)
  : Label the periods of a change table without changing them
- [`yoysmry()`](https://rootcoder007.github.io/crimlab/reference/yoysmry.md)
  : Summarise a change table
- [`yoycsv()`](https://rootcoder007.github.io/crimlab/reference/yoycsv.md)
  [`yoytsv()`](https://rootcoder007.github.io/crimlab/reference/yoycsv.md)
  [`yoyjs()`](https://rootcoder007.github.io/crimlab/reference/yoycsv.md)
  [`yoymd()`](https://rootcoder007.github.io/crimlab/reference/yoycsv.md)
  : Write a change table as delimited text, JSON or Markdown
- [`yoyhtml()`](https://rootcoder007.github.io/crimlab/reference/yoyhtml.md)
  [`yoypdf()`](https://rootcoder007.github.io/crimlab/reference/yoyhtml.md)
  : Render a change table to HTML or PDF
- [`yoywr()`](https://rootcoder007.github.io/crimlab/reference/yoywr.md)
  : Write a change table in the format its file name says

## Describing a table

The look at a table before trusting it - the shape of every column,
where the gaps are and whether they are random, which values dominate,
which rows do not belong, and whether distinct groups differ.

- [`profcols()`](https://rootcoder007.github.io/crimlab/reference/profcols.md)
  [`print(`*`<profcols>`*`)`](https://rootcoder007.github.io/crimlab/reference/profcols.md)
  : Column report for a data frame
- [`inlhist()`](https://rootcoder007.github.io/crimlab/reference/inlhist.md)
  : Inline histogram for a numeric vector
- [`freqtbl()`](https://rootcoder007.github.io/crimlab/reference/freqtbl.md)
  [`print(`*`<freqtbl>`*`)`](https://rootcoder007.github.io/crimlab/reference/freqtbl.md)
  : Frequency table for one column
- [`cortbl()`](https://rootcoder007.github.io/crimlab/reference/cortbl.md)
  [`print(`*`<cortbl>`*`)`](https://rootcoder007.github.io/crimlab/reference/cortbl.md)
  : Full pairwise correlation table
- [`topcors()`](https://rootcoder007.github.io/crimlab/reference/topcors.md)
  [`print(`*`<topcors>`*`)`](https://rootcoder007.github.io/crimlab/reference/topcors.md)
  : Strongest pairwise correlations in a data frame
- [`drpempty()`](https://rootcoder007.github.io/crimlab/reference/drp.md)
  [`drpconst()`](https://rootcoder007.github.io/crimlab/reference/drp.md)
  : Drop empty or constant columns and rows
- [`clncolnms()`](https://rootcoder007.github.io/crimlab/reference/clncolnms.md)
  : Tidy the column names of an ingested table
- [`crimesch()`](https://rootcoder007.github.io/crimlab/reference/crimesch.md)
  : Put an incident table into crimlab's internal form
- [`mahaoutl()`](https://rootcoder007.github.io/crimlab/reference/mahaoutl.md)
  [`print(`*`<mahaoutl>`*`)`](https://rootcoder007.github.io/crimlab/reference/mahaoutl.md)
  : Multivariate outliers by Mahalanobis distance
- [`missruns()`](https://rootcoder007.github.io/crimlab/reference/missruns.md)
  [`print(`*`<missruns>`*`)`](https://rootcoder007.github.io/crimlab/reference/missruns.md)
  : Runs of consecutive missing values
- [`missgrid()`](https://rootcoder007.github.io/crimlab/reference/missgrid.md)
  : Text map of where the missing values are
- [`misspat()`](https://rootcoder007.github.io/crimlab/reference/misspat.md)
  [`print(`*`<misspat>`*`)`](https://rootcoder007.github.io/crimlab/reference/misspat.md)
  : Which columns are missing together
- [`misssmry()`](https://rootcoder007.github.io/crimlab/reference/misssmry.md)
  : Missingness in one line per question
- [`mcartst()`](https://rootcoder007.github.io/crimlab/reference/mcartst.md)
  [`print(`*`<mcartst>`*`)`](https://rootcoder007.github.io/crimlab/reference/mcartst.md)
  : Little's test for data missing completely at random
- [`mipmm()`](https://rootcoder007.github.io/crimlab/reference/mipmm.md)
  [`print(`*`<mipmm>`*`)`](https://rootcoder007.github.io/crimlab/reference/mipmm.md)
  : Multiple imputation by predictive mean matching
- [`duprows()`](https://rootcoder007.github.io/crimlab/reference/duprows.md)
  : Duplicated rows, with their groups
- [`dstfit()`](https://rootcoder007.github.io/crimlab/reference/dstfit.md)
  [`print(`*`<dstfit>`*`)`](https://rootcoder007.github.io/crimlab/reference/dstfit.md)
  : Fit and rank candidate distributions
- [`dstntst()`](https://rootcoder007.github.io/crimlab/reference/dstntst.md)
  [`print(`*`<dstntst>`*`)`](https://rootcoder007.github.io/crimlab/reference/dstntst.md)
  : Do distinct groups differ? A heterogeneity test before pooling

## The footprint of a computation

The energy an analysis used and the emissions of making it on the local
grid, offline - modelled or measured, with the measured energy of other
devices added, and every assumption listed.

- [`co2fp()`](https://rootcoder007.github.io/crimlab/reference/co2fp.md)
  [`print(`*`<co2fp>`*`)`](https://rootcoder007.github.io/crimlab/reference/co2fp.md)
  : Energy and carbon footprint of a computation
- [`raplok()`](https://rootcoder007.github.io/crimlab/reference/raplok.md)
  : Is CPU energy measurable here?
- [`co2int()`](https://rootcoder007.github.io/crimlab/reference/co2int.md)
  [`co2inttab()`](https://rootcoder007.github.io/crimlab/reference/co2int.md)
  [`print(`*`<co2int>`*`)`](https://rootcoder007.github.io/crimlab/reference/co2int.md)
  : Carbon intensity of electricity by location, offline
- [`dtctloc()`](https://rootcoder007.github.io/crimlab/reference/dtctloc.md)
  : Where is this computation running?
- [`fpeqv()`](https://rootcoder007.github.io/crimlab/reference/fpeqv.md)
  [`print(`*`<fpeqv>`*`)`](https://rootcoder007.github.io/crimlab/reference/fpeqv.md)
  : Everyday equivalents of a quantity of CO2-equivalent

## Scaling and ideal points

Ideal points and spatial maps of judges, courts, legislators and survey
respondents: agreement, Aldrich-McKelvey and Basic Space scaling, metric
and nonmetric MDS, unfolding, NOMINATE, Optimal Classification, IRT by
EM and by MCMC, Wordfish.

- [`votagr()`](https://rootcoder007.github.io/crimlab/reference/votagr.md)
  : Vote agreement between legislators
- [`amscal()`](https://rootcoder007.github.io/crimlab/reference/amscal.md)
  : Aldrich-McKelvey scaling
- [`bbscal()`](https://rootcoder007.github.io/crimlab/reference/bbscal.md)
  : Basic Space (blackbox) scaling
- [`optcls()`](https://rootcoder007.github.io/crimlab/reference/optcls.md)
  : Ideal points from binary votes by a classification-error heuristic
- [`ordocl()`](https://rootcoder007.github.io/crimlab/reference/ordocl.md)
  : Ordered Optimal Classification
- [`dblctr()`](https://rootcoder007.github.io/crimlab/reference/dblctr.md)
  : Double-centre a distance matrix
- [`cmdsf()`](https://rootcoder007.github.io/crimlab/reference/cmdsf.md)
  : Classical (metric) multidimensional scaling
- [`smacf()`](https://rootcoder007.github.io/crimlab/reference/smacf.md)
  : SMACOF stress minimisation
- [`smxsrf()`](https://rootcoder007.github.io/crimlab/reference/smxsrf.md)
  : Stress as one point moves, with and without distance smoothing
- [`smxcrv()`](https://rootcoder007.github.io/crimlab/reference/smxcrv.md)
  : The smoothers of the absolute value in distance smoothing
- [`smxsim()`](https://rootcoder007.github.io/crimlab/reference/smxsim.md)
  : Simulation design of distance smoothing against SMACOF and descent
- [`smxcmp()`](https://rootcoder007.github.io/crimlab/reference/smxcmp.md)
  : Compare distance smoothing, SMACOF, descent and tunnelling over
  starts
- [`smxtnl()`](https://rootcoder007.github.io/crimlab/reference/smxtnl.md)
  : Tunnelling method for the global minimum of Minkowski stress
- [`smxtau()`](https://rootcoder007.github.io/crimlab/reference/smxtau.md)
  : Tunnelling function, its majorizer and one update
- [`smxtun()`](https://rootcoder007.github.io/crimlab/reference/smxtun.md)
  : Iterations of a tunnelling step over pole strengths and widths
- [`smxloc()`](https://rootcoder007.github.io/crimlab/reference/smxloc.md)
  : Local minima of SMACOF from random starts
- [`smxlsm()`](https://rootcoder007.github.io/crimlab/reference/smxlsm.md)
  : Simulation of the number of local minima of SMACOF
- [`smxgrv()`](https://rootcoder007.github.io/crimlab/reference/smxgrv.md)
  : Gravity-model dissimilarities from a table of counts
- [`srf3d()`](https://rootcoder007.github.io/crimlab/reference/srf3d.md)
  : Drawing geometry of a surface seen in perspective
- [`shpfit()`](https://rootcoder007.github.io/crimlab/reference/shpfit.md)
  : Fit a circle, ellipse, square, rectangle or rhombus to points
- [`shpsrf()`](https://rootcoder007.github.io/crimlab/reference/shpsrf.md)
  : Variance of l_p distances over the centre, and its majoriser
- [`shpnr()`](https://rootcoder007.github.io/crimlab/reference/shpnr.md)
  : Newton-Raphson against majorisation for the best-fitting circle
- [`shpsim()`](https://rootcoder007.github.io/crimlab/reference/shpsim.md)
  : Simulation of circle fits to points on an arc
- [`losord()`](https://rootcoder007.github.io/crimlab/reference/losord.md)
  : Line-of-sight ordering of object pairs from preference ratings
- [`losgeo()`](https://rootcoder007.github.io/crimlab/reference/losgeo.md)
  : Line-of-sight geometry of a pair of objects
- [`lossim()`](https://rootcoder007.github.io/crimlab/reference/lossim.md)
  : Monte Carlo design of the line-of-sight method
- [`losjnt()`](https://rootcoder007.github.io/crimlab/reference/losjnt.md)
  : Joint space of individuals and objects from line-of-sight ratings
- [`nmdsf()`](https://rootcoder007.github.io/crimlab/reference/nmdsf.md)
  : Nonmetric multidimensional scaling
- [`mdsfit()`](https://rootcoder007.github.io/crimlab/reference/mdsfit.md)
  : Fit of a scaling by its eigenvalues
- [`indscl()`](https://rootcoder007.github.io/crimlab/reference/indscl.md)
  : INDSCAL: scaling with individual differences
- [`unfstr()`](https://rootcoder007.github.io/crimlab/reference/unfstr.md)
  : Stress of an unfolding
- [`mlsmu()`](https://rootcoder007.github.io/crimlab/reference/mlsmu.md)
  : Least-squares metric unfolding
- [`smunf()`](https://rootcoder007.github.io/crimlab/reference/smunf.md)
  : SMACOF unfolding
- [`ipsrec()`](https://rootcoder007.github.io/crimlab/reference/ipsrec.md)
  : Ideal points from an unfolding
- [`procrs()`](https://rootcoder007.github.io/crimlab/reference/procrs.md)
  : Procrustes rotation
- [`nomutl()`](https://rootcoder007.github.io/crimlab/reference/nomutl.md)
  : NOMINATE utilities and vote probabilities
- [`nompr()`](https://rootcoder007.github.io/crimlab/reference/nompr.md)
  : One NOMINATE vote probability
- [`nomll()`](https://rootcoder007.github.io/crimlab/reference/nomll.md)
  : NOMINATE log-likelihood and classification
- [`dwnom()`](https://rootcoder007.github.io/crimlab/reference/dwnom.md)
  : DW-NOMINATE-style ideal points
- [`nombt()`](https://rootcoder007.github.io/crimlab/reference/nombt.md)
  : Parametric bootstrap of ideal points
- [`irtlik()`](https://rootcoder007.github.io/crimlab/reference/irtlik.md)
  : Binary IRT likelihood
- [`irtem()`](https://rootcoder007.github.io/crimlab/reference/irtem.md)
  : EM estimation of binary IRT ideal points
- [`irtpst()`](https://rootcoder007.github.io/crimlab/reference/irtpst.md)
  : Posterior summaries of ideal-point draws
- [`cjrirt()`](https://rootcoder007.github.io/crimlab/reference/cjrirt.md)
  : Clinton-Jackman-Rivers Bayesian IRT
- [`bamscl()`](https://rootcoder007.github.io/crimlab/reference/bamscl.md)
  : Bayesian Aldrich-McKelvey scaling
- [`bmdsf()`](https://rootcoder007.github.io/crimlab/reference/bmdsf.md)
  : Bayesian metric multidimensional scaling
- [`bunfld()`](https://rootcoder007.github.io/crimlab/reference/bunfld.md)
  : Bayesian unfolding
- [`anomin()`](https://rootcoder007.github.io/crimlab/reference/anomin.md)
  : Alpha-NOMINATE
- [`ordirt()`](https://rootcoder007.github.io/crimlab/reference/ordirt.md)
  : Ordinal IRT (ordinal factor model)
- [`dynirt()`](https://rootcoder007.github.io/crimlab/reference/dynirt.md)
  : Dynamic IRT (ideal points that drift)
- [`anchv()`](https://rootcoder007.github.io/crimlab/reference/anchv.md)
  : Anchoring vignettes
- [`scboot()`](https://rootcoder007.github.io/crimlab/reference/scboot.md)
  : Bootstrap of scaling positions
- [`nrmvec()`](https://rootcoder007.github.io/crimlab/reference/nrmvec.md)
  : Normal vector of an outside measure
- [`cutlns()`](https://rootcoder007.github.io/crimlab/reference/cutlns.md)
  : Cutting lines of votes in two dimensions
- [`wrdfsh()`](https://rootcoder007.github.io/crimlab/reference/wrdfsh.md)
  : Wordfish: positions from word counts
- [`addcst()`](https://rootcoder007.github.io/crimlab/reference/addcst.md)
  : Additive constant for Euclidean dissimilarities
- [`asymds()`](https://rootcoder007.github.io/crimlab/reference/asymds.md)
  : Models of asymmetric proximities
- [`corran()`](https://rootcoder007.github.io/crimlab/reference/corran.md)
  : Correspondence analysis
- [`gproc()`](https://rootcoder007.github.io/crimlab/reference/gproc.md)
  : Generalised Procrustes analysis
- [`mdsbt()`](https://rootcoder007.github.io/crimlab/reference/mdsbt.md)
  : Bootstrap confidence regions for an MDS solution
- [`udscl()`](https://rootcoder007.github.io/crimlab/reference/udscl.md)
  : Unidimensional scaling
- [`vecunf()`](https://rootcoder007.github.io/crimlab/reference/vecunf.md)
  : Vector model of unfolding
- [`webip()`](https://rootcoder007.github.io/crimlab/reference/webip.md)
  : Weighted Euclidean biplot
- [`plot(`*`<smxcmp>`*`)`](https://rootcoder007.github.io/crimlab/reference/plot.smxcmp.md)
  [`plot(`*`<smxsim>`*`)`](https://rootcoder007.github.io/crimlab/reference/plot.smxcmp.md)
  : Plot a comparison of minimisation methods
- [`plot(`*`<smxtnl>`*`)`](https://rootcoder007.github.io/crimlab/reference/plot.smxtnl.md)
  : Plot the tunnelling function and iterative majorization on a line
- [`plot(`*`<smxtun>`*`)`](https://rootcoder007.github.io/crimlab/reference/plot.smxtun.md)
  : Plot the tuning experiment of the tunnelling step
- [`plot(`*`<smxloc>`*`)`](https://rootcoder007.github.io/crimlab/reference/plot.smxloc.md)
  : Plot the local minima of random starts
- [`print(`*`<smxsim>`*`)`](https://rootcoder007.github.io/crimlab/reference/print.smxsim.md)
  : Print a simulation of minimisation methods in the paper's layout
- [`print(`*`<smxlsm>`*`)`](https://rootcoder007.github.io/crimlab/reference/print.smxlsm.md)
  : Print the local-minimum simulation in the paper's layout
- [`plot(`*`<srf3d>`*`)`](https://rootcoder007.github.io/crimlab/reference/plot.srf3d.md)
  [`plot(`*`<smxsrf>`*`)`](https://rootcoder007.github.io/crimlab/reference/plot.srf3d.md)
  [`plot(`*`<shpsrf>`*`)`](https://rootcoder007.github.io/crimlab/reference/plot.srf3d.md)
  [`plot(`*`<smxcrv>`*`)`](https://rootcoder007.github.io/crimlab/reference/plot.srf3d.md)
  : Plot a perspective surface
- [`plot(`*`<shpfit>`*`)`](https://rootcoder007.github.io/crimlab/reference/plot.shpfit.md)
  : Plot a shape fit
- [`plot(`*`<shpnr>`*`)`](https://rootcoder007.github.io/crimlab/reference/plot.shpnr.md)
  [`plot(`*`<shpsim>`*`)`](https://rootcoder007.github.io/crimlab/reference/plot.shpnr.md)
  : Plot the circle-fit comparisons
- [`plot(`*`<losord>`*`)`](https://rootcoder007.github.io/crimlab/reference/plot.losord.md)
  : Plot a line-of-sight ordering
- [`plot(`*`<losgeo>`*`)`](https://rootcoder007.github.io/crimlab/reference/plot.losgeo.md)
  : Plot a line-of-sight geometry
- [`plot(`*`<lossim>`*`)`](https://rootcoder007.github.io/crimlab/reference/plot.lossim.md)
  : Plot the distributions of the line-of-sight simulation
- [`plot(`*`<losjnt>`*`)`](https://rootcoder007.github.io/crimlab/reference/plot.losjnt.md)
  : Plot a line-of-sight joint space

## Counts over time and across categories

General methods for counts over time and across categories, usable on
the data of any agency - ARIMA and seasonal ARIMA forecasts, the
Ornstein-Uhlenbeck fit, simulation and Fokker-Planck density of a
series, Lotka-Volterra rates of a yearly series and the correlation of
counts per unit between categories.

- [`arimfc()`](https://rootcoder007.github.io/crimlab/reference/arimfc.md)
  : ARIMA(1,1,1) forecast of a count series
- [`sarfc()`](https://rootcoder007.github.io/crimlab/reference/sarfc.md)
  : Seasonal ARIMA forecast with a hold-out check
- [`ousim()`](https://rootcoder007.github.io/crimlab/reference/ousim.md)
  : Ornstein-Uhlenbeck (Langevin) fit and simulation of a count series
- [`fpdens()`](https://rootcoder007.github.io/crimlab/reference/fpdens.md)
  : Fokker-Planck evolution of a count density
- [`lvfit()`](https://rootcoder007.github.io/crimlab/reference/lvfit.md)
  : Lotka-Volterra rates of a yearly count series
- [`catcor()`](https://rootcoder007.github.io/crimlab/reference/catcor.md)
  : Correlation of counts per unit between categories

## Open data

Tables of the project’s open data service, loaded by their key and used
only when they match the SHA-256 the service’s manifest lists; and data
straight from its publisher, police services, statistical agencies and
open data portals in Canada, the United States, the United Kingdom,
Europe and Australia, found where the portal says it is now; the FBI’s
Crime Data Explorer (interface and bulk files) and the joins of NIBRS
segments.

- [`odtab()`](https://rootcoder007.github.io/crimlab/reference/odtab.md)
  [`odls()`](https://rootcoder007.github.io/crimlab/reference/odtab.md)
  : Tables of the open data service
- [`indtabs()`](https://rootcoder007.github.io/crimlab/reference/indtabs.md)
  : The tables of the data service about Indigenous peoples
- [`indiex()`](https://rootcoder007.github.io/crimlab/reference/indiex.md)
  : Statistics Canada tables on Indigenous peoples, by subject
- [`ckanres()`](https://rootcoder007.github.io/crimlab/reference/ckanres.md)
  [`ckanls()`](https://rootcoder007.github.io/crimlab/reference/ckanres.md)
  [`socres()`](https://rootcoder007.github.io/crimlab/reference/ckanres.md)
  [`arcres()`](https://rootcoder007.github.io/crimlab/reference/ckanres.md)
  [`srcget()`](https://rootcoder007.github.io/crimlab/reference/ckanres.md)
  [`srcls()`](https://rootcoder007.github.io/crimlab/reference/ckanres.md)
  [`srcurl()`](https://rootcoder007.github.io/crimlab/reference/ckanres.md)
  [`scres()`](https://rootcoder007.github.io/crimlab/reference/ckanres.md)
  : Open data from the publisher's portal
- [`ovrget()`](https://rootcoder007.github.io/crimlab/reference/ovrget.md)
  : Fetch one police oversight report
- [`fbiget()`](https://rootcoder007.github.io/crimlab/reference/fbiget.md)
  : Counts from the FBI's Crime Data Explorer
- [`fbiblk()`](https://rootcoder007.github.io/crimlab/reference/fbiblk.md)
  : The FBI's bulk files of crime data
- [`nibjn()`](https://rootcoder007.github.io/crimlab/reference/nibjn.md)
  : Join the segments of NIBRS into one table

## Police operations and traffic

Queues of call-taking and dispatch and staffing to an answer-time
target, relief factors and workload staffing, patrol intervals, shift
coverage and the fewest shifts for a demand curve, demand profiles,
Holt-Winters forecasts and backtests, named settings, and the exposure,
design volumes, growth, critical rates and empirical Bayes safety of
road sections.

- [`erlq()`](https://rootcoder007.github.io/crimlab/reference/erlq.md) :
  Queue measures of call-taking and dispatch: Erlang B, C and A
- [`erlcmp()`](https://rootcoder007.github.io/crimlab/reference/erlcmp.md)
  : Staffing rules for cyclic demand compared on the time-varying queue
- [`erlcyc()`](https://rootcoder007.github.io/crimlab/reference/erlcyc.md)
  : Staffing for cyclic demand: SIPP and its variants, evaluated exactly
- [`erlinf()`](https://rootcoder007.github.io/crimlab/reference/erlinf.md)
  : The infinite-server offered load of a periodic arrival rate
- [`erlrel()`](https://rootcoder007.github.io/crimlab/reference/erlrel.md)
  [`print(`*`<erlrel>`*`)`](https://rootcoder007.github.io/crimlab/reference/erlrel.md)
  [`summary(`*`<erlrel>`*`)`](https://rootcoder007.github.io/crimlab/reference/erlrel.md)
  : Reliability of the staffing rules over a grid of cyclic scenarios
- [`erlisa()`](https://rootcoder007.github.io/crimlab/reference/erlisa.md)
  : Iterative staffing for a time-varying queue, evaluated exactly
- [`qdes()`](https://rootcoder007.github.io/crimlab/reference/qdes.md) :
  Simulation of a time-varying many-server queue
- [`qdesv()`](https://rootcoder007.github.io/crimlab/reference/qdesv.md)
  : Why service-time variability matters: one queue, several cv2
- [`plot(`*`<qdes>`*`)`](https://rootcoder007.github.io/crimlab/reference/qdesp.md)
  [`plot(`*`<qdesv>`*`)`](https://rootcoder007.github.io/crimlab/reference/qdesp.md)
  : Plots of the queue simulations
- [`erlstf()`](https://rootcoder007.github.io/crimlab/reference/erlstf.md)
  : Staff each period needs: period-by-period Erlang staffing
- [`srfac()`](https://rootcoder007.github.io/crimlab/reference/srfac.md)
  : Shift-relief factor: officers to assign for each one on duty
- [`ptstaf()`](https://rootcoder007.github.io/crimlab/reference/ptstaf.md)
  : Patrol officers from workload: the performance-based staffing model
- [`shmin()`](https://rootcoder007.github.io/crimlab/reference/shmin.md)
  : Fewest shifts that cover an hourly staffing curve
- [`rotcov()`](https://rootcoder007.github.io/crimlab/reference/rotcov.md)
  : Cover produced by a shift rotation
- [`howprf()`](https://rootcoder007.github.io/crimlab/reference/howprf.md)
  : Demand by hour of the week
- [`rtpct()`](https://rootcoder007.github.io/crimlab/reference/rtpct.md)
  : Response-time percentiles and the share within a target
- [`hwfc()`](https://rootcoder007.github.io/crimlab/reference/hwfc.md) :
  Holt-Winters forecasts of calls and incidents, with intervals
- [`fcacc()`](https://rootcoder007.github.io/crimlab/reference/fcacc.md)
  : Accuracy of forecasts: errors, scaled errors, intervals and
  quantiles
- [`fcroll()`](https://rootcoder007.github.io/crimlab/reference/fcroll.md)
  : Rolling-origin backtest of demand forecasts
- [`opspre()`](https://rootcoder007.github.io/crimlab/reference/opspre.md)
  : Named settings of the operations functions: shipped and the user's
  own
- [`opsreg()`](https://rootcoder007.github.io/crimlab/reference/opsreg.md)
  [`opsdel()`](https://rootcoder007.github.io/crimlab/reference/opsreg.md)
  [`opswr()`](https://rootcoder007.github.io/crimlab/reference/opsreg.md)
  : Register, remove and write presets of the operations functions in
  code
- [`trfx()`](https://rootcoder007.github.io/crimlab/reference/trfx.md) :
  Traffic exposure, design volumes and collision rates of road sections
- [`crtrt()`](https://rootcoder007.github.io/crimlab/reference/crtrt.md)
  : Critical crash rate: network screening of sites against their
  population
- [`ebsafe()`](https://rootcoder007.github.io/crimlab/reference/ebsafe.md)
  : Empirical Bayes safety: expected collisions and before-after effects
- [`trfgr()`](https://rootcoder007.github.io/crimlab/reference/trfgr.md)
  : Traffic growth per station, and forecasts of its volume
- [`ptintv()`](https://rootcoder007.github.io/crimlab/reference/ptintv.md)
  : Patrol interval: how often a patrol passes, and the officers it
  takes
- [`erlpri()`](https://rootcoder007.github.io/crimlab/reference/erlpri.md)
  : Waiting by priority class in an M/M/c queue
- [`enfal()`](https://rootcoder007.github.io/crimlab/reference/enfal.md)
  : Enforcement hours allocated in proportion to risk or exposure
- [`mtord()`](https://rootcoder007.github.io/crimlab/reference/mtord.md)
  : Read the Ontario Ministry of Transportation's provincial traffic
  volumes
- [`bdq()`](https://rootcoder007.github.io/crimlab/reference/bdq.md) :
  Markovian queues with a waiting-room limit, a finite source or
  state-dependent service
- [`erlcost()`](https://rootcoder007.github.io/crimlab/reference/erlcost.md)
  : Cost-optimal number of servers of an M/M/c queue
- [`erlmap()`](https://rootcoder007.github.io/crimlab/reference/erlmap.md)
  [`plot(`*`<erlmap>`*`)`](https://rootcoder007.github.io/crimlab/reference/erlmap.md)
  : Reliability of stationary staffing over a grid of cyclic demands
- [`erltr()`](https://rootcoder007.github.io/crimlab/reference/erltr.md)
  [`plot(`*`<erltr>`*`)`](https://rootcoder007.github.io/crimlab/reference/erltr.md)
  : Transient M(t)/M/s(t) queue: the delay a staffing plan achieves
- [`fluidq()`](https://rootcoder007.github.io/crimlab/reference/fluidq.md)
  [`plot(`*`<fluidq>`*`)`](https://rootcoder007.github.io/crimlab/reference/fluidq.md)
  : Deterministic fluid queue: cumulative arrival and departure curves
- [`jackcl()`](https://rootcoder007.github.io/crimlab/reference/jackcl.md)
  : Closed Jackson network: a fixed population cycling through stages
- [`jacknw()`](https://rootcoder007.github.io/crimlab/reference/jacknw.md)
  : Open Jackson network of service stages
- [`mgq()`](https://rootcoder007.github.io/crimlab/reference/mgq.md) :
  Waits with general service: M/G/1 exactly, G/G/c approximately
- [`prepri()`](https://rootcoder007.github.io/crimlab/reference/prepri.md)
  : Preemptive-resume priority queue with one server
- [`qmlfit()`](https://rootcoder007.github.io/crimlab/reference/qmlfit.md)
  : Maximum-likelihood rates of an observed M/M/1 queue
- [`qsamp()`](https://rootcoder007.github.io/crimlab/reference/qsamp.md)
  [`plot(`*`<qsamp>`*`)`](https://rootcoder007.github.io/crimlab/reference/qsamp.md)
  : Queue bookkeeping from observed arrival and service times

## Road safety and crash models

Crash-frequency models (Conway-Maxwell-Poisson, zero-inflated and
hurdle, negative binomial mixtures), severity logits, the predictive
method, network screening, before-after evaluation with a comparison
group, CURE plots, economic appraisal and surrogate safety measures.

- [`cmpreg()`](https://rootcoder007.github.io/crimlab/reference/cmpreg.md)
  : Conway-Maxwell-Poisson regression of counts
- [`zicnt()`](https://rootcoder007.github.io/crimlab/reference/zicnt.md)
  : Zero-inflated and hurdle Poisson and negative binomial regression
- [`nbmix()`](https://rootcoder007.github.io/crimlab/reference/nbmix.md)
  : Finite mixture of negative binomial regressions
- [`nstlgt()`](https://rootcoder007.github.io/crimlab/reference/nstlgt.md)
  : Nested logit for an unordered outcome (crash severity)
- [`mxlgt()`](https://rootcoder007.github.io/crimlab/reference/mxlgt.md)
  : Mixed (random-parameters) logit for an unordered outcome
- [`spfprd()`](https://rootcoder007.github.io/crimlab/reference/spfprd.md)
  : Predictive method: SPF times crash modification factors and
  calibration
- [`slwin()`](https://rootcoder007.github.io/crimlab/reference/slwin.md)
  : Sliding-window and peak-searching screening along a route
- [`pexcs()`](https://rootcoder007.github.io/crimlab/reference/pexcs.md)
  : Probability that a crash type is over-represented, and its excess
- [`shfpr()`](https://rootcoder007.github.io/crimlab/reference/shfpr.md)
  : Shift of proportions of a target collision type after a treatment
- [`cgba()`](https://rootcoder007.github.io/crimlab/reference/cgba.md)
  [`plot(`*`<cgba>`*`)`](https://rootcoder007.github.io/crimlab/reference/cgba.md)
  : Before-after evaluation with a comparison group
- [`curepl()`](https://rootcoder007.github.io/crimlab/reference/curepl.md)
  : Cumulative residual (CURE) plot of a crash-frequency model
- [`safbc()`](https://rootcoder007.github.io/crimlab/reference/safbc.md)
  : Economic appraisal and priority of safety projects
- [`ttcpet()`](https://rootcoder007.github.io/crimlab/reference/ttcpet.md)
  : Time to collision and post-encroachment time (surrogate safety)

## Placement volatility and alert complexity

Counts of regional changes and of alert configurations per person-year
of a restrictive confinement release, the person-year table they are
built from, and the analysis of one on the other, pooled or by fiscal
year, with a simulation of its estimators.

- [`plcvol()`](https://rootcoder007.github.io/crimlab/reference/plcvol.md)
  : Placement volatility of each person-year
- [`alrtcx()`](https://rootcoder007.github.io/crimlab/reference/alrtcx.md)
  : Alert complexity of each person-year
- [`otpyr()`](https://rootcoder007.github.io/crimlab/reference/otpyr.md)
  : Person-year table of a restrictive confinement release
- [`cntmix()`](https://rootcoder007.github.io/crimlab/reference/cntmix.md)
  : Count regression with a random intercept per cluster
- [`cxvol()`](https://rootcoder007.github.io/crimlab/reference/cxvol.md)
  : Alert complexity and placement volatility, pooled or by fiscal year
- [`cxdml()`](https://rootcoder007.github.io/crimlab/reference/cxdml.md)
  : Double machine learning of the effect of alert complexity
- [`cxyoy()`](https://rootcoder007.github.io/crimlab/reference/cxyoy.md)
  : Placement volatility events by fiscal year
- [`cxsim()`](https://rootcoder007.github.io/crimlab/reference/cxsim.md)
  : Simulation of the alert complexity estimators
