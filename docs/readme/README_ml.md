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
· [Ελληνικά](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_el.md) · **മലയാളം** · [Roman Urdu](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ur-Latn.md) · [Română](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ro.md) · [Български](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_bg.md)

*ഈ പരിഭാഷ ഇംഗ്ലീഷ് README-യെക്കാൾ പിന്നിലായിരിക്കാം; ഇംഗ്ലീഷ് പതിപ്പാണ് ആധികാരികം.*

</div>

</div>

പോലീസ് സേവനങ്ങൾ, കോടതികൾ, ജയിലുകൾ, ഇരയാക്കൽ സർവേകൾ (victimisation
surveys), ഫോറൻസിക് ലബോറട്ടറികൾ എന്നിവയിൽ നിന്നുള്ള ഡാറ്റയ്ക്കുള്ള
എസ്റ്റിമേറ്ററുകൾ, ടെസ്റ്റുകൾ, പരിശോധനകൾ. കണക്കുകൂട്ടലുകൾ ലളിതമായ ഒരു C
ഇന്റർഫേസുള്ള (`src/crimlab.h`) കംപൈൽ ചെയ്ത C++17 കോറിലാണ് നടക്കുന്നത്;
R ഫംഗ്ഷനുകൾ അവയുടെ ആർഗ്യുമെന്റുകൾ പരിശോധിച്ച ശേഷം അതിനെ വിളിക്കുന്നു.
ഒരു ഐഡന്റിറ്റിക്കോ ഒരു ബൗണ്ടിനോ Lean-ൽ യന്ത്രം പരിശോധിച്ച തെളിവുള്ളിടത്ത്,
`proof()` ആ സിദ്ധാന്തത്തിന്റെ പേര് നൽകുന്നു.

![ഒരു മിനിറ്റിൽ crimlab: ഒരു veil-of-darkness പട്ടിക, പ്രസിദ്ധീകരിച്ച ഒരു ഓഡ്സ് റേഷ്യോ അതിന്റെ പട്ടികയുടെ എല്ലാ ലേബലിങ്ങുകൾക്കുമെതിരെ പരിശോധിച്ചത്, ഒരു ക്ലിയറൻസ് വിരോധാഭാസം, ഒരു കാറ്റഗറി ഓഡിറ്റ്, ബന്ധത്തിന് ഒരു ഇന്റർവലോടുകൂടിയ ഒരു ക്രോസ്-ടേബിൾ, പ്ലേസ്മെന്റ് അസ്ഥിരത, ഒരു ലൈക്ലിഹുഡ് റേഷ്യോയിൽ നിന്നുള്ള പോസ്റ്റീരിയർ, ഹോട്ട് സ്പോട്ടുകൾ, സ്പേഷ്യൽ ഓട്ടോകോറിലേഷൻ, കമാൻഡ്-ലൈൻ പ്രോഗ്രാം, ഒരു ഫംഗ്ഷന് പിന്നിലെ സിദ്ധാന്തങ്ങൾ](https://raw.githubusercontent.com/rootcoder007/crimlab/main/man/figures/demo.svg)

ഒരു സ്റ്റോപ്പ് രേഖയിൽ അസമത്വം ഉണ്ടോ എന്ന് പരിശോധിക്കാനും, DNA തെളിവുകളും
സ്കോർ അടിസ്ഥാനമാക്കിയ (score-based) തെളിവുകളും തൂക്കിനോക്കാനും, ഒരു നയമോ
ഒരു പരീക്ഷണമോ വിലയിരുത്താനും, ഒരു റിസ്ക് സ്കോർ ഓഡിറ്റ് ചെയ്യാനും, NCVS-ൽ
നിന്ന് ഇരയാക്കൽ കണക്കാക്കാനും, ശിക്ഷകൾ, കുറ്റകൃത്യ ജീവിതപഥങ്ങൾ, തടവ്,
കുറ്റകൃത്യ സ്ഥലങ്ങൾ എന്നിവ വിവരിക്കാനും ഇത് ഉപയോഗിക്കുക.
`vignette("crimlab")` ചില കുടുംബങ്ങളിലൂടെ കടന്നുപോകുന്നു (അസമത്വങ്ങൾ,
ഫോറൻസിക്, പോലീസിങ്, കറക്ഷൻസ്, നെറ്റ്‌വർക്കുകൾ, സ്ഥലങ്ങൾ, റിസ്ക് ഉപകരണങ്ങൾ,
പ്രീസെറ്റുകൾ, തദ്ദേശീയ ജനതയുടെ ആരോഗ്യം, പ്ലോട്ടുകൾ, തെളിവുകൾ); വെബ്‌സൈറ്റിലെ
മറ്റ് ഗൈഡുകൾ ഓരോ കുടുംബത്തെയും ക്രമമായി എടുക്കുന്നു.

## ഇൻപുട്ട് ഡാറ്റ

മിക്ക ഫംഗ്ഷനുകളും സംഗ്രഹ ഡാറ്റയിൽ പ്രവർത്തിക്കുന്നു; മറ്റുള്ളവ രേഖകൾ
സ്വീകരിക്കുന്നു (ഓരോ വ്യക്തി, കേസ്, സംഭവം, ഇടപാട് അല്ലെങ്കിൽ അഭിമുഖത്തിനും
ഒരു വരി):

* ഗ്രൂപ്പ് തിരിച്ചുള്ള എണ്ണങ്ങൾ: സ്റ്റോപ്പുകൾ, തിരച്ചിലുകൾ, ബലപ്രയോഗങ്ങൾ,
  രേഖപ്പെടുത്തിയതും തെളിയിക്കപ്പെട്ടതുമായ കുറ്റകൃത്യങ്ങൾ, താമസക്കാർ,
  കുറ്റവാളികൾ, ഇരകൾ;
* ഓരോ വ്യക്തിക്കും ഒരു ഗ്രൂപ്പോ തീരുമാനമോ സഹിതം 0 അല്ലെങ്കിൽ 1 ആയി കോഡ്
  ചെയ്ത വ്യക്തിഗത ഫലങ്ങൾ: മോചനം, ശിക്ഷ, വീണ്ടും ശിക്ഷിക്കപ്പെടൽ;
* ഒന്നോ അതിലധികമോ ലോക്കസുകളിലെ (loci) അല്ലീൽ ആവൃത്തികളും ജനിതകരൂപങ്ങളും;
* ഉറവിടം അറിയാവുന്ന വാലിഡേഷൻ താരതമ്യങ്ങളിൽ നിന്നുള്ള ലൈക്ലിഹുഡ്
  റേഷ്യോകൾ;
* ലേബലുകളുടെ എഡ്ജ് ലിസ്റ്റുകളായി നെറ്റ്‌വർക്കുകൾ (ആര് ആരോടൊപ്പം കുറ്റം
  ചെയ്തു, ആര് എന്ത് ആർക്ക് കൈമാറി), അല്ലെങ്കിൽ ഓരോ സംഭവത്തിലെയും
  കുറ്റവാളികളെ പട്ടികപ്പെടുത്തുന്ന സംഭവ പട്ടികകൾ;
* സംഭവങ്ങളുടെ ബിന്ദു സ്ഥാനങ്ങൾ, സമതലത്തിലോ രേഖാംശ-അക്ഷാംശത്തിലോ
  (വെക്ടറുകൾ, പട്ടികകൾ അല്ലെങ്കിൽ sf പോയിന്റുകൾ), സമയങ്ങൾ, ഭാരങ്ങൾ
  അല്ലെങ്കിൽ പ്രദേശം തിരിച്ചുള്ള എണ്ണങ്ങൾ സഹിതം;
* ഫലങ്ങളും ഗ്രൂപ്പുകളും സഹിതം റിസ്ക് സ്കോറുകൾ, ട്രേസ്-തെളിവ് അളവുകൾ,
  സംഭവങ്ങളുടെ സമയജാലകങ്ങൾ, പ്രസിദ്ധീകരിച്ച കണക്കുകൾ, ജോടിയാക്കിയ ജോഡികളുടെ
  വ്യത്യാസങ്ങൾ, കാലക്രമേണയുള്ള എണ്ണങ്ങൾ.

## വ്യാപ്തി

ഓരോ ഗൈഡും ഒരു ഫംഗ്ഷൻ കുടുംബത്തെ, അവയുടെ ഉദാഹരണങ്ങളും പ്ലോട്ടുകളും സഹിതം,
എടുക്കുന്നു; `vignette("crimlab")` ആണ് മൊത്തത്തിലുള്ള പരിചയപ്പെടുത്തൽ.
താഴെ, ഓരോ ഗൈഡും അത് കാണിക്കുന്ന ആദ്യ ഫംഗ്ഷനുകളും.
* അസമത്വങ്ങൾ, ബെഞ്ച്മാർക്കുകൾ, പ്രസിദ്ധീകരിച്ച ഒരു സംഖ്യയുടെ പരിശോധനകൾ:
  സ്റ്റോപ്പുകളിലും ഫലങ്ങളിലുമുള്ള അസമത്വത്തിന്റെ ടെസ്റ്റുകൾ, പ്രസിദ്ധീകരിച്ച
  ഒരു റേഷ്യോയോ പട്ടികയോ അത് പറയുന്നതായി കരുതപ്പെടുന്നതുതന്നെയാണോ
  പറയുന്നത് എന്ന പരിശോധനകൾ (`vodtst()`, `orrisk()`, `outtst()`,
  `thrtst()`, `ibench()`, കൂടാതെ 6 എണ്ണം കൂടി).
* ഫോറൻസിക് തെളിവും ഫോറൻസിക് അക്കൗണ്ടിങ്ങും: ഫോറൻസിക് താരതമ്യങ്ങൾക്കുള്ള
  ലൈക്ലിഹുഡ് റേഷ്യോകൾ, അവ റിപ്പോർട്ട് ചെയ്യുന്ന ഒരു സംവിധാനം എത്ര നന്നായി
  കാലിബ്രേറ്റ് ചെയ്യപ്പെട്ടിരിക്കുന്നു, അത് കാണിക്കുന്ന പ്ലോട്ടുകൾ, സാമ്പത്തിക
  പ്രസ്താവനകളുടെയും ലെഡ്ജറുകളുടെയും ടെസ്റ്റുകൾ (`gtmp()`, `lrpost()`,
  `cllr()`, `cllrmin()`, `lrcal()`, കൂടാതെ 55 എണ്ണം കൂടി).
* ഫോറൻസിക് സ്റ്റാറ്റിസ്റ്റിക്സ്: *Handbook of Forensic Statistics* (Banks,
  Kafadar, Kaye, Tackett, എഡി., 2020, CRC) എന്ന ഗ്രന്ഥത്തിലെ രീതികൾ, അതിലെ
  അധ്യായങ്ങളുടെ ക്രമത്തിൽ, crimlab അവ കണക്കാക്കുന്നതുപോലെ (`smlci()`,
  `bbxerr()`, `rndtst()`, `lrdec()`, `scrlr()`, കൂടാതെ 6 എണ്ണം കൂടി).
* ദൃക്സാക്ഷി തിരിച്ചറിയൽ, ടോക്സിക്കോളജി, ടഫോണമി: ലൈനപ്പുകളുടെ പ്രകടനം,
  ഒരു ടോക്സിക്കോളജി രീതിയുടെ കാലിബ്രേഷൻ, മരണാനന്തര പുനർവിതരണവും
  മരണശേഷമുള്ള സമയവും, മദ്യത്തിന്റെയും ലഹരിമരുന്നിന്റെയും ഉപയോഗം
  (`lnroc()`, `lnsize()`, `txcal()`, `lodimp()`, `pmrrat()`, കൂടാതെ 10
  എണ്ണം കൂടി).
* പോലീസിങ്, പോലീസ് രേഖപ്പെടുത്തിയ കുറ്റകൃത്യങ്ങൾ, പ്രതിരോധം (deterrence):
  ക്ലിയറൻസ് നിരക്കുകൾ, എക്സ്പോഷർ ബൗണ്ടുകൾ, കുറ്റകൃത്യ ഗൗരവവും റിപ്പോർട്ടിങ്ങും,
  പരിശോധനയുടെയോ അറസ്റ്റിന്റെയോ സാധ്യത എങ്ങനെ പിന്തിരിപ്പിക്കുന്നു
  (`clrsmp()`, `expbnd()`, `misrd()`, `rtmhs()`, `crsev()`, കൂടാതെ 8 എണ്ണം
  കൂടി).
* ക്യൂകൾ, ജീവനക്കാരുടെ എണ്ണം, പട്രോൾ വിന്യാസം: ഒരു ഡിമാൻഡ് വക്രത്തിന് എത്ര
  കോൾ-ടേക്കർമാർ, ഡിസ്പാച്ചർമാർ, പട്രോൾ ഉദ്യോഗസ്ഥർ വേണം (`erlq()`,
  `erlstf()`, `erlpri()`, `ptstaf()`, `shmin()`, കൂടാതെ 2 എണ്ണം കൂടി).
* റോഡ് സുരക്ഷ: എക്സ്പോഷർ, സ്ക്രീനിങ്, മുമ്പും-ശേഷവും: AASHTO-യുടെ *Highway
  Safety Manual* (ഒന്നാം പതിപ്പ്, 2010)-ലേതുപോലെ ഗതാഗത നിയമപാലനവും റോഡ്
  സുരക്ഷാ വിശകലനവും (`trfx()`, `trfgr()`, `crtrt()`, `crsev()`,
  `nbreg()`, കൂടാതെ 3 എണ്ണം കൂടി).
* കറക്ഷൻസ്, കസ്റ്റഡി, കോടതി പ്രവാഹം: ഇൻകപ്പാസിറ്റേഷൻ (incapacitation),
  ശിക്ഷാ ഫലങ്ങളുടെ ബൗണ്ടുകൾ, കസ്റ്റഡിയിലും കോടതി കുടിശ്ശികയിലുമുള്ള സ്റ്റോക്കും
  പ്രവാഹവും, Mandela Rules പ്രകാരം ഏകാന്ത തടവ് (segregation) (`incap()`,
  `incapr()`, `sellab()`, `losbnd()`, `sntbnd()`, കൂടാതെ 12 എണ്ണം കൂടി).
* പ്ലേസ്മെന്റ് അസ്ഥിരതയും അലേർട്ട് സങ്കീർണ്ണതയും: കസ്റ്റഡിയിലുള്ള ഒരാളെ ഒരു
  വർഷത്തിനുള്ളിൽ എത്ര തവണ മാറ്റുന്നു, ഒരു രേഖയിൽ എത്ര അലേർട്ടുകൾ ഉണ്ട്,
  ഇവ രണ്ടിൽ നിന്നും എന്ത് ഉണ്ടാകുന്നു (`plcvol()`, `alrtcx()`, `otpyr()`,
  `cntmix()`, `cxvol()`, കൂടാതെ 3 എണ്ണം കൂടി).
* മിക്സഡ് മോഡലുകൾ: എണ്ണ, ബൈനറി മോഡലുകൾക്കൊപ്പം, തുടർച്ചയായ ഒരു ഫലത്തിനുള്ള
  റാൻഡം ഇന്റർസെപ്റ്റ് (`hlmfit()`, `cntmix()`, `mlvlgt()`).
* കോടതികൾ, ശിക്ഷാവിധി, ജീവിതഗതി: ജഡ്ജി-ലീനിയൻസി ഡിസൈനുകൾ, ശിക്ഷാവിധി
  മോഡലുകൾ, പ്രായ-കുറ്റകൃത്യ വക്രം, സഞ്ചിത റിസ്ക്, നീതിന്യായ പൈപ്പ്‌ലൈൻ
  (`jdgiv()`, `jmono()`, `mmshr()`, `pscred()`, `gologt()`, കൂടാതെ 21
  എണ്ണം കൂടി).
* കൂട്ടുകുറ്റകൃത്യ (co-offending) നെറ്റ്‌വർക്കുകൾ: ഒരു കൂട്ടുകുറ്റകൃത്യ
  നെറ്റ്‌വർക്ക് നിർമ്മിക്കുകയും അതിൽ ആരാണ് കേന്ദ്രസ്ഥാനത്ത് എന്ന്
  അളക്കുകയും ചെയ്യൽ (`coofg()`, `ntdeg()`, `ntbtw()`, `ntcls()`,
  `ntevc()`, കൂടാതെ 6 എണ്ണം കൂടി).
* സ്പേഷ്യൽ ജ്യാമിതിയും സെൻട്രോഗ്രഫിയും: ദൂരങ്ങൾ, പ്രൊജക്ഷനുകൾ, കേന്ദ്രങ്ങൾ,
  ദീർഘവൃത്തങ്ങൾ, കുറ്റകൃത്യത്തിന്റെ സ്പേഷ്യൽ വിശകലനം ആരംഭിക്കുന്ന മറ്റ്
  ജ്യാമിതി (`hvdist()`, `cgstat()`, `cgmedn()`, `webpt()`, `sdell()`,
  കൂടാതെ 29 എണ്ണം കൂടി).
* പോയിന്റ് ജ്യാമിതിയും മാപ്പുകളും: WKT ആയി എഴുതിയ കോഓർഡിനേറ്റുകൾ, ഒരു
  നെറ്റ്‌വർക്കും ഇല്ലാതെ തുറക്കുന്ന സ്വയംപര്യാപ്തമായ ഒരൊറ്റ HTML ഫയലായി
  വരച്ച മാപ്പ് സ്പെസിഫിക്കേഷൻ (`ptwkt()`, `svgmap()`, `lfspec()`).
* കുറ്റകൃത്യത്തിന്റെ സ്പേഷ്യൽ വിശകലനം: ഹോട്ട് സ്പോട്ടുകൾ, ക്ലസ്റ്ററുകൾ, near
  repeats: ഹോട്ട് സ്പോട്ടുകൾ, ക്ലസ്റ്ററിങ്, സ്കാൻ സ്റ്റാറ്റിസ്റ്റിക്സ്,
  near-repeat ടെസ്റ്റുകൾ, കുറ്റകൃത്യ സാന്ദ്രതയുടെ പ്രതലങ്ങൾ (`knxnr()`,
  `kdsurf()`, `dbscn()`, `hsper()`, `ebshr()`, കൂടാതെ 33 എണ്ണം കൂടി).
* CrimeStat ശൈലിയിലുള്ള സ്പേഷ്യൽ വിശകലനം: Levine-ന്റെ *CrimeStat IV* മാനുവലിലെ
  (പതിപ്പ് 4.02, National Institute of Justice) റുട്ടീനുകൾ, അധ്യായം
  അധ്യായമായി, സിമുലേറ്റ് ചെയ്ത ഒരു സംഭവ പാറ്റേണിൽ (`cgstat()`, `gmoran()`,
  `nnidx()`, `fzmode()`, `nnhclu()`, കൂടാതെ 5 എണ്ണം കൂടി).
* ജിയോസ്റ്റാറ്റിസ്റ്റിക്സും സ്പേഷ്യൽ എപ്പിഡെമിയോളജിയും: വേരിയോഗ്രാമുകളും
  ക്രിഗിങ്ങും, സ്പേഷ്യൽ ആശ്രിതത്വമുള്ള പ്രദേശതല നിരക്ക് മോഡലുകളും (`vgemp()`,
  `vgfit()`, `okrge()`, `bkrig()`, `krigcv()`, കൂടാതെ 19 എണ്ണം കൂടി).
* റിസ്ക് ഉപകരണങ്ങളും പ്രവചനാത്മക പോലീസിങ്ങും: ഗ്രൂപ്പുകൾക്കിടയിൽ ഒരു റിസ്ക്
  സ്കോറിന്റെ ന്യായബോധം (fairness), അതിന്റെ കാലിബ്രേഷൻ, ഒരു പ്രവചനാത്മക
  പോലീസിങ് നിയമത്തിന്റെ ഓഡിറ്റുകൾ (`fairdf()`, `tmpaud()`, `calaud()`,
  `scrdsp()`, `lipaud()`, കൂടാതെ 32 എണ്ണം കൂടി).
* സ്റ്റാറ്റിസ്റ്റിക്കൽ ലേണിങ്ങ് ഉപയോഗിച്ചുള്ള റിസ്ക് പ്രവചനങ്ങൾ: Berk (2016)-ന്റെ
  നടപടിക്രമങ്ങൾ ഉപയോഗിച്ച് ക്രിമിനൽ ചരിത്ര പ്രവചകങ്ങളിൽ നിന്ന് ഒരു ബൈനറി ഫലം
  (മോചനത്തിനു ശേഷമുള്ള പരാജയം) പ്രവചിക്കൽ (`cartr()`, `rfcls()`,
  `cnftab()`, `sgbst()`, `xpimp()`, കൂടാതെ 1 എണ്ണം കൂടി).
* എണ്ണങ്ങൾ, നിരക്കുകൾ, കേന്ദ്രീകരണം, പ്രസിദ്ധീകരിച്ച പട്ടികകൾ: കൗണ്ട്
  റിഗ്രഷൻ, സ്റ്റാൻഡേർഡൈസ് ചെയ്ത നിരക്കുകൾ, ക്രോസ്-ടേബിളുകൾ, കുറ്റകൃത്യ
  കേന്ദ്രീകരണം, ഡാർക്ക് ഫിഗർ, ബാൻഡുകളായി പ്രസിദ്ധീകരിച്ച പട്ടികകൾ
  (`cntreg()`, `grprr()`, `dastd()`, `sirex()`, `ctabx()`, കൂടാതെ 11 എണ്ണം
  കൂടി).
* മാറ്റ പട്ടികകൾ, റിലീസുകൾക്കിടയിലെ ഡ്രിഫ്റ്റ്, പ്രദേശ മാപ്പുകൾ: പല
  ഫോർമാറ്റുകളിൽ വർഷാവർഷ പട്ടികകൾ, ഡാറ്റയുടെ പുതിയ റിലീസ് ഇപ്പോഴും
  മുമ്പത്തേതിനോട് സാമ്യമുള്ളതാണോ എന്ന ടെസ്റ്റുകൾ, ഒരു പ്രദേശ മാപ്പിന്റെ
  പരിശോധനകൾ (`yoysmry()`, `yoywr()`, `drftks()`, `drftpsi()`,
  `drftchisq()`, കൂടാതെ 4 എണ്ണം കൂടി).
* ഒരു പട്ടിക വിവരിക്കുകയും അതിന്റെ കാറ്റഗറികൾ കേടുകൂടാതെ സൂക്ഷിക്കുകയും
  ചെയ്യൽ: ഒരു ഡാറ്റ ഫ്രെയിമിന്റെ പ്രൊഫൈലുകൾ, ആവൃത്തി, കോറിലേഷൻ പട്ടികകൾ,
  നിശ്ശബ്ദമായി മാറുന്ന കാറ്റഗറികൾക്കെതിരായ സംരക്ഷണങ്ങൾ (`profcols()`,
  `inlhist()`, `freqtbl()`, `cortbl()`, `topcors()`, കൂടാതെ 20 എണ്ണം കൂടി).
* ലേണറുകൾ, പ്രീസെറ്റുകൾ, മെമ്മറിയെക്കാൾ വലിയ ഡാറ്റ: പാക്കേജിൽ തന്നെ എഴുതിയ
  പീനലൈസ്ഡ് റിഗ്രഷനും ഫോറസ്റ്റുകളും, ഒരു മോഡൽ ഫിറ്റ് ചെയ്യുന്നതിനു മുമ്പുള്ള
  പരിശോധനകൾ, ഒറ്റ പാസിൽ വായിക്കുന്ന ഡാറ്റയുടെ സംഗ്രഹങ്ങൾ (`enpath()`,
  `lgtreg()`, `rfor()`, `suplrn()`, `cartr()`, കൂടാതെ 31 എണ്ണം കൂടി).
* കാര്യകാരണ എസ്റ്റിമേറ്റുകളും റിഗ്രഷൻ ഡിസ്കണ്ടിന്യൂയിറ്റിയും: double machine
  learning, ബാലൻസ്, അളക്കാത്തതിനോടുള്ള ഒരു എസ്റ്റിമേറ്റിന്റെ സംവേദനക്ഷമത,
  regression discontinuity (`dmlx()`, `ulcate()`, `cbatt()`, `smdbal()`,
  `evlx()`, കൂടാതെ 22 എണ്ണം കൂടി).
* പരീക്ഷണങ്ങളും നയ വിലയിരുത്തലും: റാൻഡമൈസേഷൻ, പവർ, ഫാൽസിഫിക്കേഷൻ
  ടെസ്റ്റുകൾ, difference-in-differences, ഇവന്റ് സ്റ്റഡികൾ, സിന്തറ്റിക്
  കൺട്രോളുകൾ (`rndalc()`, `blkprm()`, `pwranv()`, `pwrsim()`, `falsctl()`,
  കൂടാതെ 16 എണ്ണം കൂടി).
* കാലത്തിലെ സംഭവങ്ങൾ: സംക്രമണം, പ്രവണതകൾ, പ്രവർത്തനങ്ങൾ: സ്വയം-ഉത്തേജിത
  പ്രക്രിയകൾ, പ്രവണതകൾ, മാറ്റ ബിന്ദുക്കൾ, സർവൈവൽ, പ്രവചനങ്ങൾ, കാലത്തിലെ
  സംഭവങ്ങൾക്കുള്ള മറ്റ് രീതികൾ (`hwkfit()`, `hwkres()`, `hwksim()`,
  `trndrr()`, `stpcp()`, കൂടാതെ 29 എണ്ണം കൂടി).
* പുറത്തുനിന്നുള്ള പട്ടികകൾ: ഒരു crimedata പട്ടികയിലെ പതിനൊന്ന് കോളങ്ങൾ
  പാക്കേജിന്റെ സ്വന്തം രൂപത്തിലേക്ക് വായിക്കുന്നു, കാണാതായ ഏത് കോളവും
  പിശക് സന്ദേശത്തിൽ പേരെടുത്ത് പറയുന്നു (`crimesch()`, `clncolnms()`).
* സർവേകളും സംഗ്രഹ സ്റ്റാറ്റിസ്റ്റിക്സും: ഡിസൈൻ സഹിതമുള്ള സർവേ
  എസ്റ്റിമേറ്റുകൾ, പാക്കേജിന്റെ ബാക്കി ഭാഗം നിർമ്മിച്ചിരിക്കുന്ന സംഗ്രഹ
  സ്റ്റാറ്റിസ്റ്റിക്സ് (`svymx()`, `svypci()`, `svyqual()`, `rscchi()`,
  `strsmp()`, കൂടാതെ 21 എണ്ണം കൂടി).
* തദ്ദേശീയ ജനതയുടെ ആരോഗ്യവും ക്ഷേമവും: First Nations, Inuit, Métis
  ജനതകളുടെ ആരോഗ്യ-ക്ഷേമ പട്ടികകൾ (`sctidy()`, `scests()`, `qltyrcd()`,
  `limfrom()`, `indgap()`, കൂടാതെ 21 എണ്ണം കൂടി).
* വായു മലിനീകരണവും ഒരു കണക്കുകൂട്ടലിന്റെ കാൽപ്പാടും: ഒരു മലിനീകാരിയുടെ
  വ്യാപനം, അതിന് ആരോപിക്കപ്പെടുന്ന ആരോഗ്യ ഭാരം, ഒരു വിശകലനം നടത്തുന്നതിന്റെ
  ഊർജ്ജ-കാർബൺ ചെലവ് (`plmfld()`, `attrfrac()`, `mortdisp()`, `polbrdn()`,
  `polbrdarea()`, കൂടാതെ 6 എണ്ണം കൂടി).
* പാരിസ്ഥിതിക എക്സ്പോഷറും കുറ്റകൃത്യവും: ഒരു പാരിസ്ഥിതിക എക്സ്പോഷറിന്
  കുറ്റകൃത്യത്തിന്മേലുള്ള ഫലം കണക്കാക്കുന്ന ഡിസൈനുകൾ (`ppmlfe()`, `ivfe()`,
  `ppmlcf()`, `expgmm()`, `windiv()`, കൂടാതെ 19 എണ്ണം കൂടി).
* പാരിസ്ഥിതിക കുറ്റകൃത്യം, പാനലുകൾ, തിരച്ചിലും രക്ഷാപ്രവർത്തനവും: പാരിസ്ഥിതിക
  കുറ്റകൃത്യത്തിന് ഉപയോഗിക്കുന്ന പാനൽ മോഡലുകളും ടെസ്റ്റുകളും, ഒരു
  തിരച്ചിൽ-രക്ഷാപ്രവർത്തന പദ്ധതിക്ക് പിന്നിലെ തിരച്ചിൽ സിദ്ധാന്തവും
  (`lmdix()`, `fepnl()`, `pcdtst()`, `gmmpnl()`, `wsctst()`, കൂടാതെ 3
  എണ്ണം കൂടി).
* സ്കെയിലിങ്ങും ഐഡിയൽ പോയിന്റുകളും: യോജിപ്പ് സ്കോറുകൾ, വോട്ടർമാരെയോ
  ജഡ്ജിമാരെയോ ഇനങ്ങളെയോ ഒരു രേഖയിലോ ഒരു തലത്തിലോ സ്ഥാപിക്കുന്ന സ്കെയിലിങ്
  രീതികൾ (`votagr()`, `amscal()`, `bbscal()`, `optcls()`, `ordocl()`,
  കൂടാതെ 58 എണ്ണം കൂടി).
* ബഹുമാന സ്കെയിലിങ്ങും അതിന്റെ അനിശ്ചിതത്വവും: ക്ലാസിക്കൽ, മെട്രിക്,
  ഓർഡിനൽ സ്കെയിലിങ്, Procrustes താരതമ്യം, വ്യക്തിഗത വ്യത്യാസങ്ങൾ,
  ബൂട്ട്സ്ട്രാപ്പ് അനിശ്ചിതത്വം (`procrs()`, `indscl()`, `scboot()`).
* പോലീസ് മേൽനോട്ട റിപ്പോർട്ടുകളും ഓപ്പൺ ഡാറ്റയും: പോലീസ് മേൽനോട്ട
  റിപ്പോർട്ടുകളുടെ വാചകം ഫീൽഡുകളിലേക്ക് വായിക്കൽ, പ്രോജക്റ്റിന്റെ ഓപ്പൺ ഡാറ്റ
  സേവനത്തിലെ പട്ടികകൾ ലോഡ് ചെയ്യൽ (`ovrtxt()`, `ovrdte()`, `ovrsch()`,
  `ovrpar()`, `ovrsoc()`, കൂടാതെ 8 എണ്ണം കൂടി).
* ഷൂ പ്രിന്റുകൾ, ചിത്രങ്ങൾ, ശബ്ദ താരതമ്യം: ഷൂ പ്രിന്റ്, ചിത്ര താരതമ്യം,
  ഫോറൻസിക് ശബ്ദ താരതമ്യത്തിന്റെ ലൈക്ലിഹുഡ് റേഷ്യോകൾ (`pngrd()`,
  `svgpng()`, `pnmrd()`, `shprep()`, `thrbin()`, കൂടാതെ 11 എണ്ണം കൂടി).
* പോലീസ് പ്രവർത്തനങ്ങൾ, ഗതാഗതം, അപകട മോഡലുകൾ: ഒരു പോലീസ് സേവനത്തിന്റെ
  പ്രവർത്തന, ഗതാഗത ഡാറ്റ, റോഡ് സുരക്ഷാ സ്ക്രീനിങ്, അപകട എണ്ണത്തിന്റെയും
  ഗൗരവത്തിന്റെയും മോഡലുകൾ (`erlq()`, `erlcmp()`, `erlcyc()`, `erlinf()`,
  `erlrel()`, കൂടാതെ 46 എണ്ണം കൂടി).
* പ്ലോട്ട് സഹായികൾ, തെളിവുകൾ, ബാക്കിയുള്ളവ: പാക്കേജ് പങ്കിടുന്ന പ്ലോട്ട്
  സഹായികൾ, ഒരു ഫംഗ്ഷന് പിന്നിലെ സിദ്ധാന്തങ്ങൾ, മറ്റൊരു ഗൈഡിലും ഇല്ലാത്ത
  ഫംഗ്ഷനുകൾ (`plotevgrid()`, `plotcoh()`, `proof()`, `updchk()`,
  `hwpwr()`).

## അൽഗോരിതങ്ങൾ

ഇവിടെയുള്ള എല്ലാ രീതികളും പ്രസിദ്ധീകരിക്കപ്പെട്ടവയാണ്, അവയുടെ സഹായ പേജിൽ
ഉദ്ധരിച്ചിരിക്കുന്നു. പാക്കേജ് ചേർക്കുന്നത് ഓരോന്നിന്റെയും ശ്രദ്ധാപൂർവ്വമായ
ഒരു നിർവ്വഹണമാണ്: ആർഗ്യുമെന്റുകൾ R-ലും വീണ്ടും കംപൈൽ ചെയ്ത കേർണലുകളിലും
പരിശോധിക്കപ്പെടുന്നു, വ്യക്തമായ സൂത്രവാക്യത്തിൽ ഓവർഫ്ലോ ചെയ്യുകയോ
റദ്ദാക്കപ്പെടുകയോ (cancellation) ചെയ്യുന്ന അളവുകൾ സ്ഥിരതയുള്ള ഒരു രൂപത്തിൽ
കണക്കാക്കപ്പെടുന്നു, മിക്ക ഫംഗ്ഷനുകളും Lean-ൽ തെളിയിക്കപ്പെട്ട ഐഡന്റിറ്റികളിലോ
ബൗണ്ടുകളിലോ അധിഷ്ഠിതമാണ്, അവയുടെ പേര് `proof()` നൽകുന്നു.

## വേഗത

ഒരേ അളവ് കണക്കാക്കുന്നതായി കണ്ടെത്തിയ മറ്റെല്ലാ പാക്കേജുകൾക്കുമെതിരെ,
സീഡ് നിശ്ചയിച്ച സ്ഥിര ഇൻപുട്ടുകളിലും പ്രായോഗികമായി കാണുന്ന വലുപ്പങ്ങളിലും,
രണ്ടും ഒരേ മൂല്യങ്ങൾ നൽകുന്നുണ്ടെന്ന് പരിശോധിച്ച ശേഷം, `dev/bench.R` ഓരോ
ഫംഗ്ഷന്റെയും സമയം അളക്കുന്നു; നെറ്റ്‌വർക്ക് ഫംഗ്ഷനുകൾക്കായി `dev/bench-net.R`
ഇതുതന്നെ ചെയ്യുന്നു. ആ പാക്കേജുകൾക്കായുള്ള തിരച്ചിൽ, ഓരോ സ്ഥാനാർത്ഥിയും ഒരേ
അളവ് കണക്കാക്കുന്നതിന്റെയോ കണക്കാക്കാത്തതിന്റെയോ കാരണം സഹിതം,
[inst/bench/counterparts.csv](https://github.com/rootcoder007/crimlab/blob/main/inst/bench/counterparts.csv) ആണ്
(`dev/cpart.R` എഴുതിയത്). ഒരു പാക്കേജും ഒരു അളവ് കണക്കാക്കാത്തിടത്ത്,
ഫംഗ്ഷന്റെ സമയം rmorie-ക്കോ സൂത്രവാക്യത്തിന്റെ ഒരു base-R നിർവ്വഹണത്തിനോ
എതിരെ അളക്കുന്നു. മെഷീൻ, ഓരോ റണ്ണിലെയും അതിന്റെ ലോഡ്, മൂന്ന് റണ്ണുകളിലെ
വ്യാപനം എന്നിവ സഹിതമുള്ള പട്ടികകൾ
[inst/bench/bench.md](https://github.com/rootcoder007/crimlab/blob/main/inst/bench/bench.md) (ഒപ്പം `bench.csv`),
`inst/bench/net.csv` എന്നിവയാണ്. താഴെയുള്ള ലിസ്റ്റുകൾ അതേ സ്ക്രിപ്റ്റുകൾ ആ
പട്ടികകളിൽ നിന്ന് എഴുതുന്നു. സ്പേഷ്യൽ ഫംഗ്ഷനുകൾക്കും ലേണറുകൾക്കും സ്വന്തം
വേഗതാ പട്ടികകളുണ്ട്, `inst/bench/sp.csv` (`dev/bench-sp.R`),
`inst/bench/dml.csv`; മൂന്നും അവയുടെ കോളങ്ങൾക്ക് ഒരുപോലെ പേരിടുന്നു.

<!-- bench start: written by dev/bench.R -->
ഒരേ അളവ് കണക്കാക്കുന്നതായി കണ്ടെത്തിയ മറ്റെല്ലാ പാക്കേജുകളെക്കാളും, സമയം അളന്ന എല്ലാ വലുപ്പങ്ങളിലും, കുറഞ്ഞത് പത്തിലൊന്ന് വേഗതയേറിയവ: `gtmp()`, `mixlr()`, `cllr()`, `cllrmin()`, `eceplt()`, `clrsmp()`.

സമയം അളന്ന ഏതെങ്കിലും ഒരു വലുപ്പത്തിൽ മറ്റൊരു പാക്കേജിനെക്കാൾ വേഗതയില്ലാത്തവ: `kinidx()`, `patidx()`, `lrcal()`.

ഒരേ അളവ് കണക്കാക്കുന്ന മറ്റൊരു പാക്കേജും കണ്ടെത്തിയില്ല, അതിനാൽ മറ്റുള്ളവയ്ക്കെതിരെ വേഗതയുടെ അവകാശവാദമില്ല: `vodtst()`, `orrisk()`, `outtst()`, `dspbm()`, `dyadrt()`, `expbnd()`, `misrd()`, `rtmhs()`, `incap()`, `incapr()`, `sellab()`, `losbnd()`, `sntbnd()`, `hzdsel()`, `lrpost()`, `dbsrch()`, `tipplt()`, `proof()`. ഇവയിൽ, rmorie-യുമായി താരതമ്യം ചെയ്യുമ്പോൾ: സമയം അളന്ന എല്ലാ വലുപ്പങ്ങളിലും വേഗതയേറിയവ: `vodtst()`, `orrisk()`, `outtst()`, `dspbm()`, `dyadrt()`, `expbnd()`, `misrd()`, `rtmhs()`, `incapr()`, `sellab()`, `losbnd()`, `sntbnd()`, `hzdsel()`; ഏതെങ്കിലും ഒരു വലുപ്പത്തിൽ വേഗതയില്ലാത്തത്: `incap()`. സൂത്രവാക്യത്തിന്റെ ഒരു base-R നിർവ്വഹണവുമായി താരതമ്യം ചെയ്യുമ്പോൾ: സമയം അളന്ന എല്ലാ വലുപ്പങ്ങളിലും വേഗതയേറിയവ: `dbsrch()`, `proof()`; ഏതെങ്കിലും ഒരു വലുപ്പത്തിൽ വേഗതയില്ലാത്തവ: `lrpost()`, `tipplt()`.
<!-- bench end -->

<!-- netbench start: written by dev/bench-net.R -->
നെറ്റ്‌വർക്കുകൾ, igraph, sna, tnet, netmem എന്നിവയ്ക്കെതിരെ: ഒരേ അളവ് കണക്കാക്കുന്ന എല്ലാ പാക്കേജുകളെക്കാളും, സമയം അളന്ന എല്ലാ വലുപ്പങ്ങളിലും, കുറഞ്ഞത് പത്തിലൊന്ന് വേഗതയേറിയവ, മറ്റേ പാക്കേജ് ഇതിനകം നിർമ്മിച്ച ഒരു ഗ്രാഫിലെ അളവ് മാത്രം കണക്കിലെടുക്കുമ്പോൾ: `ntcls()`, `ntevc()`, `ntcmp()`, `ntlvn()`, `ntmod()`, `ntbrk()`, `coofg()`. ആ കണക്കനുസരിച്ച് ഏതെങ്കിലും ഒരു വലുപ്പത്തിൽ വേഗതയില്ലാത്തവ: `ntdeg()`, `ntbtw()`, `ntcore()`; ഇവയിൽ, crimlab-ന്റെ സമയത്തിൽ ഉൾപ്പെടുന്ന, അതേ ലേബലുകളിൽ നിന്ന് മറ്റേ പാക്കേജിന്റെ ഗ്രാഫ് നിർമ്മിക്കുന്നതുകൂടി കണക്കിലെടുക്കുമ്പോൾ, എല്ലാ വലുപ്പങ്ങളിലും വേഗതയേറിയത്: `ntcore()`. മറ്റൊരു പാക്കേജും കണ്ടെത്തിയില്ല: `ntchg()`.
<!-- netbench end -->

## ജീവിതചക്രം

പരീക്ഷണാത്മകം: പതിപ്പ് 1.0-ന് മുമ്പ് ഫംഗ്ഷൻ പേരുകളും ആർഗ്യുമെന്റുകളും
ഫലങ്ങളും മാറിയേക്കാം. `NEWS.md` ഓരോ മാറ്റവും രേഖപ്പെടുത്തുന്നു.

## ഇൻസ്റ്റലേഷൻ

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

പിന്നീട് കമാൻഡ് അപ്ഡേറ്റ് ചെയ്യാൻ `crimlab update` പ്രവർത്തിപ്പിക്കുക: അത്
ഒരു Homebrew പകർപ്പിനെ brew ഉപയോഗിച്ച് അപ്ഗ്രേഡ് ചെയ്യുന്നു, മറ്റേതൊരു
പാക്കേജ് ചെയ്ത പകർപ്പിന്റെയും ഉടമയായ പാക്കേജ് മാനേജറിന്റെ പേര് പറയുന്നു,
ഇൻസ്റ്റാൾ സ്ക്രിപ്റ്റുകൾ ഉണ്ടാക്കിയ ഒരു പകർപ്പിനെ ഏറ്റവും പുതിയ റിലീസ്
ഉപയോഗിച്ച് മാറ്റിസ്ഥാപിക്കുന്നു, അതിന്റെ ഒപ്പിട്ട `SHA256SUMS`-നെതിരെ
പരിശോധിച്ച ശേഷം. GitHub ലഭ്യമല്ലാത്തപ്പോൾ, റിലീസ് ഫയലുകൾ
`https://crimlab.dev/rel`-ലും ലഭ്യമാക്കുന്നു (ഏറ്റവും പുതിയ റിലീസിന്റെ
ദൈനംദിന പകർപ്പ്); `CRIMLAB_BASE=https://crimlab.dev/rel` ഇൻസ്റ്റാൾ
സ്ക്രിപ്റ്റുകളെ അങ്ങോട്ട് തിരിച്ചുവിടുന്നു.

Java (Maven Central): `io.github.rootcoder007:crimlab`. Debian, Ubuntu, openSUSE: [openSUSE Build Service റിപ്പോസിറ്ററികൾ](https://build.opensuse.org/package/show/home:rootcoder007/crimlab) (കമാൻഡുകൾ `crimlab.dev`-ൽ).

R പാക്കേജിന് ഒരു C++17 കംപൈലർ ആവശ്യമാണ്, R-നൊപ്പം വരുന്നവയല്ലാതെ മറ്റൊരു
R പാക്കേജും ആവശ്യമില്ല.

C, C++ പ്രോഗ്രാമുകൾ അതേ കേർണലുകളുമായി നേരിട്ട് ലിങ്ക് ചെയ്യുന്നു — താഴെ
[C-യിൽ നിന്നും C++-ൽ നിന്നും ഉപയോഗിക്കൽ](#using-it-from-c-and-c) കാണുക.

<a id="using-it-from-c-and-c"></a>

## C-യിൽ നിന്നും C++-ൽ നിന്നും ഉപയോഗിക്കൽ

R കേർണലുകളിലേക്കുള്ള ഒരു ഫ്രണ്ട് എൻഡ് മാത്രമാണ്, അവയ്ക്കുള്ള ഒരു
ആവശ്യകതയല്ല. ഓരോ സ്റ്റാറ്റിസ്റ്റിക്കും `src/crimlab.h`-ലെ ഒരു സാധാരണ C
ഫംഗ്ഷനാണ് — ഒരു എക്സപ്ഷനും അതിർത്തി കടക്കുന്നില്ല, നിങ്ങൾക്കുവേണ്ടി ഒരു
മെമ്മറിയും അനുവദിക്കപ്പെടുന്നില്ല, അതിലെ ഒന്നിനും R-നെക്കുറിച്ച്
അറിയില്ല. കമാൻഡ്-ലൈൻ പ്രോഗ്രാമും R പാക്കേജും ഒരേ ഫംഗ്ഷനുകളെ വിളിക്കുന്നു.

ഇത് ഉപയോഗിക്കാൻ രണ്ട് വഴികൾ:

```bash
# CMake
find_package(crimlab REQUIRED)
target_link_libraries(app PRIVATE crimlab::crimlab)
```

```sh
# pkg-config
cc $(pkg-config --cflags crimlab) app.c $(pkg-config --libs crimlab) -o app
```

രണ്ടിനും ലൈബ്രറി ഒരിക്കൽ ബിൽഡ് ചെയ്ത് ഇൻസ്റ്റാൾ ചെയ്യേണ്ടതുണ്ട്:

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
sudo cmake --install build            # lib, header, .pc and CMake config
```

`make -C cli install` CMake ഇല്ലാതെ ഇതേ ജോലി ചെയ്യുന്നു, ഡിസ്ട്രിബ്യൂഷൻ
പാക്കേജുകൾ ഉപയോഗിക്കുന്നതും അതാണ്. രണ്ടും `crimlab.h`-നെ
`include/crimlab/`-ന് കീഴിൽ ഇൻസ്റ്റാൾ ചെയ്യുന്നു, അതിനാൽ include വരി
`#include <crimlab.h>` ആണ്.

ഇൻസ്റ്റാൾ ചെയ്ത ലൈബ്രറിക്കെതിരെ പരിശോധിച്ച ഒരു പൂർണ്ണ പ്രോഗ്രാം:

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

ഇന്റർഫേസിന്റെ മൂന്ന് ഗുണങ്ങൾ, ഇവയെല്ലാം ഹെഡർ പ്രസ്താവിക്കുകയും `tests/`-ലെ
ടെസ്റ്റ് പ്രയോഗിച്ച് നോക്കുകയും ചെയ്യുന്നു:

- **റിട്ടേൺ കോഡുകൾ, എക്സപ്ഷനുകളല്ല.** `CLAB_OK` കൂടാതെ `CLAB_EARG`,
  `CLAB_EDOM`, `CLAB_EINTR`, `CLAB_ENOMEM`; `clab_strerror(code)` അതിന്റെ
  വിവരണം വാക്കുകളിൽ നൽകുന്നു. തെറ്റായ ഒരു ആർഗ്യുമെന്റ് നിങ്ങൾ പരിശോധിക്കുന്ന
  ഒരു മൂല്യമാണ്, ഒരിക്കലും ഒരു longjmp-ഓ throw-ഓ അല്ല.
- **ഓരോ അറേയും വിളിക്കുന്നയാളുടേതാണ്.** ഇൻപുട്ടുകൾ നിങ്ങൾ നൽകുന്ന
  പോയിന്ററുകളാണ്, ഔട്ട്പുട്ടുകൾ നിങ്ങൾ അനുവദിക്കുന്ന പോയിന്ററുകളാണ്.
  നിങ്ങൾ സ്വതന്ത്രമാക്കേണ്ട ഒന്നും ലൈബ്രറി അനുവദിക്കുന്നില്ല.
- **ഇന്ററപ്റ്റുകൾ നിങ്ങളുടേതാണ്.** `clab_onintr(f, ev)` ദീർഘമായ ലൂപ്പുകൾ
  പരിശോധിക്കുന്ന ഒരു പ്രെഡിക്കേറ്റ് സ്വീകരിക്കുന്നു; R-ന്റെ Ctrl-C ഒരു
  റീസാമ്പ്ലിങ് കേർണലിൽ എത്തുന്നത് ഇങ്ങനെയാണ്. ഒരു C അല്ലെങ്കിൽ C++ ഹോസ്റ്റ്
  സ്വന്തമായതൊന്ന് നൽകുന്നു, അല്ലെങ്കിൽ ഒരിക്കലും നിർത്താതിരിക്കാൻ NULL.

`clab_jrun(name, json)` ആണ് മറ്റേ എൻട്രി പോയിന്റ്: മുഴുവൻ കമാൻഡ്-ലൈൻ
ഉപരിതലവും ഒറ്റ കോളായി, അതിനടുത്തുള്ള `jrun.h`-ൽ ഡിക്ലയർ ചെയ്തത്, ഒരു JSON
ഉത്തരം തിരികെ നൽകുന്നു. `crimlab`-ന്റെ ആർഗ്യുമെന്റ് കൈകാര്യം ചെയ്യലും
പ്രീസെറ്റുകളും വേണമെങ്കിൽ അത് ഉപയോഗിക്കുക; സംഖ്യകൾ വേണമെങ്കിൽ `clab_*`
ഫംഗ്ഷനുകൾ ഉപയോഗിക്കുക.

## ഉദാഹരണങ്ങൾ

### പോലീസിങ്ങിലെ അസമത്വങ്ങൾ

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

### ക്ലിയറൻസ് നിരക്കുകൾ

```r
# both offence types clear better in B, yet B's aggregate rate is lower
clrsmp(clra = c(minor = 90, serious = 20), reca = c(minor = 100, serious = 50),
       clrb = c(minor = 19, serious = 60), recb = c(minor = 20, serious = 140))
```

### കറക്ഷൻസ്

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

### DNA പൊരുത്ത സ്റ്റാറ്റിസ്റ്റിക്സ്

```r
# match probability with the Balding-Nichols correction
gtmp(p = c(D3 = 0.1, vWA = 0.2), q = c(0.3, NA), hom = c(FALSE, TRUE),
     theta = 0.03)

# a likelihood ratio needs a prior before it is a probability
lrpost(lr = 1e6, prior = 1 / 5e6)

# a match found by searching a database
dbsrch(mp = 1e-9, n = 5e6, pop = 3e7)
```

### രക്തബന്ധം, പിതൃത്വം, മിശ്രിതങ്ങൾ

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

### ലൈക്ലിഹുഡ് റേഷ്യോകളുടെ പ്രകടനം

```r
same <- c(50, 200, 8, 0.5)
diff <- c(0.01, 0.2, 1.5, 0.001)
cllr(same, diff)
cllrmin(same, diff)
lrcal(same, diff)
tipplt(same, diff)
eceplt(same, diff)
```

### കൂട്ടുകുറ്റകൃത്യ നെറ്റ്‌വർക്കുകൾ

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

### സ്പേഷ്യൽ ഇൻപുട്ട്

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

സമതല ഫംഗ്ഷനുകൾ ഒരു നീള യൂണിറ്റിലുള്ള കാർട്ടീഷ്യൻ കോഓർഡിനേറ്റുകൾ
അനുമാനിക്കുകയും ആ യൂണിറ്റിൽ നീളങ്ങൾ തിരികെ നൽകുകയും ചെയ്യുന്നു; `lonlat`
ആർഗ്യുമെന്റുള്ള ഫംഗ്ഷനുകൾ രേഖാംശവും അക്ഷാംശവും സ്വയം മീറ്ററിലേക്ക്
പ്രൊജക്റ്റ് ചെയ്യുന്നു (പോയിന്റുകളുടെ കേന്ദ്രത്തെ ആധാരമാക്കിയ ഒരു
സമവിസ്തീർണ്ണ പ്രൊജക്ഷൻ) കേന്ദ്രങ്ങൾ ഡിഗ്രിയിൽ തിരികെ നൽകുന്നു; ഒരു പഠന
ദീർഘചതുരം (`win`) സ്വീകരിക്കുന്ന ഫംഗ്ഷനുകൾ സമതല കോഓർഡിനേറ്റുകൾ മാത്രം
സ്വീകരിക്കുന്നു. എല്ലാം ദ്വിമാനമാണ്.

### ഹോട്ട് സ്പോട്ടുകൾ, സ്ഥല-കാലം, കുറ്റകൃത്യത്തിലേക്കുള്ള യാത്ര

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


### സ്പേഷ്യൽ ഭാരങ്ങളും ഓട്ടോകോറിലേഷനും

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
### Near repeats, ഹോട്ട് സ്പോട്ടുകൾ, സ്കാനുകൾ, സ്പേഷ്യൽ റിഗ്രഷൻ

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

### റിസ്ക് ഉപകരണങ്ങൾ, ട്രേസ് തെളിവ്, സമയം, ഡാറ്റ സ്ക്രീനുകൾ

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

### റിസ്ക് ഉപകരണങ്ങളുടെയും പ്രവചനാത്മക പോലീസിങ്ങിന്റെയും ഓഡിറ്റുകൾ

```r
d <- fairsim(4000, nareas = 24, bias = 0.5, seed = 1)  # a known disparity
fairdf(d$det, d$group, base = "A")$tab[, c("group", "dp", "di", "dilo", "dihi")]
calaud(d$area, d$risk, d$det, d$group, nperm = 499, seed = 1)$groups
scrdsp(d$risk, d$group)$anova
nsbnd(c(a = 0.35, b = 0.55), a = 0.1, b = 0.2)$pairs   # ordered under noise?
impfpr(p = c(a = 0.3, b = 0.5), ppv = 0.6, fnr = 0.25)  # Chouldechova
oaxbd(d$risk, d$truth, d$group, ref = "A")$dec
```

### റിപ്പോർട്ടുകളും ഇൻപുട്ടുകളും പരിശോധിക്കൽ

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

### തെളിവുകൾ

```r
proof("vodtst")
```

## തെളിവുകൾ പരിശോധിക്കൽ

Lean 4 ഫയലുകൾ `inst/lean`-ൽ ആണ് (`system.file("lean", package =
"crimlab")`-ന് കീഴിൽ ഇൻസ്റ്റാൾ ചെയ്യപ്പെടുന്നു).
[elan](https://github.com/leanprover/elan) ഇൻസ്റ്റാൾ ചെയ്തിട്ടുണ്ടെങ്കിൽ:

```sh
cd inst/lean
lake exe cache get   # prebuilt Mathlib, about 5 GB
lake build
```

ഒരു പിശകും `sorry`-യും ഇല്ലാത്ത ഒരു ബിൽഡ് ആണ് പരിശോധന.

## നന്ദി

ഈ മേഖല വളരെ മുമ്പുതന്നെ അടയാളപ്പെടുത്തിയ ഗവേഷകരുടെ ചുമലിലാണ് crimlab
നിൽക്കുന്നത്. രീതികൾ അവരുടേതാണ്, ഓരോ സഹായ പേജും ഉറവിടം പേരെടുത്ത് പറയുന്നു,
ഒരു ഉദ്ധരണിക്ക് വഹിക്കാൻ കഴിയുന്നതിനപ്പുറം ആ പ്രവർത്തനം പാക്കേജിനെ
രൂപപ്പെടുത്തിയിടത്ത്, അത് താഴെ പേരെടുത്ത് പറയുന്നു.

* തദ്ദേശീയ മാനസിക സൗഖ്യത്തിന്റെ എസ്റ്റിമേറ്ററുകൾ University of Toronto-യിലെ
  Dalla Lana School of Public Health-ന്റെ Waakebiness-Bryce Institute for
  Indigenous Health-ലെ പ്രൊഫസർ Suzanne Stewart (Yellowknives Dene First
  Nation), പ്രൊഫസർ Angela Mashford-Pringle (Timiskaming First Nation)
  എന്നിവരുടെ ചട്ടക്കൂടുകൾ പിന്തുടരുന്നു. അവരുടെ ചട്ടക്കൂടുകളെ
  എസ്റ്റിമേറ്ററുകളാക്കി മാറ്റുന്നതിലെ ഏത് പിശകും പാക്കേജിന്റേതാണ്,
  അവരുടേതല്ല.
* നയ-വിലയിരുത്തൽ ഫംഗ്ഷനുകളും അവയുടെ പ്ലോട്ടുകളും (ഇവന്റ് സ്റ്റഡികൾ,
  ഘട്ടംഘട്ടമായുള്ള സ്വീകരണം, Goodman-Bacon പാനൽ, കോഹോർട്ട് ഫലങ്ങൾ,
  leave-one-out, പെർമ്യൂട്ടേഷൻ പരിശോധനകൾ) ക്രിമിനൽ നടപടിക്രമ പരിഷ്കരണത്തെക്കുറിച്ചുള്ള
  പ്രൊഫസർ Ángela Zorro Medina-യുടെ പഠനങ്ങളുടെ ഡിസൈനുകൾ പിന്തുടരുന്നു
  (Zorro Medina 2020; Acosta, Mejia, Zorro Medina 2023).
* `gologt()` ത്രെഷോൾഡ് അനുസരിച്ച് ചരിവുകൾ വ്യത്യാസപ്പെടാവുന്ന ഓർഡിനൽ
  ലോജിറ്റുകൾ, സഞ്ചിതമോ അടുത്തടുത്ത കാറ്റഗറികളുടേതോ, ഫിറ്റ് ചെയ്യുന്നു.
  `acatlg()`, `bayord()` (കൂടാതെ `gologt(fam = "acat")`) അടുത്തടുത്ത
  കാറ്റഗറി രൂപം ഫിറ്റ് ചെയ്യുന്നു, മാക്സിമം ലൈക്ലിഹുഡ് വഴിയും പോസ്റ്റീരിയർ
  ഡ്രോകൾ വഴിയും; കനേഡിയൻ ഫെഡറൽ ജയിലുകളിലെ റിസ്ക്-അസസ്മെന്റ് നിലകൾക്കായി
  O'Connell, Laniyonu (2025) പ്രസിദ്ധീകരിക്കുന്ന സംഭാവ്യതകളെ അതിന്റെ
  പ്രവചിത സംഭാവ്യതകൾ പുനരുൽപ്പാദിപ്പിക്കുന്ന രൂപമാണിത്. പ്രദേശതല
  അവശിഷ്ടങ്ങളിലെ (residuals) സ്പേഷ്യൽ ആശ്രിതത്വത്തിന്റെ ടെസ്റ്റുകൾ
  (`gmoran()`, `lmspd()`) പ്രൊഫസർ Ayobami Laniyonu (2018) Moran's I-യും
  Lagrange multiplier ടെസ്റ്റുകളും ഉപയോഗിച്ച രീതി പിന്തുടരുന്നു.
* ഒരു കസ്റ്റോഡിയൽ ജനസംഖ്യയുടെ സ്റ്റോക്ക്-പ്രവാഹ അളവുകൾ (`stkflw()`: ശരാശരി
  ദൈനംദിന ജനസംഖ്യ, ശരാശരി താമസ ദൈർഘ്യം, അവയെ ബന്ധിപ്പിക്കുന്ന ഐഡന്റിറ്റി)
  Lakner-ന്റെ *A Manual of Statistical Sampling Methods for Corrections
  Planners* (1976)-ലേതാണ്.
* `mndla()` ഏകാന്ത തടവ് പ്ലേസ്മെന്റുകളെ Mandela Rules അനുസരിച്ച് വായിക്കുന്നു.
  സെല്ലിന് പുറത്തുള്ള മണിക്കൂറുകൾ രേഖപ്പെടുത്തിയിട്ടുള്ളിടത്ത്, കാനഡയിലെ
  Structured Intervention Units-ലെ താമസങ്ങൾക്ക് പ്രൊഫസർ Jane B. Sprott,
  പ്രൊഫസർ എമെരിറ്റസ് Anthony N. Doob എന്നിവർ പ്രയോഗിച്ച പ്രവർത്തനപരമായ
  നിർവചനം അത് നൽകുന്നു ([Sprott and
  Doob 2021](https://www.crimsl.utoronto.ca/sites/www.crimsl.utoronto.ca/files/TortureSolitarySIUsSprottDoob23Feb2021_0.pdf));
  ദൈർഘ്യങ്ങളും അലേർട്ടുകളും പ്രസിദ്ധീകരിക്കുന്ന ഒന്റാറിയോയുടെ ഏകാന്ത തടവ്
  പട്ടികകളുടെ വായന പാക്കേജിന്റെ സ്വന്തമാണ്. അവരുടെ റിപ്പോർട്ടുകളും, പ്രൊഫസർ
  Doob അധ്യക്ഷനായിരുന്ന Structured Intervention Unit Implementation
  Advisory Panel-ന്റെ പ്രവർത്തനവും, ഇവിടെയുള്ള ഒന്റാറിയോ പട്ടികകളുടെ
  വിശകലനങ്ങൾക്ക് അടിസ്ഥാനമായി. *Canadian Civil Liberties Association et al.
  v. The Attorney General of Canada* (Federal Court file T-539-20, 2020)
  എന്ന കേസിലെ പ്രൊഫസർ Doob-ന്റെ സത്യവാങ്മൂലത്തിലെ (affidavit) പട്ടികകളിലെ
  പ്രീസെറ്റുകൾ മോചനങ്ങൾ, തടവുകാരുടെ പ്രവാഹം, പ്രായം എന്നിവയുടെ അദ്ദേഹത്തിന്റെ
  വിശകലനങ്ങൾ പുനരുൽപ്പാദിപ്പിക്കുന്നു (`grprr()`, `stkflw()`); തടവ്
  കുറ്റകൃത്യത്തെ പിന്തുടരുന്നുണ്ടോ എന്ന അദ്ദേഹത്തിന്റെ ചോദ്യം `xcser()`,
  `stpcp()` എന്നിവ രണ്ട് ശ്രേണികളിൽ ചോദിക്കുന്നു. പുനഃപരിശോധനകൾ, സെല്ലിന്
  പുറത്തുള്ള മണിക്കൂറുകൾ, Independent External Decision Makers-ന്റെ
  തീരുമാനങ്ങൾ എന്നിവയെക്കുറിച്ചുള്ള Sprott, Doob (2021), Sprott, Doob,
  Iftene (2021) എന്നിവരുടെ വിശകലനങ്ങളെ `rvwtim()`, `entcmp()`, `dmvar()`
  എന്നിവ പൊതു ഫംഗ്ഷനുകളാക്കുന്നു.
* പൊതുസ്ഥാപനങ്ങൾ പ്രസിദ്ധീകരിക്കുന്ന പട്ടികകൾ പ്രീസെറ്റുകൾ വായിക്കുന്നു:
  ഒന്റാറിയോയുടെ Ministry of the Solicitor General (Offender Tracking
  Information System-ൽ നിന്നുള്ള ഏകാന്ത തടവും കസ്റ്റഡി മരണങ്ങളും), Special
  Investigations Unit, Toronto Police Service, Correctional Service of
  Canada, Statistics Canada. പ്രസിദ്ധീകരിച്ച ഒരു കോൺട്രാസ്റ്റിനെ അതിന്റെ
  പട്ടികയുടെ എല്ലാ ലേബലിങ്ങുകൾക്കുമെതിരെ പരിശോധിക്കുന്നത് (`relchk()`) 2023-ൽ
  Ontario Human Rights Commission പ്രസിദ്ധീകരിച്ച തിരുത്തലിൽ നിന്നാണ് അതിന്റെ
  ഉദാഹരണം എടുക്കുന്നത്.
* ഫലങ്ങൾ ഈ R പാക്കേജുകൾക്കെതിരെ പരിശോധിക്കുകയും വേഗത അവയുമായി താരതമ്യം
  ചെയ്യുകയും ചെയ്തു: bacondecomp, cobalt, DasGuptR, data.table, ddml,
  DemoDecomp, did, DRDID, EValue, Familias, fixest, forensim, forrel,
  geosphere, glmnet, grf, igraph, MatchIt, mlr3, netmem, paramlink,
  pedtools, ranger, relSim, sna, spatstat, spdep, SuperLearner, survey,
  tmle, tnet, WeightIt.

തങ്ങളുടെ സമയം നൽകിയ ആളുകൾക്കും നന്ദി: CRAN-ലെ Uwe Ligges-നും
സഹപ്രവർത്തകർക്കും; R-universe-ന് Jeroen Ooms-ന്; rOpenSci-യുടെ റിവ്യൂവിൽ,
അവരുടെ റിവ്യൂകളും ഉപകരണങ്ങളും ഇവിടത്തെ പരിശോധനകളെ രൂപപ്പെടുത്തിയ Mark
Padgham-നും Mauro Lepore-നും; COPR-ലെ സഹായത്തിന് Fedora സമൂഹത്തിന്,
പ്രത്യേകിച്ച് അതിന്റെ സിസ്റ്റം അഡ്മിനിസ്ട്രേറ്റർമാർക്ക്; അഭ്യർത്ഥനകൾക്ക്
മറുപടി നൽകുകയും അവ റിവ്യൂ ചെയ്യുകയും ചെയ്ത CRAN Task Views-ന്റെയും
ഡിസ്ട്രിബ്യൂഷനുകളുടെ പാക്കേജ് ശേഖരങ്ങളുടെയും പരിപാലകർക്ക്; ഈ പ്രവർത്തനം ഒരു
പാക്കേജ് ആകുന്നതിനു മുമ്പ് അത് റിവ്യൂ ചെയ്ത എല്ലാവർക്കും.

ഈ പാക്കേജ് ആശ്രയിക്കുന്ന സാഹിത്യത്തിലേക്ക് പ്രവേശനം നൽകിയതിന് University
of Toronto Libraries-ന് നന്ദി.

കൂടാതെ, ഞങ്ങളിൽ മിക്കവരും ശ്രമിക്കുന്നതിനേക്കാൾ ദൂരം ടെക്സ്റ്റ് ഇന്റർഫേസുകളെ മുന്നോട്ടു നയിക്കുന്ന Tattoy-യുടെ Thomas (Tom) Buckley-Houston-നോടും, ഒരു സ്വതന്ത്ര ഡിസ്ട്രിബ്യൂഷനെ ജീവനോടെ നിർത്തുന്ന T2 SDE-യുടെ René Rebe-യോടും, ഈ പ്രവൃത്തി പാക്കേജ് ചെയ്യാൻ താൽപ്പര്യം കാണിച്ച Awesome-OS-ന്റെ Frank Lemanschik-നോടും നന്ദി: ഈ ആവാസവ്യവസ്ഥയുടെ അസ്വസ്ഥവും സ്വതന്ത്രവുമായ അറ്റം നിലനിർത്തിയതിനും, ഈ ലൈബ്രറി അവിടെ എത്തുമ്പോൾ തുടങ്ങുന്ന സംഭാഷണങ്ങൾക്കും.


## ഉദ്ധരണി

> Ruhela, V. S. *crimlab: Statistical Toolkit for Criminology and Sociolegal Research.*
> R package. <https://github.com/rootcoder007/crimlab>

`citation("crimlab")` ഇൻസ്റ്റാൾ ചെയ്ത പാക്കേജിന്റെ വർഷവും പതിപ്പും സഹിതം ഈ
എൻട്രി നൽകുന്നു.

## ലൈസൻസ്

Copyright 2026 Vansh Singh Ruhela (`rootcoder007`). GNU General Public
License, version 3 or later; `COPYING` കാണുക. SPDX ഐഡന്റിഫയർ
`GPL-3.0-or-later` ആണ്.

## Python-ഉം മറ്റ് ഭാഷകളും

`py/`-ൽ crimlab എന്നുതന്നെ പേരുള്ള ഒരു Python പാക്കേജ് ഉണ്ട്, അത് `src/`-ൽ
നിന്ന് അതേ കേർണലുകൾ കംപൈൽ ചെയ്യുകയും അതേ ഫംഗ്ഷനുകളും ആർഗ്യുമെന്റ് പേരുകളും
ഫലങ്ങളും നൽകുകയും ചെയ്യുന്നു, R-ൽ മാത്രമുള്ള നാല് ഫംഗ്ഷനുകൾ ഒഴികെ:
`frmdl()`, `lrmdl()`, `gaopt()`, `rfimp()`. അതിന്റെ ടെസ്റ്റുകൾ ഓരോ സംഖ്യയും R
പാക്കേജിനെതിരെ പരിശോധിക്കുന്നു. അതിന് റൺടൈം ഡിപൻഡൻസികളൊന്നുമില്ല. `pip
install crimlab` ഉപയോഗിച്ചോ, ഒരു ക്ലോണിൽ നിന്ന് `pip install ./py`
ഉപയോഗിച്ചോ അത് ഇൻസ്റ്റാൾ ചെയ്യുക; ഇൻപുട്ടുകൾ പേര് അനുസരിച്ച് എങ്ങനെ
പൊരുത്തപ്പെടുത്തുന്നു എന്നതിനും R-ൽ നിന്നുള്ള ചുരുക്കം വ്യത്യാസങ്ങൾക്കും
`py/README.md` കാണുക.

എല്ലാ ഭാഷകളിലും ഓരോ ഫംഗ്ഷന്റെയും ഡോക്യുമെന്റേഷൻ അതിന്റെ R സഹായ പേജാണ്:
Python-ലെ `help(crimlab.vodtst)` (സൂത്രവാക്യങ്ങൾ LaTeX-ൽ, `.. math::`),
`go doc crimlab.Vodtst`, `Fns.vodtst(json)`-ന്റെ Javadoc, npm പാക്കേജിന്റെ
ടൈപ്പ് ചെയ്ത ഡിഫോൾട്ട് എക്സ്പോർട്ട്, Rust ഡോക്യുമെന്റേഷൻ (docs.rs-ൽ KaTeX
ടൈപ്പ്സെറ്റ് ചെയ്യുന്ന സൂത്രവാക്യങ്ങൾ) എന്നിവ അതിന്റെ നൊട്ടേഷൻ,
സൂത്രവാക്യങ്ങൾ, വേരിയൻസ്, അൽഗോരിതം, അനുമാനങ്ങൾ, റഫറൻസുകൾ എന്നിവ
വഹിക്കുന്നു; `crimlab help FN` അവ കമാൻഡ് ലൈനിനായി പ്രിന്റ് ചെയ്യുന്നു, `man
crimlab-fn`-ൽ അവയെല്ലാം ഉണ്ട്.

`cli/` കമാൻഡ്-ലൈൻ പ്രോഗ്രാം `crimlab`-ഉം ലൈബ്രറി libcrimlab-ഉം ബിൽഡ്
ചെയ്യുന്നു; അതിന്റെ ഏക എൻട്രി പോയിന്റായ `clab_jrun()` (`cli/jrun.h`)
പാക്കേജിലെ ഒരു ഫംഗ്ഷനെ അതിന്റെ R പേരിലൂടെ, ആർഗ്യുമെന്റുകൾ ഒരു JSON
ഒബ്ജക്റ്റായി നൽകി, പ്രവർത്തിപ്പിക്കുകയും ഫലം JSON ആയി, R-ന്റെ പരിശോധനകളും
സന്ദേശങ്ങളും സഹിതം, തിരികെ നൽകുകയും ചെയ്യുന്നു. `bindings/`-ന് കീഴിലുള്ള
Go, Rust, Java, JavaScript പാക്കേജുകൾ അതിനെ വിളിക്കുന്നു, Python പാക്കേജിലെ
മിക്ക ഫംഗ്ഷനുകളും അങ്ങനെതന്നെ. R-ൽ മാത്രമുള്ള ഏഴെണ്ണം ഒഴികെ R പാക്കേജിലെ
എക്സ്പോർട്ട് ചെയ്ത എല്ലാ ഫംഗ്ഷനുകളും അതിലുണ്ട്: `frmdl()`, `lrmdl()`,
`gaopt()`, `rfimp()`, ഓപ്പറേഷൻസ് പ്രീസെറ്റുകളുടെ സെഷൻ രജിസ്ട്രി (`opsreg()`,
`opsdel()`, `opswr()`). ഒരു ഫലത്തിന്റെ `plot()`-ഉം R-ന്റേത് മാത്രമാണ്;
മറ്റ് പ്ലോട്ട് ഫംഗ്ഷനുകൾ എല്ലാ ഭാഷകളിലും അവ വരയ്ക്കുന്ന ഡാറ്റ തിരികെ
നൽകുന്നു. `plotsvg` അവയെ SVG ആയും `plotpng` PNG ആയും (`scale`, `dpi`,
`file`) വരയ്ക്കുന്നു, പാക്കേജിന്റെ സ്വന്തം റാസ്റ്ററൈസറും സ്ട്രോക്ക്
ഫോണ്ടും (stroke font) ഉപയോഗിച്ച്; `svgpng` ഈ പ്ലോട്ടുകളുടെ SVG വാചകത്തെ
PNG ആക്കി മാറ്റുന്നു. `crimlab -l` അതിലുള്ള ഫംഗ്ഷനുകളും അവയുടെ
ആർഗ്യുമെന്റുകളും ലിസ്റ്റ് ചെയ്യുന്നു, `cli/test.tsv`-ൽ R പാക്കേജ് അവയ്ക്ക്
നൽകുന്ന മൂല്യങ്ങൾ (`dev/clref.R`) ഉണ്ട്, എല്ലാ ഫ്രണ്ട് എൻഡുകളും അവയ്ക്കെതിരെ
ടെസ്റ്റ് ചെയ്യപ്പെടുന്നു. R നൽകുമായിരുന്ന ഒരു മുന്നറിയിപ്പ് ഫലത്തിൽ
`warnings` ആയി, അതിന്റെ സന്ദേശങ്ങളുടെ ഒരു അറേയായി, തിരികെ നൽകുന്നു. R-ന്
പുറത്ത് ഒരു മാട്രിക്സ് അതിന്റെ വരികളുടെ ഒരു അറേയാണ്, വരി-കോളം പേരുകൾ
ഇല്ലാതെ, അതിനാൽ പേരില്ലാത്ത ഒരു മാട്രിക്സിന് R ചെയ്യുന്നതുപോലെ ഒരു ഫലം
അതിന്റെ കോളങ്ങൾക്ക് പേരിടുന്നു; R ഒരു ഫംഗ്ഷനായി സ്വീകരിക്കുന്ന ഒരു
ആർഗ്യുമെന്റിന് (`bandx()`-ന്റെ `stat`) തത്തുല്യമായ ഒന്നില്ല.

    crimlab orrisk --or 2 --rate 0.1 --share 0.3
    echo '{"from": ["a", "a", "b"], "to": ["b", "c", "c"]}' | crimlab ntdeg -j

ഫലം റാൻഡം ആയ ഒരു ഫംഗ്ഷൻ R-ന് പുറത്ത് `seed` സ്വീകരിക്കുന്നു, കാരണം അവിടെ
അത് എടുക്കാൻ R-ന്റെ ഒരു ജനറേറ്റർ ഇല്ല.

<!-- source: README.md SHA256 4bd7302bcbdd3f507002e010dbe43d7d60b5bb97c26eb599228d1018b0031e0b -->
