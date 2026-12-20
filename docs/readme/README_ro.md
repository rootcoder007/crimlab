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
· [Ελληνικά](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_el.md) · [മലയാളം](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ml.md) · [Roman Urdu](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ur-Latn.md) · **Română** · [Български](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_bg.md)

*Această traducere poate rămâne în urma README-ului în engleză; versiunea în engleză este cea care face fe.*

</div>

</div>

Estimatori, teste și verificări pentru date provenite de la poliție,
instanțe, penitenciare, anchete de victimizare și laboratoare
criminalistice. Calculele rulează într-un nucleu compilat C++17, cu o
interfață C simplă (`src/crimlab.h`); funcțiile R își verifică argumentele
și îl apelează. Acolo unde o identitate sau o margine are o demonstrație
verificată automat în Lean, `proof()` indică numele teoremei.

![crimlab într-un minut: un tabel veil of darkness, un odds ratio raportat verificat față de fiecare etichetare a tabelului său, un paradox al ratelor de soluționare, un audit al categoriilor, un tabel de contingență cu un interval pentru asocierea sa, volatilitatea plasamentelor, o distribuție a posteriori dintr-un raport de verosimilitate, puncte fierbinți, autocorelare spațială, programul în linie de comandă și teoremele din spatele unei funcții](https://raw.githubusercontent.com/rootcoder007/crimlab/main/man/figures/demo.svg)

Folosiți-l pentru a testa disparitățile dintr-un registru de opriri, a
cântări probe ADN și probe bazate pe scoruri (score-based), a evalua o
politică sau un studiu, a audita un scor de risc, a estima victimizarea din
NCVS și a descrie pedepse, cariere infracționale, detenție și locuri ale
infracțiunilor. `vignette("crimlab")` parcurge câteva dintre familii
(disparități, criminalistică, activitate polițienească, sistem
penitenciar, rețele, locuri, instrumente de evaluare a riscului, preseturi,
sănătatea popoarelor indigene, grafice și demonstrații); celelalte ghiduri,
pe site, tratează pe rând fiecare familie.

## Date de intrare

Majoritatea funcțiilor lucrează pe date agregate; altele primesc
înregistrări (un rând pentru fiecare persoană, cauză, incident, tranzacție
sau interviu):

* numărători pe grupuri: opriri, percheziții, utilizări ale forței,
  infracțiuni înregistrate și soluționate, rezidenți, făptuitori și
  victime;
* rezultate individuale codificate 0 sau 1, cu un grup sau o decizie
  pentru fiecare persoană: eliberare, pedeapsă, recondamnare;
* frecvențe alelice și genotipuri la unul sau mai mulți loci;
* rapoarte de verosimilitate din comparații de validare cu sursă
  cunoscută;
* rețele ca liste de muchii etichetate (cine a comis infracțiuni cu cine,
  cine ce a transmis cui), sau tabele de incidente care enumeră făptuitorii
  fiecărui incident;
* localizări punctuale ale incidentelor, plane sau în longitudine și
  latitudine (vectori, tabele sau puncte sf), cu momente, ponderi sau
  numărători pe zone;
* scoruri de risc cu rezultate și grupuri, măsurători de urme, ferestre
  temporale ale evenimentelor, cifre raportate, diferențe între perechi
  potrivite și numărători în timp.

## Domeniu

Fiecare ghid tratează o familie de funcții, prezentate cu exemplele și
graficele lor; `vignette("crimlab")` este prezentarea de ansamblu. Mai jos,
fiecare ghid cu primele funcții pe care le prezintă.
* Disparități, repere și verificări ale unei cifre raportate: teste de
  disparitate în opriri și rezultate, și verificări că un raport sau un
  tabel publicat spune ceea ce se consideră că spune (`vodtst()`,
  `orrisk()`, `outtst()`, `thrtst()`, `ibench()` și încă 6).
* Probe criminalistice și contabilitate judiciară: rapoarte de
  verosimilitate pentru comparații criminalistice, cât de bine calibrat
  este un sistem care le raportează, graficele care arată acest lucru, și
  testele situațiilor financiare și ale registrelor contabile (`gtmp()`,
  `lrpost()`, `cllr()`, `cllrmin()`, `lrcal()` și încă 55).
* Statistică criminalistică: metodele din *Handbook of Forensic Statistics*
  (Banks, Kafadar, Kaye și Tackett, ed., 2020, CRC), în ordinea
  capitolelor sale, așa cum le calculează crimlab (`smlci()`, `bbxerr()`,
  `rndtst()`, `lrdec()`, `scrlr()` și încă 6).
* Identificarea de către martori oculari, toxicologie și tafonomie:
  performanța recunoașterilor din grup (lineups), calibrarea unei metode
  toxicologice, redistribuirea post-mortem și timpul scurs de la deces, și
  consumul de alcool și droguri (`lnroc()`, `lnsize()`, `txcal()`,
  `lodimp()`, `pmrrat()` și încă 10).
* Activitate polițienească, criminalitate înregistrată de poliție și
  descurajare: rate de soluționare, margini ale expunerii, gravitatea și
  raportarea infracțiunilor, și cum descurajează riscul de control sau de
  arestare (`clrsmp()`, `expbnd()`, `misrd()`, `rtmhs()`, `crsev()` și încă
  8).
* Cozi, necesar de personal și alocarea patrulelor: de câți operatori de
  apeluri, dispeceri și polițiști de patrulă are nevoie o curbă a cererii
  (`erlq()`, `erlstf()`, `erlpri()`, `ptstaf()`, `shmin()` și încă 2).
* Siguranța rutieră: expunere, identificare și înainte-după: controlul
  traficului și analiza siguranței rutiere ca în *Highway Safety Manual* al
  AASHTO (ed. 1, 2010) (`trfx()`, `trfgr()`, `crtrt()`, `crsev()`,
  `nbreg()` și încă 3).
* Sistem penitenciar, detenție și fluxul cauzelor în instanțe:
  incapacitare, margini ale efectelor pedepsei, stoc și flux în detenție și
  în restanțele instanțelor, și izolarea (segregation) în raport cu Regulile
  Mandela (`incap()`, `incapr()`, `sellab()`, `losbnd()`, `sntbnd()` și
  încă 12).
* Volatilitatea plasamentelor și complexitatea alertelor: cât de des este
  mutată o persoană aflată în detenție într-un an, câte alerte conține o
  înregistrare și ce decurge din ambele (`plcvol()`, `alrtcx()`, `otpyr()`,
  `cntmix()`, `cxvol()` și încă 3).
* Modele mixte: o interceptare aleatoare pentru un rezultat continuu, pe
  lângă cele pentru numărători și binare (`hlmfit()`, `cntmix()`,
  `mlvlgt()`).
* Instanțe, individualizarea pedepsei și parcursul vieții: designuri bazate
  pe clemența judecătorilor, modele de individualizare a pedepsei, curba
  vârstă-criminalitate, riscul cumulativ și traseul sistemului de justiție
  (`jdgiv()`, `jmono()`, `mmshr()`, `pscred()`, `gologt()` și încă 21).
* Rețele de participație penală: construirea unei rețele de coautori și
  măsurarea cine ocupă o poziție centrală în ea (`coofg()`, `ntdeg()`,
  `ntbtw()`, `ntcls()`, `ntevc()` și încă 6).
* Geometrie spațială și centrografie: distanțe, proiecții, centre, elipse
  și restul geometriei de la care pornește analiza spațială a
  criminalității (`hvdist()`, `cgstat()`, `cgmedn()`, `webpt()`, `sdell()`
  și încă 29).
* Geometria punctelor și hărți: coordonate scrise ca WKT, și specificația
  hărții desenată ca un singur fișier HTML autonom care se deschide fără
  nicio rețea (`ptwkt()`, `svgmap()`, `lfspec()`).
* Analiza spațială a criminalității: puncte fierbinți, clustere și near
  repeats: puncte fierbinți, grupare, statistici de scanare, teste
  near-repeat și suprafețe ale densității criminalității (`knxnr()`,
  `kdsurf()`, `dbscn()`, `hsper()`, `ebshr()` și încă 33).
* Analiză spațială în stilul CrimeStat: rutinele din manualul *CrimeStat
  IV* al lui Levine (versiunea 4.02, National Institute of Justice),
  capitol cu capitol, pe un singur tipar de incidente simulat (`cgstat()`,
  `gmoran()`, `nnidx()`, `fzmode()`, `nnhclu()` și încă 5).
* Geostatistică și epidemiologie spațială: variograme și kriging, și modele
  ale ratelor la nivel de zonă cu dependență spațială (`vgemp()`,
  `vgfit()`, `okrge()`, `bkrig()`, `krigcv()` și încă 19).
* Instrumente de evaluare a riscului și poliție predictivă: echitatea
  (fairness) unui scor de risc între grupuri, calibrarea sa, și audituri ale
  unei reguli de poliție predictivă (`fairdf()`, `tmpaud()`, `calaud()`,
  `scrdsp()`, `lipaud()` și încă 32).
* Prognoze de risc cu învățare statistică: prognozarea unui rezultat binar
  (eșec după eliberare) din predictori ai antecedentelor penale cu
  procedurile lui Berk (2016) (`cartr()`, `rfcls()`, `cnftab()`, `sgbst()`,
  `xpimp()` și încă 1).
* Numărători, rate, concentrare și tabele publicate: regresie pentru
  numărători, rate standardizate, tabele de contingență, concentrarea
  criminalității, cifra neagră și tabele publicate pe intervale
  (`cntreg()`, `grprr()`, `dastd()`, `sirex()`, `ctabx()` și încă 11).
* Tabele de variație, deriva între ediții și hărți ale regiunilor: tabele
  an la an în mai multe formate, teste că o nouă ediție a datelor seamănă
  încă cu cea precedentă, și verificări ale unei hărți a regiunilor
  (`yoysmry()`, `yoywr()`, `drftks()`, `drftpsi()`, `drftchisq()` și încă
  4).
* Descrierea unui tabel și păstrarea întreagă a categoriilor sale: profiluri
  ale unui data frame, tabele de frecvențe și de corelații, și protecții
  împotriva categoriilor care se schimbă pe tăcute (`profcols()`,
  `inlhist()`, `freqtbl()`, `cortbl()`, `topcors()` și încă 20).
* Modele de învățare, preseturi și date mai mari decât memoria: regresie
  penalizată și păduri aleatoare scrise în pachet, verificări înainte de
  ajustarea unui model, și rezumate ale datelor citite într-o singură
  trecere (`enpath()`, `lgtreg()`, `rfor()`, `suplrn()`, `cartr()` și încă
  31).
* Estimări cauzale și regresie cu discontinuitate: double machine learning,
  echilibrare, sensibilitatea unei estimări la ceea ce nu a fost măsurat, și
  regresie cu discontinuitate (`dmlx()`, `ulcate()`, `cbatt()`,
  `smdbal()`, `evlx()` și încă 22).
* Experimente și evaluarea politicilor: randomizare, putere, teste de
  falsificare, diferența în diferențe, studii de eveniment și controale
  sintetice (`rndalc()`, `blkprm()`, `pwranv()`, `pwrsim()`, `falsctl()` și
  încă 16).
* Evenimente în timp: contagiune, tendințe și operațiuni: procese
  autoexcitante, tendințe, puncte de schimbare, analiză de supraviețuire,
  prognoze și celelalte metode pentru evenimente în timp (`hwkfit()`,
  `hwkres()`, `hwksim()`, `trndrr()`, `stpcp()` și încă 29).
* Tabele din exterior: cele unsprezece coloane ale unui tabel crimedata
  citite în forma proprie a pachetului, cu orice coloană lipsă numită în
  mesajul de eroare (`crimesch()`, `clncolnms()`).
* Anchete și statistici descriptive: estimări din anchete împreună cu
  designul lor, și statisticile descriptive pe care este construit restul
  pachetului (`svymx()`, `svypci()`, `svyqual()`, `rscchi()`, `strsmp()` și
  încă 21).
* Sănătatea și bunăstarea popoarelor indigene: tabele privind sănătatea și
  bunăstarea First Nations, Inuit și Métis (`sctidy()`, `scests()`,
  `qltyrcd()`, `limfrom()`, `indgap()` și încă 21).
* Poluarea aerului și amprenta unui calcul: dispersia unui poluant, povara
  asupra sănătății atribuită acestuia, și costul energetic și de carbon al
  rulării unei analize (`plmfld()`, `attrfrac()`, `mortdisp()`,
  `polbrdn()`, `polbrdarea()` și încă 6).
* Expunerea de mediu și criminalitatea: designuri care estimează efectul
  unei expuneri de mediu asupra criminalității (`ppmlfe()`, `ivfe()`,
  `ppmlcf()`, `expgmm()`, `windiv()` și încă 19).
* Infracțiuni de mediu, date panel și căutare și salvare: modele și teste
  panel folosite pentru infracțiunile de mediu, și teoria căutării din
  spatele unui plan de căutare și salvare (`lmdix()`, `fepnl()`,
  `pcdtst()`, `gmmpnl()`, `wsctst()` și încă 3).
* Scalare și puncte ideale: scoruri de acord și metodele de scalare care
  plasează alegători, judecători sau itemi pe o dreaptă sau într-un plan
  (`votagr()`, `amscal()`, `bbscal()`, `optcls()`, `ordocl()` și încă 58).
* Scalare multidimensională și incertitudinea ei: scalare clasică, metrică
  și ordinală, comparație Procrustes, diferențe individuale și
  incertitudine bootstrap (`procrs()`, `indscl()`, `scboot()`).
* Rapoarte ale organelor de supraveghere a poliției și date deschise:
  citirea în câmpuri a textului rapoartelor de supraveghere a poliției, și
  încărcarea tabelelor din serviciul de date deschise al proiectului
  (`ovrtxt()`, `ovrdte()`, `ovrsch()`, `ovrpar()`, `ovrsoc()` și încă 8).
* Urme de încălțăminte, imagini și compararea vocii: compararea urmelor de
  încălțăminte și a imaginilor, și rapoartele de verosimilitate ale
  comparării criminalistice a vocii (`pngrd()`, `svgpng()`, `pnmrd()`,
  `shprep()`, `thrbin()` și încă 11).
* Operațiuni polițienești, trafic și modele ale accidentelor: date
  operaționale și de trafic ale unui serviciu de poliție, identificarea
  zonelor periculoase și modelele numărului și gravității accidentelor
  (`erlq()`, `erlcmp()`, `erlcyc()`, `erlinf()`, `erlrel()` și încă 46).
* Funcții auxiliare pentru grafice, demonstrații și restul: funcțiile
  auxiliare pentru grafice comune pachetului, teoremele din spatele unei
  funcții, și funcțiile pe care nu le cuprinde niciun alt ghid
  (`plotevgrid()`, `plotcoh()`, `proof()`, `updchk()`, `hwpwr()`).

## Algoritmi

Fiecare metodă de aici este una publicată, citată pe pagina ei de ajutor.
Ceea ce adaugă pachetul este o implementare atentă a fiecăreia: argumentele
sunt verificate în R și din nou în nucleele compilate, mărimile care în
formula evidentă depășesc capacitatea (overflow) sau suferă anulare sunt
calculate într-o formă stabilă, iar majoritatea funcțiilor se sprijină pe
identități sau margini demonstrate în Lean, pe care le indică `proof()`.

## Viteză

`dev/bench.R` cronometrează fiecare funcție față de fiecare alt pachet
găsit care calculează aceeași mărime, pe intrări fixe generate dintr-o
sămânță și la dimensiuni întâlnite în practică, după ce verifică faptul că
cele două dau aceleași valori; `dev/bench-net.R` face același lucru pentru
funcțiile de rețea. Căutarea acelor pachete, cu motivul pentru care fiecare
candidat calculează sau nu aceeași mărime, este
[inst/bench/counterparts.csv](https://github.com/rootcoder007/crimlab/blob/main/inst/bench/counterparts.csv) (scris de
`dev/cpart.R`). Acolo unde niciun pachet nu calculează o mărime, funcția
este cronometrată față de rmorie sau față de o implementare a formulei în
base R. Tabelele, cu mașina, încărcarea ei în timpul fiecărei rulări și
dispersia pe trei rulări, sunt
[inst/bench/bench.md](https://github.com/rootcoder007/crimlab/blob/main/inst/bench/bench.md) (și `bench.csv`) și
`inst/bench/net.csv`. Listele de mai jos sunt scrise de aceleași scripturi
pe baza acelor tabele. Funcțiile spațiale și modelele de învățare au
tabele de viteză proprii, `inst/bench/sp.csv` (`dev/bench-sp.R`) și
`inst/bench/dml.csv`; toate trei își denumesc coloanele la fel.

<!-- bench start: written by dev/bench.R -->
Mai rapide, cu cel puțin o zecime, decât orice alt pachet găsit care calculează aceeași mărime, la fiecare dimensiune cronometrată: `gtmp()`, `mixlr()`, `cllr()`, `cllrmin()`, `eceplt()`, `clrsmp()`.

Nu mai rapide decât un alt pachet la o anumită dimensiune cronometrată: `kinidx()`, `patidx()`, `lrcal()`.

Nu s-a găsit niciun alt pachet care să calculeze aceeași mărime, deci nicio afirmație de viteză față de celelalte: `vodtst()`, `orrisk()`, `outtst()`, `dspbm()`, `dyadrt()`, `expbnd()`, `misrd()`, `rtmhs()`, `incap()`, `incapr()`, `sellab()`, `losbnd()`, `sntbnd()`, `hzdsel()`, `lrpost()`, `dbsrch()`, `tipplt()`, `proof()`. Dintre acestea, comparativ cu rmorie: mai rapide la fiecare dimensiune cronometrată: `vodtst()`, `orrisk()`, `outtst()`, `dspbm()`, `dyadrt()`, `expbnd()`, `misrd()`, `rtmhs()`, `incapr()`, `sellab()`, `losbnd()`, `sntbnd()`, `hzdsel()`; nu mai rapidă la o anumită dimensiune: `incap()`. Comparativ cu o implementare a formulei în base R: mai rapide la fiecare dimensiune cronometrată: `dbsrch()`, `proof()`; nu mai rapide la o anumită dimensiune: `lrpost()`, `tipplt()`.
<!-- bench end -->

<!-- netbench start: written by dev/bench-net.R -->
Rețele, față de igraph, sna, tnet și netmem: mai rapide, cu cel puțin o zecime, decât orice pachet care calculează aceeași măsură, la fiecare dimensiune cronometrată, luând în calcul doar măsura pe un graf pe care celălalt pachet l-a construit deja: `ntcls()`, `ntevc()`, `ntcmp()`, `ntlvn()`, `ntmod()`, `ntbrk()`, `coofg()`. Nu mai rapide la o anumită dimensiune după acest calcul: `ntdeg()`, `ntbtw()`, `ntcore()`; dintre acestea, luând în calcul și construirea grafului celuilalt pachet din aceleași etichete, pe care timpul crimlab o include, mai rapidă la fiecare dimensiune: `ntcore()`. Niciun alt pachet găsit: `ntchg()`.
<!-- netbench end -->

## Ciclu de viață

Experimental: numele funcțiilor, argumentele și rezultatele se pot schimba
înainte de versiunea 1.0. `NEWS.md` consemnează fiecare modificare.

## Instalare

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

Pentru a actualiza ulterior comanda, rulați `crimlab update`: actualizează
o copie Homebrew cu brew, numește managerul de pachete căruia îi aparține
orice altă copie împachetată, și înlocuiește o copie creată de scripturile
de instalare cu cea mai nouă versiune, verificată față de `SHA256SUMS`
semnat al acesteia. Când GitHub nu poate fi accesat, fișierele versiunii
sunt servite și la `https://crimlab.dev/rel` (o copie zilnică a celei mai
recente versiuni); `CRIMLAB_BASE=https://crimlab.dev/rel` direcționează
scripturile de instalare acolo.

Java (Maven Central): `io.github.rootcoder007:crimlab`. Debian, Ubuntu și openSUSE: [depozitele openSUSE Build Service](https://build.opensuse.org/package/show/home:rootcoder007/crimlab) (comenzi pe `crimlab.dev`).

Pachetul R are nevoie de un compilator C++17 și de niciun pachet R în afara
celor care vin cu R.

Programele C și C++ se leagă direct de aceleași nuclee — vedeți
[Utilizarea din C și C++](#using-it-from-c-and-c) mai jos.

<a id="using-it-from-c-and-c"></a>

## Utilizarea din C și C++

R este una dintre interfețele către nuclee, nu o condiție pentru ele.
Fiecare statistică este o funcție C simplă în `src/crimlab.h` — nicio
excepție nu traversează granița, nu se alocă memorie în numele
dumneavoastră și nimic din ea nu știe de R. Programul în linie de comandă
și pachetul R apelează aceleași funcții.

Două moduri de a-l folosi:

```bash
# CMake
find_package(crimlab REQUIRED)
target_link_libraries(app PRIVATE crimlab::crimlab)
```

```sh
# pkg-config
cc $(pkg-config --cflags crimlab) app.c $(pkg-config --libs crimlab) -o app
```

Oricare dintre ele are nevoie ca biblioteca să fie compilată și instalată o
dată:

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
sudo cmake --install build            # lib, header, .pc and CMake config
```

`make -C cli install` face aceeași treabă fără CMake și este ceea ce
folosesc pachetele distribuțiilor. Ambele instalează `crimlab.h` sub
`include/crimlab/`, deci linia de includere este `#include <crimlab.h>`.

Un program complet, verificat cu biblioteca instalată:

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

Trei proprietăți ale interfeței, toate enunțate de antet și verificate de
testul din `tests/`:

- **Coduri de retur, nu excepții.** `CLAB_OK` și `CLAB_EARG`, `CLAB_EDOM`,
  `CLAB_EINTR`, `CLAB_ENOMEM`; `clab_strerror(code)` dă descrierea în
  cuvinte. Un argument greșit este o valoare pe care o verificați, niciodată
  un longjmp sau un throw.
- **Apelantul deține fiecare tablou.** Intrările sunt pointeri pe care îi
  transmiteți, ieșirile sunt pointeri pe care îi alocați. Biblioteca nu
  alocă nimic ce ar trebui să eliberați.
- **Întreruperile vă aparțin.** `clab_onintr(f, ev)` primește un predicat
  pe care buclele lungi îl interoghează; așa ajunge Ctrl-C din R la un
  nucleu de reeșantionare. O gazdă C sau C++ transmite propriul predicat,
  sau NULL pentru a nu se opri niciodată.

`clab_jrun(name, json)` este celălalt punct de intrare: întreaga suprafață
a liniei de comandă ca un singur apel, declarat în `jrun.h` alături, care
întoarce un răspuns JSON. Folosiți-l când vreți tratarea argumentelor și
preseturile din `crimlab`; folosiți funcțiile `clab_*` când vreți cifrele.

## Exemple

### Disparități în activitatea polițienească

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

### Rate de soluționare

```r
# both offence types clear better in B, yet B's aggregate rate is lower
clrsmp(clra = c(minor = 90, serious = 20), reca = c(minor = 100, serious = 50),
       clrb = c(minor = 19, serious = 60), recb = c(minor = 20, serious = 140))
```

### Sistem penitenciar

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

### Statistici de potrivire ADN

```r
# match probability with the Balding-Nichols correction
gtmp(p = c(D3 = 0.1, vWA = 0.2), q = c(0.3, NA), hom = c(FALSE, TRUE),
     theta = 0.03)

# a likelihood ratio needs a prior before it is a probability
lrpost(lr = 1e6, prior = 1 / 5e6)

# a match found by searching a database
dbsrch(mp = 1e-9, n = 5e6, pop = 3e7)
```

### Rudenie, paternitate și amestecuri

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

### Performanța rapoartelor de verosimilitate

```r
same <- c(50, 200, 8, 0.5)
diff <- c(0.01, 0.2, 1.5, 0.001)
cllr(same, diff)
cllrmin(same, diff)
lrcal(same, diff)
tipplt(same, diff)
eceplt(same, diff)
```

### Rețele de participație penală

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

### Intrări spațiale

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

Funcțiile plane presupun coordonate carteziene într-o singură unitate de
lungime și întorc lungimi în acea unitate; funcțiile cu un argument
`lonlat` proiectează singure longitudinea și latitudinea în metri (o
proiecție echivalentă centrată pe centrul punctelor) și întorc centre în
grade; funcțiile care primesc un dreptunghi de studiu (`win`) acceptă doar
coordonate plane. Toate sunt bidimensionale.

### Puncte fierbinți, spațiu-timp și drumul spre infracțiune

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


### Ponderi spațiale și autocorelare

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
### Near repeats, puncte fierbinți, scanări și regresie spațială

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

### Instrumente de evaluare a riscului, urme, timp și filtrarea datelor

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

### Audituri ale instrumentelor de evaluare a riscului și ale poliției predictive

```r
d <- fairsim(4000, nareas = 24, bias = 0.5, seed = 1)  # a known disparity
fairdf(d$det, d$group, base = "A")$tab[, c("group", "dp", "di", "dilo", "dihi")]
calaud(d$area, d$risk, d$det, d$group, nperm = 499, seed = 1)$groups
scrdsp(d$risk, d$group)$anova
nsbnd(c(a = 0.35, b = 0.55), a = 0.1, b = 0.2)$pairs   # ordered under noise?
impfpr(p = c(a = 0.3, b = 0.5), ppv = 0.6, fnr = 0.25)  # Chouldechova
oaxbd(d$risk, d$truth, d$group, ref = "A")$dec
```

### Verificarea rapoartelor și a datelor de intrare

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

### Demonstrații

```r
proof("vodtst")
```

## Verificarea demonstrațiilor

Fișierele Lean 4 se află în `inst/lean` (instalate sub
`system.file("lean", package = "crimlab")`). Cu
[elan](https://github.com/leanprover/elan) instalat:

```sh
cd inst/lean
lake exe cache get   # prebuilt Mathlib, about 5 GB
lake build
```

O compilare fără nicio eroare și fără `sorry` este verificarea.

## Mulțumiri

crimlab stă pe umerii cercetătorilor care au cartografiat acest teren cu
mult înaintea lui. Metodele le aparțin, fiecare pagină de ajutor numește
sursa, iar acolo unde munca lor a modelat pachetul dincolo de ceea ce poate
transmite o citare, ea este menționată mai jos.

* Estimatorii bunăstării mintale a popoarelor indigene urmează cadrele
  conceptuale ale profesoarei Suzanne Stewart (Yellowknives Dene First
  Nation) și ale profesoarei Angela Mashford-Pringle (Timiskaming First
  Nation), de la Waakebiness-Bryce Institute for Indigenous Health din
  cadrul Dalla Lana School of Public Health a Universității din Toronto.
  Orice eroare în transformarea cadrelor lor în estimatori aparține
  pachetului, nu lor.
* Funcțiile de evaluare a politicilor și graficele lor (studii de
  eveniment, adoptare eșalonată, panoul Goodman-Bacon, rezultate pe
  cohorte, verificări leave-one-out și de permutare) urmează designurile
  studiilor profesoarei Ángela Zorro Medina privind reforma procedurii
  penale (Zorro Medina 2020; Acosta, Mejia și Zorro Medina 2023).
* `gologt()` ajustează logiți ordinali ale căror pante pot diferi în
  funcție de prag, cumulativi sau cu categorii adiacente. `acatlg()` și
  `bayord()` (și `gologt(fam = "acat")`) ajustează forma cu categorii
  adiacente, prin verosimilitate maximă și prin extrageri din distribuția a
  posteriori; este forma ale cărei probabilități prezise le reproduc pe cele
  pe care O'Connell și Laniyonu (2025) le publică pentru nivelurile de
  evaluare a riscului din penitenciarele federale canadiene. Testele de
  dependență spațială în reziduurile pe zone (`gmoran()`, `lmspd()`)
  urmează modul în care profesorul Ayobami Laniyonu (2018) a folosit I-ul
  lui Moran și testele multiplicatorului Lagrange.
* Măsurile de stoc și flux ale unei populații aflate în detenție
  (`stkflw()`: populația medie zilnică, durata medie a șederii și
  identitatea care le leagă) sunt cele din *A Manual of Statistical
  Sampling Methods for Corrections Planners* al lui Lakner (1976).
* `mndla()` citește plasările în izolare în raport cu Regulile Mandela.
  Acolo unde orele petrecute în afara celulei sunt înregistrate, oferă
  definiția operațională pe care profesoara Jane B. Sprott și profesorul
  emerit Anthony N. Doob au aplicat-o șederilor în Structured Intervention
  Units din Canada ([Sprott și
  Doob 2021](https://www.crimsl.utoronto.ca/sites/www.crimsl.utoronto.ca/files/TortureSolitarySIUsSprottDoob23Feb2021_0.pdf));
  citirea tabelelor de izolare din Ontario, care publică durate și alerte,
  aparține pachetului. Rapoartele lor, și activitatea Structured
  Intervention Unit Implementation Advisory Panel prezidat de profesorul
  Doob, au stat la baza analizelor tabelelor din Ontario de aici.
  Preseturile pe tabelele din declarația sub jurământ (affidavit) a
  profesorului Doob în *Canadian Civil Liberties Association et al. v. The
  Attorney General of Canada* (Federal Court file T-539-20, 2020)
  reproduc analizele sale privind eliberările, fluxul deținuților și vârsta
  (`grprr()`, `stkflw()`); întrebarea sa, dacă încarcerarea urmează
  criminalitatea, este pusă pentru două serii de `xcser()` și `stpcp()`.
  `rvwtim()`, `entcmp()` și `dmvar()` transformă în funcții generale
  analizele din Sprott și Doob (2021) și din Sprott, Doob și Iftene (2021)
  privind revizuirile, orele petrecute în afara celulei și deciziile
  Independent External Decision Makers.
* Preseturile citesc tabele publicate de organisme publice: Ministry of the
  Solicitor General din Ontario (izolare și decese în detenție, din
  Offender Tracking Information System), Special Investigations Unit,
  Toronto Police Service, Correctional Service of Canada și Statistics
  Canada. Verificarea unui contrast raportat față de fiecare etichetare a
  tabelului său (`relchk()`) își ia cazul din corectura publicată de Ontario
  Human Rights Commission în 2023.
* Rezultatele au fost verificate față de aceste pachete R, iar viteza
  comparată cu ele: bacondecomp, cobalt, DasGuptR, data.table, ddml,
  DemoDecomp, did, DRDID, EValue, Familias, fixest, forensim, forrel,
  geosphere, glmnet, grf, igraph, MatchIt, mlr3, netmem, paramlink,
  pedtools, ranger, relSim, sna, spatstat, spdep, SuperLearner, survey,
  tmle, tnet și WeightIt.

Mulțumiri, de asemenea, celor care și-au dăruit timpul: lui Uwe Ligges și
colegilor săi de la CRAN; lui Jeroen Ooms, pentru R-universe; lui Mark
Padgham și lui Mauro Lepore, în evaluarea rOpenSci, ale căror evaluări și
instrumente au dat formă verificărilor de aici; comunității Fedora, și mai
ales administratorilor ei de sistem, pentru ajutorul cu COPR; întreținătorilor
CRAN Task Views și ai colecțiilor de pachete ale distribuțiilor care au
răspuns solicitărilor și le-au examinat; și tuturor celor care au evaluat
această lucrare înainte ca ea să devină un pachet.

Mulțumiri University of Toronto Libraries pentru accesul la literatura pe
care se sprijină acest pachet.

Și lui Thomas (Tom) Buckley-Houston, al cărui Tattoy împinge interfețele text mai departe decât încearcă majoritatea dintre noi; lui René Rebe, al cărui T2 SDE ține în viață o distribuție independentă; și lui Frank Lemanschik, al cărui Awesome-OS s-a arătat interesat să împacheteze această lucrare: pentru că țin în funcțiune capătul incomod și independent al acestui ecosistem, și pentru conversațiile care apar când biblioteca ajunge acolo.


## Citare

> Ruhela, V. S. *crimlab: Statistical Toolkit for Criminology and Sociolegal Research.*
> R package. <https://github.com/rootcoder007/crimlab>

`citation("crimlab")` dă această intrare cu anul și versiunea pachetului
instalat.

## Licență

Copyright 2026 Vansh Singh Ruhela (`rootcoder007`). GNU General Public
License, version 3 or later; vedeți `COPYING`. Identificatorul SPDX este
`GPL-3.0-or-later`.

## Python și alte limbaje

`py/` conține un pachet Python, numit tot crimlab, care compilează aceleași
nuclee din `src/` și oferă aceleași funcții, nume de argumente și
rezultate, cu excepția a patru funcții care există doar în R: `frmdl()`,
`lrmdl()`, `gaopt()` și `rfimp()`. Testele sale verifică fiecare număr față
de pachetul R. Nu are dependențe de execuție. Instalați-l cu
`pip install crimlab`, sau dintr-o clonă cu `pip install ./py`; vedeți
`py/README.md` pentru modul în care intrările sunt potrivite după nume și
pentru puținele diferențe față de R.

Documentația fiecărei funcții în fiecare limbaj este pagina sa de ajutor
din R: `help(crimlab.vodtst)` în Python (formule în LaTeX, `.. math::`),
`go doc crimlab.Vodtst`, Javadoc-ul pentru `Fns.vodtst(json)`, exportul
implicit tipizat al pachetului npm și documentația Rust (formule culese cu
KaTeX pe docs.rs) conțin notația, formulele, varianța, algoritmul, ipotezele
și referințele ei; `crimlab help FN` le afișează pentru linia de comandă,
iar `man crimlab-fn` le conține pe toate.

`cli/` construiește programul în linie de comandă `crimlab` și biblioteca
libcrimlab, al cărei unic punct de intrare `clab_jrun()` (`cli/jrun.h`)
rulează o funcție a pachetului după numele ei din R, cu argumentele sale ca
obiect JSON, și întoarce rezultatul ca JSON, cu verificările și mesajele
din R. Pachetele Go, Rust, Java și JavaScript din `bindings/` o apelează, la
fel ca majoritatea funcțiilor pachetului Python. Conține fiecare funcție
exportată a pachetului R, cu excepția a șapte care există doar în R:
`frmdl()`, `lrmdl()`, `gaopt()`, `rfimp()` și registrul de sesiune al
preseturilor operaționale (`opsreg()`, `opsdel()`, `opswr()`). Și `plot()`
al unui rezultat ține doar de R; celelalte funcții grafice întorc, în
fiecare limbaj, datele pe care le desenează. `plotsvg` le desenează ca SVG
și `plotpng` ca PNG (`scale`, `dpi`, `file`), cu rasterizatorul și fontul
vectorial din linii (stroke font) proprii pachetului; `svgpng` transformă
textul SVG al acestor grafice în PNG. `crimlab -l` enumeră funcțiile pe
care le conține și argumentele lor, iar `cli/test.tsv` conține valorile pe
care pachetul R le dă pentru ele (`dev/clref.R`), față de care este testată
fiecare interfață. Un avertisment pe care l-ar da R este întors în rezultat
ca `warnings`, un tablou cu mesajele sale. În afara R, o matrice este un
tablou al rândurilor ei, fără nume de rânduri sau de coloane, astfel încât
un rezultat își denumește coloanele așa cum o face R pentru o matrice fără
nume; iar un argument pe care R îl primește ca funcție (`stat` din
`bandx()`) nu are echivalent.

    crimlab orrisk --or 2 --rate 0.1 --share 0.3
    echo '{"from": ["a", "a", "b"], "to": ["b", "c", "c"]}' | crimlab ntdeg -j

O funcție al cărei rezultat este aleator primește `seed` în afara R, unde nu
există un generator al R din care să fie extras.

<!-- source: README.md SHA256 4bd7302bcbdd3f507002e010dbe43d7d60b5bb97c26eb599228d1018b0031e0b -->
