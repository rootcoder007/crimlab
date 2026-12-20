# crimlab <img src="https://raw.githubusercontent.com/rootcoder007/crimlab/main/man/figures/logo.png" align="right" height="139" alt="crimlab-Hex-Logo" />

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

[English](https://github.com/rootcoder007/crimlab/blob/main/README.md) · [简体中文](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_zh.md) · [繁體中文](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_zh-TW.md) · [日本語](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ja.md) · [한국어](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ko.md) · [Türkçe](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_tr.md) · [Русский](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ru.md) · [Tiếng Việt](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_vi.md) · [ไทย](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_th.md) · **Deutsch** · [Español](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_es.md) · [Français](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_fr.md) · [Українська](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_uk.md) · [Polski](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_pl.md) · [Português (Brasil)](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_pt-BR.md) · [العربية](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ar.md) · [فارسی](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_fa.md) · [Bahasa Indonesia](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_id.md) · [Italiano](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_it.md)
· [Ελληνικά](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_el.md) · [മലയാളം](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ml.md) · [Roman Urdu](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ur-Latn.md) · [Română](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ro.md) · [Български](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_bg.md)

*Diese Übersetzung kann hinter dem englischen README zurückliegen; maßgeblich ist die englische Fassung.*

</div>

</div>

Schätzer, Tests und Prüfungen für Daten aus Polizeibehörden, Gerichten, Gefängnissen, Viktimisierungsbefragungen und forensischen Laboren. Die Berechnungen laufen in einem kompilierten C++17-Kern mit einer schlichten C-Schnittstelle (`src/crimlab.h`); die R-Funktionen prüfen ihre Argumente und rufen ihn auf. Wo eine Identität oder eine Schranke einen maschinell geprüften Beweis in Lean hat, nennt `proof()` das Theorem.

![crimlab in einer Minute: eine Veil-of-Darkness-Tabelle, eine berichtete Odds Ratio, geprüft gegen jede Beschriftung ihrer Tabelle, ein Aufklärungsparadoxon, eine Prüfung kategorialer Daten, eine Kreuztabelle mit einem Intervall für ihren Zusammenhang, Verlegungsvolatilität, eine A-posteriori-Wahrscheinlichkeit aus einem Likelihood-Quotienten, Hotspots, räumliche Autokorrelation, das Kommandozeilenprogramm und die Theoreme hinter einer Funktion](https://raw.githubusercontent.com/rootcoder007/crimlab/main/man/figures/demo.svg)

Damit lässt sich ein Kontrollregister auf Ungleichbehandlung (disparity) testen, DNA- und scorebasierte Evidenz gewichten, eine Maßnahme oder eine Studie evaluieren, ein Risikoscore prüfen, Viktimisierung aus dem NCVS schätzen, und Strafen, kriminelle Karrieren, Haft und Tatorte beschreiben. `vignette("crimlab")` führt durch einige der Funktionsfamilien (Disparitäten, Forensik, Polizeiarbeit, Strafvollzug, Netzwerke, Orte, Risikoinstrumente, Voreinstellungen (presets), indigene Gesundheit, Grafiken und Beweise); die übrigen Leitfäden auf der Website behandeln jede Familie einzeln.

## Eingabedaten

Die meisten Funktionen arbeiten mit aggregierten Daten; andere nehmen Einzeldatensätze (eine Zeile pro Person, Fall, Vorfall, Transaktion oder Interview):

* Zählungen nach Gruppe: Kontrollen, Durchsuchungen, Gewaltanwendungen, registrierte und aufgeklärte Straftaten, Einwohner, Täter und Opfer;
* individuelle Ergebnisse, kodiert als 0 oder 1, mit einer Gruppe oder einer Entscheidung für jede Person: Entlassung, Strafe, erneute Verurteilung;
* Allelfrequenzen und Genotypen an einem oder mehreren Loci;
* Likelihood-Quotienten aus Validierungsvergleichen, deren Quelle bekannt ist;
* Netzwerke als Kantenlisten aus Bezeichnungen (wer mit wem gemeinsam Straftaten beging, wer was an wen weitergab) oder Vorfalltabellen, die die Täter jedes Vorfalls auflisten;
* Punktkoordinaten von Vorfällen, planar oder als Längen- und Breitengrad (Vektoren, Tabellen oder sf-Punkte), mit Zeitpunkten, Gewichten oder Zählungen nach Gebiet;
* Risikoscores mit Ergebnissen und Gruppen, Messungen von Spurenmaterial, Zeitfenster von Ereignissen, berichtete Kennzahlen, Differenzen gematchter Paare und Zählungen über die Zeit.

## Umfang

Jeder Leitfaden behandelt eine Funktionsfamilie, gezeigt mit ihren Beispielen und Grafiken; `vignette("crimlab")` ist der Rundgang. Im Folgenden jeder Leitfaden mit den ersten Funktionen, die er zeigt.
* Disparitäten, Benchmarks und Prüfungen einer berichteten Zahl: Tests auf Disparität bei Kontrollen und Ergebnissen sowie Prüfungen, ob ein veröffentlichter Quotient oder eine Tabelle das aussagt, was man ihr zuschreibt (`vodtst()`, `orrisk()`, `outtst()`, `thrtst()`, `ibench()` und 6 weitere).
* Forensische Evidenz und forensische Buchprüfung: Likelihood-Quotienten für forensische Vergleiche, wie gut ein System, das sie ausgibt, kalibriert ist, die Grafiken, die das zeigen, und die Tests von Jahresabschlüssen und Hauptbüchern (`gtmp()`, `lrpost()`, `cllr()`, `cllrmin()`, `lrcal()` und 55 weitere).
* Forensische Statistik: die Methoden des *Handbook of Forensic Statistics* (Banks, Kafadar, Kaye und Tackett, Hrsg., 2020, CRC), in der Reihenfolge seiner Kapitel, so wie crimlab sie berechnet (`smlci()`, `bbxerr()`, `rndtst()`, `lrdec()`, `scrlr()` und 6 weitere).
* Identifizierung durch Augenzeugen, Toxikologie und Taphonomie: Güte von Gegenüberstellungen, Kalibrierung einer toxikologischen Methode, postmortale Umverteilung und die Liegezeit sowie Alkohol- und Drogenkonsum (`lnroc()`, `lnsize()`, `txcal()`, `lodimp()`, `pmrrat()` und 10 weitere).
* Polizeiarbeit, polizeilich registrierte Kriminalität und Abschreckung: Aufklärungsquoten, Expositionsschranken, Schwere von Kriminalität und Anzeigeverhalten sowie die abschreckende Wirkung des Kontroll- oder Festnahmerisikos (`clrsmp()`, `expbnd()`, `misrd()`, `rtmhs()`, `crsev()` und 8 weitere).
* Warteschlangen, Personalbedarf und Streifenzuteilung: wie viele Notrufannehmer, Disponenten und Streifenbeamte eine Nachfragekurve erfordert (`erlq()`, `erlstf()`, `erlpri()`, `ptstaf()`, `shmin()` und 2 weitere).
* Verkehrssicherheit: Exposition, Screening und Vorher-Nachher-Vergleiche: Verkehrsüberwachung und Verkehrssicherheitsanalyse wie im *Highway Safety Manual* der AASHTO (1. Aufl., 2010) (`trfx()`, `trfgr()`, `crtrt()`, `crsev()`, `nbreg()` und 3 weitere).
* Strafvollzug, Haft und Verfahrensfluss bei Gericht: Inkapazitation, Schranken für Strafwirkungen, Bestand und Fluss in Haft und bei Rückständen der Gerichte sowie Absonderung gemessen an den Mandela-Regeln (Mandela Rules) (`incap()`, `incapr()`, `sellab()`, `losbnd()`, `sntbnd()` und 12 weitere).
* Verlegungsvolatilität und Komplexität von Warnhinweisen: wie oft eine inhaftierte Person innerhalb eines Jahres verlegt wird, wie viele Warnhinweise (alerts) eine Akte trägt und was aus beidem folgt (`plcvol()`, `alrtcx()`, `otpyr()`, `cntmix()`, `cxvol()` und 3 weitere).
* Gemischte Modelle: ein zufälliger Achsenabschnitt für ein stetiges Ergebnis, neben denen für Zähl- und binäre Ergebnisse (`hlmfit()`, `cntmix()`, `mlvlgt()`).
* Gerichte, Strafzumessung und Lebensverlauf: Designs zur Milde von Richtern, Strafzumessungsmodelle, die Alters-Kriminalitäts-Kurve, kumuliertes Risiko und die Strafverfolgungskette (`jdgiv()`, `jmono()`, `mmshr()`, `pscred()`, `gologt()` und 21 weitere).
* Netzwerke gemeinschaftlicher Tatbegehung: Aufbau eines Mittäternetzwerks und Messung, wer darin zentral ist (`coofg()`, `ntdeg()`, `ntbtw()`, `ntcls()`, `ntevc()` und 6 weitere).
* Räumliche Geometrie und Zentrografie: Distanzen, Projektionen, Zentren, Ellipsen und die übrige Geometrie, von der die räumliche Kriminalitätsanalyse ausgeht (`hvdist()`, `cgstat()`, `cgmedn()`, `webpt()`, `sdell()` und 29 weitere).
* Punktgeometrie und Karten: Koordinaten als WKT geschrieben und die Kartenspezifikation, gezeichnet als eine eigenständige HTML-Datei, die sich ganz ohne Netzwerk öffnet (`ptwkt()`, `svgmap()`, `lfspec()`).
* Räumliche Kriminalitätsanalyse: Hotspots, Cluster und Near Repeats: Hotspots, Clusterbildung, Scan-Statistiken, Near-Repeat-Tests und Oberflächen der Kriminalitätsdichte (`knxnr()`, `kdsurf()`, `dbscn()`, `hsper()`, `ebshr()` und 33 weitere).
* Räumliche Analyse im Stil von CrimeStat: die Routinen aus Levines Handbuch *CrimeStat IV* (Version 4.02, National Institute of Justice), Kapitel für Kapitel, an einem simulierten Vorfallmuster (`cgstat()`, `gmoran()`, `nnidx()`, `fzmode()`, `nnhclu()` und 5 weitere).
* Geostatistik und räumliche Epidemiologie: Variogramme und Kriging sowie Modelle von Raten auf Gebietsebene mit räumlicher Abhängigkeit (`vgemp()`, `vgfit()`, `okrge()`, `bkrig()`, `krigcv()` und 19 weitere).
* Risikoinstrumente und Predictive Policing: Fairness eines Risikoscores über Gruppen hinweg, seine Kalibrierung und Prüfungen einer Predictive-Policing-Regel (`fairdf()`, `tmpaud()`, `calaud()`, `scrdsp()`, `lipaud()` und 32 weitere).
* Risikoprognosen mit statistischem Lernen: Prognose eines binären Ergebnisses (Scheitern nach der Entlassung) aus Prädiktoren der Vorstrafengeschichte mit den Verfahren von Berk (2016) (`cartr()`, `rfcls()`, `cnftab()`, `sgbst()`, `xpimp()` und 1 weitere).
* Zählungen, Raten, Konzentration und veröffentlichte Tabellen: Zählregression, standardisierte Raten, Kreuztabellen, Konzentration von Kriminalität, das Dunkelfeld und in Bändern veröffentlichte Tabellen (`cntreg()`, `grprr()`, `dastd()`, `sirex()`, `ctabx()` und 11 weitere).
* Veränderungstabellen, Drift zwischen Veröffentlichungen und Regionenkarten: Vorjahresvergleichstabellen in mehreren Formaten, Tests, ob eine neue Datenveröffentlichung noch der letzten gleicht, und Prüfungen einer Regionenkarte (`yoysmry()`, `yoywr()`, `drftks()`, `drftpsi()`, `drftchisq()` und 4 weitere).
* Eine Tabelle beschreiben und ihre Kategorien intakt halten: Profile eines Data Frames, Häufigkeits- und Korrelationstabellen sowie Schutz vor Kategorien, die sich stillschweigend ändern (`profcols()`, `inlhist()`, `freqtbl()`, `cortbl()`, `topcors()` und 20 weitere).
* Lernverfahren, Voreinstellungen und Daten, die größer als der Arbeitsspeicher sind: penalisierte Regression und Random Forests, im Paket selbst geschrieben, Prüfungen vor der Anpassung eines Modells und Zusammenfassungen von Daten, die in einem Durchgang gelesen werden (`enpath()`, `lgtreg()`, `rfor()`, `suplrn()`, `cartr()` und 31 weitere).
* Kausale Schätzungen und Regressionsdiskontinuität: Double Machine Learning, Balance, Sensitivität einer Schätzung gegenüber nicht Gemessenem und Regressionsdiskontinuität (`dmlx()`, `ulcate()`, `cbatt()`, `smdbal()`, `evlx()` und 22 weitere).
* Experimente und Politikevaluation: Randomisierung, Teststärke, Falsifikationstests, Differenz-von-Differenzen, Ereignisstudien und synthetische Kontrollen (`rndalc()`, `blkprm()`, `pwranv()`, `pwrsim()`, `falsctl()` und 16 weitere).
* Ereignisse in der Zeit: Ansteckung, Trends und Einsatzgeschehen: selbsterregende Prozesse, Trends, Strukturbrüche, Überlebenszeitanalyse, Prognosen und die übrigen Methoden für Ereignisse in der Zeit (`hwkfit()`, `hwkres()`, `hwksim()`, `trndrr()`, `stpcp()` und 29 weitere).
* Tabellen von außen: die elf Spalten einer crimedata-Tabelle, eingelesen in die paketeigene Form, wobei jede fehlende Spalte in der Fehlermeldung genannt wird (`crimesch()`, `clncolnms()`).
* Befragungen und zusammenfassende Statistiken: Befragungsschätzungen mit ihrem Design und die zusammenfassenden Statistiken, auf denen der Rest des Pakets aufbaut (`svymx()`, `svypci()`, `svyqual()`, `rscchi()`, `strsmp()` und 21 weitere).
* Indigene Gesundheit und Wohlbefinden: Tabellen zu Gesundheit und Wohlbefinden von First Nations, Inuit und Métis (`sctidy()`, `scests()`, `qltyrcd()`, `limfrom()`, `indgap()` und 21 weitere).
* Luftverschmutzung und der Fußabdruck einer Berechnung: Ausbreitung eines Schadstoffs, die ihm zugeschriebene Krankheitslast sowie der Energie- und CO₂-Aufwand einer Analyse (`plmfld()`, `attrfrac()`, `mortdisp()`, `polbrdn()`, `polbrdarea()` und 6 weitere).
* Umweltexposition und Kriminalität: Designs, die die Wirkung einer Umweltexposition auf Kriminalität schätzen (`ppmlfe()`, `ivfe()`, `ppmlcf()`, `expgmm()`, `windiv()` und 19 weitere).
* Umweltkriminalität, Paneldaten und Suche und Rettung: Panelmodelle und Tests für Umweltkriminalität sowie die Suchtheorie hinter einem Such- und Rettungsplan (`lmdix()`, `fepnl()`, `pcdtst()`, `gmmpnl()`, `wsctst()` und 3 weitere).
* Skalierung und Idealpunkte: Übereinstimmungswerte und die Skalierungsverfahren, die Abstimmende, Richter oder Items auf einer Linie oder in einer Ebene verorten (`votagr()`, `amscal()`, `bbscal()`, `optcls()`, `ordocl()` und 58 weitere).
* Multidimensionale Skalierung und ihre Unsicherheit: klassische, metrische und ordinale Skalierung, Procrustes-Vergleich, individuelle Unterschiede und Bootstrap-Unsicherheit (`procrs()`, `indscl()`, `scboot()`).
* Berichte der Polizeiaufsicht und offene Daten: der Text von Berichten der Polizeiaufsicht, in Felder eingelesen, und das Laden von Tabellen aus dem Open-Data-Dienst des Projekts (`ovrtxt()`, `ovrdte()`, `ovrsch()`, `ovrpar()`, `ovrsoc()` und 8 weitere).
* Schuhabdrücke, Bilder und Stimmvergleich: Vergleich von Schuhabdrücken und Bildern sowie die Likelihood-Quotienten des forensischen Stimmvergleichs (`pngrd()`, `svgpng()`, `pnmrd()`, `shprep()`, `thrbin()` und 11 weitere).
* Polizeieinsätze, Verkehr und Unfallmodelle: Einsatz- und Verkehrsdaten einer Polizeibehörde, Screening der Verkehrssicherheit und die Modelle für Unfallzahlen und Unfallschwere (`erlq()`, `erlcmp()`, `erlcyc()`, `erlinf()`, `erlrel()` und 46 weitere).
* Grafikhelfer, Beweise und der Rest: die im Paket gemeinsam genutzten Grafikhelfer, die Theoreme hinter einer Funktion und die Funktionen, die in keinem anderen Leitfaden stehen (`plotevgrid()`, `plotcoh()`, `proof()`, `updchk()`, `hwpwr()`).

## Algorithmen

Jede Methode hier ist eine veröffentlichte und auf ihrer Hilfeseite zitiert. Das Paket fügt jeweils eine sorgfältige Implementierung hinzu: Argumente werden in R und noch einmal in den kompilierten Kernels geprüft, Größen, die in der naheliegenden Formel überlaufen oder durch Auslöschung verfälscht werden, werden in einer numerisch stabilen Form berechnet, und die meisten Funktionen beruhen auf Identitäten oder Schranken, die in Lean bewiesen sind und die `proof()` nennt.

## Geschwindigkeit

`dev/bench.R` misst die Laufzeit jeder Funktion gegen jedes andere gefundene Paket, das dieselbe Größe berechnet, auf festen, mit Seed erzeugten Eingaben und in praxisüblichen Größen, nachdem geprüft wurde, dass beide dieselben Werte liefern; `dev/bench-net.R` tut dasselbe für die Netzwerkfunktionen. Die Suche nach diesen Paketen, mit dem Grund, warum jeder Kandidat dieselbe Größe berechnet oder nicht, steht in [inst/bench/counterparts.csv](https://github.com/rootcoder007/crimlab/blob/main/inst/bench/counterparts.csv) (geschrieben von `dev/cpart.R`). Wo kein Paket eine Größe berechnet, wird die Funktion gegen rmorie oder eine Base-R-Implementierung der Formel gemessen. Die Tabellen, mit der Maschine, ihrer Last während jedes Laufs und der Streuung über drei Läufe, sind [inst/bench/bench.md](https://github.com/rootcoder007/crimlab/blob/main/inst/bench/bench.md) (und `bench.csv`) sowie `inst/bench/net.csv`. Die folgenden Listen schreiben dieselben Skripte aus diesen Tabellen. Die räumlichen Funktionen und die Lernverfahren haben eigene Geschwindigkeitstabellen, `inst/bench/sp.csv` (`dev/bench-sp.R`) und `inst/bench/dml.csv`; alle drei benennen ihre Spalten gleich.

Um mindestens ein Zehntel schneller als jedes andere gefundene Paket, das dieselbe Größe berechnet, bei jeder gemessenen Größe: `gtmp()`, `mixlr()`, `cllr()`, `cllrmin()`, `eceplt()`, `clrsmp()`.

Bei mindestens einer gemessenen Größe nicht schneller als ein anderes Paket: `kinidx()`, `patidx()`, `lrcal()`.

Kein anderes Paket gefunden, das dieselbe Größe berechnet, daher kein Geschwindigkeitsanspruch gegenüber anderen Paketen: `vodtst()`, `orrisk()`, `outtst()`, `dspbm()`, `dyadrt()`, `expbnd()`, `misrd()`, `rtmhs()`, `incap()`, `incapr()`, `sellab()`, `losbnd()`, `sntbnd()`, `hzdsel()`, `lrpost()`, `dbsrch()`, `tipplt()`, `proof()`. Davon, verglichen mit rmorie: schneller bei jeder gemessenen Größe: `vodtst()`, `orrisk()`, `outtst()`, `dspbm()`, `dyadrt()`, `expbnd()`, `misrd()`, `rtmhs()`, `incapr()`, `sellab()`, `losbnd()`, `sntbnd()`, `hzdsel()`; bei mindestens einer Größe nicht schneller: `incap()`. Verglichen mit einer Base-R-Implementierung der Formel: schneller bei jeder gemessenen Größe: `dbsrch()`, `proof()`; bei mindestens einer Größe nicht schneller: `lrpost()`, `tipplt()`.

Netzwerke, gegen igraph, sna, tnet und netmem: um mindestens ein Zehntel schneller als jedes Paket, das dasselbe Maß berechnet, bei jeder gemessenen Größe, wobei nur das Maß auf einem Graphen gezählt wird, den das andere Paket bereits aufgebaut hat: `ntcls()`, `ntevc()`, `ntcmp()`, `ntlvn()`, `ntmod()`, `ntbrk()`, `coofg()`. Nach dieser Zählung bei mindestens einer Größe nicht schneller: `ntdeg()`, `ntbtw()`, `ntcore()`; davon, wenn der Aufbau des Graphen des anderen Pakets aus denselben Bezeichnungen mitgezählt wird, den die Zeit von crimlab einschließt, bei jeder Größe schneller: `ntcore()`. Kein anderes Paket gefunden: `ntchg()`.

## Entwicklungsstand

Experimentell: Funktionsnamen, Argumente und Ergebnisse können sich vor Version 1.0 ändern. `NEWS.md` verzeichnet jede Änderung.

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

Um das Kommando später zu aktualisieren, führen Sie `crimlab update` aus: Es aktualisiert eine Homebrew-Installation mit brew, nennt den Paketmanager, dem jede andere paketierte Installation gehört, und ersetzt eine von den Installationsskripten angelegte Kopie durch die neueste Version, geprüft gegen deren signierte `SHA256SUMS`. Wenn GitHub nicht erreichbar ist, werden die Release-Dateien auch unter `https://crimlab.dev/rel` bereitgestellt (eine tägliche Kopie des neuesten Release); `CRIMLAB_BASE=https://crimlab.dev/rel` lenkt die Installationsskripte dorthin.

Java (Maven Central): `io.github.rootcoder007:crimlab`. Debian, Ubuntu und openSUSE: die [Repositorys des openSUSE Build Service](https://build.opensuse.org/package/show/home:rootcoder007/crimlab) (Befehle auf `crimlab.dev`).

Das R-Paket benötigt einen C++17-Compiler und kein R-Paket über die mit R ausgelieferten hinaus.

C- und C++-Programme binden dieselben Kernels direkt ein – siehe [Verwendung aus C und C++](#using-it-from-c-and-c) weiter unten.

<a id="using-it-from-c-and-c"></a>

## Verwendung aus C und C++

R ist eine Oberfläche für die Kernels, keine Voraussetzung für sie. Jede Statistik ist eine schlichte C-Funktion in `src/crimlab.h` – keine Ausnahmen überschreiten die Grenze, kein Speicher wird in Ihrem Namen alloziert, und nichts darin weiß von R. Das Kommandozeilenprogramm und das R-Paket rufen beide dieselben Funktionen auf.

Zwei Wege, sie einzubinden:

```bash
# CMake
find_package(crimlab REQUIRED)
target_link_libraries(app PRIVATE crimlab::crimlab)
```

```sh
# pkg-config
cc $(pkg-config --cflags crimlab) app.c $(pkg-config --libs crimlab) -o app
```

Beide erfordern, dass die Bibliothek einmal gebaut und installiert wird:

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
sudo cmake --install build            # lib, header, .pc and CMake config
```

`make -C cli install` erledigt dasselbe ohne CMake und wird von den Distributionspaketen verwendet. Beide installieren `crimlab.h` unter `include/crimlab/`, sodass die Include-Zeile `#include <crimlab.h>` lautet.

Ein vollständiges Programm, geprüft gegen die installierte Bibliothek:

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

Drei Eigenschaften der Schnittstelle, die alle im Header festgehalten sind und vom Test in `tests/` geprüft werden:

- **Rückgabecodes statt Ausnahmen.** `CLAB_OK` sowie `CLAB_EARG`, `CLAB_EDOM`, `CLAB_EINTR`, `CLAB_ENOMEM`; `clab_strerror(code)` liefert den Wortlaut. Ein ungültiges Argument ist ein Wert, den Sie prüfen, niemals ein longjmp oder ein throw.
- **Der Aufrufer besitzt jedes Array.** Eingaben sind Zeiger, die Sie übergeben, Ausgaben sind Zeiger, die Sie allozieren. Die Bibliothek alloziert nichts, was Sie freigeben müssten.
- **Unterbrechungen liegen bei Ihnen.** `clab_onintr(f, ev)` nimmt ein Prädikat entgegen, das lange Schleifen abfragen; so erreicht das Strg-C von R einen Resampling-Kernel. Ein C- oder C++-Host übergibt sein eigenes oder NULL, um nie anzuhalten.

`clab_jrun(name, json)` ist der andere Einstiegspunkt: die gesamte Kommandozeilen-Oberfläche als ein Aufruf, deklariert in `jrun.h` daneben, mit einer JSON-Antwort. Verwenden Sie ihn, wenn Sie die Argumentbehandlung und die Voreinstellungen von `crimlab` möchten; verwenden Sie die `clab_*`-Funktionen, wenn Sie die Zahlen möchten.

## Beispiele

### Disparitäten in der Polizeiarbeit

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

### Aufklärungsquoten

```r
# both offence types clear better in B, yet B's aggregate rate is lower
clrsmp(clra = c(minor = 90, serious = 20), reca = c(minor = 100, serious = 50),
       clrb = c(minor = 19, serious = 60), recb = c(minor = 20, serious = 140))
```

### Strafvollzug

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

### DNA-Übereinstimmungsstatistiken

```r
# match probability with the Balding-Nichols correction
gtmp(p = c(D3 = 0.1, vWA = 0.2), q = c(0.3, NA), hom = c(FALSE, TRUE),
     theta = 0.03)

# a likelihood ratio needs a prior before it is a probability
lrpost(lr = 1e6, prior = 1 / 5e6)

# a match found by searching a database
dbsrch(mp = 1e-9, n = 5e6, pop = 3e7)
```

### Verwandtschaft, Vaterschaft und Mischspuren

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

### Güte von Likelihood-Quotienten

```r
same <- c(50, 200, 8, 0.5)
diff <- c(0.01, 0.2, 1.5, 0.001)
cllr(same, diff)
cllrmin(same, diff)
lrcal(same, diff)
tipplt(same, diff)
eceplt(same, diff)
```

### Netzwerke gemeinschaftlicher Tatbegehung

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

### Räumliche Eingaben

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

Die planaren Funktionen setzen kartesische Koordinaten in einer Längeneinheit voraus und geben Längen in dieser Einheit zurück; Funktionen mit einem Argument `lonlat` projizieren Längen- und Breitengrad selbst in Meter (eine flächentreue Projektion um das Zentrum der Punkte) und geben Zentren in Grad zurück; Funktionen, die ein Untersuchungsrechteck (`win`) annehmen, akzeptieren nur planare Koordinaten. Alle sind zweidimensional.

### Hotspots, Raum-Zeit und Tatwege (journey to crime)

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

### Räumliche Gewichte und Autokorrelation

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

### Near Repeats, Hotspots, Scans und räumliche Regression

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

### Risikoinstrumente, Spurenmaterial, Zeit und Datenprüfungen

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

### Prüfungen von Risikoinstrumenten und Predictive Policing

```r
d <- fairsim(4000, nareas = 24, bias = 0.5, seed = 1)  # a known disparity
fairdf(d$det, d$group, base = "A")$tab[, c("group", "dp", "di", "dilo", "dihi")]
calaud(d$area, d$risk, d$det, d$group, nperm = 499, seed = 1)$groups
scrdsp(d$risk, d$group)$anova
nsbnd(c(a = 0.35, b = 0.55), a = 0.1, b = 0.2)$pairs   # ordered under noise?
impfpr(p = c(a = 0.3, b = 0.5), ppv = 0.6, fnr = 0.25)  # Chouldechova
oaxbd(d$risk, d$truth, d$group, ref = "A")$dec
```

### Berichte und Eingaben prüfen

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

### Beweise

```r
proof("vodtst")
```

## Die Beweise prüfen

Die Lean-4-Dateien liegen in `inst/lean` (installiert unter `system.file("lean", package = "crimlab")`). Mit installiertem [elan](https://github.com/leanprover/elan):

```sh
cd inst/lean
lake exe cache get   # prebuilt Mathlib, about 5 GB
lake build
```

Ein Build ohne Fehler und ohne `sorry` ist die Prüfung.

## Danksagung

crimlab steht auf den Schultern der Forschenden, die dieses Gebiet lange zuvor vermessen haben. Die Methoden sind ihre, jede Hilfeseite nennt die Quelle, und wo diese Arbeit das Paket über das hinaus geprägt hat, was ein Zitat tragen kann, wird sie unten genannt.

* Die Schätzer für das psychische Wohlbefinden Indigener folgen den Rahmenkonzepten von Professorin Suzanne Stewart (Yellowknives Dene First Nation) und Professorin Angela Mashford-Pringle (Timiskaming First Nation) vom Waakebiness-Bryce Institute for Indigenous Health an der Dalla Lana School of Public Health der University of Toronto. Jeder Fehler bei der Übertragung ihrer Rahmenkonzepte in Schätzer ist der des Pakets, nicht ihrer.
* Die Funktionen zur Politikevaluation und ihre Grafiken (Ereignisstudien, gestaffelte Einführung, das Goodman-Bacon-Panel, Kohortenergebnisse, Leave-one-out- und Permutationsprüfungen) folgen den Designs der Studien von Professorin Ángela Zorro Medina zur Reform des Strafverfahrens (Zorro Medina 2020; Acosta, Mejia und Zorro Medina 2023).
* `gologt()` passt ordinale Logits an, deren Steigungen sich nach Schwelle unterscheiden dürfen, kumulativ oder nach benachbarten Kategorien. `acatlg()` und `bayord()` (sowie `gologt(fam = "acat")`) passen die Form mit benachbarten Kategorien an, per Maximum Likelihood und per Posterior-Ziehungen; es ist die Form, deren vorhergesagte Wahrscheinlichkeiten diejenigen reproduzieren, die O'Connell und Laniyonu (2025) für Risikobewertungsstufen in kanadischen Bundesgefängnissen veröffentlichen. Die Tests auf räumliche Abhängigkeit in Residuen von Gebietsdaten (`gmoran()`, `lmspd()`) folgen der Verwendung, die Professor Ayobami Laniyonu (2018) von Morans I und von Lagrange-Multiplikator-Tests gemacht hat.
* Die Bestands- und Flussmaße einer Gefangenenpopulation (`stkflw()`: durchschnittliche Tagesbelegung, durchschnittliche Verweildauer und die Identität, die beide verbindet) sind die aus Lakners *A Manual of Statistical Sampling Methods for Corrections Planners* (1976).
* `mndla()` liest Absonderungsunterbringungen anhand der Mandela-Regeln (Mandela Rules). Wo die Stunden außerhalb der Zelle erfasst sind, bietet es die operationale Definition an, die Professorin Jane B. Sprott und Professor Emeritus Anthony N. Doob auf Aufenthalte in den Structured Intervention Units Kanadas angewendet haben ([Sprott und Doob 2021](https://www.crimsl.utoronto.ca/sites/www.crimsl.utoronto.ca/files/TortureSolitarySIUsSprottDoob23Feb2021_0.pdf)); die Lesart der Absonderungstabellen Ontarios, die Dauern und Warnhinweise veröffentlichen, ist die eigene des Pakets. Ihre Berichte und die Arbeit des Structured Intervention Unit Implementation Advisory Panel, dessen Vorsitz Professor Doob innehatte, flossen in die Analysen der Tabellen Ontarios hier ein. Die Voreinstellungen zu den Tabellen der eidesstattlichen Erklärung (affidavit) von Professor Doob in *Canadian Civil Liberties Association et al. v. The Attorney General of Canada* (Federal Court, Aktenzeichen T-539-20, 2020) reproduzieren deren Analysen zu Entlassungen, zum Fluss von Gefangenen und zum Alter (`grprr()`, `stkflw()`); ihre Frage, ob Inhaftierung der Kriminalität folgt, stellen `xcser()` und `stpcp()` an zwei Zeitreihen. `rvwtim()`, `entcmp()` und `dmvar()` machen aus den Analysen in Sprott und Doob (2021) und in Sprott, Doob und Iftene (2021) zu Überprüfungen, zu Stunden außerhalb der Zelle und zu den Entscheidungen der Independent External Decision Makers allgemeine Funktionen.
* Die Voreinstellungen lesen Tabellen, die öffentliche Stellen veröffentlichen: das Ministry of the Solicitor General von Ontario (Absonderung und Todesfälle in Haft, aus dem Offender Tracking Information System), die Special Investigations Unit, der Toronto Police Service, der Correctional Service of Canada und Statistics Canada. Die Prüfung eines berichteten Kontrasts gegen jede Beschriftung seiner Tabelle (`relchk()`) nimmt ihren Fall aus der Korrektur, die die Ontario Human Rights Commission 2023 veröffentlichte.
* Die Ergebnisse wurden gegen diese R-Pakete geprüft und die Geschwindigkeit mit ihnen verglichen: bacondecomp, cobalt, DasGuptR, data.table, ddml, DemoDecomp, did, DRDID, EValue, Familias, fixest, forensim, forrel, geosphere, glmnet, grf, igraph, MatchIt, mlr3, netmem, paramlink, pedtools, ranger, relSim, sna, spatstat, spdep, SuperLearner, survey, tmle, tnet und WeightIt.

Dank auch an die Menschen, die ihre Zeit gegeben haben: Uwe Ligges und seine Kolleginnen und Kollegen bei CRAN; Jeroen Ooms für R-universe; Mark Padgham und Mauro Lepore im Review von rOpenSci, deren Reviews und Werkzeuge die Prüfungen hier geprägt haben; die Fedora-Community und besonders ihre Systemadministratoren für ihre Hilfe mit COPR; die Betreuer der CRAN Task Views und der Paketsammlungen der Distributionen, die die Anfragen beantwortet und geprüft haben; und alle, die diese Arbeit begutachtet haben, bevor sie ein Paket war.

Dank an die University of Toronto Libraries für den Zugang zur Literatur, auf die sich dieses Paket stützt.

Und an Thomas (Tom) Buckley-Houston, dessen Tattoy textbasierte Oberflächen weiter treibt, als die meisten von uns es versuchen; René Rebe, dessen T2 SDE eine unabhängige Distribution am Leben hält; und Frank Lemanschik, dessen Awesome-OS Interesse gezeigt hat, diese Arbeit zu paketieren: dafür, dass sie das unbequeme, unabhängige Ende dieses Ökosystems am Laufen halten, und für die Gespräche, die entstehen, wenn die Bibliothek dort auftaucht.


## Zitation

> Ruhela, V. S. *crimlab: Statistical Toolkit for Criminology and Sociolegal Research.*
> R package. <https://github.com/rootcoder007/crimlab>

`citation("crimlab")` liefert diesen Eintrag mit dem Jahr und der Version des installierten Pakets.

## Lizenz

Copyright 2026 Vansh Singh Ruhela (`rootcoder007`). GNU General Public License, Version 3 oder später; siehe `COPYING`. Der SPDX-Bezeichner ist `GPL-3.0-or-later`.

## Python und andere Sprachen

`py/` enthält ein Python-Paket, ebenfalls crimlab genannt, das dieselben Kernels aus `src/` kompiliert und dieselben Funktionen, Argumentnamen und Ergebnisse bietet, mit Ausnahme von vier Funktionen, die es nur in R gibt: `frmdl()`, `lrmdl()`, `gaopt()` und `rfimp()`. Seine Tests prüfen jede Zahl gegen das R-Paket. Es hat keine Laufzeitabhängigkeiten. Installieren Sie es mit `pip install crimlab` oder aus einem Klon mit `pip install ./py`; siehe `py/README.md` dazu, wie Eingaben nach Namen zugeordnet werden, und zu den wenigen Unterschieden zu R.

Die Dokumentation jeder Funktion ist in jeder Sprache ihre R-Hilfeseite: `help(crimlab.vodtst)` in Python (Formeln in LaTeX, `.. math::`), `go doc crimlab.Vodtst`, das Javadoc von `Fns.vodtst(json)`, der typisierte Default-Export des npm-Pakets und die Rust-Dokumentation (Formeln auf docs.rs mit KaTeX gesetzt) enthalten ihre Notation, Formeln, Varianz, ihren Algorithmus, ihre Annahmen und Literaturangaben; `crimlab help FN` gibt sie für die Kommandozeile aus, und `man crimlab-fn` enthält sie alle.

`cli/` baut das Kommandozeilenprogramm `crimlab` und die Bibliothek libcrimlab, deren einziger Einstiegspunkt `clab_jrun()` (`cli/jrun.h`) eine Funktion des Pakets über ihren R-Namen mit ihren Argumenten als JSON-Objekt ausführt und ihr Ergebnis als JSON zurückgibt, mit den Prüfungen und Meldungen von R. Die Go-, Rust-, Java- und JavaScript-Pakete unter `bindings/` rufen sie auf, ebenso die meisten Funktionen des Python-Pakets. Sie enthält jede exportierte Funktion des R-Pakets außer sieben, die es nur in R gibt: `frmdl()`, `lrmdl()`, `gaopt()`, `rfimp()` und die Sitzungsregistrierung der Einsatz-Voreinstellungen (`opsreg()`, `opsdel()`, `opswr()`). `plot()` eines Ergebnisses gibt es ebenfalls nur in R; die anderen Grafikfunktionen geben in jeder Sprache die Daten zurück, die sie zeichnen. `plotsvg` zeichnet sie als SVG und `plotpng` als PNG (`scale`, `dpi`, `file`), mit dem paketeigenen Rasterizer und der eigenen Strichschrift; `svgpng` wandelt SVG-Text dieser Grafiken in PNG um. `crimlab -l` listet die enthaltenen Funktionen und ihre Argumente auf, und `cli/test.tsv` enthält die Werte, die das R-Paket für sie liefert (`dev/clref.R`), gegen die jede Oberfläche getestet wird. Eine Warnung, die R ausgeben würde, wird im Ergebnis als `warnings` zurückgegeben, ein Array ihrer Meldungen. Außerhalb von R ist eine Matrix ein Array ihrer Zeilen, ohne Zeilen- oder Spaltennamen, sodass ein Ergebnis seine Spalten so benennt, wie R es bei einer unbenannten Matrix tut; und ein Argument, das R als Funktion entgegennimmt (das `stat` von `bandx()`), hat keine Entsprechung.

    crimlab orrisk --or 2 --rate 0.1 --share 0.3
    echo '{"from": ["a", "a", "b"], "to": ["b", "c", "c"]}' | crimlab ntdeg -j

Eine Funktion, deren Ergebnis zufällig ist, nimmt außerhalb von R ein `seed` entgegen, da es dort keinen Zufallsgenerator von R gibt, aus dem es gezogen werden könnte.

<!-- source: README.md SHA256 4bd7302bcbdd3f507002e010dbe43d7d60b5bb97c26eb599228d1018b0031e0b -->
