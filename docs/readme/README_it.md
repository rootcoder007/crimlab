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

[English](https://github.com/rootcoder007/crimlab/blob/main/README.md) · [简体中文](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_zh.md) · [繁體中文](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_zh-TW.md) · [日本語](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ja.md) · [한국어](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ko.md) · [Türkçe](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_tr.md) · [Русский](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ru.md) · [Tiếng Việt](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_vi.md) · [ไทย](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_th.md) · [Deutsch](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_de.md) · [Español](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_es.md) · [Français](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_fr.md) · [Українська](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_uk.md) · [Polski](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_pl.md) · [Português (Brasil)](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_pt-BR.md) · [العربية](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ar.md) · [فارسی](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_fa.md) · [Bahasa Indonesia](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_id.md) · **Italiano**
· [Ελληνικά](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_el.md) · [മലയാളം](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ml.md) · [Roman Urdu](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ur-Latn.md) · [Română](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ro.md) · [Български](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_bg.md)

*Questa traduzione può non essere aggiornata rispetto al README inglese; fa fede la versione inglese.*

</div>

</div>

Stimatori, test e controlli per dati provenienti da forze di polizia,
tribunali, carceri, indagini di vittimizzazione e laboratori forensi. I
calcoli vengono eseguiti in un nucleo compilato in C++17 con una semplice
interfaccia C (`src/crimlab.h`); le funzioni R controllano i propri
argomenti e lo richiamano. Dove un'identità o un limite ha una
dimostrazione verificata automaticamente in Lean, `proof()` indica il nome
del teorema.

![crimlab in un minuto: una tabella veil of darkness, un odds ratio riportato verificato rispetto a ogni etichettatura della sua tabella, un paradosso dei tassi di risoluzione, un audit delle categorie, una tabella a doppia entrata con un intervallo per la sua associazione, la volatilità delle collocazioni, una distribuzione a posteriori da un rapporto di verosimiglianza, hot spot, autocorrelazione spaziale, il programma da riga di comando e i teoremi alla base di una funzione](https://raw.githubusercontent.com/rootcoder007/crimlab/main/man/figures/demo.svg)

Si usa per verificare disparità in un registro di fermi, pesare prove del
DNA e prove basate su punteggi (score-based), valutare una politica o una
sperimentazione, sottoporre ad audit un punteggio di rischio, stimare la
vittimizzazione dalla NCVS e descrivere condanne, carriere criminali,
detenzione e luoghi del crimine. `vignette("crimlab")` illustra alcune
delle famiglie (disparità, scienze forensi, attività di polizia, sistema
penitenziario, reti, luoghi, strumenti di valutazione del rischio, preset,
salute dei popoli indigeni, grafici e dimostrazioni); le altre guide, sul
sito web, trattano ciascuna famiglia a turno.

## Dati di input

La maggior parte delle funzioni lavora su dati aggregati; altre accettano
record (una riga per persona, caso, episodio, transazione o intervista):

* conteggi per gruppo: fermi, perquisizioni, usi della forza, reati
  registrati e risolti, residenti, autori e vittime;
* esiti individuali codificati come 0 o 1, con un gruppo o una decisione
  per ciascuna persona: scarcerazione, condanna, nuova condanna;
* frequenze alleliche e genotipi in uno o più loci;
* rapporti di verosimiglianza da confronti di validazione di origine nota;
* reti come liste di archi etichettati (chi ha commesso reati con chi, chi
  ha passato cosa a chi), o tabelle di episodi che elencano gli autori di
  ciascun episodio;
* localizzazioni puntuali degli episodi, piane o in longitudine e
  latitudine (vettori, tabelle o punti sf), con tempi, pesi o conteggi per
  area;
* punteggi di rischio con esiti e gruppi, misure di tracce, finestre
  temporali di eventi, cifre riportate, differenze tra coppie appaiate e
  conteggi nel tempo.

## Ambito

Ogni guida tratta una famiglia di funzioni, mostrate con i loro esempi e
grafici; `vignette("crimlab")` è la panoramica. Di seguito, ogni guida con
le prime funzioni che presenta.
* Disparità, benchmark e controlli di un numero riportato: test di
  disparità nei fermi e negli esiti, e controlli che un rapporto o una
  tabella pubblicati dicano ciò che si ritiene dicano (`vodtst()`,
  `orrisk()`, `outtst()`, `thrtst()`, `ibench()` e altre 6).
* Prove forensi e contabilità forense: rapporti di verosimiglianza per
  confronti forensi, quanto è ben calibrato un sistema che li riporta, i
  grafici che lo mostrano, e i test di bilanci e libri contabili (`gtmp()`,
  `lrpost()`, `cllr()`, `cllrmin()`, `lrcal()` e altre 55).
* Statistica forense: i metodi dell'*Handbook of Forensic Statistics*
  (Banks, Kafadar, Kaye e Tackett, a cura di, 2020, CRC), nell'ordine dei
  suoi capitoli, così come li calcola crimlab (`smlci()`, `bbxerr()`,
  `rndtst()`, `lrdec()`, `scrlr()` e altre 6).
* Identificazione da parte di testimoni oculari, tossicologia e tafonomia:
  prestazioni delle ricognizioni (lineup), calibrazione di un metodo
  tossicologico, ridistribuzione post mortem e tempo trascorso dalla morte,
  e consumo di alcol e droghe (`lnroc()`, `lnsize()`, `txcal()`,
  `lodimp()`, `pmrrat()` e altre 10).
* Attività di polizia, criminalità registrata dalla polizia e deterrenza:
  tassi di risoluzione, limiti di esposizione, gravità dei reati e
  denuncia, e come il rischio di controllo o di arresto dissuade
  (`clrsmp()`, `expbnd()`, `misrd()`, `rtmhs()`, `crsev()` e altre 8).
* Code, dotazione di personale e assegnazione delle pattuglie: quanti
  operatori di centrale, dispatcher e agenti di pattuglia richiede una
  curva di domanda (`erlq()`, `erlstf()`, `erlpri()`, `ptstaf()`,
  `shmin()` e altre 2).
* Sicurezza stradale: esposizione, screening e prima-dopo: controllo del
  traffico e analisi della sicurezza stradale come nell'*Highway Safety
  Manual* dell'AASHTO (1ª ed., 2010) (`trfx()`, `trfgr()`, `crtrt()`,
  `crsev()`, `nbreg()` e altre 3).
* Sistema penitenziario, detenzione e flussi giudiziari: incapacitazione,
  limiti agli effetti della pena, stock e flussi nella detenzione e negli
  arretrati giudiziari, e isolamento (segregation) alla luce delle Regole
  Mandela (`incap()`, `incapr()`, `sellab()`, `losbnd()`, `sntbnd()` e altre
  12).
* Volatilità delle collocazioni e complessità delle segnalazioni: quanto
  spesso una persona detenuta viene trasferita in un anno, quante
  segnalazioni (alert) contiene un fascicolo, e cosa ne consegue
  (`plcvol()`, `alrtcx()`, `otpyr()`, `cntmix()`, `cxvol()` e altre 3).
* Modelli misti: un'intercetta casuale per un esito continuo, accanto a
  quelli per conteggi e binari (`hlmfit()`, `cntmix()`, `mlvlgt()`).
* Tribunali, commisurazione della pena e corso di vita: disegni basati sulla
  clemenza dei giudici, modelli di commisurazione della pena, la curva
  età-criminalità, il rischio cumulativo e il percorso della giustizia
  (`jdgiv()`, `jmono()`, `mmshr()`, `pscred()`, `gologt()` e altre 21).
* Reti di correità: costruire una rete di correità e misurare chi vi occupa
  una posizione centrale (`coofg()`, `ntdeg()`, `ntbtw()`, `ntcls()`,
  `ntevc()` e altre 6).
* Geometria spaziale e centrografia: distanze, proiezioni, centri, ellissi
  e il resto della geometria da cui parte l'analisi spaziale del crimine
  (`hvdist()`, `cgstat()`, `cgmedn()`, `webpt()`, `sdell()` e altre 29).
* Geometria dei punti e mappe: coordinate scritte come WKT, e la specifica
  della mappa disegnata come un unico file HTML autonomo che si apre senza
  alcuna rete (`ptwkt()`, `svgmap()`, `lfspec()`).
* Analisi spaziale del crimine: hot spot, cluster e near repeat: hot spot,
  clustering, statistiche di scansione, test di near-repeat e superfici di
  densità del crimine (`knxnr()`, `kdsurf()`, `dbscn()`, `hsper()`,
  `ebshr()` e altre 33).
* Analisi spaziale in stile CrimeStat: le procedure del manuale *CrimeStat
  IV* di Levine (versione 4.02, National Institute of Justice), capitolo per
  capitolo, su un unico pattern di episodi simulato (`cgstat()`,
  `gmoran()`, `nnidx()`, `fzmode()`, `nnhclu()` e altre 5).
* Geostatistica ed epidemiologia spaziale: variogrammi e kriging, e modelli
  di tassi a livello di area con dipendenza spaziale (`vgemp()`, `vgfit()`,
  `okrge()`, `bkrig()`, `krigcv()` e altre 19).
* Strumenti di valutazione del rischio e polizia predittiva: equità di un
  punteggio di rischio tra gruppi, la sua calibrazione, e audit di una
  regola di polizia predittiva (`fairdf()`, `tmpaud()`, `calaud()`,
  `scrdsp()`, `lipaud()` e altre 32).
* Previsioni del rischio con l'apprendimento statistico: previsione di un
  esito binario (fallimento dopo la scarcerazione) a partire da predittori
  della storia criminale con le procedure di Berk (2016) (`cartr()`,
  `rfcls()`, `cnftab()`, `sgbst()`, `xpimp()` e 1 altra).
* Conteggi, tassi, concentrazione e tabelle pubblicate: regressione per
  conteggi, tassi standardizzati, tabelle a doppia entrata, concentrazione
  del crimine, il numero oscuro e tabelle pubblicate per classi
  (`cntreg()`, `grprr()`, `dastd()`, `sirex()`, `ctabx()` e altre 11).
* Tabelle delle variazioni, deriva tra rilasci e mappe delle regioni:
  tabelle anno su anno in diversi formati, test che un nuovo rilascio dei
  dati somigli ancora al precedente, e controlli di una mappa delle regioni
  (`yoysmry()`, `yoywr()`, `drftks()`, `drftpsi()`, `drftchisq()` e altre
  4).
* Descrivere una tabella e mantenerne integre le categorie: profili di un
  data frame, tabelle di frequenza e di correlazione, e protezioni contro
  categorie che cambiano silenziosamente (`profcols()`, `inlhist()`,
  `freqtbl()`, `cortbl()`, `topcors()` e altre 20).
* Learner, preset e dati più grandi della memoria: regressione penalizzata
  e foreste scritte nel pacchetto, controlli prima di stimare un modello, e
  riepiloghi di dati letti in un solo passaggio (`enpath()`, `lgtreg()`,
  `rfor()`, `suplrn()`, `cartr()` e altre 31).
* Stime causali e regressione con discontinuità: double machine learning,
  bilanciamento, sensibilità di una stima a ciò che non è stato misurato, e
  regressione con discontinuità (`dmlx()`, `ulcate()`, `cbatt()`,
  `smdbal()`, `evlx()` e altre 22).
* Esperimenti e valutazione delle politiche: randomizzazione, potenza, test
  di falsificazione, differenze nelle differenze, event study e controlli
  sintetici (`rndalc()`, `blkprm()`, `pwranv()`, `pwrsim()`, `falsctl()` e
  altre 16).
* Eventi nel tempo: contagio, tendenze e operazioni: processi
  autoeccitanti, tendenze, punti di cambiamento, analisi di sopravvivenza,
  previsioni e gli altri metodi per eventi nel tempo (`hwkfit()`,
  `hwkres()`, `hwksim()`, `trndrr()`, `stpcp()` e altre 29).
* Tabelle esterne: le undici colonne di una tabella crimedata lette nella
  forma propria del pacchetto, con ogni colonna mancante indicata
  nell'errore (`crimesch()`, `clncolnms()`).
* Indagini campionarie e statistiche riassuntive: stime campionarie con il
  loro disegno, e le statistiche riassuntive su cui è costruito il resto del
  pacchetto (`svymx()`, `svypci()`, `svyqual()`, `rscchi()`, `strsmp()` e
  altre 21).
* Salute e benessere dei popoli indigeni: tabelle sulla salute e il
  benessere di First Nations, Inuit e Métis (`sctidy()`, `scests()`,
  `qltyrcd()`, `limfrom()`, `indgap()` e altre 21).
* Inquinamento atmosferico e impronta di un calcolo: dispersione di un
  inquinante, il carico sanitario a esso attribuito, e il costo in energia
  e carbonio dell'esecuzione di un'analisi (`plmfld()`, `attrfrac()`,
  `mortdisp()`, `polbrdn()`, `polbrdarea()` e altre 6).
* Esposizione ambientale e criminalità: disegni che stimano l'effetto di
  un'esposizione ambientale sulla criminalità (`ppmlfe()`, `ivfe()`,
  `ppmlcf()`, `expgmm()`, `windiv()` e altre 19).
* Criminalità ambientale, panel e ricerca e soccorso: modelli e test panel
  usati per la criminalità ambientale, e la teoria della ricerca alla base
  di un piano di ricerca e soccorso (`lmdix()`, `fepnl()`, `pcdtst()`,
  `gmmpnl()`, `wsctst()` e altre 3).
* Scaling e punti ideali: indici di accordo e i metodi di scaling che
  collocano elettori, giudici o item su una retta o in un piano
  (`votagr()`, `amscal()`, `bbscal()`, `optcls()`, `ordocl()` e altre 58).
* Scaling multidimensionale e la sua incertezza: scaling classico, metrico
  e ordinale, confronto di Procuste, differenze individuali e incertezza
  bootstrap (`procrs()`, `indscl()`, `scboot()`).
* Rapporti degli organi di controllo sulla polizia e open data: lettura in
  campi del testo dei rapporti degli organi di controllo sulla polizia, e
  caricamento delle tabelle del servizio open data del progetto
  (`ovrtxt()`, `ovrdte()`, `ovrsch()`, `ovrpar()`, `ovrsoc()` e altre 8).
* Impronte di calzature, immagini e confronto vocale: confronto di impronte
  di calzature e di immagini, e i rapporti di verosimiglianza del confronto
  vocale forense (`pngrd()`, `svgpng()`, `pnmrd()`, `shprep()`, `thrbin()`
  e altre 11).
* Operazioni di polizia, traffico e modelli degli incidenti: dati operativi
  e di traffico di un corpo di polizia, screening della sicurezza stradale
  e i modelli del numero e della gravità degli incidenti (`erlq()`,
  `erlcmp()`, `erlcyc()`, `erlinf()`, `erlrel()` e altre 46).
* Funzioni di supporto per i grafici, dimostrazioni e il resto: le funzioni
  di supporto per i grafici condivise dal pacchetto, i teoremi alla base di
  una funzione, e le funzioni che nessun'altra guida contiene
  (`plotevgrid()`, `plotcoh()`, `proof()`, `updchk()`, `hwpwr()`).

## Algoritmi

Ogni metodo qui presente è un metodo pubblicato, citato nella sua pagina di
aiuto. Ciò che il pacchetto aggiunge è un'implementazione accurata di
ciascuno: gli argomenti vengono controllati in R e di nuovo nei kernel
compilati, le quantità che nella formula ovvia vanno in overflow o
subiscono cancellazione vengono calcolate in forma stabile, e la maggior
parte delle funzioni si basa su identità o limiti dimostrati in Lean, che
`proof()` indica.

## Velocità

`dev/bench.R` misura i tempi di ogni funzione rispetto a ogni altro
pacchetto trovato che calcola la stessa quantità, su input fissi generati
da un seme e a dimensioni che si incontrano nella pratica, dopo aver
verificato che i due diano gli stessi valori; `dev/bench-net.R` fa lo
stesso per le funzioni di rete. La ricerca di quei pacchetti, con il motivo
per cui ciascun candidato calcola o non calcola la stessa quantità, è in
[inst/bench/counterparts.csv](https://github.com/rootcoder007/crimlab/blob/main/inst/bench/counterparts.csv) (scritto da
`dev/cpart.R`). Dove nessun pacchetto calcola una quantità, la funzione è
cronometrata rispetto a rmorie o a un'implementazione della formula in base
R. Le tabelle, con la macchina, il suo carico durante ogni esecuzione e la
dispersione su tre esecuzioni, sono
[inst/bench/bench.md](https://github.com/rootcoder007/crimlab/blob/main/inst/bench/bench.md) (e `bench.csv`) e
`inst/bench/net.csv`. Gli elenchi seguenti sono scritti dagli stessi script
a partire da quelle tabelle. Le funzioni spaziali e i learner hanno tabelle
di velocità proprie, `inst/bench/sp.csv` (`dev/bench-sp.R`) e
`inst/bench/dml.csv`; tutte e tre nominano le colonne allo stesso modo.

<!-- bench start: written by dev/bench.R -->
Più veloci, di almeno un decimo, di ogni altro pacchetto trovato che calcola la stessa quantità, a ogni dimensione misurata: `gtmp()`, `mixlr()`, `cllr()`, `cllrmin()`, `eceplt()`, `clrsmp()`.

Non più veloci di un altro pacchetto a qualche dimensione misurata: `kinidx()`, `patidx()`, `lrcal()`.

Nessun altro pacchetto trovato che calcola la stessa quantità, quindi nessuna affermazione di velocità rispetto agli altri: `vodtst()`, `orrisk()`, `outtst()`, `dspbm()`, `dyadrt()`, `expbnd()`, `misrd()`, `rtmhs()`, `incap()`, `incapr()`, `sellab()`, `losbnd()`, `sntbnd()`, `hzdsel()`, `lrpost()`, `dbsrch()`, `tipplt()`, `proof()`. Di queste, rispetto a rmorie: più veloci a ogni dimensione misurata: `vodtst()`, `orrisk()`, `outtst()`, `dspbm()`, `dyadrt()`, `expbnd()`, `misrd()`, `rtmhs()`, `incapr()`, `sellab()`, `losbnd()`, `sntbnd()`, `hzdsel()`; non più veloce a qualche dimensione: `incap()`. Rispetto a un'implementazione della formula in base R: più veloci a ogni dimensione misurata: `dbsrch()`, `proof()`; non più veloci a qualche dimensione: `lrpost()`, `tipplt()`.
<!-- bench end -->

<!-- netbench start: written by dev/bench-net.R -->
Reti, rispetto a igraph, sna, tnet e netmem: più veloci, di almeno un decimo, di ogni pacchetto che calcola la stessa misura, a ogni dimensione misurata, contando solo la misura su un grafo che l'altro pacchetto ha già costruito: `ntcls()`, `ntevc()`, `ntcmp()`, `ntlvn()`, `ntmod()`, `ntbrk()`, `coofg()`. Non più veloci a qualche dimensione con quel conteggio: `ntdeg()`, `ntbtw()`, `ntcore()`; di queste, contando la costruzione del grafo dell'altro pacchetto dalle stesse etichette, che il tempo di crimlab include, più veloce a ogni dimensione: `ntcore()`. Nessun altro pacchetto trovato: `ntchg()`.
<!-- netbench end -->

## Ciclo di vita

Sperimentale: nomi delle funzioni, argomenti e risultati possono cambiare
prima della versione 1.0. `NEWS.md` registra ogni modifica.

## Installazione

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

Per aggiornare il comando in seguito, eseguire `crimlab update`: aggiorna
una copia Homebrew con brew, indica il gestore di pacchetti a cui
appartiene ogni altra copia pacchettizzata, e sostituisce una copia creata
dagli script di installazione con la release più recente, verificata
rispetto al suo `SHA256SUMS` firmato. Quando GitHub non è raggiungibile, i
file della release sono serviti anche su `https://crimlab.dev/rel` (una
copia giornaliera dell'ultima release); `CRIMLAB_BASE=https://crimlab.dev/rel`
indirizza lì gli script di installazione.

Java (Maven Central): `io.github.rootcoder007:crimlab`. Debian, Ubuntu e openSUSE: i [repository dell'openSUSE Build Service](https://build.opensuse.org/package/show/home:rootcoder007/crimlab) (comandi su `crimlab.dev`).

Il pacchetto R richiede un compilatore C++17 e nessun pacchetto R oltre a
quelli distribuiti con R.

I programmi C e C++ si collegano direttamente agli stessi kernel — si veda
[Uso da C e C++](#using-it-from-c-and-c) più avanti.

<a id="using-it-from-c-and-c"></a>

## Uso da C e C++

R è un'interfaccia ai kernel, non un requisito per usarli. Ogni statistica
è una semplice funzione C in `src/crimlab.h` — nessuna eccezione attraversa
il confine, nessuna memoria viene allocata per conto vostro, e nulla al suo
interno sa dell'esistenza di R. Il programma da riga di comando e il
pacchetto R chiamano le stesse funzioni.

Due modi di usarlo:

```bash
# CMake
find_package(crimlab REQUIRED)
target_link_libraries(app PRIVATE crimlab::crimlab)
```

```sh
# pkg-config
cc $(pkg-config --cflags crimlab) app.c $(pkg-config --libs crimlab) -o app
```

Entrambi richiedono che la libreria sia compilata e installata una volta:

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
sudo cmake --install build            # lib, header, .pc and CMake config
```

`make -C cli install` fa lo stesso lavoro senza CMake ed è ciò che usano i
pacchetti delle distribuzioni. Entrambi installano `crimlab.h` sotto
`include/crimlab/`, quindi la riga di inclusione è `#include <crimlab.h>`.

Un programma completo, verificato con la libreria installata:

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

Tre proprietà dell'interfaccia, tutte dichiarate nell'header e verificate
dal test in `tests/`:

- **Codici di ritorno, non eccezioni.** `CLAB_OK` e `CLAB_EARG`,
  `CLAB_EDOM`, `CLAB_EINTR`, `CLAB_ENOMEM`; `clab_strerror(code)` ne dà la
  descrizione a parole. Un argomento errato è un valore che si controlla,
  mai un longjmp o un throw.
- **Ogni array appartiene al chiamante.** Gli input sono puntatori che si
  passano, gli output sono puntatori che si allocano. La libreria non
  alloca nulla che si debba liberare.
- **Le interruzioni sono vostre.** `clab_onintr(f, ev)` accetta un
  predicato che i cicli lunghi interrogano; è così che il Ctrl-C di R
  raggiunge un kernel di ricampionamento. Un host C o C++ passa il proprio,
  oppure NULL per non fermarsi mai.

`clab_jrun(name, json)` è l'altro punto di ingresso: l'intera superficie
della riga di comando in un'unica chiamata, dichiarata in `jrun.h` accanto,
che restituisce una risposta JSON. Si usa quando si vogliono la gestione
degli argomenti e i preset di `crimlab`; si usano le funzioni `clab_*`
quando si vogliono i numeri.

## Esempi

### Disparità nell'attività di polizia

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

### Tassi di risoluzione

```r
# both offence types clear better in B, yet B's aggregate rate is lower
clrsmp(clra = c(minor = 90, serious = 20), reca = c(minor = 100, serious = 50),
       clrb = c(minor = 19, serious = 60), recb = c(minor = 20, serious = 140))
```

### Sistema penitenziario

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

### Statistiche di corrispondenza del DNA

```r
# match probability with the Balding-Nichols correction
gtmp(p = c(D3 = 0.1, vWA = 0.2), q = c(0.3, NA), hom = c(FALSE, TRUE),
     theta = 0.03)

# a likelihood ratio needs a prior before it is a probability
lrpost(lr = 1e6, prior = 1 / 5e6)

# a match found by searching a database
dbsrch(mp = 1e-9, n = 5e6, pop = 3e7)
```

### Parentela, paternità e miscele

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

### Prestazioni dei rapporti di verosimiglianza

```r
same <- c(50, 200, 8, 0.5)
diff <- c(0.01, 0.2, 1.5, 0.001)
cllr(same, diff)
cllrmin(same, diff)
lrcal(same, diff)
tipplt(same, diff)
eceplt(same, diff)
```

### Reti di correità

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

### Input spaziale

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

Le funzioni piane presuppongono coordinate cartesiane in un'unica unità di
lunghezza e restituiscono lunghezze in quell'unità; le funzioni con un
argomento `lonlat` proiettano da sé longitudine e latitudine in metri (una
proiezione equivalente centrata sul centro dei punti) e restituiscono i
centri in gradi; le funzioni che accettano un rettangolo di studio (`win`)
accettano solo coordinate piane. Sono tutte bidimensionali.

### Hot spot, spazio-tempo e journey to crime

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


### Pesi spaziali e autocorrelazione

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
### Near repeat, hot spot, scansioni e regressione spaziale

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

### Strumenti di valutazione del rischio, tracce, tempo e screening dei dati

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

### Audit di strumenti di valutazione del rischio e della polizia predittiva

```r
d <- fairsim(4000, nareas = 24, bias = 0.5, seed = 1)  # a known disparity
fairdf(d$det, d$group, base = "A")$tab[, c("group", "dp", "di", "dilo", "dihi")]
calaud(d$area, d$risk, d$det, d$group, nperm = 499, seed = 1)$groups
scrdsp(d$risk, d$group)$anova
nsbnd(c(a = 0.35, b = 0.55), a = 0.1, b = 0.2)$pairs   # ordered under noise?
impfpr(p = c(a = 0.3, b = 0.5), ppv = 0.6, fnr = 0.25)  # Chouldechova
oaxbd(d$risk, d$truth, d$group, ref = "A")$dec
```

### Verifica di rapporti e input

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

### Dimostrazioni

```r
proof("vodtst")
```

## Verificare le dimostrazioni

I file Lean 4 si trovano in `inst/lean` (installati in
`system.file("lean", package = "crimlab")`). Con
[elan](https://github.com/leanprover/elan) installato:

```sh
cd inst/lean
lake exe cache get   # prebuilt Mathlib, about 5 GB
lake build
```

Una compilazione senza errori e senza `sorry` costituisce la verifica.

## Ringraziamenti

crimlab poggia sulle spalle dei ricercatori che hanno tracciato questo
territorio molto prima di esso. I metodi sono loro, ogni pagina di aiuto ne
cita la fonte e, dove quel lavoro ha plasmato il pacchetto oltre quanto una
citazione possa esprimere, è menzionato qui sotto.

* Gli stimatori del benessere mentale indigeno seguono i quadri concettuali
  della professoressa Suzanne Stewart (Yellowknives Dene First Nation) e
  della professoressa Angela Mashford-Pringle (Timiskaming First Nation),
  del Waakebiness-Bryce Institute for Indigenous Health presso la Dalla
  Lana School of Public Health dell'Università di Toronto. Ogni errore nel
  tradurre i loro quadri in stimatori è del pacchetto, non loro.
* Le funzioni di valutazione delle politiche e i loro grafici (event study,
  adozione scaglionata, il pannello di Goodman-Bacon, esiti per coorte,
  controlli leave-one-out e di permutazione) seguono i disegni degli studi
  della professoressa Ángela Zorro Medina sulla riforma della procedura
  penale (Zorro Medina 2020; Acosta, Mejia e Zorro Medina 2023).
* `gologt()` stima logit ordinali le cui pendenze possono variare per
  soglia, cumulativi o a categorie adiacenti. `acatlg()` e `bayord()` (e
  `gologt(fam = "acat")`) stimano la forma a categorie adiacenti, per
  massima verosimiglianza e tramite estrazioni dalla distribuzione a
  posteriori; è la forma le cui probabilità previste riproducono quelle che
  O'Connell e Laniyonu (2025) pubblicano per i livelli di valutazione del
  rischio nelle carceri federali canadesi. I test di dipendenza spaziale
  nei residui areali (`gmoran()`, `lmspd()`) seguono l'uso che il
  professor Ayobami Laniyonu (2018) ha fatto dell'I di Moran e dei test del
  moltiplicatore di Lagrange.
* Le misure di stock e flusso di una popolazione detenuta (`stkflw()`:
  popolazione giornaliera media, durata media della permanenza e
  l'identità che le lega) sono quelle di *A Manual of Statistical Sampling
  Methods for Corrections Planners* di Lakner (1976).
* `mndla()` legge i collocamenti in isolamento alla luce delle Regole
  Mandela. Dove sono registrate le ore fuori dalla cella, offre la
  definizione operativa che la professoressa Jane B. Sprott e il professore
  emerito Anthony N. Doob hanno applicato alle permanenze nelle Structured
  Intervention Units del Canada ([Sprott e
  Doob 2021](https://www.crimsl.utoronto.ca/sites/www.crimsl.utoronto.ca/files/TortureSolitarySIUsSprottDoob23Feb2021_0.pdf));
  la lettura delle tabelle sull'isolamento dell'Ontario, che pubblicano
  durate e segnalazioni, è propria del pacchetto. I loro rapporti, e il
  lavoro dello Structured Intervention Unit Implementation Advisory Panel
  presieduto dal professor Doob, hanno orientato le analisi delle tabelle
  dell'Ontario qui presenti. I preset sulle tabelle dell'affidavit del
  professor Doob in *Canadian Civil Liberties Association et al. v. The
  Attorney General of Canada* (Federal Court file T-539-20, 2020)
  riproducono le sue analisi delle scarcerazioni, del flusso dei detenuti e
  dell'età (`grprr()`, `stkflw()`); la sua domanda, se la carcerazione
  segua la criminalità, viene posta a due serie da `xcser()` e `stpcp()`.
  `rvwtim()`, `entcmp()` e `dmvar()` rendono funzioni generali le analisi
  di Sprott e Doob (2021) e di Sprott, Doob e Iftene (2021) sui riesami,
  sulle ore fuori dalla cella e sulle decisioni degli Independent External
  Decision Makers.
* I preset leggono tabelle pubblicate da enti pubblici: il Ministry of the
  Solicitor General dell'Ontario (isolamento e decessi in custodia,
  dall'Offender Tracking Information System), la Special Investigations
  Unit, il Toronto Police Service, il Correctional Service of Canada e
  Statistics Canada. Il controllo di un contrasto riportato rispetto a ogni
  etichettatura della sua tabella (`relchk()`) prende il suo caso dalla
  rettifica pubblicata dalla Ontario Human Rights Commission nel 2023.
* I risultati sono stati verificati rispetto a questi pacchetti R, e la
  velocità confrontata con essi: bacondecomp, cobalt, DasGuptR, data.table,
  ddml, DemoDecomp, did, DRDID, EValue, Familias, fixest, forensim, forrel,
  geosphere, glmnet, grf, igraph, MatchIt, mlr3, netmem, paramlink,
  pedtools, ranger, relSim, sna, spatstat, spdep, SuperLearner, survey,
  tmle, tnet e WeightIt.

Grazie anche alle persone che hanno dedicato il loro tempo: Uwe Ligges e i
suoi colleghi del CRAN; Jeroen Ooms, per R-universe; Mark Padgham e Mauro
Lepore, nella revisione di rOpenSci, le cui revisioni e i cui strumenti
hanno dato forma ai controlli qui presenti; la comunità Fedora, e in
particolare i suoi amministratori di sistema, per l'aiuto con COPR; i
manutentori delle CRAN Task Views e delle raccolte di pacchetti delle
distribuzioni che hanno risposto alle richieste e le hanno esaminate; e
tutti coloro che hanno revisionato questo lavoro prima che diventasse un
pacchetto.

Grazie alle University of Toronto Libraries per l'accesso alla letteratura
su cui si basa questo pacchetto.

E a Thomas (Tom) Buckley-Houston, il cui Tattoy spinge le interfacce testuali più in là di quanto la maggior parte di noi tenti; a René Rebe, il cui T2 SDE tiene viva una distribuzione indipendente; e a Frank Lemanschik, il cui Awesome-OS si è interessato a impacchettare questo lavoro: per tenere in piedi l'estremità scomoda e indipendente di questo ecosistema, e per le conversazioni che nascono quando la libreria vi compare.


## Citazione

> Ruhela, V. S. *crimlab: Statistical Toolkit for Criminology and Sociolegal Research.*
> R package. <https://github.com/rootcoder007/crimlab>

`citation("crimlab")` fornisce questa voce con l'anno e la versione del
pacchetto installato.

## Licenza

Copyright 2026 Vansh Singh Ruhela (`rootcoder007`). GNU General Public
License, version 3 or later; si veda `COPYING`. L'identificatore SPDX è
`GPL-3.0-or-later`.

## Python e altri linguaggi

`py/` contiene un pacchetto Python, anch'esso chiamato crimlab, che compila
gli stessi kernel da `src/` e fornisce le stesse funzioni, gli stessi nomi
degli argomenti e gli stessi risultati, tranne quattro funzioni che
esistono solo in R: `frmdl()`, `lrmdl()`, `gaopt()` e `rfimp()`. I suoi
test verificano ogni numero rispetto al pacchetto R. Non ha dipendenze di
runtime. Lo si installa con `pip install crimlab`, oppure da un clone con
`pip install ./py`; si veda `py/README.md` per come gli input vengono
abbinati per nome e per le poche differenze rispetto a R.

La documentazione di ogni funzione in ogni linguaggio è la sua pagina di
aiuto R: `help(crimlab.vodtst)` in Python (formule in LaTeX, `.. math::`),
`go doc crimlab.Vodtst`, il Javadoc di `Fns.vodtst(json)`, l'export
predefinito tipizzato del pacchetto npm e la documentazione Rust (formule
composte da KaTeX su docs.rs) ne riportano notazione, formule, varianza,
algoritmo, ipotesi e riferimenti; `crimlab help FN` le stampa per la riga
di comando, e `man crimlab-fn` le contiene tutte.

`cli/` compila il programma da riga di comando `crimlab` e la libreria
libcrimlab, il cui unico punto di ingresso `clab_jrun()` (`cli/jrun.h`)
esegue una funzione del pacchetto tramite il suo nome R con i suoi
argomenti come oggetto JSON e ne restituisce il risultato come JSON, con i
controlli e i messaggi di R. I pacchetti Go, Rust, Java e JavaScript sotto
`bindings/` la chiamano, così come la maggior parte delle funzioni del
pacchetto Python. Contiene ogni funzione esportata del pacchetto R tranne
sette che esistono solo in R: `frmdl()`, `lrmdl()`, `gaopt()`, `rfimp()` e
il registro di sessione dei preset operativi (`opsreg()`, `opsdel()`,
`opswr()`). Anche `plot()` di un risultato è solo di R; le altre funzioni
grafiche restituiscono in ogni linguaggio i dati che disegnano. `plotsvg`
li disegna come SVG e `plotpng` come PNG (`scale`, `dpi`, `file`), con il
rasterizzatore e il font a tratto (stroke font) propri del pacchetto;
`svgpng` converte in PNG il testo SVG di questi grafici. `crimlab -l`
elenca le funzioni che contiene e i loro argomenti, e `cli/test.tsv`
contiene i valori che il pacchetto R restituisce per esse (`dev/clref.R`),
rispetto ai quali viene testata ogni interfaccia. Un avviso che R
emetterebbe viene restituito nel risultato come `warnings`, un array dei
suoi messaggi. Fuori da R una matrice è un array delle sue righe, senza
nomi di riga o di colonna, quindi un risultato nomina le sue colonne come
fa R per una matrice senza nomi; e un argomento che R accetta come
funzione (lo `stat` di `bandx()`) non ha equivalente.

    crimlab orrisk --or 2 --rate 0.1 --share 0.3
    echo '{"from": ["a", "a", "b"], "to": ["b", "c", "c"]}' | crimlab ntdeg -j

Una funzione il cui risultato è casuale accetta `seed` fuori da R, dove non
esiste un generatore di R da cui estrarlo.

<!-- source: README.md SHA256 4bd7302bcbdd3f507002e010dbe43d7d60b5bb97c26eb599228d1018b0031e0b -->
