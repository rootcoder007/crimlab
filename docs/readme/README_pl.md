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

[English](https://github.com/rootcoder007/crimlab/blob/main/README.md) · [简体中文](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_zh.md) · [繁體中文](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_zh-TW.md) · [日本語](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ja.md) · [한국어](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ko.md) · [Türkçe](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_tr.md) · [Русский](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ru.md) · [Tiếng Việt](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_vi.md) · [ไทย](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_th.md) · [Deutsch](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_de.md) · [Español](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_es.md) · [Français](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_fr.md) · [Українська](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_uk.md) · **Polski** · [Português (Brasil)](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_pt-BR.md) · [العربية](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ar.md) · [فارسی](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_fa.md) · [Bahasa Indonesia](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_id.md) · [Italiano](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_it.md)
· [Ελληνικά](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_el.md) · [മലയാളം](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ml.md) · [Roman Urdu](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ur-Latn.md) · [Română](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ro.md) · [Български](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_bg.md)

*To tłumaczenie może nie nadążać za angielskim README; rozstrzygająca jest wersja angielska.*

</div>

</div>

Estymatory, testy i kontrole dla danych z policji, sądów, więzień, badań
wiktymizacyjnych i laboratoriów kryminalistycznych. Obliczenia wykonuje
skompilowany rdzeń C++17 z prostym interfejsem C (`src/crimlab.h`);
funkcje R sprawdzają argumenty i go wywołują. Tam, gdzie tożsamość lub
oszacowanie ma dowód sprawdzony maszynowo w Lean, `proof()` podaje nazwę
twierdzenia.

![crimlab w minutę: tabela veil of darkness, zgłoszony iloraz szans sprawdzony względem każdego oznaczenia jego tabeli, paradoks wykrywalności, audyt kategorii, tabela krzyżowa z przedziałem dla jej związku, zmienność rozmieszczenia, rozkład a posteriori z ilorazu wiarygodności, hot spoty, autokorelacja przestrzenna, program wiersza poleceń i twierdzenia stojące za funkcją](https://raw.githubusercontent.com/rootcoder007/crimlab/main/man/figures/demo.svg)

Pakiet służy do testowania rejestru zatrzymań pod kątem dysproporcji,
ważenia dowodów DNA i dowodów opartych na wynikach (score-based),
ewaluacji polityki lub badania, audytu narzędzia oceny ryzyka, szacowania
wiktymizacji z NCVS oraz opisu wyroków, karier, pozbawienia wolności i
miejsc przestępstw. `vignette("crimlab")` omawia kilka rodzin funkcji
(dysproporcje, kryminalistyka, działania policji, system penitencjarny,
sieci, miejsca, narzędzia oceny ryzyka, presety, zdrowie ludności rdzennej,
wykresy i dowody); pozostałe przewodniki, na stronie internetowej,
omawiają kolejno każdą rodzinę.

## Dane wejściowe

Większość funkcji działa na danych zagregowanych; inne przyjmują rekordy
(jeden wiersz na osobę, sprawę, zdarzenie, transakcję lub wywiad):

* liczebności według grup: zatrzymania, przeszukania, użycia siły,
  przestępstwa zarejestrowane i wykryte, mieszkańcy, sprawcy i ofiary;
* indywidualne wyniki kodowane jako 0 lub 1, z grupą lub decyzją dla każdej
  osoby: zwolnienie, wyrok, ponowne skazanie;
* częstości alleli i genotypy w jednym lub wielu loci;
* ilorazy wiarygodności z porównań walidacyjnych o znanym źródle;
* sieci jako listy krawędzi z etykietami (kto popełnił przestępstwo z kim,
  kto co komu przekazał) lub tabele zdarzeń wymieniające sprawców każdego
  zdarzenia;
* lokalizacje punktowe zdarzeń, płaskie lub jako długość i szerokość
  geograficzna (wektory, tabele lub punkty sf), z czasami, wagami lub
  liczebnościami według obszarów;
* wyniki oceny ryzyka z wynikami rzeczywistymi i grupami, pomiary śladów,
  okna czasowe zdarzeń, zgłoszone wartości, różnice w parach dopasowanych
  i liczebności w czasie.

## Zakres

Każdy przewodnik omawia jedną rodzinę funkcji, pokazanych z przykładami i
wykresami; `vignette("crimlab")` jest przeglądem całości. Poniżej każdy
przewodnik z pierwszymi funkcjami, które pokazuje.
* Dysproporcje, punkty odniesienia i kontrole zgłoszonej liczby: testy
  dysproporcji w zatrzymaniach i ich skutkach oraz kontrole, czy
  opublikowany iloraz lub tabela mówi to, co się jej przypisuje (`vodtst()`,
  `orrisk()`, `outtst()`, `thrtst()`, `ibench()` i 6 innych).
* Dowody kryminalistyczne i rachunkowość śledcza: ilorazy wiarygodności dla
  porównań kryminalistycznych, jak dobrze skalibrowany jest system, który je
  podaje, wykresy, które to pokazują, oraz testy sprawozdań finansowych i
  ksiąg (`gtmp()`, `lrpost()`, `cllr()`, `cllrmin()`, `lrcal()` i 55 innych).
* Statystyka kryminalistyczna: metody z *Handbook of Forensic Statistics*
  (Banks, Kafadar, Kaye i Tackett, red., 2020, CRC), w kolejności jej
  rozdziałów, tak jak oblicza je crimlab (`smlci()`, `bbxerr()`, `rndtst()`,
  `lrdec()`, `scrlr()` i 6 innych).
* Identyfikacja przez naocznych świadków, toksykologia i tafonomia:
  skuteczność okazań, kalibracja metody toksykologicznej, redystrybucja
  pośmiertna i czas od zgonu oraz używanie alkoholu i narkotyków (`lnroc()`,
  `lnsize()`, `txcal()`, `lodimp()`, `pmrrat()` i 10 innych).
* Działania policji, przestępczość rejestrowana przez policję i
  odstraszanie: wskaźniki wykrywalności, ograniczenia ekspozycji, waga
  przestępstw i zgłaszalność oraz to, jak ryzyko kontroli lub zatrzymania
  odstrasza (`clrsmp()`, `expbnd()`, `misrd()`, `rtmhs()`, `crsev()` i 8
  innych).
* Kolejki, obsada i przydział patroli: ilu przyjmujących zgłoszenia,
  dyspozytorów i funkcjonariuszy patrolowych potrzeba przy danej krzywej
  zapotrzebowania (`erlq()`, `erlstf()`, `erlpri()`, `ptstaf()`, `shmin()` i
  2 inne).
* Bezpieczeństwo ruchu drogowego: ekspozycja, typowanie miejsc i analizy
  przed-po: nadzór nad ruchem i analiza bezpieczeństwa ruchu drogowego jak w
  *Highway Safety Manual* AASHTO (1. wyd., 2010) (`trfx()`, `trfgr()`,
  `crtrt()`, `crsev()`, `nbreg()` i 3 inne).
* System penitencjarny, pozbawienie wolności i przepływ spraw w sądach:
  izolacja (incapacitation), granice efektów kary, stan i przepływ w
  detencji i zaległościach sądowych oraz izolacja (segregation) w świetle
  Reguł Mandeli (`incap()`, `incapr()`, `sellab()`, `losbnd()`, `sntbnd()` i
  12 innych).
* Zmienność rozmieszczenia i złożoność alertów: jak często osoba pozbawiona
  wolności jest przenoszona w ciągu roku, ile alertów zawiera rekord i co z
  obu wynika (`plcvol()`, `alrtcx()`, `otpyr()`, `cntmix()`, `cxvol()` i 3
  inne).
* Modele mieszane: losowy wyraz wolny dla zmiennej ciągłej, obok modeli
  dla liczebności i zmiennych binarnych (`hlmfit()`, `cntmix()`,
  `mlvlgt()`).
* Sądy, wymiar kary i bieg życia: schematy oparte na łagodności sędziów,
  modele wymiaru kary, krzywa wiek-przestępczość, ryzyko skumulowane i
  ścieżka wymiaru sprawiedliwości (`jdgiv()`, `jmono()`, `mmshr()`,
  `pscred()`, `gologt()` i 21 innych).
* Sieci współsprawstwa: budowa sieci współsprawstwa i pomiar, kto zajmuje
  w niej centralne miejsce (`coofg()`, `ntdeg()`, `ntbtw()`, `ntcls()`,
  `ntevc()` i 6 innych).
* Geometria przestrzenna i centrografia: odległości, odwzorowania, środki,
  elipsy i inna geometria, od której zaczyna się przestrzenna analiza
  przestępczości (`hvdist()`, `cgstat()`, `cgmedn()`, `webpt()`, `sdell()` i
  29 innych).
* Geometria punktów i mapy: współrzędne zapisane jako WKT oraz specyfikacja
  mapy narysowana jako jeden samodzielny plik HTML, który otwiera się bez
  żadnej sieci (`ptwkt()`, `svgmap()`, `lfspec()`).
* Przestrzenna analiza przestępczości: hot spoty, skupiska i near repeats:
  hot spoty, grupowanie, statystyki skanujące, testy near-repeat i
  powierzchnie gęstości przestępczości (`knxnr()`, `kdsurf()`, `dbscn()`,
  `hsper()`, `ebshr()` i 33 inne).
* Analiza przestrzenna w stylu CrimeStat: procedury z podręcznika *CrimeStat
  IV* Levine'a (wersja 4.02, National Institute of Justice), rozdział po
  rozdziale, na jednym symulowanym wzorcu zdarzeń (`cgstat()`, `gmoran()`,
  `nnidx()`, `fzmode()`, `nnhclu()` i 5 innych).
* Geostatystyka i epidemiologia przestrzenna: wariogramy i kriging oraz
  modele wskaźników na poziomie obszarów z zależnością przestrzenną
  (`vgemp()`, `vgfit()`, `okrge()`, `bkrig()`, `krigcv()` i 19 innych).
* Narzędzia oceny ryzyka i policja predykcyjna: sprawiedliwość wyniku
  ryzyka między grupami, jego kalibracja oraz audyty reguły policji
  predykcyjnej (`fairdf()`, `tmpaud()`, `calaud()`, `scrdsp()`, `lipaud()` i
  32 inne).
* Prognozy ryzyka z uczeniem statystycznym: prognozowanie wyniku binarnego
  (niepowodzenia po zwolnieniu) z predyktorów dotyczących przeszłości
  kryminalnej procedurami Berka (2016) (`cartr()`, `rfcls()`, `cnftab()`,
  `sgbst()`, `xpimp()` i 1 inna).
* Liczebności, wskaźniki, koncentracja i opublikowane tabele: regresja dla
  liczebności, wskaźniki standaryzowane, tabele krzyżowe, koncentracja
  przestępczości, ciemna liczba oraz tabele publikowane w przedziałach
  (`cntreg()`, `grprr()`, `dastd()`, `sirex()`, `ctabx()` i 11 innych).
* Tabele zmian, dryf między wydaniami i mapy regionów: tabele rok do roku w
  kilku formatach, testy, czy nowe wydanie danych nadal przypomina
  poprzednie, oraz kontrole mapy regionów (`yoysmry()`, `yoywr()`,
  `drftks()`, `drftpsi()`, `drftchisq()` i 4 inne).
* Opis tabeli i zachowanie całości jej kategorii: profile ramki danych,
  tabele częstości i korelacji oraz zabezpieczenia przed kategoriami, które
  zmieniają się po cichu (`profcols()`, `inlhist()`, `freqtbl()`, `cortbl()`,
  `topcors()` i 20 innych).
* Modele uczące, presety i dane większe niż pamięć: regresja z karą i lasy
  losowe napisane w pakiecie, kontrole przed dopasowaniem modelu oraz
  podsumowania danych wczytanych w jednym przebiegu (`enpath()`, `lgtreg()`,
  `rfor()`, `suplrn()`, `cartr()` i 31 innych).
* Oszacowania przyczynowe i regresja nieciągła: double machine learning,
  zbalansowanie, wrażliwość oszacowania na to, czego nie zmierzono, oraz
  regresja nieciągła (`dmlx()`, `ulcate()`, `cbatt()`, `smdbal()`, `evlx()`
  i 22 inne).
* Eksperymenty i ewaluacja polityk: randomizacja, moc, testy falsyfikacyjne,
  różnica w różnicach, event studies i syntetyczne grupy kontrolne
  (`rndalc()`, `blkprm()`, `pwranv()`, `pwrsim()`, `falsctl()` i 16 innych).
* Zdarzenia w czasie: zaraźliwość, trendy i operacje: procesy
  samowzbudzające, trendy, punkty zmiany, analiza przeżycia, prognozy i
  inne metody dla zdarzeń w czasie (`hwkfit()`, `hwkres()`, `hwksim()`,
  `trndrr()`, `stpcp()` i 29 innych).
* Tabele z zewnątrz: jedenaście kolumn tabeli crimedata wczytanych do
  własnej postaci pakietu, z nazwą każdej brakującej kolumny w komunikacie
  błędu (`crimesch()`, `clncolnms()`).
* Badania sondażowe i statystyki opisowe: oszacowania sondażowe z ich
  schematem oraz statystyki opisowe, na których zbudowana jest reszta
  pakietu (`svymx()`, `svypci()`, `svyqual()`, `rscchi()`, `strsmp()` i 21
  innych).
* Zdrowie i dobrostan ludności rdzennej: tabele zdrowia i dobrostanu
  Pierwszych Narodów, Inuitów i Metysów (`sctidy()`, `scests()`,
  `qltyrcd()`, `limfrom()`, `indgap()` i 21 innych).
* Zanieczyszczenie powietrza i ślad obliczeń: rozprzestrzenianie się
  zanieczyszczenia, przypisane mu obciążenie zdrowotne oraz koszt
  energetyczny i węglowy przeprowadzenia analizy (`plmfld()`, `attrfrac()`,
  `mortdisp()`, `polbrdn()`, `polbrdarea()` i 6 innych).
* Ekspozycja środowiskowa a przestępczość: schematy szacujące wpływ
  ekspozycji środowiskowej na przestępczość (`ppmlfe()`, `ivfe()`,
  `ppmlcf()`, `expgmm()`, `windiv()` i 19 innych).
* Przestępczość środowiskowa, panele oraz poszukiwania i ratownictwo: modele
  i testy panelowe stosowane do przestępczości środowiskowej oraz teoria
  poszukiwań stojąca za planem akcji poszukiwawczo-ratowniczej (`lmdix()`,
  `fepnl()`, `pcdtst()`, `gmmpnl()`, `wsctst()` i 3 inne).
* Skalowanie i punkty idealne: wskaźniki zgodności i metody skalowania,
  które umieszczają głosujących, sędziów lub pozycje na prostej lub na
  płaszczyźnie (`votagr()`, `amscal()`, `bbscal()`, `optcls()`, `ordocl()` i
  58 innych).
* Skalowanie wielowymiarowe i jego niepewność: skalowanie klasyczne,
  metryczne i porządkowe, porównanie Prokrustesa, różnice indywidualne i
  niepewność bootstrapowa (`procrs()`, `indscl()`, `scboot()`).
* Raporty nadzoru nad policją i otwarte dane: wczytywanie tekstu raportów
  nadzoru nad policją do pól oraz ładowanie tabel z usługi otwartych danych
  projektu (`ovrtxt()`, `ovrdte()`, `ovrsch()`, `ovrpar()`, `ovrsoc()` i 8
  innych).
* Odciski obuwia, obrazy i porównanie głosu: porównanie śladów obuwia i
  obrazów oraz ilorazy wiarygodności kryminalistycznego porównania głosu
  (`pngrd()`, `svgpng()`, `pnmrd()`, `shprep()`, `thrbin()` i 11 innych).
* Operacje policyjne, ruch drogowy i modele wypadków: dane operacyjne i
  drogowe służby policyjnej, typowanie miejsc niebezpiecznych oraz modele
  liczby i ciężkości wypadków (`erlq()`, `erlcmp()`, `erlcyc()`, `erlinf()`,
  `erlrel()` i 46 innych).
* Funkcje pomocnicze wykresów, dowody i reszta: wspólne funkcje pomocnicze
  wykresów pakietu, twierdzenia stojące za funkcją oraz funkcje, których nie
  obejmuje żaden inny przewodnik (`plotevgrid()`, `plotcoh()`, `proof()`,
  `updchk()`, `hwpwr()`).

## Algorytmy

Każda metoda jest metodą opublikowaną, cytowaną na swojej stronie pomocy.
Pakiet dodaje staranną implementację każdej z nich: argumenty są sprawdzane
w R i ponownie w skompilowanych jądrach, wielkości, które w oczywistym
wzorze przepełniają się lub ulegają zniesieniu, są obliczane w stabilnej
postaci, a większość funkcji opiera się na tożsamościach lub
ograniczeniach udowodnionych w Lean, które podaje `proof()`.

## Szybkość

`dev/bench.R` mierzy czas każdej funkcji względem każdego innego
znalezionego pakietu, który oblicza tę samą wielkość, na ustalonych danych
wejściowych z ziarnem i przy rozmiarach spotykanych w praktyce, po
sprawdzeniu, że oba dają te same wartości; `dev/bench-net.R` robi to samo
dla funkcji sieciowych. Wyszukiwanie tych pakietów, z powodem, dla którego
każdy kandydat oblicza lub nie oblicza tej samej wielkości, znajduje się w
[inst/bench/counterparts.csv](https://github.com/rootcoder007/crimlab/blob/main/inst/bench/counterparts.csv) (zapisanym
przez `dev/cpart.R`). Gdy żaden pakiet nie oblicza danej wielkości, czas
funkcji mierzy się względem rmorie lub implementacji wzoru w base R.
Tabele, z maszyną, jej obciążeniem podczas każdego przebiegu i rozrzutem z
trzech przebiegów, to [inst/bench/bench.md](https://github.com/rootcoder007/crimlab/blob/main/inst/bench/bench.md) (oraz
`bench.csv`) i `inst/bench/net.csv`. Poniższe listy są zapisywane przez te
same skrypty na podstawie tych tabel. Funkcje przestrzenne i modele uczące
mają własne tabele szybkości, `inst/bench/sp.csv` (`dev/bench-sp.R`) i
`inst/bench/dml.csv`; wszystkie trzy nazywają kolumny tak samo.

<!-- bench start: written by dev/bench.R -->
Szybsze, co najmniej o jedną dziesiątą, od każdego innego znalezionego pakietu, który oblicza tę samą wielkość, przy każdym mierzonym rozmiarze: `gtmp()`, `mixlr()`, `cllr()`, `cllrmin()`, `eceplt()`, `clrsmp()`.

Nie szybsze od innego pakietu przy którymś mierzonym rozmiarze: `kinidx()`, `patidx()`, `lrcal()`.

Nie znaleziono innego pakietu, który oblicza tę samą wielkość, więc brak twierdzenia o szybkości względem innych: `vodtst()`, `orrisk()`, `outtst()`, `dspbm()`, `dyadrt()`, `expbnd()`, `misrd()`, `rtmhs()`, `incap()`, `incapr()`, `sellab()`, `losbnd()`, `sntbnd()`, `hzdsel()`, `lrpost()`, `dbsrch()`, `tipplt()`, `proof()`. Spośród nich, w porównaniu z rmorie: szybsze przy każdym mierzonym rozmiarze: `vodtst()`, `orrisk()`, `outtst()`, `dspbm()`, `dyadrt()`, `expbnd()`, `misrd()`, `rtmhs()`, `incapr()`, `sellab()`, `losbnd()`, `sntbnd()`, `hzdsel()`; nie szybsze przy którymś rozmiarze: `incap()`. W porównaniu z implementacją wzoru w base R: szybsze przy każdym mierzonym rozmiarze: `dbsrch()`, `proof()`; nie szybsze przy którymś rozmiarze: `lrpost()`, `tipplt()`.
<!-- bench end -->

<!-- netbench start: written by dev/bench-net.R -->
Sieci, względem igraph, sna, tnet i netmem: szybsze, co najmniej o jedną dziesiątą, od każdego pakietu, który oblicza tę samą miarę, przy każdym mierzonym rozmiarze, licząc tylko obliczenie miary na grafie już zbudowanym przez drugi pakiet: `ntcls()`, `ntevc()`, `ntcmp()`, `ntlvn()`, `ntmod()`, `ntbrk()`, `coofg()`. Nie szybsze przy którymś rozmiarze przy takim liczeniu: `ntdeg()`, `ntbtw()`, `ntcore()`; spośród nich, licząc budowę grafu drugiego pakietu z tych samych etykiet, którą obejmuje czas crimlab, szybsze przy każdym rozmiarze: `ntcore()`. Nie znaleziono innego pakietu: `ntchg()`.
<!-- netbench end -->

## Cykl życia

Eksperymentalny: nazwy funkcji, argumenty i wyniki mogą się zmienić przed
wersją 1.0. `NEWS.md` odnotowuje każdą zmianę.

## Instalacja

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

Aby później zaktualizować polecenie, uruchom `crimlab update`: aktualizuje
ono kopię z Homebrew za pomocą brew, podaje nazwę menedżera pakietów, do
którego należy każda inna spakowana kopia, a kopię utworzoną przez skrypty
instalacyjne zastępuje najnowszym wydaniem, sprawdzonym względem jego
podpisanego `SHA256SUMS`. Gdy GitHub jest nieosiągalny, pliki wydania są
też udostępniane pod `https://crimlab.dev/rel` (codzienna kopia
najnowszego wydania); `CRIMLAB_BASE=https://crimlab.dev/rel` kieruje tam
skrypty instalacyjne.

Java (Maven Central): `io.github.rootcoder007:crimlab`. Debian, Ubuntu i openSUSE: [repozytoria openSUSE Build Service](https://build.opensuse.org/package/show/home:rootcoder007/crimlab) (polecenia na `crimlab.dev`).

Pakiet R wymaga kompilatora C++17 i żadnego pakietu R poza tymi, które
są dostarczane z R.

Programy w C i C++ linkują te same jądra bezpośrednio — zob.
[Użycie z C i C++](#using-it-from-c-and-c) poniżej.

<a id="using-it-from-c-and-c"></a>

## Użycie z C i C++

R jest jednym z interfejsów do jąder, a nie warunkiem ich użycia. Każda
statystyka jest zwykłą funkcją C w `src/crimlab.h` — żadne wyjątki nie
przekraczają granicy, żadna pamięć nie jest alokowana w twoim imieniu i nic
w nim nie wie o R. Program wiersza poleceń i pakiet R wywołują te same
funkcje.

Dwa sposoby użycia:

```bash
# CMake
find_package(crimlab REQUIRED)
target_link_libraries(app PRIVATE crimlab::crimlab)
```

```sh
# pkg-config
cc $(pkg-config --cflags crimlab) app.c $(pkg-config --libs crimlab) -o app
```

Każdy z nich wymaga jednokrotnego zbudowania i zainstalowania biblioteki:

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
sudo cmake --install build            # lib, header, .pc and CMake config
```

`make -C cli install` wykonuje tę samą pracę bez CMake i z niego korzystają
pakiety dystrybucji. Oba instalują `crimlab.h` w `include/crimlab/`, więc
dyrektywa dołączenia to `#include <crimlab.h>`.

Kompletny program, sprawdzony z zainstalowaną biblioteką:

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

Trzy właściwości interfejsu, z których wszystkie podaje nagłówek i
sprawdza test w `tests/`:

- **Kody powrotu, nie wyjątki.** `CLAB_OK` oraz `CLAB_EARG`, `CLAB_EDOM`,
  `CLAB_EINTR`, `CLAB_ENOMEM`; `clab_strerror(code)` podaje ich opis
  słowny. Błędny argument to wartość, którą sprawdzasz, nigdy longjmp ani
  throw.
- **Każda tablica należy do wywołującego.** Wejścia to wskaźniki, które
  przekazujesz, wyjścia to wskaźniki, które sam alokujesz. Biblioteka nie
  alokuje niczego, co musiałbyś zwalniać.
- **Przerwania należą do ciebie.** `clab_onintr(f, ev)` przyjmuje predykat,
  który odpytują długie pętle; w ten sposób Ctrl-C w R dociera do jądra
  resamplingu. Host w C lub C++ przekazuje własny predykat albo NULL, aby
  nigdy nie przerywać.

`clab_jrun(name, json)` to drugi punkt wejścia: cała powierzchnia wiersza
poleceń jako jedno wywołanie, zadeklarowane w `jrun.h` obok, zwracające
odpowiedź w JSON. Używaj go, gdy chcesz obsługi argumentów i presetów
`crimlab`; używaj funkcji `clab_*`, gdy chcesz liczb.

## Przykłady

### Dysproporcje w działaniach policji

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

### Wskaźniki wykrywalności

```r
# both offence types clear better in B, yet B's aggregate rate is lower
clrsmp(clra = c(minor = 90, serious = 20), reca = c(minor = 100, serious = 50),
       clrb = c(minor = 19, serious = 60), recb = c(minor = 20, serious = 140))
```

### System penitencjarny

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

### Statystyki zgodności DNA

```r
# match probability with the Balding-Nichols correction
gtmp(p = c(D3 = 0.1, vWA = 0.2), q = c(0.3, NA), hom = c(FALSE, TRUE),
     theta = 0.03)

# a likelihood ratio needs a prior before it is a probability
lrpost(lr = 1e6, prior = 1 / 5e6)

# a match found by searching a database
dbsrch(mp = 1e-9, n = 5e6, pop = 3e7)
```

### Pokrewieństwo, ojcostwo i mieszaniny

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

### Skuteczność ilorazów wiarygodności

```r
same <- c(50, 200, 8, 0.5)
diff <- c(0.01, 0.2, 1.5, 0.001)
cllr(same, diff)
cllrmin(same, diff)
lrcal(same, diff)
tipplt(same, diff)
eceplt(same, diff)
```

### Sieci współsprawstwa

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

### Przestrzenne dane wejściowe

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

Funkcje płaskie zakładają współrzędne kartezjańskie w jednej jednostce
długości i zwracają długości w tej jednostce; funkcje z argumentem `lonlat`
same rzutują długość i szerokość geograficzną na metry (odwzorowaniem
równopolowym wokół środka punktów) i zwracają środki w stopniach; funkcje,
które przyjmują prostokąt badania (`win`), przyjmują tylko współrzędne
płaskie. Wszystkie są dwuwymiarowe.

### Hot spoty, czasoprzestrzeń i droga do przestępstwa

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


### Wagi przestrzenne i autokorelacja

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
### Near repeats, hot spoty, skany i regresja przestrzenna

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

### Narzędzia oceny ryzyka, ślady, czas i przesiewy danych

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

### Audyty narzędzi oceny ryzyka i policji predykcyjnej

```r
d <- fairsim(4000, nareas = 24, bias = 0.5, seed = 1)  # a known disparity
fairdf(d$det, d$group, base = "A")$tab[, c("group", "dp", "di", "dilo", "dihi")]
calaud(d$area, d$risk, d$det, d$group, nperm = 499, seed = 1)$groups
scrdsp(d$risk, d$group)$anova
nsbnd(c(a = 0.35, b = 0.55), a = 0.1, b = 0.2)$pairs   # ordered under noise?
impfpr(p = c(a = 0.3, b = 0.5), ppv = 0.6, fnr = 0.25)  # Chouldechova
oaxbd(d$risk, d$truth, d$group, ref = "A")$dec
```

### Sprawdzanie raportów i danych wejściowych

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

### Dowody

```r
proof("vodtst")
```

## Sprawdzanie dowodów

Pliki Lean 4 znajdują się w `inst/lean` (instalowane w
`system.file("lean", package = "crimlab")`). Z zainstalowanym
[elan](https://github.com/leanprover/elan):

```sh
cd inst/lean
lake exe cache get   # prebuilt Mathlib, about 5 GB
lake build
```

Kompilacja bez błędu i bez `sorry` jest sprawdzeniem.

## Podziękowania

crimlab stoi na ramionach badaczy, którzy wytyczyli ten teren na długo
przed nim. Metody są ich, każda strona pomocy podaje źródło, a tam, gdzie
ich praca ukształtowała pakiet bardziej, niż może to oddać cytat, wymieniono
ją poniżej.

* Estymatory dobrostanu psychicznego ludności rdzennej opierają się na
  ramach koncepcyjnych prof. Suzanne Stewart (Yellowknives Dene First
  Nation) i prof. Angeli Mashford-Pringle (Timiskaming First Nation) z
  Waakebiness-Bryce Institute for Indigenous Health przy Dalla Lana School
  of Public Health University of Toronto. Każdy błąd w przełożeniu ich ram
  na estymatory obciąża pakiet, nie je.
* Funkcje ewaluacji polityk i ich wykresy (event studies, stopniowe
  wdrażanie, panel Goodmana-Bacona, wyniki kohort, kontrole leave-one-out i
  permutacyjne) opierają się na schematach badań prof. Ángeli Zorro Mediny
  nad reformą procedury karnej (Zorro Medina 2020; Acosta, Mejia i Zorro
  Medina 2023).
* `gologt()` dopasowuje logity porządkowe, których nachylenia mogą się
  różnić w zależności od progu, w wersji skumulowanej lub kategorii
  sąsiednich. `acatlg()` i `bayord()` (oraz `gologt(fam = "acat")`)
  dopasowują postać kategorii sąsiednich, metodą największej
  wiarygodności i losowaniami z rozkładu a posteriori; jest to postać,
  której przewidywane prawdopodobieństwa odtwarzają te, które O'Connell i
  Laniyonu (2025) publikują dla poziomów oceny ryzyka w kanadyjskich
  więzieniach federalnych. Testy zależności przestrzennej w resztach
  obszarowych (`gmoran()`, `lmspd()`) opierają się na sposobie, w jaki prof.
  Ayobami Laniyonu (2018) zastosował I Morana i testy mnożnika Lagrange'a.
* Miary stanu i przepływu populacji osadzonych (`stkflw()`: średnia
  dzienna populacja, średnia długość pobytu i tożsamość, która je wiąże)
  pochodzą z *A Manual of Statistical Sampling Methods for Corrections
  Planners* Laknera (1976).
* `mndla()` odczytuje umieszczenia w izolacji w świetle Reguł Mandeli. Gdy
  zarejestrowano godziny poza celą, oferuje definicję operacyjną, którą
  prof. Jane B. Sprott i prof. emeryt Anthony N. Doob zastosowali do pobytów
  w kanadyjskich Structured Intervention Units ([Sprott i
  Doob 2021](https://www.crimsl.utoronto.ca/sites/www.crimsl.utoronto.ca/files/TortureSolitarySIUsSprottDoob23Feb2021_0.pdf));
  odczyt ontaryjskich tabel izolacji, które publikują czasy trwania i
  alerty, jest własny pakietu. Ich raporty oraz prace Structured
  Intervention Unit Implementation Advisory Panel, któremu przewodniczył
  prof. Doob, wpłynęły na zawarte tu analizy tabel z Ontario. Presety na
  tabelach z oświadczenia pod przysięgą (affidavit) prof. Dooba w sprawie
  *Canadian Civil Liberties Association et al. v. The Attorney General of
  Canada* (Federal Court file T-539-20, 2020) odtwarzają jego analizy
  zwolnień, przepływu więźniów i wieku (`grprr()`, `stkflw()`); jego
  pytanie, czy pozbawienie wolności podąża za przestępczością, stawiają
  dwóm szeregom `xcser()` i `stpcp()`. `rvwtim()`, `entcmp()` i `dmvar()`
  czynią funkcjami ogólnymi analizy z Sprott i Doob (2021) oraz z Sprott,
  Doob i Iftene (2021) dotyczące przeglądów, godzin poza celą i decyzji
  Independent External Decision Makers.
* Presety odczytują tabele publikowane przez organy publiczne: Ministerstwo
  Solicitor General Ontario (izolacja i zgony w areszcie, z Offender
  Tracking Information System), Special Investigations Unit, Toronto
  Police Service, Correctional Service of Canada i Statistics Canada.
  Sprawdzenie zgłoszonego kontrastu względem każdego oznaczenia jego tabeli
  (`relchk()`) bierze swój przypadek z korekty, którą Ontario Human Rights
  Commission opublikowała w 2023 r.
* Wyniki sprawdzono z tymi pakietami R i z nimi porównano szybkość:
  bacondecomp, cobalt, DasGuptR, data.table, ddml, DemoDecomp, did, DRDID,
  EValue, Familias, fixest, forensim, forrel, geosphere, glmnet, grf,
  igraph, MatchIt, mlr3, netmem, paramlink, pedtools, ranger, relSim, sna,
  spatstat, spdep, SuperLearner, survey, tmle, tnet i WeightIt.

Dziękujemy także osobom, które poświęciły swój czas: Uwe Liggesowi i jego
współpracownikom w CRAN; Jeroenowi Oomsowi za R-universe; Markowi
Padghamowi i Mauro Leporemu, w recenzji rOpenSci, których recenzje i
narzędzia ukształtowały tutejsze kontrole; społeczności Fedory, a
zwłaszcza jej administratorom systemów, za pomoc z COPR; opiekunom CRAN
Task Views i kolekcji pakietów dystrybucji, którzy odpowiedzieli na
zgłoszenia i je zrecenzowali; oraz wszystkim, którzy recenzowali tę pracę,
zanim stała się pakietem.

Dziękujemy University of Toronto Libraries za dostęp do literatury, z
której czerpie ten pakiet.

I Thomasowi (Tomowi) Buckley-Houstonowi, którego Tattoy popycha interfejsy tekstowe dalej, niż większość z nas próbuje; René Rebe, którego T2 SDE utrzymuje przy życiu niezależną dystrybucję; i Frankowi Lemanschikowi, którego Awesome-OS zainteresował się pakowaniem tej pracy: za utrzymywanie przy życiu niewygodnego, niezależnego końca tego ekosystemu i za rozmowy, które się rodzą, gdy biblioteka się tam pojawia.


## Cytowanie

> Ruhela, V. S. *crimlab: Statistical Toolkit for Criminology and Sociolegal Research.*
> R package. <https://github.com/rootcoder007/crimlab>

`citation("crimlab")` podaje ten wpis z rokiem i wersją zainstalowanego
pakietu.

## Licencja

Copyright 2026 Vansh Singh Ruhela (`rootcoder007`). GNU General Public
License, version 3 or later; zob. `COPYING`. Identyfikator SPDX to
`GPL-3.0-or-later`.

## Python i inne języki

`py/` zawiera pakiet Pythona, również o nazwie crimlab, który kompiluje te
same jądra z `src/` i udostępnia te same funkcje, nazwy argumentów i
wyniki, z wyjątkiem czterech funkcji dostępnych tylko w R: `frmdl()`,
`lrmdl()`, `gaopt()` i `rfimp()`. Jego testy sprawdzają każdą liczbę
względem pakietu R. Nie ma zależności czasu wykonania. Zainstaluj go
poleceniem `pip install crimlab` lub z klonu repozytorium poleceniem `pip
install ./py`; zob. `py/README.md`, jak dane wejściowe są dopasowywane po
nazwie, oraz nieliczne różnice względem R.

Dokumentacją każdej funkcji w każdym języku jest jej strona pomocy R:
`help(crimlab.vodtst)` w Pythonie (wzory w LaTeX, `.. math::`), `go doc
crimlab.Vodtst`, Javadoc `Fns.vodtst(json)`, typowany eksport domyślny
pakietu npm i dokumentacja Rust (wzory składane przez KaTeX na docs.rs)
zawierają jej notację, wzory, wariancję, algorytm, założenia i
bibliografię; `crimlab help FN` wypisuje je w wierszu poleceń, a `man
crimlab-fn` zawiera je wszystkie.

`cli/` buduje program wiersza poleceń `crimlab` i bibliotekę libcrimlab,
której jedyny punkt wejścia `clab_jrun()` (`cli/jrun.h`) uruchamia funkcję
pakietu po jej nazwie w R, z argumentami jako obiektem JSON, i zwraca jej
wynik jako JSON, z kontrolami i komunikatami R. Wywołują ją pakiety Go,
Rust, Java i JavaScript w `bindings/`, a także większość funkcji pakietu
Pythona. Zawiera każdą eksportowaną funkcję pakietu R z wyjątkiem siedmiu
dostępnych tylko w R: `frmdl()`, `lrmdl()`, `gaopt()`, `rfimp()` oraz
sesyjnego rejestru presetów operacyjnych (`opsreg()`, `opsdel()`,
`opswr()`). `plot()` wyniku również jest tylko w R; pozostałe funkcje
wykresów zwracają w każdym języku dane, które rysują. `plotsvg` rysuje je
jako SVG, a `plotpng` jako PNG (`scale`, `dpi`, `file`), własnym
rasteryzatorem i czcionką kreskową pakietu; `svgpng` zamienia tekst SVG
tych wykresów na PNG. `crimlab -l` wypisuje funkcje, które zawiera, i ich
argumenty, a `cli/test.tsv` zawiera wartości, które daje dla nich pakiet R
(`dev/clref.R`), względem których testowany jest każdy interfejs.
Ostrzeżenie, które dałby R, jest zwracane w wyniku jako `warnings`, tablica
jego komunikatów. Poza R macierz jest tablicą swoich wierszy, bez nazw
wierszy i kolumn, więc wynik nazywa swoje kolumny tak, jak R robi to dla
macierzy bez nazw; a argument, który R przyjmuje jako funkcję (`stat` w
`bandx()`), nie ma odpowiednika.

    crimlab orrisk --or 2 --rate 0.1 --share 0.3
    echo '{"from": ["a", "a", "b"], "to": ["b", "c", "c"]}' | crimlab ntdeg -j

Funkcja, której wynik jest losowy, przyjmuje poza R argument `seed`, ponieważ
nie ma tam generatora R, z którego można by go wylosować.

<!-- source: README.md SHA256 4bd7302bcbdd3f507002e010dbe43d7d60b5bb97c26eb599228d1018b0031e0b -->
