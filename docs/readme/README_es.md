# crimlab <img src="https://raw.githubusercontent.com/rootcoder007/crimlab/main/man/figures/logo.png" align="right" height="139" alt="logotipo hexagonal de crimlab" />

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

[English](https://github.com/rootcoder007/crimlab/blob/main/README.md) · [简体中文](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_zh.md) · [繁體中文](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_zh-TW.md) · [日本語](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ja.md) · [한국어](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ko.md) · [Türkçe](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_tr.md) · [Русский](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ru.md) · [Tiếng Việt](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_vi.md) · [ไทย](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_th.md) · [Deutsch](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_de.md) · **Español** · [Français](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_fr.md) · [Українська](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_uk.md) · [Polski](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_pl.md) · [Português (Brasil)](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_pt-BR.md) · [العربية](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ar.md) · [فارسی](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_fa.md) · [Bahasa Indonesia](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_id.md) · [Italiano](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_it.md)
· [Ελληνικά](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_el.md) · [മലയാളം](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ml.md) · [Roman Urdu](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ur-Latn.md) · [Română](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ro.md) · [Български](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_bg.md)

*Esta traducción puede ir por detrás del README en inglés; la versión en inglés es la que prevalece.*

</div>

</div>

Estimadores, pruebas y comprobaciones para datos de servicios policiales, tribunales, prisiones, encuestas de victimización y laboratorios forenses. Los cálculos se ejecutan en un núcleo compilado en C++17 con una interfaz C sencilla (`src/crimlab.h`); las funciones de R comprueban sus argumentos y lo llaman. Cuando una identidad o una cota tiene una demostración verificada por máquina en Lean, `proof()` nombra el teorema.

![crimlab en un minuto: una tabla de velo de oscuridad (veil of darkness), una razón de momios publicada comprobada frente a cada etiquetado de su tabla, una paradoja del esclarecimiento, una auditoría de variables categóricas, una tabla cruzada con un intervalo para su asociación, la volatilidad de los traslados, una probabilidad a posteriori a partir de una razón de verosimilitud, puntos calientes, autocorrelación espacial, el programa de línea de órdenes y los teoremas que respaldan una función](https://raw.githubusercontent.com/rootcoder007/crimlab/main/man/figures/demo.svg)

Sirve para contrastar un registro de paradas en busca de disparidades, ponderar pruebas de ADN y pruebas basadas en puntuaciones, evaluar una política o un ensayo, auditar una puntuación de riesgo, estimar la victimización a partir de la NCVS, y describir condenas, carreras delictivas, custodia y lugares del delito. `vignette("crimlab")` recorre algunas de las familias (disparidades, ciencias forenses, policía, sistema penitenciario, redes, lugares, herramientas de riesgo, preajustes (presets), salud indígena, gráficos y demostraciones); las demás guías, en el sitio web, tratan cada familia por separado.

## Datos de entrada

La mayoría de las funciones trabajan con datos agregados; otras reciben registros (una fila por persona, caso, incidente, transacción o entrevista):

* recuentos por grupo: paradas, registros, usos de la fuerza, delitos registrados y esclarecidos, residentes, infractores y víctimas;
* resultados individuales codificados como 0 o 1, con un grupo o una decisión para cada persona: puesta en libertad, condena, nueva condena;
* frecuencias alélicas y genotipos en uno o más loci;
* razones de verosimilitud de comparaciones de validación cuyo origen se conoce;
* redes como listas de aristas entre etiquetas (quién delinquió con quién, quién pasó qué a quién), o tablas de incidentes que enumeran a los infractores de cada incidente;
* localizaciones puntuales de incidentes, planas o en longitud y latitud (vectores, tablas o puntos sf), con fechas, pesos o recuentos por área;
* puntuaciones de riesgo con resultados y grupos, mediciones de indicios, ventanas temporales de eventos, cifras publicadas, diferencias de pares emparejados y recuentos a lo largo del tiempo.

## Alcance

Cada guía trata una familia de funciones, mostradas con sus ejemplos y gráficos; `vignette("crimlab")` es el recorrido general. A continuación, cada guía con las primeras funciones que muestra.
* Disparidades, puntos de referencia y comprobación de una cifra publicada: pruebas de disparidad en paradas y resultados, y comprobaciones de que una razón o una tabla publicadas dicen lo que se les atribuye (`vodtst()`, `orrisk()`, `outtst()`, `thrtst()`, `ibench()` y 6 más).
* Prueba forense y contabilidad forense: razones de verosimilitud para comparaciones forenses, qué tan bien calibrado está un sistema que las reporta, los gráficos que lo muestran, y las pruebas de estados financieros y libros contables (`gtmp()`, `lrpost()`, `cllr()`, `cllrmin()`, `lrcal()` y 55 más).
* Estadística forense: los métodos del *Handbook of Forensic Statistics* (Banks, Kafadar, Kaye y Tackett, eds., 2020, CRC), en el orden de sus capítulos, tal como crimlab los calcula (`smlci()`, `bbxerr()`, `rndtst()`, `lrdec()`, `scrlr()` y 6 más).
* Identificación por testigos, toxicología y tafonomía: rendimiento de las ruedas de reconocimiento, calibración de un método toxicológico, redistribución post mortem y tiempo transcurrido desde la muerte, y consumo de alcohol y drogas (`lnroc()`, `lnsize()`, `txcal()`, `lodimp()`, `pmrrat()` y 10 más).
* Policía, delincuencia registrada por la policía y disuasión: tasas de esclarecimiento, cotas de exposición, gravedad de la delincuencia y denuncia, y cómo disuade el riesgo de inspección o de detención (`clrsmp()`, `expbnd()`, `misrd()`, `rtmhs()`, `crsev()` y 8 más).
* Colas, dotación de personal y asignación de patrullas: cuántos operadores de llamadas, despachadores y agentes de patrulla requiere una curva de demanda (`erlq()`, `erlstf()`, `erlpri()`, `ptstaf()`, `shmin()` y 2 más).
* Seguridad vial: exposición, cribado y antes-después: control del tráfico y análisis de seguridad vial como en el *Highway Safety Manual* de la AASHTO (1.ª ed., 2010) (`trfx()`, `trfgr()`, `crtrt()`, `crsev()`, `nbreg()` y 3 más).
* Sistema penitenciario, custodia y flujo judicial: incapacitación, cotas de los efectos de las condenas, existencias y flujos en custodia y en los atrasos judiciales, y aislamiento frente a las Reglas Mandela (Mandela Rules) (`incap()`, `incapr()`, `sellab()`, `losbnd()`, `sntbnd()` y 12 más).
* Volatilidad de los traslados y complejidad de las alertas: con qué frecuencia se traslada a una persona privada de libertad en un año, cuántas alertas lleva un expediente, y qué se sigue de ambas cosas (`plcvol()`, `alrtcx()`, `otpyr()`, `cntmix()`, `cxvol()` y 3 más).
* Modelos mixtos: un intercepto aleatorio para un resultado continuo, junto a los de recuento y binarios (`hlmfit()`, `cntmix()`, `mlvlgt()`).
* Tribunales, imposición de penas y curso de vida: diseños basados en la indulgencia de los jueces, modelos de imposición de penas, la curva edad-delito, el riesgo acumulado y el embudo del sistema de justicia (`jdgiv()`, `jmono()`, `mmshr()`, `pscred()`, `gologt()` y 21 más).
* Redes de codelincuencia: construir una red de codelincuencia y medir quién ocupa una posición central en ella (`coofg()`, `ntdeg()`, `ntbtw()`, `ntcls()`, `ntevc()` y 6 más).
* Geometría espacial y centrografía: distancias, proyecciones, centros, elipses y el resto de la geometría de la que parte el análisis espacial del delito (`hvdist()`, `cgstat()`, `cgmedn()`, `webpt()`, `sdell()` y 29 más).
* Geometría de puntos y mapas: coordenadas escritas como WKT, y la especificación del mapa dibujada como un único archivo HTML autocontenido que se abre sin ninguna conexión de red (`ptwkt()`, `svgmap()`, `lfspec()`).
* Análisis espacial del delito: puntos calientes, conglomerados y repeticiones cercanas (near repeats): puntos calientes, agrupamiento, estadísticos de barrido (scan), pruebas de repetición cercana y superficies de densidad delictiva (`knxnr()`, `kdsurf()`, `dbscn()`, `hsper()`, `ebshr()` y 33 más).
* Análisis espacial al estilo de CrimeStat: las rutinas del manual *CrimeStat IV* de Levine (versión 4.02, National Institute of Justice), capítulo a capítulo, sobre un único patrón simulado de incidentes (`cgstat()`, `gmoran()`, `nnidx()`, `fzmode()`, `nnhclu()` y 5 más).
* Geoestadística y epidemiología espacial: variogramas y krigeado, y modelos de tasas a nivel de área con dependencia espacial (`vgemp()`, `vgfit()`, `okrge()`, `bkrig()`, `krigcv()` y 19 más).
* Herramientas de riesgo y policía predictiva: equidad de una puntuación de riesgo entre grupos, su calibración, y auditorías de una regla de policía predictiva (`fairdf()`, `tmpaud()`, `calaud()`, `scrdsp()`, `lipaud()` y 32 más).
* Pronósticos de riesgo con aprendizaje estadístico: pronosticar un resultado binario (fracaso tras la puesta en libertad) a partir de predictores de antecedentes penales con los procedimientos de Berk (2016) (`cartr()`, `rfcls()`, `cnftab()`, `sgbst()`, `xpimp()` y 1 más).
* Recuentos, tasas, concentración y tablas publicadas: regresión de recuentos, tasas estandarizadas, tablas cruzadas, concentración del delito, la cifra negra, y tablas publicadas por tramos (`cntreg()`, `grprr()`, `dastd()`, `sirex()`, `ctabx()` y 11 más).
* Tablas de cambio, deriva entre publicaciones y mapas de regiones: tablas interanuales en varios formatos, pruebas de que una nueva publicación de datos todavía se parece a la anterior, y comprobaciones de un mapa de regiones (`yoysmry()`, `yoywr()`, `drftks()`, `drftpsi()`, `drftchisq()` y 4 más).
* Describir una tabla y mantener íntegras sus categorías: perfiles de un data frame, tablas de frecuencias y de correlaciones, y salvaguardas contra categorías que cambian sin aviso (`profcols()`, `inlhist()`, `freqtbl()`, `cortbl()`, `topcors()` y 20 más).
* Algoritmos de aprendizaje, preajustes y datos mayores que la memoria: regresión penalizada y bosques escritos en el propio paquete, comprobaciones antes de ajustar un modelo, y resúmenes de datos leídos en una sola pasada (`enpath()`, `lgtreg()`, `rfor()`, `suplrn()`, `cartr()` y 31 más).
* Estimaciones causales y regresión discontinua: double machine learning, balance, sensibilidad de una estimación a lo que no se midió, y regresión discontinua (`dmlx()`, `ulcate()`, `cbatt()`, `smdbal()`, `evlx()` y 22 más).
* Experimentos y evaluación de políticas: aleatorización, potencia, pruebas de falsificación, diferencias en diferencias, estudios de eventos y controles sintéticos (`rndalc()`, `blkprm()`, `pwranv()`, `pwrsim()`, `falsctl()` y 16 más).
* Eventos en el tiempo: contagio, tendencias y operaciones: procesos autoexcitados, tendencias, puntos de cambio, supervivencia, pronósticos y los demás métodos para eventos en el tiempo (`hwkfit()`, `hwkres()`, `hwksim()`, `trndrr()`, `stpcp()` y 29 más).
* Tablas de fuera: las once columnas de una tabla de crimedata leídas en la forma propia del paquete, con cualquier columna que falte nombrada en el error (`crimesch()`, `clncolnms()`).
* Encuestas y estadísticos descriptivos: estimaciones de encuestas con su diseño, y los estadísticos descriptivos sobre los que se construye el resto del paquete (`svymx()`, `svypci()`, `svyqual()`, `rscchi()`, `strsmp()` y 21 más).
* Salud y bienestar indígenas: tablas de salud y bienestar de las Primeras Naciones, los inuit y los métis (`sctidy()`, `scests()`, `qltyrcd()`, `limfrom()`, `indgap()` y 21 más).
* Contaminación del aire y la huella de un cálculo: dispersión de un contaminante, la carga sanitaria que se le atribuye, y el coste en energía y carbono de ejecutar un análisis (`plmfld()`, `attrfrac()`, `mortdisp()`, `polbrdn()`, `polbrdarea()` y 6 más).
* Exposición ambiental y delincuencia: diseños que estiman el efecto de una exposición ambiental sobre la delincuencia (`ppmlfe()`, `ivfe()`, `ppmlcf()`, `expgmm()`, `windiv()` y 19 más).
* Delitos ambientales, datos de panel y búsqueda y rescate: modelos de panel y pruebas usados para los delitos ambientales, y la teoría de la búsqueda que sustenta un plan de búsqueda y rescate (`lmdix()`, `fepnl()`, `pcdtst()`, `gmmpnl()`, `wsctst()` y 3 más).
* Escalamiento y puntos ideales: índices de acuerdo y los métodos de escalamiento que sitúan a votantes, jueces o ítems en una recta o en un plano (`votagr()`, `amscal()`, `bbscal()`, `optcls()`, `ordocl()` y 58 más).
* Escalamiento multidimensional y su incertidumbre: escalamiento clásico, métrico y ordinal, comparación de Procrustes, diferencias individuales e incertidumbre por bootstrap (`procrs()`, `indscl()`, `scboot()`).
* Informes de supervisión policial y datos abiertos: leer el texto de los informes de supervisión policial en campos, y cargar tablas del servicio de datos abiertos del proyecto (`ovrtxt()`, `ovrdte()`, `ovrsch()`, `ovrpar()`, `ovrsoc()` y 8 más).
* Huellas de calzado, imágenes y comparación de voz: comparación de huellas de calzado y de imágenes, y las razones de verosimilitud de la comparación forense de voz (`pngrd()`, `svgpng()`, `pnmrd()`, `shprep()`, `thrbin()` y 11 más).
* Operaciones policiales, tráfico y modelos de siniestros: datos operativos y de tráfico de un servicio policial, cribado de seguridad vial y los modelos del número y la gravedad de los siniestros (`erlq()`, `erlcmp()`, `erlcyc()`, `erlinf()`, `erlrel()` y 46 más).
* Utilidades gráficas, demostraciones y el resto: las utilidades gráficas compartidas por el paquete, los teoremas que respaldan una función, y las funciones que no recoge ninguna otra guía (`plotevgrid()`, `plotcoh()`, `proof()`, `updchk()`, `hwpwr()`).

## Algoritmos

Cada método aquí incluido es un método publicado, citado en su página de ayuda. Lo que aporta el paquete es una implementación cuidadosa de cada uno: los argumentos se comprueban en R y de nuevo en los núcleos compilados, las magnitudes que desbordan o sufren cancelación en la fórmula obvia se calculan de forma estable, y la mayoría de las funciones se apoyan en identidades o cotas demostradas en Lean, que `proof()` nombra.

## Velocidad

`dev/bench.R` cronometra cada función frente a todos los demás paquetes encontrados que calculan la misma magnitud, con entradas fijas generadas con semilla y con tamaños habituales en la práctica, tras comprobar que ambos dan los mismos valores; `dev/bench-net.R` hace lo mismo con las funciones de redes. La búsqueda de esos paquetes, con la razón por la que cada candidato calcula o no la misma magnitud, está en [inst/bench/counterparts.csv](https://github.com/rootcoder007/crimlab/blob/main/inst/bench/counterparts.csv) (escrito por `dev/cpart.R`). Cuando ningún paquete calcula una magnitud, la función se cronometra frente a rmorie o a una implementación de la fórmula en R base. Las tablas, con la máquina, su carga durante cada ejecución y la dispersión en tres ejecuciones, son [inst/bench/bench.md](https://github.com/rootcoder007/crimlab/blob/main/inst/bench/bench.md) (y `bench.csv`) e `inst/bench/net.csv`. Las listas siguientes las escriben los mismos scripts a partir de esas tablas. Las funciones espaciales y los algoritmos de aprendizaje tienen sus propias tablas de velocidad, `inst/bench/sp.csv` (`dev/bench-sp.R`) e `inst/bench/dml.csv`; las tres nombran sus columnas igual.

Más rápidas, al menos en una décima parte, que cualquier otro paquete encontrado que calcule la misma magnitud, en todos los tamaños cronometrados: `gtmp()`, `mixlr()`, `cllr()`, `cllrmin()`, `eceplt()`, `clrsmp()`.

No más rápidas que otro paquete en algún tamaño cronometrado: `kinidx()`, `patidx()`, `lrcal()`.

No se encontró ningún otro paquete que calcule la misma magnitud, así que no hay afirmación de velocidad frente a otros: `vodtst()`, `orrisk()`, `outtst()`, `dspbm()`, `dyadrt()`, `expbnd()`, `misrd()`, `rtmhs()`, `incap()`, `incapr()`, `sellab()`, `losbnd()`, `sntbnd()`, `hzdsel()`, `lrpost()`, `dbsrch()`, `tipplt()`, `proof()`. De ellas, comparadas con rmorie: más rápidas en todos los tamaños cronometrados: `vodtst()`, `orrisk()`, `outtst()`, `dspbm()`, `dyadrt()`, `expbnd()`, `misrd()`, `rtmhs()`, `incapr()`, `sellab()`, `losbnd()`, `sntbnd()`, `hzdsel()`; no más rápida en algún tamaño: `incap()`. Comparadas con una implementación de la fórmula en R base: más rápidas en todos los tamaños cronometrados: `dbsrch()`, `proof()`; no más rápidas en algún tamaño: `lrpost()`, `tipplt()`.

Redes, frente a igraph, sna, tnet y netmem: más rápidas, al menos en una décima parte, que cualquier paquete que calcule la misma medida, en todos los tamaños cronometrados, contando solo la medida sobre un grafo que el otro paquete ya ha construido: `ntcls()`, `ntevc()`, `ntcmp()`, `ntlvn()`, `ntmod()`, `ntbrk()`, `coofg()`. No más rápidas en algún tamaño según ese cómputo: `ntdeg()`, `ntbtw()`, `ntcore()`; de ellas, contando la construcción del grafo del otro paquete a partir de las mismas etiquetas, que el tiempo de crimlab incluye, más rápida en todos los tamaños: `ntcore()`. No se encontró ningún otro paquete: `ntchg()`.

## Ciclo de vida

Experimental: los nombres de las funciones, sus argumentos y sus resultados pueden cambiar antes de la versión 1.0. `NEWS.md` registra cada cambio.

## Instalación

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

Para actualizar la orden más adelante, ejecute `crimlab update`: actualiza una copia de Homebrew con brew, indica el gestor de paquetes al que pertenece cualquier otra copia empaquetada, y sustituye una copia creada por los scripts de instalación por la versión más reciente, verificada frente a su `SHA256SUMS` firmado. Cuando no se puede acceder a GitHub, los archivos de la versión también se sirven en `https://crimlab.dev/rel` (una copia diaria de la última versión); `CRIMLAB_BASE=https://crimlab.dev/rel` hace que los scripts de instalación apunten allí.

Java (Maven Central): `io.github.rootcoder007:crimlab`. Debian, Ubuntu y openSUSE: los [repositorios del openSUSE Build Service](https://build.opensuse.org/package/show/home:rootcoder007/crimlab) (órdenes en `crimlab.dev`).

El paquete de R necesita un compilador de C++17 y ningún paquete de R aparte de los que vienen con R.

Los programas en C y C++ enlazan directamente los mismos núcleos; véase [Uso desde C y C++](#using-it-from-c-and-c) más abajo.

<a id="using-it-from-c-and-c"></a>

## Uso desde C y C++

R es una interfaz para los núcleos, no un requisito para usarlos. Cada estadístico es una función C sencilla en `src/crimlab.h`: ninguna excepción cruza la frontera, no se reserva memoria en su nombre, y nada en ella sabe de R. El programa de línea de órdenes y el paquete de R llaman a las mismas funciones.

Dos formas de usarlo:

```bash
# CMake
find_package(crimlab REQUIRED)
target_link_libraries(app PRIVATE crimlab::crimlab)
```

```sh
# pkg-config
cc $(pkg-config --cflags crimlab) app.c $(pkg-config --libs crimlab) -o app
```

Ambas requieren compilar e instalar la biblioteca una vez:

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
sudo cmake --install build            # lib, header, .pc and CMake config
```

`make -C cli install` hace el mismo trabajo sin CMake y es lo que usan los paquetes de las distribuciones. Ambos instalan `crimlab.h` en `include/crimlab/`, de modo que la línea de inclusión es `#include <crimlab.h>`.

Un programa completo, comprobado con la biblioteca instalada:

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

Tres propiedades de la interfaz, todas ellas declaradas en la cabecera y ejercitadas por la prueba de `tests/`:

- **Códigos de retorno, no excepciones.** `CLAB_OK` y `CLAB_EARG`, `CLAB_EDOM`, `CLAB_EINTR`, `CLAB_ENOMEM`; `clab_strerror(code)` da el texto. Un argumento erróneo es un valor que usted comprueba, nunca un longjmp ni un throw.
- **El llamador es dueño de cada arreglo.** Las entradas son punteros que usted pasa; las salidas, punteros que usted reserva. La biblioteca no reserva nada que usted tenga que liberar.
- **Las interrupciones son suyas.** `clab_onintr(f, ev)` recibe un predicado que consultan los bucles largos; así es como el Ctrl-C de R llega a un núcleo de remuestreo. Un anfitrión en C o C++ pasa el suyo, o NULL para no detenerse nunca.

`clab_jrun(name, json)` es el otro punto de entrada: toda la interfaz de línea de órdenes en una sola llamada, declarada en `jrun.h` junto a la anterior, que devuelve una respuesta JSON. Úselo cuando quiera el tratamiento de argumentos y los preajustes de `crimlab`; use las funciones `clab_*` cuando quiera los números.

## Ejemplos

### Disparidades en la actuación policial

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

### Tasas de esclarecimiento

```r
# both offence types clear better in B, yet B's aggregate rate is lower
clrsmp(clra = c(minor = 90, serious = 20), reca = c(minor = 100, serious = 50),
       clrb = c(minor = 19, serious = 60), recb = c(minor = 20, serious = 140))
```

### Sistema penitenciario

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

### Estadísticas de coincidencia de ADN

```r
# match probability with the Balding-Nichols correction
gtmp(p = c(D3 = 0.1, vWA = 0.2), q = c(0.3, NA), hom = c(FALSE, TRUE),
     theta = 0.03)

# a likelihood ratio needs a prior before it is a probability
lrpost(lr = 1e6, prior = 1 / 5e6)

# a match found by searching a database
dbsrch(mp = 1e-9, n = 5e6, pop = 3e7)
```

### Parentesco, paternidad y mezclas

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

### Rendimiento de las razones de verosimilitud

```r
same <- c(50, 200, 8, 0.5)
diff <- c(0.01, 0.2, 1.5, 0.001)
cllr(same, diff)
cllrmin(same, diff)
lrcal(same, diff)
tipplt(same, diff)
eceplt(same, diff)
```

### Redes de codelincuencia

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

### Entrada espacial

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

Las funciones planas suponen coordenadas cartesianas en una sola unidad de longitud y devuelven longitudes en esa unidad; las funciones con un argumento `lonlat` proyectan ellas mismas la longitud y la latitud a metros (una proyección equivalente en torno al centro de los puntos) y devuelven los centros en grados; las funciones que reciben un rectángulo de estudio (`win`) solo aceptan coordenadas planas. Todas son bidimensionales.

### Puntos calientes, espacio-tiempo y desplazamiento al delito (journey to crime)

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

### Pesos espaciales y autocorrelación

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

### Repeticiones cercanas, puntos calientes, barridos y regresión espacial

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

### Herramientas de riesgo, indicios, tiempo y cribado de datos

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

### Auditorías de herramientas de riesgo y de policía predictiva

```r
d <- fairsim(4000, nareas = 24, bias = 0.5, seed = 1)  # a known disparity
fairdf(d$det, d$group, base = "A")$tab[, c("group", "dp", "di", "dilo", "dihi")]
calaud(d$area, d$risk, d$det, d$group, nperm = 499, seed = 1)$groups
scrdsp(d$risk, d$group)$anova
nsbnd(c(a = 0.35, b = 0.55), a = 0.1, b = 0.2)$pairs   # ordered under noise?
impfpr(p = c(a = 0.3, b = 0.5), ppv = 0.6, fnr = 0.25)  # Chouldechova
oaxbd(d$risk, d$truth, d$group, ref = "A")$dec
```

### Comprobación de informes y entradas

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

### Demostraciones

```r
proof("vodtst")
```

## Comprobar las demostraciones

Los archivos de Lean 4 están en `inst/lean` (instalados en `system.file("lean", package = "crimlab")`). Con [elan](https://github.com/leanprover/elan) instalado:

```sh
cd inst/lean
lake exe cache get   # prebuilt Mathlib, about 5 GB
lake build
```

Una compilación sin errores y sin `sorry` es la comprobación.

## Agradecimientos

crimlab se apoya en los hombros de las investigadoras y los investigadores que cartografiaron este terreno mucho antes. Los métodos son suyos, cada página de ayuda nombra la fuente y, cuando ese trabajo dio forma al paquete más allá de lo que puede recoger una cita, se nombra a continuación.

* Los estimadores del bienestar mental indígena siguen los marcos de la profesora Suzanne Stewart (Primera Nación Yellowknives Dene) y de la profesora Angela Mashford-Pringle (Primera Nación Timiskaming), del Waakebiness-Bryce Institute for Indigenous Health de la Dalla Lana School of Public Health de la Universidad de Toronto. Cualquier error al convertir sus marcos en estimadores es del paquete, no suyo.
* Las funciones de evaluación de políticas y sus gráficos (estudios de eventos, adopción escalonada, el panel de Goodman-Bacon, resultados por cohorte, comprobaciones de dejar uno fuera (leave-one-out) y de permutación) siguen los diseños de los estudios de la profesora Ángela Zorro Medina sobre la reforma del procedimiento penal (Zorro Medina 2020; Acosta, Mejia y Zorro Medina 2023).
* `gologt()` ajusta logits ordinales cuyas pendientes pueden variar según el umbral, acumulativos o de categorías adyacentes. `acatlg()` y `bayord()` (y `gologt(fam = "acat")`) ajustan la forma de categorías adyacentes, por máxima verosimilitud y mediante extracciones de la distribución a posteriori; es la forma cuyas probabilidades predichas reproducen las que O'Connell y Laniyonu (2025) publican para los niveles de evaluación del riesgo en las prisiones federales de Canadá. Las pruebas de dependencia espacial en residuos areales (`gmoran()`, `lmspd()`) siguen el uso que el profesor Ayobami Laniyonu (2018) hizo de la I de Moran y de las pruebas del multiplicador de Lagrange.
* Las medidas de existencias y flujos de una población penitenciaria (`stkflw()`: población diaria media, duración media de la estancia y la identidad que las vincula) son las del *A Manual of Statistical Sampling Methods for Corrections Planners* de Lakner (1976).
* `mndla()` lee los internamientos en aislamiento frente a las Reglas Mandela (Mandela Rules). Cuando se registran las horas fuera de la celda, ofrece la definición operativa que la profesora Jane B. Sprott y el profesor emérito Anthony N. Doob aplicaron a las estancias en las Structured Intervention Units de Canadá ([Sprott y Doob 2021](https://www.crimsl.utoronto.ca/sites/www.crimsl.utoronto.ca/files/TortureSolitarySIUsSprottDoob23Feb2021_0.pdf)); la lectura de las tablas de aislamiento de Ontario, que publican duraciones y alertas, es propia del paquete. Sus informes, y el trabajo del Structured Intervention Unit Implementation Advisory Panel que presidió el profesor Doob, informaron los análisis de las tablas de Ontario que aquí se incluyen. Los preajustes sobre las tablas de la declaración jurada (affidavit) del profesor Doob en *Canadian Civil Liberties Association et al. v. The Attorney General of Canada* (Tribunal Federal, expediente T-539-20, 2020) reproducen sus análisis de las puestas en libertad, del flujo de presos y de la edad (`grprr()`, `stkflw()`); su pregunta, si el encarcelamiento sigue al delito, la plantean `xcser()` y `stpcp()` a dos series. `rvwtim()`, `entcmp()` y `dmvar()` convierten en funciones generales los análisis de Sprott y Doob (2021) y de Sprott, Doob e Iftene (2021) sobre las revisiones, las horas fuera de la celda y las decisiones de los Independent External Decision Makers.
* Los preajustes leen tablas que publican organismos públicos: el Ministerio del Procurador General (Solicitor General) de Ontario (aislamiento y muertes bajo custodia, a partir del Offender Tracking Information System), la Special Investigations Unit, el Servicio de Policía de Toronto, el Servicio Correccional de Canadá y Statistics Canada. La comprobación de un contraste publicado frente a cada etiquetado de su tabla (`relchk()`) toma su caso de la corrección que publicó la Comisión de Derechos Humanos de Ontario en 2023.
* Los resultados se comprobaron frente a estos paquetes de R, y la velocidad se comparó con ellos: bacondecomp, cobalt, DasGuptR, data.table, ddml, DemoDecomp, did, DRDID, EValue, Familias, fixest, forensim, forrel, geosphere, glmnet, grf, igraph, MatchIt, mlr3, netmem, paramlink, pedtools, ranger, relSim, sna, spatstat, spdep, SuperLearner, survey, tmle, tnet y WeightIt.

Gracias también a las personas que dedicaron su tiempo: Uwe Ligges y sus colegas de CRAN; Jeroen Ooms, por R-universe; Mark Padgham y Mauro Lepore, en la revisión de rOpenSci, cuyas revisiones y herramientas dieron forma a las comprobaciones de aquí; la comunidad de Fedora, y en especial sus administradores de sistemas, por su ayuda con COPR; los responsables de las CRAN Task Views y de las colecciones de paquetes de las distribuciones que respondieron y revisaron las solicitudes; y a todas las personas que revisaron este trabajo antes de que fuera un paquete.

Gracias a las bibliotecas de la Universidad de Toronto por el acceso a la bibliografía en la que se basa este paquete.

Y a Thomas (Tom) Buckley-Houston, cuyo Tattoy lleva las interfaces de texto más lejos de lo que la mayoría intentamos; a René Rebe, cuyo T2 SDE mantiene viva una distribución independiente; y a Frank Lemanschik, cuyo Awesome-OS se ha interesado por empaquetar este trabajo: por mantener en marcha el extremo incómodo e independiente de este ecosistema, y por las conversaciones que surgen cuando la biblioteca aparece por allí.


## Cita

> Ruhela, V. S. *crimlab: Statistical Toolkit for Criminology and Sociolegal Research.*
> R package. <https://github.com/rootcoder007/crimlab>

`citation("crimlab")` da esta entrada con el año y la versión del paquete instalado.

## Licencia

Copyright 2026 Vansh Singh Ruhela (`rootcoder007`). GNU General Public License, versión 3 o posterior; véase `COPYING`. El identificador SPDX es `GPL-3.0-or-later`.

## Python y otros lenguajes

`py/` contiene un paquete de Python, también llamado crimlab, que compila los mismos núcleos de `src/` y ofrece las mismas funciones, nombres de argumentos y resultados, salvo cuatro funciones que solo existen en R: `frmdl()`, `lrmdl()`, `gaopt()` y `rfimp()`. Sus pruebas comprueban cada número frente al paquete de R. No tiene dependencias en tiempo de ejecución. Instálelo con `pip install crimlab`, o desde un clon con `pip install ./py`; consulte `py/README.md` para saber cómo se emparejan las entradas por nombre y las pocas diferencias con R.

La documentación de cada función, en todos los lenguajes, es su página de ayuda de R: `help(crimlab.vodtst)` en Python (fórmulas en LaTeX, `.. math::`), `go doc crimlab.Vodtst`, el Javadoc de `Fns.vodtst(json)`, la exportación por defecto tipada del paquete de npm y la documentación de Rust (fórmulas compuestas con KaTeX en docs.rs) recogen su notación, fórmulas, varianza, algoritmo, supuestos y referencias; `crimlab help FN` las muestra en la línea de órdenes, y `man crimlab-fn` las contiene todas.

`cli/` construye el programa de línea de órdenes `crimlab` y la biblioteca libcrimlab, cuyo único punto de entrada `clab_jrun()` (`cli/jrun.h`) ejecuta una función del paquete por su nombre en R con sus argumentos como un objeto JSON y devuelve su resultado como JSON, con las comprobaciones y los mensajes de R. Los paquetes de Go, Rust, Java y JavaScript de `bindings/` la llaman, al igual que la mayoría de las funciones del paquete de Python. Contiene todas las funciones exportadas del paquete de R salvo siete que solo existen en R: `frmdl()`, `lrmdl()`, `gaopt()`, `rfimp()` y el registro de sesión de los preajustes de operaciones (`opsreg()`, `opsdel()`, `opswr()`). `plot()` de un resultado también es exclusivo de R; las demás funciones gráficas devuelven, en todos los lenguajes, los datos que dibujan. `plotsvg` los dibuja como SVG y `plotpng` como PNG (`scale`, `dpi`, `file`), con el rasterizador y la fuente de trazo propios del paquete; `svgpng` convierte a PNG el texto SVG de estos gráficos. `crimlab -l` enumera las funciones que contiene y sus argumentos, y `cli/test.tsv` contiene los valores que da el paquete de R para ellas (`dev/clref.R`), frente a los que se prueba cada interfaz. Una advertencia que R emitiría se devuelve en el resultado como `warnings`, un arreglo de sus mensajes. Fuera de R, una matriz es un arreglo de sus filas, sin nombres de filas ni de columnas, de modo que un resultado nombra sus columnas como lo hace R con una matriz sin nombres; y un argumento que R recibe como función (el `stat` de `bandx()`) no tiene equivalente.

    crimlab orrisk --or 2 --rate 0.1 --share 0.3
    echo '{"from": ["a", "a", "b"], "to": ["b", "c", "c"]}' | crimlab ntdeg -j

Una función cuyo resultado es aleatorio recibe `seed` fuera de R, donde no hay un generador de R del que obtenerlo.

<!-- source: README.md SHA256 4bd7302bcbdd3f507002e010dbe43d7d60b5bb97c26eb599228d1018b0031e0b -->
