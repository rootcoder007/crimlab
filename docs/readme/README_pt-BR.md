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

[English](https://github.com/rootcoder007/crimlab/blob/main/README.md) · [简体中文](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_zh.md) · [繁體中文](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_zh-TW.md) · [日本語](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ja.md) · [한국어](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ko.md) · [Türkçe](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_tr.md) · [Русский](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ru.md) · [Tiếng Việt](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_vi.md) · [ไทย](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_th.md) · [Deutsch](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_de.md) · [Español](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_es.md) · [Français](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_fr.md) · [Українська](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_uk.md) · [Polski](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_pl.md) · **Português (Brasil)** · [العربية](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ar.md) · [فارسی](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_fa.md) · [Bahasa Indonesia](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_id.md) · [Italiano](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_it.md)
· [Ελληνικά](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_el.md) · [മലയാളം](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ml.md) · [Roman Urdu](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ur-Latn.md) · [Română](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ro.md) · [Български](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_bg.md)

*Esta tradução pode estar desatualizada em relação ao README em inglês; a versão em inglês é a que prevalece.*

</div>

</div>

Estimadores, testes e verificações para dados de serviços policiais,
tribunais, prisões, pesquisas de vitimização e laboratórios forenses. Os
cálculos são feitos em um núcleo compilado em C++17 com uma interface C
simples (`src/crimlab.h`); as funções em R verificam seus argumentos e o
chamam. Quando uma identidade ou um limite tem uma prova verificada por
máquina em Lean, `proof()` informa o nome do teorema.

![crimlab em um minuto: uma tabela veil of darkness, uma razão de chances publicada conferida contra todas as rotulagens de sua tabela, um paradoxo de esclarecimento, uma auditoria de categorias, uma tabela cruzada com um intervalo para sua associação, a volatilidade de alocação, uma posterior a partir de uma razão de verossimilhança, hot spots, autocorrelação espacial, o programa de linha de comando e os teoremas por trás de uma função](https://raw.githubusercontent.com/rootcoder007/crimlab/main/man/figures/demo.svg)

Use-o para testar disparidades em um registro de abordagens, ponderar
evidências de DNA e evidências baseadas em escores (score-based), avaliar
uma política ou um ensaio, auditar um escore de risco, estimar a
vitimização a partir da NCVS e descrever penas, carreiras criminais,
custódia e locais de crime. `vignette("crimlab")` percorre algumas das
famílias (disparidades, ciências forenses, policiamento, sistema
prisional, redes, lugares, instrumentos de risco, predefinições (presets),
saúde indígena, gráficos e provas); os outros guias, no site, tratam de
cada família por vez.

## Dados de entrada

A maioria das funções trabalha com dados agregados; outras recebem
registros (uma linha por pessoa, caso, ocorrência, transação ou
entrevista):

* contagens por grupo: abordagens, revistas, usos da força, crimes
  registrados e esclarecidos, residentes, autores e vítimas;
* desfechos individuais codificados como 0 ou 1, com um grupo ou uma
  decisão para cada pessoa: soltura, pena, reincidência com nova condenação;
* frequências alélicas e genótipos em um ou mais loci;
* razões de verossimilhança de comparações de validação cuja origem é
  conhecida;
* redes como listas de arestas com rótulos (quem cometeu crimes com quem,
  quem passou o quê para quem), ou tabelas de ocorrências que listam os
  autores de cada ocorrência;
* localizações pontuais de ocorrências, planas ou em longitude e latitude
  (vetores, tabelas ou pontos sf), com tempos, pesos ou contagens por área;
* escores de risco com desfechos e grupos, medidas de vestígios, janelas
  de tempo de eventos, números publicados, diferenças entre pares
  pareados e contagens ao longo do tempo.

## Escopo

Cada guia trata de uma família de funções, apresentadas com seus exemplos
e gráficos; `vignette("crimlab")` é o roteiro geral. Abaixo, cada guia com
as primeiras funções que apresenta.
* Disparidades, referências (benchmarks) e verificações de um número
  publicado: testes de disparidade em abordagens e desfechos, e
  verificações de que uma razão ou tabela publicada diz o que se entende
  que ela diz (`vodtst()`, `orrisk()`, `outtst()`, `thrtst()`, `ibench()` e
  mais 6).
* Evidência forense e contabilidade forense: razões de verossimilhança para
  comparações forenses, quão bem calibrado está um sistema que as
  informa, os gráficos que mostram isso e os testes de demonstrações
  financeiras e livros contábeis (`gtmp()`, `lrpost()`, `cllr()`,
  `cllrmin()`, `lrcal()` e mais 55).
* Estatística forense: os métodos do *Handbook of Forensic Statistics*
  (Banks, Kafadar, Kaye e Tackett, orgs., 2020, CRC), na ordem de seus
  capítulos, tal como o crimlab os calcula (`smlci()`, `bbxerr()`,
  `rndtst()`, `lrdec()`, `scrlr()` e mais 6).
* Reconhecimento por testemunhas oculares, toxicologia e tafonomia:
  desempenho de reconhecimentos (lineups), calibração de um método
  toxicológico, redistribuição post-mortem e o tempo desde a morte, e uso
  de álcool e drogas (`lnroc()`, `lnsize()`, `txcal()`, `lodimp()`,
  `pmrrat()` e mais 10).
* Policiamento, criminalidade registrada pela polícia e dissuasão: taxas de
  esclarecimento, limites de exposição, gravidade do crime e notificação, e
  como o risco de fiscalização ou de prisão dissuade (`clrsmp()`,
  `expbnd()`, `misrd()`, `rtmhs()`, `crsev()` e mais 8).
* Filas, dimensionamento de pessoal e alocação de patrulhas: quantos
  atendentes, despachantes e policiais de patrulha uma curva de demanda
  exige (`erlq()`, `erlstf()`, `erlpri()`, `ptstaf()`, `shmin()` e mais 2).
* Segurança viária: exposição, triagem e antes-depois: fiscalização de
  trânsito e análise de segurança viária como no *Highway Safety Manual* da
  AASHTO (1ª ed., 2010) (`trfx()`, `trfgr()`, `crtrt()`, `crsev()`,
  `nbreg()` e mais 3).
* Sistema prisional, custódia e fluxo judicial: incapacitação, limites para
  os efeitos da pena, estoque e fluxo na custódia e nos acúmulos de
  processos, e isolamento (segregation) à luz das Regras de Mandela
  (`incap()`, `incapr()`, `sellab()`, `losbnd()`, `sntbnd()` e mais 12).
* Volatilidade de alocação e complexidade de alertas: com que frequência
  uma pessoa sob custódia é transferida em um ano, quantos alertas um
  registro contém e o que decorre de ambos (`plcvol()`, `alrtcx()`,
  `otpyr()`, `cntmix()`, `cxvol()` e mais 3).
* Modelos mistos: um intercepto aleatório para um desfecho contínuo, ao
  lado dos de contagem e binários (`hlmfit()`, `cntmix()`, `mlvlgt()`).
* Tribunais, sentenças e curso de vida: desenhos baseados na leniência de
  juízes, modelos de fixação da pena, a curva idade-crime, risco cumulativo
  e o fluxo do sistema de justiça (`jdgiv()`, `jmono()`, `mmshr()`,
  `pscred()`, `gologt()` e mais 21).
* Redes de coautoria criminal: construção de uma rede de coautoria e
  medida de quem é central nela (`coofg()`, `ntdeg()`, `ntbtw()`,
  `ntcls()`, `ntevc()` e mais 6).
* Geometria espacial e centrografia: distâncias, projeções, centros,
  elipses e o restante da geometria de que parte a análise espacial do
  crime (`hvdist()`, `cgstat()`, `cgmedn()`, `webpt()`, `sdell()` e mais
  29).
* Geometria de pontos e mapas: coordenadas escritas como WKT, e a
  especificação do mapa desenhada como um único arquivo HTML autocontido
  que abre sem nenhuma rede (`ptwkt()`, `svgmap()`, `lfspec()`).
* Análise espacial do crime: hot spots, aglomerados e near repeats: hot
  spots, agrupamento, estatísticas de varredura, testes de near-repeat e
  superfícies de densidade criminal (`knxnr()`, `kdsurf()`, `dbscn()`,
  `hsper()`, `ebshr()` e mais 33).
* Análise espacial no estilo CrimeStat: as rotinas do manual *CrimeStat IV*
  de Levine (versão 4.02, National Institute of Justice), capítulo por
  capítulo, sobre um único padrão simulado de ocorrências (`cgstat()`,
  `gmoran()`, `nnidx()`, `fzmode()`, `nnhclu()` e mais 5).
* Geoestatística e epidemiologia espacial: variogramas e krigagem, e
  modelos de taxas por área com dependência espacial (`vgemp()`, `vgfit()`,
  `okrge()`, `bkrig()`, `krigcv()` e mais 19).
* Instrumentos de risco e policiamento preditivo: equidade de um escore de
  risco entre grupos, sua calibração e auditorias de uma regra de
  policiamento preditivo (`fairdf()`, `tmpaud()`, `calaud()`, `scrdsp()`,
  `lipaud()` e mais 32).
* Previsões de risco com aprendizado estatístico: previsão de um desfecho
  binário (falha após a soltura) a partir de preditores de histórico
  criminal com os procedimentos de Berk (2016) (`cartr()`, `rfcls()`,
  `cnftab()`, `sgbst()`, `xpimp()` e mais 1).
* Contagens, taxas, concentração e tabelas publicadas: regressão para
  contagens, taxas padronizadas, tabelas cruzadas, concentração do crime,
  a cifra oculta e tabelas publicadas em faixas (`cntreg()`, `grprr()`,
  `dastd()`, `sirex()`, `ctabx()` e mais 11).
* Tabelas de variação, deriva entre versões e mapas de regiões: tabelas
  ano a ano em vários formatos, testes de que uma nova versão dos dados
  ainda se parece com a anterior e verificações de um mapa de regiões
  (`yoysmry()`, `yoywr()`, `drftks()`, `drftpsi()`, `drftchisq()` e mais 4).
* Descrever uma tabela e manter suas categorias íntegras: perfis de um data
  frame, tabelas de frequência e de correlação, e proteções contra
  categorias que mudam silenciosamente (`profcols()`, `inlhist()`,
  `freqtbl()`, `cortbl()`, `topcors()` e mais 20).
* Modelos de aprendizado, predefinições e dados maiores que a memória:
  regressão penalizada e florestas escritas no próprio pacote,
  verificações antes de ajustar um modelo e resumos de dados lidos em uma
  única passada (`enpath()`, `lgtreg()`, `rfor()`, `suplrn()`, `cartr()` e
  mais 31).
* Estimativas causais e regressão descontínua: double machine learning,
  balanceamento, sensibilidade de uma estimativa ao que não foi medido e
  regressão descontínua (`dmlx()`, `ulcate()`, `cbatt()`, `smdbal()`,
  `evlx()` e mais 22).
* Experimentos e avaliação de políticas: randomização, poder, testes de
  falsificação, diferenças em diferenças, estudos de evento e controles
  sintéticos (`rndalc()`, `blkprm()`, `pwranv()`, `pwrsim()`, `falsctl()` e
  mais 16).
* Eventos no tempo: contágio, tendências e operações: processos
  autoexcitáveis, tendências, pontos de mudança, sobrevivência, previsões e
  os demais métodos para eventos no tempo (`hwkfit()`, `hwkres()`,
  `hwksim()`, `trndrr()`, `stpcp()` e mais 29).
* Tabelas externas: as onze colunas de uma tabela do crimedata lidas para
  o formato próprio do pacote, com qualquer coluna ausente nomeada no erro
  (`crimesch()`, `clncolnms()`).
* Pesquisas amostrais e estatísticas descritivas: estimativas amostrais
  com seu desenho e as estatísticas descritivas sobre as quais o restante
  do pacote é construído (`svymx()`, `svypci()`, `svyqual()`, `rscchi()`,
  `strsmp()` e mais 21).
* Saúde e bem-estar indígenas: tabelas de saúde e bem-estar das First
  Nations, dos Inuit e dos Métis (`sctidy()`, `scests()`, `qltyrcd()`,
  `limfrom()`, `indgap()` e mais 21).
* Poluição do ar e a pegada de um cálculo: dispersão de um poluente, a
  carga de saúde atribuída a ele e o custo em energia e carbono de executar
  uma análise (`plmfld()`, `attrfrac()`, `mortdisp()`, `polbrdn()`,
  `polbrdarea()` e mais 6).
* Exposição ambiental e crime: desenhos que estimam o efeito de uma
  exposição ambiental sobre o crime (`ppmlfe()`, `ivfe()`, `ppmlcf()`,
  `expgmm()`, `windiv()` e mais 19).
* Crime ambiental, painéis e busca e salvamento: modelos e testes de painel
  usados para o crime ambiental, e a teoria da busca por trás de um plano
  de busca e salvamento (`lmdix()`, `fepnl()`, `pcdtst()`, `gmmpnl()`,
  `wsctst()` e mais 3).
* Escalonamento e pontos ideais: índices de concordância e os métodos de
  escalonamento que situam eleitores, juízes ou itens em uma reta ou em um
  plano (`votagr()`, `amscal()`, `bbscal()`, `optcls()`, `ordocl()` e mais
  58).
* Escalonamento multidimensional e sua incerteza: escalonamento clássico,
  métrico e ordinal, comparação de Procrustes, diferenças individuais e
  incerteza por bootstrap (`procrs()`, `indscl()`, `scboot()`).
* Relatórios de controle externo da polícia e dados abertos: leitura do
  texto de relatórios de controle da polícia em campos e carregamento de
  tabelas do serviço de dados abertos do projeto (`ovrtxt()`, `ovrdte()`,
  `ovrsch()`, `ovrpar()`, `ovrsoc()` e mais 8).
* Pegadas de calçados, imagens e comparação de voz: comparação de pegadas
  e de imagens, e as razões de verossimilhança da comparação forense de voz
  (`pngrd()`, `svgpng()`, `pnmrd()`, `shprep()`, `thrbin()` e mais 11).
* Operações policiais, trânsito e modelos de sinistros: dados operacionais
  e de trânsito de um serviço policial, triagem de segurança viária e os
  modelos de contagem e gravidade de sinistros (`erlq()`, `erlcmp()`,
  `erlcyc()`, `erlinf()`, `erlrel()` e mais 46).
* Auxiliares de gráficos, provas e o restante: os auxiliares de gráficos
  compartilhados pelo pacote, os teoremas por trás de uma função e as
  funções que nenhum outro guia abrange (`plotevgrid()`, `plotcoh()`,
  `proof()`, `updchk()`, `hwpwr()`).

## Algoritmos

Todo método aqui é um método publicado, citado em sua página de ajuda. O
que o pacote acrescenta é uma implementação cuidadosa de cada um: os
argumentos são verificados em R e novamente nos kernels compilados,
grandezas que transbordam ou sofrem cancelamento na fórmula óbvia são
calculadas em forma estável, e a maioria das funções se apoia em
identidades ou limites provados em Lean, que `proof()` informa.

## Velocidade

`dev/bench.R` cronometra cada função contra todos os outros pacotes
encontrados que calculam a mesma grandeza, com entradas fixas geradas a
partir de uma semente e em tamanhos encontrados na prática, depois de
verificar que os dois dão os mesmos valores; `dev/bench-net.R` faz o mesmo
para as funções de redes. A busca por esses pacotes, com o motivo pelo
qual cada candidato calcula ou não a mesma grandeza, está em
[inst/bench/counterparts.csv](https://github.com/rootcoder007/crimlab/blob/main/inst/bench/counterparts.csv) (escrito
por `dev/cpart.R`). Quando nenhum pacote calcula uma grandeza, a função é
cronometrada contra o rmorie ou contra uma implementação da fórmula em R
base. As tabelas, com a máquina, sua carga durante cada execução e a
dispersão entre três execuções, estão em
[inst/bench/bench.md](https://github.com/rootcoder007/crimlab/blob/main/inst/bench/bench.md) (e `bench.csv`) e
`inst/bench/net.csv`. As listas abaixo são escritas pelos mesmos scripts a
partir dessas tabelas. As funções espaciais e os modelos de aprendizado
têm tabelas de velocidade próprias, `inst/bench/sp.csv` (`dev/bench-sp.R`)
e `inst/bench/dml.csv`; as três nomeiam suas colunas da mesma forma.

<!-- bench start: written by dev/bench.R -->
Mais rápidas, por pelo menos um décimo, do que todos os outros pacotes encontrados que calculam a mesma grandeza, em todos os tamanhos cronometrados: `gtmp()`, `mixlr()`, `cllr()`, `cllrmin()`, `eceplt()`, `clrsmp()`.

Não mais rápidas do que outro pacote em algum tamanho cronometrado: `kinidx()`, `patidx()`, `lrcal()`.

Nenhum outro pacote encontrado calcula a mesma grandeza, portanto não há afirmação de velocidade em relação aos demais: `vodtst()`, `orrisk()`, `outtst()`, `dspbm()`, `dyadrt()`, `expbnd()`, `misrd()`, `rtmhs()`, `incap()`, `incapr()`, `sellab()`, `losbnd()`, `sntbnd()`, `hzdsel()`, `lrpost()`, `dbsrch()`, `tipplt()`, `proof()`. Dentre estas, em comparação com o rmorie: mais rápidas em todos os tamanhos cronometrados: `vodtst()`, `orrisk()`, `outtst()`, `dspbm()`, `dyadrt()`, `expbnd()`, `misrd()`, `rtmhs()`, `incapr()`, `sellab()`, `losbnd()`, `sntbnd()`, `hzdsel()`; não mais rápida em algum tamanho: `incap()`. Em comparação com uma implementação da fórmula em R base: mais rápidas em todos os tamanhos cronometrados: `dbsrch()`, `proof()`; não mais rápidas em algum tamanho: `lrpost()`, `tipplt()`.
<!-- bench end -->

<!-- netbench start: written by dev/bench-net.R -->
Redes, contra igraph, sna, tnet e netmem: mais rápidas, por pelo menos um décimo, do que todos os pacotes que calculam a mesma medida, em todos os tamanhos cronometrados, contando apenas a medida sobre um grafo que o outro pacote já construiu: `ntcls()`, `ntevc()`, `ntcmp()`, `ntlvn()`, `ntmod()`, `ntbrk()`, `coofg()`. Não mais rápidas em algum tamanho por essa contagem: `ntdeg()`, `ntbtw()`, `ntcore()`; dentre estas, contando a construção do grafo do outro pacote a partir dos mesmos rótulos, que o tempo do crimlab inclui, mais rápida em todos os tamanhos: `ntcore()`. Nenhum outro pacote encontrado: `ntchg()`.
<!-- netbench end -->

## Ciclo de vida

Experimental: nomes de funções, argumentos e resultados podem mudar antes
da versão 1.0. `NEWS.md` registra cada mudança.

## Instalação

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

Para atualizar o comando depois, execute `crimlab update`: ele atualiza uma
cópia do Homebrew com o brew, informa o gerenciador de pacotes responsável
por qualquer outra cópia empacotada e substitui uma cópia feita pelos
scripts de instalação pela versão mais recente, conferida contra seu
`SHA256SUMS` assinado. Quando o GitHub não pode ser acessado, os arquivos
da versão também são servidos em `https://crimlab.dev/rel` (uma cópia
diária da versão mais recente); `CRIMLAB_BASE=https://crimlab.dev/rel`
aponta os scripts de instalação para lá.

Java (Maven Central): `io.github.rootcoder007:crimlab`. Debian, Ubuntu e openSUSE: os [repositórios do openSUSE Build Service](https://build.opensuse.org/package/show/home:rootcoder007/crimlab) (comandos em `crimlab.dev`).

O pacote R precisa de um compilador C++17 e de nenhum pacote R além dos que
vêm com o R.

Programas em C e C++ se ligam diretamente aos mesmos kernels — veja
[Uso a partir de C e C++](#using-it-from-c-and-c) abaixo.

<a id="using-it-from-c-and-c"></a>

## Uso a partir de C e C++

O R é uma das interfaces para os kernels, não um requisito para eles. Cada
estatística é uma função C simples em `src/crimlab.h` — nenhuma exceção
atravessa a fronteira, nenhuma memória é alocada em seu nome e nada nele
sabe da existência do R. O programa de linha de comando e o pacote R
chamam as mesmas funções.

Duas formas de usá-lo:

```bash
# CMake
find_package(crimlab REQUIRED)
target_link_libraries(app PRIVATE crimlab::crimlab)
```

```sh
# pkg-config
cc $(pkg-config --cflags crimlab) app.c $(pkg-config --libs crimlab) -o app
```

Qualquer uma delas exige que a biblioteca seja compilada e instalada uma
vez:

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
sudo cmake --install build            # lib, header, .pc and CMake config
```

`make -C cli install` faz o mesmo trabalho sem CMake e é o que os pacotes
das distribuições usam. Ambos instalam `crimlab.h` em `include/crimlab/`,
de modo que a linha de inclusão é `#include <crimlab.h>`.

Um programa completo, verificado contra a biblioteca instalada:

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

Três propriedades da interface, todas declaradas pelo cabeçalho e
exercitadas pelo teste em `tests/`:

- **Códigos de retorno, não exceções.** `CLAB_OK` e `CLAB_EARG`,
  `CLAB_EDOM`, `CLAB_EINTR`, `CLAB_ENOMEM`; `clab_strerror(code)` dá a
  descrição em palavras. Um argumento inválido é um valor que você
  verifica, nunca um longjmp ou um throw.
- **O chamador é dono de todos os arrays.** As entradas são ponteiros que
  você passa, as saídas são ponteiros que você aloca. A biblioteca não
  aloca nada que você precise liberar.
- **As interrupções são suas.** `clab_onintr(f, ev)` recebe um predicado
  que os laços longos consultam, que é como o Ctrl-C do R chega a um kernel
  de reamostragem. Um hospedeiro em C ou C++ passa o seu próprio, ou NULL
  para nunca parar.

`clab_jrun(name, json)` é o outro ponto de entrada: toda a superfície da
linha de comando como uma única chamada, declarada em `jrun.h` ao lado,
retornando uma resposta em JSON. Use-o quando quiser o tratamento de
argumentos e as predefinições do `crimlab`; use as funções `clab_*` quando
quiser os números.

## Exemplos

### Disparidades no policiamento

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

### Taxas de esclarecimento

```r
# both offence types clear better in B, yet B's aggregate rate is lower
clrsmp(clra = c(minor = 90, serious = 20), reca = c(minor = 100, serious = 50),
       clrb = c(minor = 19, serious = 60), recb = c(minor = 20, serious = 140))
```

### Sistema prisional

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

### Estatísticas de coincidência de DNA

```r
# match probability with the Balding-Nichols correction
gtmp(p = c(D3 = 0.1, vWA = 0.2), q = c(0.3, NA), hom = c(FALSE, TRUE),
     theta = 0.03)

# a likelihood ratio needs a prior before it is a probability
lrpost(lr = 1e6, prior = 1 / 5e6)

# a match found by searching a database
dbsrch(mp = 1e-9, n = 5e6, pop = 3e7)
```

### Parentesco, paternidade e misturas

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

### Desempenho de razões de verossimilhança

```r
same <- c(50, 200, 8, 0.5)
diff <- c(0.01, 0.2, 1.5, 0.001)
cllr(same, diff)
cllrmin(same, diff)
lrcal(same, diff)
tipplt(same, diff)
eceplt(same, diff)
```

### Redes de coautoria criminal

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

As funções planas pressupõem coordenadas cartesianas em uma única unidade
de comprimento e retornam comprimentos nessa unidade; as funções com um
argumento `lonlat` projetam elas mesmas longitude e latitude em metros
(uma projeção equivalente em área centrada nos pontos) e retornam centros
em graus; as funções que recebem um retângulo de estudo (`win`) aceitam
apenas coordenadas planas. Todas são bidimensionais.

### Hot spots, espaço-tempo e trajeto até o crime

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


### Pesos espaciais e autocorrelação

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
### Near repeats, hot spots, varreduras e regressão espacial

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

### Instrumentos de risco, vestígios, tempo e triagem de dados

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

### Auditorias de instrumentos de risco e de policiamento preditivo

```r
d <- fairsim(4000, nareas = 24, bias = 0.5, seed = 1)  # a known disparity
fairdf(d$det, d$group, base = "A")$tab[, c("group", "dp", "di", "dilo", "dihi")]
calaud(d$area, d$risk, d$det, d$group, nperm = 499, seed = 1)$groups
scrdsp(d$risk, d$group)$anova
nsbnd(c(a = 0.35, b = 0.55), a = 0.1, b = 0.2)$pairs   # ordered under noise?
impfpr(p = c(a = 0.3, b = 0.5), ppv = 0.6, fnr = 0.25)  # Chouldechova
oaxbd(d$risk, d$truth, d$group, ref = "A")$dec
```

### Verificação de relatórios e de entradas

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

### Provas

```r
proof("vodtst")
```

## Verificação das provas

Os arquivos Lean 4 estão em `inst/lean` (instalados em
`system.file("lean", package = "crimlab")`). Com o
[elan](https://github.com/leanprover/elan) instalado:

```sh
cd inst/lean
lake exe cache get   # prebuilt Mathlib, about 5 GB
lake build
```

Uma compilação sem erro e sem `sorry` é a verificação.

## Agradecimentos

O crimlab se apoia nos ombros dos pesquisadores que mapearam este terreno
muito antes dele. Os métodos são deles, cada página de ajuda cita a fonte
e, onde esse trabalho moldou o pacote além do que uma citação consegue
transmitir, ele é mencionado abaixo.

* Os estimadores de bem-estar mental indígena seguem os referenciais da
  Professora Suzanne Stewart (Yellowknives Dene First Nation) e da
  Professora Angela Mashford-Pringle (Timiskaming First Nation), do
  Waakebiness-Bryce Institute for Indigenous Health da Dalla Lana School of
  Public Health da University of Toronto. Qualquer erro ao transformar
  seus referenciais em estimadores é do pacote, não delas.
* As funções de avaliação de políticas e seus gráficos (estudos de evento,
  adoção escalonada, o painel de Goodman-Bacon, desfechos por coorte,
  verificações leave-one-out e de permutação) seguem os desenhos dos
  estudos da Professora Ángela Zorro Medina sobre a reforma do processo
  penal (Zorro Medina 2020; Acosta, Mejia e Zorro Medina 2023).
* `gologt()` ajusta logits ordinais cujas inclinações podem variar por
  limiar, cumulativos ou de categorias adjacentes. `acatlg()` e `bayord()`
  (e `gologt(fam = "acat")`) ajustam a forma de categorias adjacentes, por
  máxima verossimilhança e por amostras da posterior; é a forma cujas
  probabilidades previstas reproduzem as que O'Connell e Laniyonu (2025)
  publicam para os níveis de avaliação de risco nas prisões federais
  canadenses. Os testes de dependência espacial em resíduos de áreas
  (`gmoran()`, `lmspd()`) seguem o uso que o Professor Ayobami Laniyonu
  (2018) fez do I de Moran e dos testes de multiplicador de Lagrange.
* As medidas de estoque e fluxo de uma população custodiada (`stkflw()`:
  população diária média, tempo médio de permanência e a identidade que
  os liga) são as de *A Manual of Statistical Sampling Methods for
  Corrections Planners*, de Lakner (1976).
* `mndla()` lê as colocações em isolamento à luz das Regras de Mandela.
  Quando as horas fora da cela estão registradas, oferece a definição
  operacional que a Professora Jane B. Sprott e o Professor Emérito Anthony
  N. Doob aplicaram às permanências nas Structured Intervention Units do
  Canadá ([Sprott e
  Doob 2021](https://www.crimsl.utoronto.ca/sites/www.crimsl.utoronto.ca/files/TortureSolitarySIUsSprottDoob23Feb2021_0.pdf));
  a leitura das tabelas de isolamento de Ontário, que publicam durações e
  alertas, é do próprio pacote. Os relatórios deles, e o trabalho do
  Structured Intervention Unit Implementation Advisory Panel presidido pelo
  Professor Doob, orientaram as análises das tabelas de Ontário aqui. As
  predefinições sobre as tabelas da declaração juramentada (affidavit) do
  Professor Doob em *Canadian Civil Liberties Association et al. v. The
  Attorney General of Canada* (Federal Court file T-539-20, 2020)
  reproduzem suas análises de solturas, do fluxo de presos e da idade
  (`grprr()`, `stkflw()`); sua pergunta, se o encarceramento acompanha o
  crime, é aplicada a duas séries por `xcser()` e `stpcp()`. `rvwtim()`,
  `entcmp()` e `dmvar()` transformam em funções gerais as análises de
  Sprott e Doob (2021) e de Sprott, Doob e Iftene (2021) sobre revisões,
  horas fora da cela e as decisões dos Independent External Decision
  Makers.
* As predefinições leem tabelas que órgãos públicos publicam: o Ministry of
  the Solicitor General de Ontário (isolamento e mortes sob custódia, a
  partir do Offender Tracking Information System), a Special
  Investigations Unit, o Toronto Police Service, o Correctional Service of
  Canada e o Statistics Canada. A verificação de um contraste publicado
  contra todas as rotulagens de sua tabela (`relchk()`) toma seu caso da
  correção que a Ontario Human Rights Commission publicou em 2023.
* Os resultados foram conferidos com estes pacotes R, e a velocidade foi
  comparada com eles: bacondecomp, cobalt, DasGuptR, data.table, ddml,
  DemoDecomp, did, DRDID, EValue, Familias, fixest, forensim, forrel,
  geosphere, glmnet, grf, igraph, MatchIt, mlr3, netmem, paramlink,
  pedtools, ranger, relSim, sna, spatstat, spdep, SuperLearner, survey,
  tmle, tnet e WeightIt.

Agradecimentos também às pessoas que dedicaram seu tempo: Uwe Ligges e
seus colegas no CRAN; Jeroen Ooms, pelo R-universe; Mark Padgham e Mauro
Lepore, na revisão da rOpenSci, cujas revisões e ferramentas moldaram as
verificações aqui; a comunidade Fedora, e especialmente seus
administradores de sistemas, pela ajuda com o COPR; os mantenedores das
CRAN Task Views e das coleções de pacotes das distribuições, que
responderam aos pedidos e os revisaram; e todos que revisaram este
trabalho antes de ele ser um pacote.

Agradecimentos às University of Toronto Libraries pelo acesso à literatura
em que este pacote se baseia.

E a Thomas (Tom) Buckley-Houston, cujo Tattoy leva as interfaces em texto mais longe do que a maioria de nós tenta; a René Rebe, cujo T2 SDE mantém viva uma distribuição independente; e a Frank Lemanschik, cujo Awesome-OS se interessou por empacotar este trabalho: por manter de pé a ponta incômoda e independente deste ecossistema, e pelas conversas que surgem quando a biblioteca aparece por lá.


## Citação

> Ruhela, V. S. *crimlab: Statistical Toolkit for Criminology and Sociolegal Research.*
> R package. <https://github.com/rootcoder007/crimlab>

`citation("crimlab")` fornece esta entrada com o ano e a versão do pacote
instalado.

## Licença

Copyright 2026 Vansh Singh Ruhela (`rootcoder007`). GNU General Public
License, version 3 or later; veja `COPYING`. O identificador SPDX é
`GPL-3.0-or-later`.

## Python e outras linguagens

`py/` contém um pacote Python, também chamado crimlab, que compila os
mesmos kernels de `src/` e oferece as mesmas funções, nomes de argumentos e
resultados, exceto quatro funções que existem apenas em R: `frmdl()`,
`lrmdl()`, `gaopt()` e `rfimp()`. Seus testes conferem cada número contra o
pacote R. Ele não tem dependências em tempo de execução. Instale-o com `pip
install crimlab`, ou a partir de um clone com `pip install ./py`; veja
`py/README.md` para saber como as entradas são casadas por nome e as poucas
diferenças em relação ao R.

A documentação de cada função em todas as linguagens é a sua página de
ajuda do R: `help(crimlab.vodtst)` em Python (fórmulas em LaTeX, `.. math::`),
`go doc crimlab.Vodtst`, o Javadoc de `Fns.vodtst(json)`, a
exportação padrão tipada do pacote npm e a documentação Rust (fórmulas
compostas pelo KaTeX no docs.rs) trazem sua notação, fórmulas, variância,
algoritmo, pressupostos e referências; `crimlab help FN` as imprime na
linha de comando, e `man crimlab-fn` contém todas elas.

`cli/` compila o programa de linha de comando `crimlab` e a biblioteca
libcrimlab, cujo único ponto de entrada `clab_jrun()` (`cli/jrun.h`)
executa uma função do pacote pelo seu nome em R, com seus argumentos como
um objeto JSON, e retorna o resultado como JSON, com as verificações e
mensagens do R. Os pacotes Go, Rust, Java e JavaScript em `bindings/` a
chamam, assim como a maioria das funções do pacote Python. Ela contém todas
as funções exportadas do pacote R, exceto sete que existem apenas em R:
`frmdl()`, `lrmdl()`, `gaopt()`, `rfimp()` e o registro de sessão das
predefinições de operações (`opsreg()`, `opsdel()`, `opswr()`). `plot()` de
um resultado também é exclusivo do R; as demais funções de gráficos
retornam, em todas as linguagens, os dados que desenham. `plotsvg` os
desenha como SVG e `plotpng` como PNG (`scale`, `dpi`, `file`), com o
rasterizador e a fonte de traço próprios do pacote; `svgpng` converte o
texto SVG desses gráficos em PNG. `crimlab -l` lista as funções que contém
e seus argumentos, e `cli/test.tsv` contém os valores que o pacote R dá
para elas (`dev/clref.R`), contra os quais toda interface é testada. Um
aviso que o R emitiria é retornado no resultado como `warnings`, um array
de suas mensagens. Fora do R, uma matriz é um array de suas linhas, sem
nomes de linhas ou colunas, de modo que um resultado nomeia suas colunas
como o R faz para uma matriz sem nomes; e um argumento que o R recebe como
função (o `stat` de `bandx()`) não tem equivalente.

    crimlab orrisk --or 2 --rate 0.1 --share 0.3
    echo '{"from": ["a", "a", "b"], "to": ["b", "c", "c"]}' | crimlab ntdeg -j

Uma função cujo resultado é aleatório recebe `seed` fora do R, onde não há
um gerador do R do qual extraí-la.

<!-- source: README.md SHA256 4bd7302bcbdd3f507002e010dbe43d7d60b5bb97c26eb599228d1018b0031e0b -->
