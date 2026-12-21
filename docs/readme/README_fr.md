# crimlab <img src="https://raw.githubusercontent.com/rootcoder007/crimlab/main/man/figures/logo.png" align="right" height="139" alt="logo hexagonal de crimlab" />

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

[English](https://github.com/rootcoder007/crimlab/blob/main/README.md) · [简体中文](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_zh.md) · [繁體中文](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_zh-TW.md) · [日本語](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ja.md) · [한국어](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ko.md) · [Türkçe](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_tr.md) · [Русский](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ru.md) · [Tiếng Việt](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_vi.md) · [ไทย](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_th.md) · [Deutsch](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_de.md) · [Español](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_es.md) · **Français** · [Українська](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_uk.md) · [Polski](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_pl.md) · [Português (Brasil)](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_pt-BR.md) · [العربية](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ar.md) · [فارسی](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_fa.md) · [Bahasa Indonesia](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_id.md) · [Italiano](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_it.md)
· [Ελληνικά](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_el.md) · [മലയാളം](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ml.md) · [Roman Urdu](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ur-Latn.md) · [Română](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ro.md) · [Български](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_bg.md)

*Cette traduction peut être en retard sur le README anglais ; la version anglaise fait foi.*

</div>

</div>

Estimateurs, tests et vérifications pour les données des services de police, des tribunaux, des prisons, des enquêtes de victimation et des laboratoires de police scientifique. Les calculs s'exécutent dans un noyau compilé en C++17 doté d'une interface C simple (`src/crimlab.h`) ; les fonctions R vérifient leurs arguments et l'appellent. Lorsqu'une identité ou une borne dispose d'une preuve vérifiée par machine en Lean, `proof()` nomme le théorème.

![crimlab en une minute : une table de « voile d'obscurité » (veil of darkness), un rapport de cotes publié vérifié contre chaque étiquetage de sa table, un paradoxe d'élucidation, un audit de variables catégorielles, un tableau croisé avec un intervalle pour son association, la volatilité des placements, une probabilité a posteriori tirée d'un rapport de vraisemblance, des points chauds, l'autocorrélation spatiale, le programme en ligne de commande et les théorèmes qui sous-tendent une fonction](https://raw.githubusercontent.com/rootcoder007/crimlab/main/man/figures/demo.svg)

Il permet de tester un registre d'interpellations pour détecter des disparités, de pondérer des preuves ADN et des preuves fondées sur des scores, d'évaluer une politique ou un essai, d'auditer un score de risque, d'estimer la victimation à partir de la NCVS, et de décrire les peines, les carrières, la détention et les lieux du crime. `vignette("crimlab")` parcourt quelques-unes des familles (disparités, criminalistique, police, système correctionnel, réseaux, lieux, outils de risque, préréglages (presets), santé autochtone, graphiques et preuves) ; les autres guides, sur le site web, traitent chaque famille tour à tour.

## Données d'entrée

La plupart des fonctions travaillent sur des données agrégées ; d'autres prennent des enregistrements individuels (une ligne par personne, affaire, incident, transaction ou entretien) :

* des effectifs par groupe : interpellations, fouilles, recours à la force, infractions enregistrées et élucidées, résidents, auteurs et victimes ;
* des issues individuelles codées 0 ou 1, avec un groupe ou une décision pour chaque personne : libération, peine, nouvelle condamnation ;
* des fréquences alléliques et des génotypes à un ou plusieurs loci ;
* des rapports de vraisemblance issus de comparaisons de validation dont la source est connue ;
* des réseaux sous forme de listes d'arêtes entre étiquettes (qui a commis une infraction avec qui, qui a transmis quoi à qui), ou des tables d'incidents qui énumèrent les auteurs de chaque incident ;
* des localisations ponctuelles d'incidents, planes ou en longitude et latitude (vecteurs, tables ou points sf), avec des dates, des poids ou des effectifs par zone ;
* des scores de risque avec leurs issues et leurs groupes, des mesures de traces, des fenêtres temporelles d'événements, des chiffres publiés, des différences entre paires appariées et des effectifs dans le temps.

## Portée

Chaque guide traite une famille de fonctions, présentées avec leurs exemples et leurs graphiques ; `vignette("crimlab")` en est la visite guidée. Ci-dessous, chaque guide avec les premières fonctions qu'il présente.
* Disparités, référentiels et vérification d'un chiffre publié : tests de disparité dans les interpellations et leurs issues, et vérifications qu'un ratio ou une table publiés disent bien ce qu'on leur fait dire (`vodtst()`, `orrisk()`, `outtst()`, `thrtst()`, `ibench()` et 6 autres).
* Preuve scientifique et juricomptabilité : rapports de vraisemblance pour les comparaisons forensiques, qualité de l'étalonnage d'un système qui les produit, graphiques qui le montrent, et tests des états financiers et des grands livres (`gtmp()`, `lrpost()`, `cllr()`, `cllrmin()`, `lrcal()` et 55 autres).
* Statistique forensique : les méthodes du *Handbook of Forensic Statistics* (Banks, Kafadar, Kaye et Tackett, dir., 2020, CRC), dans l'ordre de ses chapitres, telles que crimlab les calcule (`smlci()`, `bbxerr()`, `rndtst()`, `lrdec()`, `scrlr()` et 6 autres).
* Identification par témoin oculaire, toxicologie et taphonomie : performance des séances d'identification (lineups), étalonnage d'une méthode toxicologique, redistribution post-mortem et délai depuis la mort, et consommation d'alcool et de drogues (`lnroc()`, `lnsize()`, `txcal()`, `lodimp()`, `pmrrat()` et 10 autres).
* Police, criminalité enregistrée par la police et dissuasion : taux d'élucidation, bornes d'exposition, gravité de la criminalité et signalement, et effet dissuasif du risque de contrôle ou d'arrestation (`clrsmp()`, `expbnd()`, `misrd()`, `rtmhs()`, `crsev()` et 8 autres).
* Files d'attente, effectifs et affectation des patrouilles : combien de preneurs d'appels, de répartiteurs et de patrouilleurs une courbe de demande exige (`erlq()`, `erlstf()`, `erlpri()`, `ptstaf()`, `shmin()` et 2 autres).
* Sécurité routière : exposition, dépistage et avant-après : contrôle routier et analyse de sécurité routière selon le *Highway Safety Manual* de l'AASHTO (1re éd., 2010) (`trfx()`, `trfgr()`, `crtrt()`, `crsev()`, `nbreg()` et 3 autres).
* Système correctionnel, détention et flux judiciaires : neutralisation (incapacitation), bornes sur les effets des peines, stocks et flux en détention et dans l'arriéré des tribunaux, et isolement au regard des Règles Nelson Mandela (Mandela Rules) (`incap()`, `incapr()`, `sellab()`, `losbnd()`, `sntbnd()` et 12 autres).
* Volatilité des placements et complexité des alertes : à quelle fréquence une personne détenue est déplacée au cours d'une année, combien d'alertes porte un dossier, et ce qui découle des deux (`plcvol()`, `alrtcx()`, `otpyr()`, `cntmix()`, `cxvol()` et 3 autres).
* Modèles mixtes : une ordonnée à l'origine aléatoire pour une issue continue, à côté de celles pour les comptages et les issues binaires (`hlmfit()`, `cntmix()`, `mlvlgt()`).
* Tribunaux, détermination de la peine et parcours de vie : plans fondés sur la clémence des juges, modèles de détermination de la peine, courbe âge-crime, risque cumulé et chaîne pénale (`jdgiv()`, `jmono()`, `mmshr()`, `pscred()`, `gologt()` et 21 autres).
* Réseaux de co-délinquance : construire un réseau de co-délinquance et mesurer qui y occupe une position centrale (`coofg()`, `ntdeg()`, `ntbtw()`, `ntcls()`, `ntevc()` et 6 autres).
* Géométrie spatiale et centrographie : distances, projections, centres, ellipses et le reste de la géométrie dont part l'analyse spatiale de la criminalité (`hvdist()`, `cgstat()`, `cgmedn()`, `webpt()`, `sdell()` et 29 autres).
* Géométrie ponctuelle et cartes : coordonnées écrites en WKT, et spécification de carte dessinée sous forme d'un fichier HTML autonome qui s'ouvre sans aucun réseau (`ptwkt()`, `svgmap()`, `lfspec()`).
* Analyse spatiale de la criminalité : points chauds, agrégats et répétitions proches (near repeats) : points chauds, agrégation, statistiques de balayage (scan), tests de répétition proche et surfaces de densité de la criminalité (`knxnr()`, `kdsurf()`, `dbscn()`, `hsper()`, `ebshr()` et 33 autres).
* Analyse spatiale à la manière de CrimeStat : les routines du manuel *CrimeStat IV* de Levine (version 4.02, National Institute of Justice), chapitre par chapitre, sur un seul semis d'incidents simulé (`cgstat()`, `gmoran()`, `nnidx()`, `fzmode()`, `nnhclu()` et 5 autres).
* Géostatistique et épidémiologie spatiale : variogrammes et krigeage, et modèles de taux par zone avec dépendance spatiale (`vgemp()`, `vgfit()`, `okrge()`, `bkrig()`, `krigcv()` et 19 autres).
* Outils d'évaluation du risque et police prédictive : équité d'un score de risque entre groupes, son étalonnage, et audits d'une règle de police prédictive (`fairdf()`, `tmpaud()`, `calaud()`, `scrdsp()`, `lipaud()` et 32 autres).
* Prévisions du risque par apprentissage statistique : prévoir une issue binaire (échec après la libération) à partir de prédicteurs tirés des antécédents judiciaires avec les procédures de Berk (2016) (`cartr()`, `rfcls()`, `cnftab()`, `sgbst()`, `xpimp()` et 1 autre).
* Comptages, taux, concentration et tables publiées : régression de comptage, taux standardisés, tableaux croisés, concentration de la criminalité, chiffre noir, et tables publiées par tranches (`cntreg()`, `grprr()`, `dastd()`, `sirex()`, `ctabx()` et 11 autres).
* Tables d'évolution, dérive entre publications et cartes de régions : tables d'une année sur l'autre en plusieurs formats, tests qu'une nouvelle publication de données ressemble encore à la précédente, et vérifications d'une carte de régions (`yoysmry()`, `yoywr()`, `drftks()`, `drftpsi()`, `drftchisq()` et 4 autres).
* Décrire une table et préserver ses catégories : profils d'un data frame, tables de fréquences et de corrélations, et garde-fous contre les catégories qui changent sans bruit (`profcols()`, `inlhist()`, `freqtbl()`, `cortbl()`, `topcors()` et 20 autres).
* Apprenants, préréglages et données plus grandes que la mémoire : régression pénalisée et forêts écrites dans le paquet, vérifications avant l'ajustement d'un modèle, et résumés de données lues en une seule passe (`enpath()`, `lgtreg()`, `rfor()`, `suplrn()`, `cartr()` et 31 autres).
* Estimations causales et régression sur discontinuité : double machine learning, équilibre, sensibilité d'une estimation à ce qui n'a pas été mesuré, et régression sur discontinuité (`dmlx()`, `ulcate()`, `cbatt()`, `smdbal()`, `evlx()` et 22 autres).
* Expériences et évaluation des politiques : randomisation, puissance, tests de falsification, doubles différences, études d'événements et contrôles synthétiques (`rndalc()`, `blkprm()`, `pwranv()`, `pwrsim()`, `falsctl()` et 16 autres).
* Événements dans le temps : contagion, tendances et opérations : processus auto-excitants, tendances, points de rupture, survie, prévisions et les autres méthodes pour les événements dans le temps (`hwkfit()`, `hwkres()`, `hwksim()`, `trndrr()`, `stpcp()` et 29 autres).
* Tables venues de l'extérieur : les onze colonnes d'une table crimedata lues dans la forme propre au paquet, toute colonne manquante étant nommée dans l'erreur (`crimesch()`, `clncolnms()`).
* Enquêtes et statistiques descriptives : estimations d'enquête avec leur plan de sondage, et les statistiques descriptives sur lesquelles repose le reste du paquet (`svymx()`, `svypci()`, `svyqual()`, `rscchi()`, `strsmp()` et 21 autres).
* Santé et bien-être autochtones : tables de santé et de bien-être des Premières Nations, des Inuits et des Métis (`sctidy()`, `scests()`, `qltyrcd()`, `limfrom()`, `indgap()` et 21 autres).
* Pollution de l'air et empreinte d'un calcul : dispersion d'un polluant, charge sanitaire qui lui est attribuée, et coût en énergie et en carbone de l'exécution d'une analyse (`plmfld()`, `attrfrac()`, `mortdisp()`, `polbrdn()`, `polbrdarea()` et 6 autres).
* Exposition environnementale et criminalité : plans qui estiment l'effet d'une exposition environnementale sur la criminalité (`ppmlfe()`, `ivfe()`, `ppmlcf()`, `expgmm()`, `windiv()` et 19 autres).
* Criminalité environnementale, données de panel et recherche et sauvetage : modèles de panel et tests utilisés pour la criminalité environnementale, et la théorie de la recherche derrière un plan de recherche et sauvetage (`lmdix()`, `fepnl()`, `pcdtst()`, `gmmpnl()`, `wsctst()` et 3 autres).
* Échelonnement et points idéaux : scores d'accord et méthodes d'échelonnement qui placent des votants, des juges ou des items sur une droite ou dans un plan (`votagr()`, `amscal()`, `bbscal()`, `optcls()`, `ordocl()` et 58 autres).
* Positionnement multidimensionnel et son incertitude : positionnement classique, métrique et ordinal, comparaison de Procuste, différences individuelles et incertitude par bootstrap (`procrs()`, `indscl()`, `scboot()`).
* Rapports de surveillance de la police et données ouvertes : lire le texte des rapports des organismes de surveillance de la police dans des champs, et charger les tables du service de données ouvertes du projet (`ovrtxt()`, `ovrdte()`, `ovrsch()`, `ovrpar()`, `ovrsoc()` et 8 autres).
* Empreintes de chaussures, images et comparaison de voix : comparaison d'empreintes de chaussures et d'images, et rapports de vraisemblance de la comparaison de voix en criminalistique (`pngrd()`, `svgpng()`, `pnmrd()`, `shprep()`, `thrbin()` et 11 autres).
* Opérations policières, circulation et modèles d'accidents : données d'opérations et de circulation d'un service de police, dépistage en sécurité routière et modèles du nombre et de la gravité des accidents (`erlq()`, `erlcmp()`, `erlcyc()`, `erlinf()`, `erlrel()` et 46 autres).
* Aides graphiques, preuves et le reste : les aides graphiques partagées par le paquet, les théorèmes qui sous-tendent une fonction, et les fonctions qu'aucun autre guide ne couvre (`plotevgrid()`, `plotcoh()`, `proof()`, `updchk()`, `hwpwr()`).

## Algorithmes

Chaque méthode présentée ici est publiée et citée sur sa page d'aide. Ce que le paquet apporte, c'est une implémentation soignée de chacune : les arguments sont vérifiés en R puis de nouveau dans les noyaux compilés, les quantités qui débordent ou subissent une annulation numérique dans la formule évidente sont calculées sous une forme stable, et la plupart des fonctions reposent sur des identités ou des bornes prouvées en Lean, que `proof()` nomme.

## Vitesse

`dev/bench.R` chronomètre chaque fonction face à tous les autres paquets trouvés qui calculent la même quantité, sur des entrées fixes générées avec une graine et à des tailles rencontrées en pratique, après avoir vérifié que les deux donnent les mêmes valeurs ; `dev/bench-net.R` fait de même pour les fonctions de réseau. La recherche de ces paquets, avec la raison pour laquelle chaque candidat calcule ou non la même quantité, se trouve dans [inst/bench/counterparts.csv](https://github.com/rootcoder007/crimlab/blob/main/inst/bench/counterparts.csv) (écrit par `dev/cpart.R`). Lorsqu'aucun paquet ne calcule une quantité, la fonction est chronométrée face à rmorie ou à une implémentation de la formule en R de base. Les tables, avec la machine, sa charge pendant chaque exécution et la dispersion sur trois exécutions, sont [inst/bench/bench.md](https://github.com/rootcoder007/crimlab/blob/main/inst/bench/bench.md) (et `bench.csv`) et `inst/bench/net.csv`. Les listes ci-dessous sont écrites par les mêmes scripts à partir de ces tables. Les fonctions spatiales et les apprenants ont leurs propres tables de vitesse, `inst/bench/sp.csv` (`dev/bench-sp.R`) et `inst/bench/dml.csv` ; les trois nomment leurs colonnes de la même façon.

Plus rapide, d'au moins un dixième, que tout autre paquet trouvé qui calcule la même quantité, à chaque taille chronométrée : `gtmp()`, `mixlr()`, `cllr()`, `cllrmin()`, `eceplt()`, `clrsmp()`.

Pas plus rapide qu'un autre paquet à au moins une taille chronométrée : `kinidx()`, `patidx()`, `lrcal()`.

Aucun autre paquet trouvé qui calcule la même quantité, donc aucune revendication de vitesse face aux autres : `vodtst()`, `orrisk()`, `outtst()`, `dspbm()`, `dyadrt()`, `expbnd()`, `misrd()`, `rtmhs()`, `incap()`, `incapr()`, `sellab()`, `losbnd()`, `sntbnd()`, `hzdsel()`, `lrpost()`, `dbsrch()`, `tipplt()`, `proof()`. Parmi elles, comparées à rmorie : plus rapides à chaque taille chronométrée : `vodtst()`, `orrisk()`, `outtst()`, `dspbm()`, `dyadrt()`, `expbnd()`, `misrd()`, `rtmhs()`, `incapr()`, `sellab()`, `losbnd()`, `sntbnd()`, `hzdsel()` ; pas plus rapide à au moins une taille : `incap()`. Comparées à une implémentation de la formule en R de base : plus rapides à chaque taille chronométrée : `dbsrch()`, `proof()` ; pas plus rapides à au moins une taille : `lrpost()`, `tipplt()`.

Réseaux, face à igraph, sna, tnet et netmem : plus rapides, d'au moins un dixième, que tout paquet qui calcule la même mesure, à chaque taille chronométrée, en ne comptant que la mesure sur un graphe que l'autre paquet a déjà construit : `ntcls()`, `ntevc()`, `ntcmp()`, `ntlvn()`, `ntmod()`, `ntbrk()`, `coofg()`. Pas plus rapides à au moins une taille selon ce décompte : `ntdeg()`, `ntbtw()`, `ntcore()` ; parmi elles, en comptant la construction du graphe de l'autre paquet à partir des mêmes étiquettes, que le temps de crimlab inclut, plus rapide à chaque taille : `ntcore()`. Aucun autre paquet trouvé : `ntchg()`.

## Cycle de vie

Expérimental : les noms de fonctions, les arguments et les résultats peuvent changer avant la version 1.0. `NEWS.md` consigne chaque changement.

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

Pour mettre à jour la commande plus tard, lancez `crimlab update` : elle met à niveau une copie Homebrew avec brew, nomme le gestionnaire de paquets auquel appartient toute autre copie empaquetée, et remplace une copie installée par les scripts d'installation par la dernière version, vérifiée contre son fichier signé `SHA256SUMS`. Lorsque GitHub est inaccessible, les fichiers de la version sont aussi servis à `https://crimlab.dev/rel` (une copie quotidienne de la dernière version) ; `CRIMLAB_BASE=https://crimlab.dev/rel` y redirige les scripts d'installation.

Java (Maven Central) : `io.github.rootcoder007:crimlab`. Debian, Ubuntu et openSUSE : les [dépôts de l'openSUSE Build Service](https://build.opensuse.org/package/show/home:rootcoder007/crimlab) (commandes sur `crimlab.dev`).

Le paquet R nécessite un compilateur C++17 et aucun paquet R au-delà de ceux fournis avec R.

Les programmes C et C++ se lient directement aux mêmes noyaux ; voir [Utilisation depuis C et C++](#using-it-from-c-and-c) ci-dessous.

<a id="using-it-from-c-and-c"></a>

## Utilisation depuis C et C++

R est une interface parmi d'autres vers les noyaux, pas une condition pour les utiliser. Chaque statistique est une simple fonction C dans `src/crimlab.h` : aucune exception ne traverse la frontière, aucune mémoire n'est allouée à votre place, et rien n'y connaît R. Le programme en ligne de commande et le paquet R appellent tous deux les mêmes fonctions.

Deux façons de l'utiliser :

```bash
# CMake
find_package(crimlab REQUIRED)
target_link_libraries(app PRIVATE crimlab::crimlab)
```

```sh
# pkg-config
cc $(pkg-config --cflags crimlab) app.c $(pkg-config --libs crimlab) -o app
```

L'une comme l'autre exige que la bibliothèque soit compilée et installée une fois :

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
sudo cmake --install build            # lib, header, .pc and CMake config
```

`make -C cli install` fait le même travail sans CMake ; c'est ce qu'utilisent les paquets des distributions. Les deux installent `crimlab.h` sous `include/crimlab/`, de sorte que la ligne d'inclusion est `#include <crimlab.h>`.

Un programme complet, vérifié avec la bibliothèque installée :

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

Trois propriétés de l'interface, toutes énoncées dans l'en-tête et exercées par le test dans `tests/` :

- **Des codes de retour, pas des exceptions.** `CLAB_OK` et `CLAB_EARG`, `CLAB_EDOM`, `CLAB_EINTR`, `CLAB_ENOMEM` ; `clab_strerror(code)` en donne le libellé. Un mauvais argument est une valeur que vous vérifiez, jamais un longjmp ni un throw.
- **L'appelant possède chaque tableau.** Les entrées sont des pointeurs que vous passez, les sorties des pointeurs que vous allouez. La bibliothèque n'alloue rien que vous ayez à libérer.
- **Les interruptions vous appartiennent.** `clab_onintr(f, ev)` prend un prédicat que les longues boucles interrogent ; c'est ainsi que le Ctrl-C de R atteint un noyau de rééchantillonnage. Un hôte C ou C++ passe le sien, ou NULL pour ne jamais s'arrêter.

`clab_jrun(name, json)` est l'autre point d'entrée : toute l'interface en ligne de commande en un seul appel, déclarée dans `jrun.h` à côté, qui renvoie une réponse JSON. Utilisez-le si vous voulez le traitement des arguments et les préréglages de `crimlab` ; utilisez les fonctions `clab_*` si vous voulez les nombres.

## Exemples

### Disparités dans l'action policière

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

### Taux d'élucidation

```r
# both offence types clear better in B, yet B's aggregate rate is lower
clrsmp(clra = c(minor = 90, serious = 20), reca = c(minor = 100, serious = 50),
       clrb = c(minor = 19, serious = 60), recb = c(minor = 20, serious = 140))
```

### Système correctionnel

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

### Statistiques de correspondance ADN

```r
# match probability with the Balding-Nichols correction
gtmp(p = c(D3 = 0.1, vWA = 0.2), q = c(0.3, NA), hom = c(FALSE, TRUE),
     theta = 0.03)

# a likelihood ratio needs a prior before it is a probability
lrpost(lr = 1e6, prior = 1 / 5e6)

# a match found by searching a database
dbsrch(mp = 1e-9, n = 5e6, pop = 3e7)
```

### Parenté, paternité et mélanges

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

### Performance des rapports de vraisemblance

```r
same <- c(50, 200, 8, 0.5)
diff <- c(0.01, 0.2, 1.5, 0.001)
cllr(same, diff)
cllrmin(same, diff)
lrcal(same, diff)
tipplt(same, diff)
eceplt(same, diff)
```

### Réseaux de co-délinquance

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

### Données spatiales en entrée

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

Les fonctions planes supposent des coordonnées cartésiennes dans une seule unité de longueur et renvoient des longueurs dans cette unité ; les fonctions dotées d'un argument `lonlat` projettent elles-mêmes la longitude et la latitude en mètres (une projection équivalente centrée sur le centre des points) et renvoient les centres en degrés ; les fonctions qui prennent un rectangle d'étude (`win`) n'acceptent que des coordonnées planes. Toutes sont bidimensionnelles.

### Points chauds, espace-temps et trajet vers le crime (journey to crime)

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

### Pondérations spatiales et autocorrélation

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

### Répétitions proches, points chauds, balayages et régression spatiale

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

### Outils de risque, traces, temps et contrôles de données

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

### Audits des outils de risque et de la police prédictive

```r
d <- fairsim(4000, nareas = 24, bias = 0.5, seed = 1)  # a known disparity
fairdf(d$det, d$group, base = "A")$tab[, c("group", "dp", "di", "dilo", "dihi")]
calaud(d$area, d$risk, d$det, d$group, nperm = 499, seed = 1)$groups
scrdsp(d$risk, d$group)$anova
nsbnd(c(a = 0.35, b = 0.55), a = 0.1, b = 0.2)$pairs   # ordered under noise?
impfpr(p = c(a = 0.3, b = 0.5), ppv = 0.6, fnr = 0.25)  # Chouldechova
oaxbd(d$risk, d$truth, d$group, ref = "A")$dec
```

### Vérifier des rapports et des entrées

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

### Preuves

```r
proof("vodtst")
```

## Vérifier les preuves

Les fichiers Lean 4 se trouvent dans `inst/lean` (installés sous `system.file("lean", package = "crimlab")`). Avec [elan](https://github.com/leanprover/elan) installé :

```sh
cd inst/lean
lake exe cache get   # prebuilt Mathlib, about 5 GB
lake build
```

Une compilation sans erreur et sans `sorry` constitue la vérification.

## Remerciements

crimlab se tient sur les épaules des chercheuses et chercheurs qui ont cartographié ce terrain bien avant lui. Les méthodes sont les leurs, chaque page d'aide en nomme la source, et lorsque ces travaux ont façonné le paquet au-delà de ce qu'une citation peut porter, ils sont nommés ci-dessous.

* Les estimateurs du mieux-être mental autochtone suivent les cadres de la professeure Suzanne Stewart (Première Nation des Dénés Yellowknives) et de la professeure Angela Mashford-Pringle (Première Nation de Timiskaming), du Waakebiness-Bryce Institute for Indigenous Health de la Dalla Lana School of Public Health de l'Université de Toronto. Toute erreur dans la traduction de leurs cadres en estimateurs est celle du paquet, non la leur.
* Les fonctions d'évaluation des politiques et leurs graphiques (études d'événements, adoption échelonnée, panel de Goodman-Bacon, issues par cohorte, vérifications par exclusion d'une unité (leave-one-out) et par permutation) suivent les plans des études de la professeure Ángela Zorro Medina sur la réforme de la procédure pénale (Zorro Medina 2020 ; Acosta, Mejia et Zorro Medina 2023).
* `gologt()` ajuste des logits ordinaux dont les pentes peuvent varier selon le seuil, cumulatifs ou à catégories adjacentes. `acatlg()` et `bayord()` (et `gologt(fam = "acat")`) ajustent la forme à catégories adjacentes, par maximum de vraisemblance et par tirages a posteriori ; c'est la forme dont les probabilités prédites reproduisent celles que publient O'Connell et Laniyonu (2025) pour les niveaux d'évaluation du risque dans les pénitenciers fédéraux canadiens. Les tests de dépendance spatiale dans les résidus surfaciques (`gmoran()`, `lmspd()`) suivent l'usage que le professeur Ayobami Laniyonu (2018) a fait du I de Moran et des tests du multiplicateur de Lagrange.
* Les mesures de stock et de flux d'une population carcérale (`stkflw()` : population quotidienne moyenne, durée moyenne de séjour et l'identité qui les relie) sont celles du *A Manual of Statistical Sampling Methods for Corrections Planners* de Lakner (1976).
* `mndla()` lit les placements en isolement au regard des Règles Nelson Mandela (Mandela Rules). Lorsque les heures hors cellule sont enregistrées, il propose la définition opérationnelle que la professeure Jane B. Sprott et le professeur émérite Anthony N. Doob ont appliquée aux séjours dans les unités d'intervention structurée (Structured Intervention Units) du Canada ([Sprott et Doob 2021](https://www.crimsl.utoronto.ca/sites/www.crimsl.utoronto.ca/files/TortureSolitarySIUsSprottDoob23Feb2021_0.pdf)) ; la lecture des tables d'isolement de l'Ontario, qui publient des durées et des alertes, est propre au paquet. Leurs rapports, ainsi que les travaux du Structured Intervention Unit Implementation Advisory Panel présidé par le professeur Doob, ont éclairé les analyses des tables de l'Ontario présentées ici. Les préréglages portant sur les tables de l'affidavit du professeur Doob dans *Canadian Civil Liberties Association et al. v. The Attorney General of Canada* (Cour fédérale, dossier T-539-20, 2020) reproduisent ses analyses des libérations, du flux des détenus et de l'âge (`grprr()`, `stkflw()`) ; sa question, celle de savoir si l'incarcération suit la criminalité, est posée à deux séries par `xcser()` et `stpcp()`. `rvwtim()`, `entcmp()` et `dmvar()` font des fonctions générales des analyses de Sprott et Doob (2021) et de Sprott, Doob et Iftene (2021) portant sur les examens, les heures hors cellule et les décisions des décideurs externes indépendants (Independent External Decision Makers).
* Les préréglages lisent des tables publiées par des organismes publics : le ministère du Solliciteur général de l'Ontario (isolement et décès en détention, tirés de l'Offender Tracking Information System), l'Unité des enquêtes spéciales (Special Investigations Unit), le Service de police de Toronto, le Service correctionnel du Canada et Statistique Canada. La vérification d'un contraste publié contre chaque étiquetage de sa table (`relchk()`) tire son cas de la correction publiée par la Commission ontarienne des droits de la personne en 2023.
* Les résultats ont été vérifiés par rapport à ces paquets R, et leur vitesse comparée avec eux : bacondecomp, cobalt, DasGuptR, data.table, ddml, DemoDecomp, did, DRDID, EValue, Familias, fixest, forensim, forrel, geosphere, glmnet, grf, igraph, MatchIt, mlr3, netmem, paramlink, pedtools, ranger, relSim, sna, spatstat, spdep, SuperLearner, survey, tmle, tnet et WeightIt.

Merci aussi aux personnes qui ont donné de leur temps : Uwe Ligges et ses collègues du CRAN ; Jeroen Ooms, pour R-universe ; Mark Padgham et Mauro Lepore, dans la revue de rOpenSci, dont les relectures et les outils ont façonné les vérifications présentées ici ; la communauté Fedora, et en particulier ses administrateurs système, pour leur aide avec COPR ; les responsables des CRAN Task Views et des collections de paquets des distributions qui ont répondu aux demandes et les ont examinées ; et toutes les personnes qui ont relu ce travail avant qu'il ne devienne un paquet.

Merci aux bibliothèques de l'Université de Toronto pour l'accès à la littérature sur laquelle s'appuie ce paquet.

Et à Thomas (Tom) Buckley-Houston, dont Tattoy pousse les interfaces en mode texte plus loin que la plupart d'entre nous ne l'essaient ; à René Rebe, dont T2 SDE maintient en vie une distribution indépendante ; et à Frank Lemanschik, dont Awesome-OS s'est intéressé à l'empaquetage de ce travail : pour avoir maintenu en vie le bout malcommode et indépendant de cet écosystème, et pour les conversations qui s'ensuivent lorsque la bibliothèque y apparaît.


## Citation

> Ruhela, V. S. *crimlab: Statistical Toolkit for Criminology and Sociolegal Research.*
> R package. <https://github.com/rootcoder007/crimlab>

`citation("crimlab")` donne cette entrée avec l'année et la version du paquet installé.

## Licence

Copyright 2026 Vansh Singh Ruhela (`rootcoder007`). GNU General Public License, version 3 ou ultérieure ; voir `COPYING`. L'identifiant SPDX est `GPL-3.0-or-later`.

## Python et autres langages

`py/` contient un paquet Python, également nommé crimlab, qui compile les mêmes noyaux depuis `src/` et fournit les mêmes fonctions, noms d'arguments et résultats, à l'exception de quatre fonctions disponibles uniquement en R : `frmdl()`, `lrmdl()`, `gaopt()` et `rfimp()`. Ses tests vérifient chaque nombre par rapport au paquet R. Il n'a aucune dépendance d'exécution. Installez-le avec `pip install crimlab`, ou depuis un clone avec `pip install ./py` ; voir `py/README.md` pour la façon dont les entrées sont appariées par nom et les quelques différences avec R.

Dans chaque langage, la documentation de chaque fonction est sa page d'aide R : `help(crimlab.vodtst)` en Python (formules en LaTeX, `.. math::`), `go doc crimlab.Vodtst`, la Javadoc de `Fns.vodtst(json)`, l'export par défaut typé du paquet npm et la documentation Rust (formules composées par KaTeX sur docs.rs) en portent la notation, les formules, la variance, l'algorithme, les hypothèses et les références ; `crimlab help FN` les affiche en ligne de commande, et `man crimlab-fn` les contient toutes.

`cli/` construit le programme en ligne de commande `crimlab` et la bibliothèque libcrimlab, dont l'unique point d'entrée `clab_jrun()` (`cli/jrun.h`) exécute une fonction du paquet par son nom R avec ses arguments sous forme d'objet JSON et renvoie son résultat en JSON, avec les vérifications et les messages de R. Les paquets Go, Rust, Java et JavaScript sous `bindings/` l'appellent, tout comme la plupart des fonctions du paquet Python. Elle contient toutes les fonctions exportées du paquet R sauf sept, disponibles uniquement en R : `frmdl()`, `lrmdl()`, `gaopt()`, `rfimp()` et le registre de session des préréglages opérationnels (`opsreg()`, `opsdel()`, `opswr()`). `plot()` d'un résultat est également propre à R ; les autres fonctions graphiques renvoient, dans chaque langage, les données qu'elles dessinent. `plotsvg` les dessine en SVG et `plotpng` en PNG (`scale`, `dpi`, `file`), avec le rastériseur et la police vectorielle propres au paquet ; `svgpng` convertit en PNG le texte SVG de ces graphiques. `crimlab -l` liste les fonctions qu'elle contient et leurs arguments, et `cli/test.tsv` contient les valeurs que le paquet R donne pour elles (`dev/clref.R`), contre lesquelles chaque interface est testée. Un avertissement que R émettrait est renvoyé dans le résultat sous `warnings`, un tableau de ses messages. Hors de R, une matrice est un tableau de ses lignes, sans noms de lignes ni de colonnes, de sorte qu'un résultat nomme ses colonnes comme R le fait pour une matrice sans noms ; et un argument que R prend sous forme de fonction (le `stat` de `bandx()`) n'a pas d'équivalent.

    crimlab orrisk --or 2 --rate 0.1 --share 0.3
    echo '{"from": ["a", "a", "b"], "to": ["b", "c", "c"]}' | crimlab ntdeg -j

Une fonction dont le résultat est aléatoire prend un `seed` hors de R, où il n'existe pas de générateur de R dans lequel le tirer.

<!-- source: README.md SHA256 4bd7302bcbdd3f507002e010dbe43d7d60b5bb97c26eb599228d1018b0031e0b -->
