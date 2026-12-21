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
· [Ελληνικά](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_el.md) · [മലയാളം](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ml.md) · [Roman Urdu](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ur-Latn.md) · [Română](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ro.md) · **Български**

*Този превод може да изостава от английския README; меродавна е английската версия.*

</div>

</div>

Оценители, тестове и проверки за данни от полицейски служби, съдилища,
затвори, проучвания на виктимизацията и криминалистични лаборатории.
Изчисленията се извършват в компилирано ядро на C++17 с прост C интерфейс
(`src/crimlab.h`); функциите на R проверяват аргументите си и го извикват.
Където едно тъждество или една граница има машинно проверено доказателство
в Lean, `proof()` посочва името на теоремата.

![crimlab за една минута: таблица veil of darkness, докладвано отношение на шансовете, проверено спрямо всяко етикетиране на таблицата му, парадокс на разкриваемостта, одит на категориите, таблица на кръстосана класификация с интервал за асоциацията ѝ, нестабилност на настаняванията, апостериорно разпределение от отношение на правдоподобие, горещи точки, пространствена автокорелация, програмата за команден ред и теоремите зад една функция](https://raw.githubusercontent.com/rootcoder007/crimlab/main/man/figures/demo.svg)

Използвайте го, за да проверите регистър на спиранията за неравенства, да
претеглите ДНК доказателства и доказателства, основани на оценки
(score-based), да оцените политика или изпитване, да одитирате оценка на
риска, да оцените виктимизацията по NCVS и да опишете присъди, престъпни
кариери, задържане и места на престъпления. `vignette("crimlab")`
разглежда няколко от семействата (неравенства, криминалистика, полицейска
дейност, пенитенциарна система, мрежи, места, инструменти за оценка на
риска, предварителни настройки (presets), здраве на коренното население,
графики и доказателства); останалите ръководства, на уебсайта, разглеждат
поред всяко семейство.

## Входни данни

Повечето функции работят с обобщени данни; други приемат записи (по един
ред на лице, дело, инцидент, трансакция или интервю):

* броеве по групи: спирания, претърсвания, употреби на сила, регистрирани и
  разкрити престъпления, жители, извършители и жертви;
* индивидуални изходи, кодирани като 0 или 1, с група или решение за всяко
  лице: освобождаване, присъда, повторно осъждане;
* алелни честоти и генотипове в един или повече локуса;
* отношения на правдоподобие от валидационни сравнения с известен
  източник;
* мрежи като списъци с ребра от етикети (кой е извършил престъпление с
  кого, кой какво е предал на кого), или таблици с инциденти, които
  изброяват извършителите на всеки инцидент;
* точкови местоположения на инциденти, равнинни или в географска дължина и
  ширина (вектори, таблици или sf точки), с моменти, тегла или броеве по
  райони;
* оценки на риска с изходи и групи, измервания на следи, времеви прозорци
  на събития, докладвани стойности, разлики между съчетани двойки и броеве
  във времето.

## Обхват

Всяко ръководство разглежда едно семейство функции, показани с примерите и
графиките им; `vignette("crimlab")` е общият преглед. По-долу всяко
ръководство с първите функции, които показва.
* Неравенства, сравнителни показатели и проверки на докладвано число:
  тестове за неравенство при спиранията и изходите, и проверки дали
  публикувано отношение или таблица казва това, което се приема, че казва
  (`vodtst()`, `orrisk()`, `outtst()`, `thrtst()`, `ibench()` и още 6).
* Криминалистични доказателства и съдебно-счетоводна експертиза: отношения
  на правдоподобие за криминалистични сравнения, колко добре е калибрирана
  система, която ги докладва, графиките, които показват това, и тестовете
  на финансови отчети и счетоводни книги (`gtmp()`, `lrpost()`, `cllr()`,
  `cllrmin()`, `lrcal()` и още 55).
* Криминалистична статистика: методите от *Handbook of Forensic
  Statistics* (Banks, Kafadar, Kaye и Tackett, съст., 2020, CRC), в реда на
  главите му, както ги изчислява crimlab (`smlci()`, `bbxerr()`,
  `rndtst()`, `lrdec()`, `scrlr()` и още 6).
* Разпознаване от очевидци, токсикология и тафономия: ефективност на
  разпознаванията (lineups), калибриране на токсикологичен метод,
  посмъртно преразпределение и времето от настъпване на смъртта, и
  употреба на алкохол и наркотици (`lnroc()`, `lnsize()`, `txcal()`,
  `lodimp()`, `pmrrat()` и още 10).
* Полицейска дейност, регистрирана от полицията престъпност и възпиране:
  нива на разкриваемост, граници на експозицията, тежест на престъпленията
  и подаване на сигнали, и как рискът от проверка или арест възпира
  (`clrsmp()`, `expbnd()`, `misrd()`, `rtmhs()`, `crsev()` и още 8).
* Опашки, щатна осигуреност и разпределение на патрулите: колко приемащи
  обаждания, диспечери и патрулни служители изисква дадена крива на
  търсенето (`erlq()`, `erlstf()`, `erlpri()`, `ptstaf()`, `shmin()` и още
  2).
* Пътна безопасност: експозиция, скрининг и преди-след: контрол на
  движението и анализ на пътната безопасност както в *Highway Safety
  Manual* на AASHTO (1-во изд., 2010) (`trfx()`, `trfgr()`, `crtrt()`,
  `crsev()`, `nbreg()` и още 3).
* Пенитенциарна система, задържане и движение на делата в съдилищата:
  изолиращ ефект (incapacitation), граници на ефектите от присъдите, наличност
  и поток при задържането и при натрупаните съдебни дела, и изолацията
  (segregation) спрямо Правилата на Мандела (`incap()`, `incapr()`,
  `sellab()`, `losbnd()`, `sntbnd()` и още 12).
* Нестабилност на настаняванията и сложност на предупрежденията: колко
  често задържано лице се премества в рамките на година, колко
  предупреждения (alerts) съдържа един запис и какво следва от двете
  (`plcvol()`, `alrtcx()`, `otpyr()`, `cntmix()`, `cxvol()` и още 3).
* Смесени модели: случаен свободен член за непрекъснат изход, наред с
  моделите за броеве и бинарните (`hlmfit()`, `cntmix()`, `mlvlgt()`).
* Съдилища, налагане на наказания и жизнен път: дизайни, основани на
  снизходителността на съдиите, модели на налагане на наказанията, кривата
  възраст-престъпност, кумулативният риск и пътят през правосъдната система
  (`jdgiv()`, `jmono()`, `mmshr()`, `pscred()`, `gologt()` и още 21).
* Мрежи на съучастие: изграждане на мрежа на съучастие и измерване на това
  кой е централен в нея (`coofg()`, `ntdeg()`, `ntbtw()`, `ntcls()`,
  `ntevc()` и още 6).
* Пространствена геометрия и центрография: разстояния, проекции, центрове,
  елипси и останалата геометрия, от която започва пространственият анализ
  на престъпността (`hvdist()`, `cgstat()`, `cgmedn()`, `webpt()`,
  `sdell()` и още 29).
* Геометрия на точките и карти: координати, записани като WKT, и
  спецификацията на картата, начертана като един самостоятелен HTML файл,
  който се отваря без никаква мрежа (`ptwkt()`, `svgmap()`, `lfspec()`).
* Пространствен анализ на престъпността: горещи точки, клъстери и near
  repeats: горещи точки, клъстеризация, статистики на сканиране, тестове
  near-repeat и повърхнини на плътността на престъпността (`knxnr()`,
  `kdsurf()`, `dbscn()`, `hsper()`, `ebshr()` и още 33).
* Пространствен анализ в стила на CrimeStat: процедурите от ръководството
  *CrimeStat IV* на Levine (версия 4.02, National Institute of Justice),
  глава по глава, върху един симулиран модел на инциденти (`cgstat()`,
  `gmoran()`, `nnidx()`, `fzmode()`, `nnhclu()` и още 5).
* Геостатистика и пространствена епидемиология: вариограми и кригинг, и
  модели на равнища по райони с пространствена зависимост (`vgemp()`,
  `vgfit()`, `okrge()`, `bkrig()`, `krigcv()` и още 19).
* Инструменти за оценка на риска и предиктивна полицейска дейност:
  справедливост (fairness) на оценката на риска между групите, нейното
  калибриране и одити на правило на предиктивната полицейска дейност
  (`fairdf()`, `tmpaud()`, `calaud()`, `scrdsp()`, `lipaud()` и още 32).
* Прогнози за риска със статистическо обучение: прогнозиране на бинарен
  изход (неуспех след освобождаване) от предиктори на криминалното минало
  с процедурите на Berk (2016) (`cartr()`, `rfcls()`, `cnftab()`,
  `sgbst()`, `xpimp()` и още 1).
* Броеве, равнища, концентрация и публикувани таблици: регресия за броеве,
  стандартизирани равнища, таблици на кръстосана класификация, концентрация
  на престъпността, тъмната цифра и таблици, публикувани в интервали
  (`cntreg()`, `grprr()`, `dastd()`, `sirex()`, `ctabx()` и още 11).
* Таблици на промените, дрейф между изданията и карти на регионите:
  таблици година спрямо година в няколко формата, тестове дали ново издание
  на данните все още прилича на предишното, и проверки на карта на
  регионите (`yoysmry()`, `yoywr()`, `drftks()`, `drftpsi()`, `drftchisq()`
  и още 4).
* Описание на таблица и запазване на категориите ѝ цели: профили на data
  frame, честотни и корелационни таблици, и защити срещу категории, които
  се променят безшумно (`profcols()`, `inlhist()`, `freqtbl()`, `cortbl()`,
  `topcors()` и още 20).
* Обучаващи модели, предварителни настройки и данни, по-големи от паметта:
  регресия с наказание и случайни гори, написани в пакета, проверки преди
  напасването на модел, и обобщения на данни, прочетени с едно преминаване
  (`enpath()`, `lgtreg()`, `rfor()`, `suplrn()`, `cartr()` и още 31).
* Причинно-следствени оценки и регресия с прекъсване: double machine
  learning, балансиране, чувствителност на оценката към неизмереното, и
  регресия с прекъсване (regression discontinuity) (`dmlx()`, `ulcate()`,
  `cbatt()`, `smdbal()`, `evlx()` и още 22).
* Експерименти и оценка на политики: рандомизация, мощност, тестове за
  фалшификация, разлика в разликите, изследвания на събития и синтетични
  контроли (`rndalc()`, `blkprm()`, `pwranv()`, `pwrsim()`, `falsctl()` и
  още 16).
* Събития във времето: зараза, тенденции и операции: самовъзбуждащи се
  процеси, тенденции, точки на промяна, анализ на преживяемостта, прогнози
  и другите методи за събития във времето (`hwkfit()`, `hwkres()`,
  `hwksim()`, `trndrr()`, `stpcp()` и още 29).
* Таблици отвън: единадесетте колони на таблица на crimedata, прочетени в
  собствената форма на пакета, като всяка липсваща колона се посочва в
  грешката (`crimesch()`, `clncolnms()`).
* Изследвания и обобщаващи статистики: оценки от изследвания заедно с
  дизайна им, и обобщаващите статистики, върху които е изградена
  останалата част от пакета (`svymx()`, `svypci()`, `svyqual()`,
  `rscchi()`, `strsmp()` и още 21).
* Здраве и благосъстояние на коренното население: таблици за здравето и
  благосъстоянието на First Nations, инуитите и метисите (`sctidy()`,
  `scests()`, `qltyrcd()`, `limfrom()`, `indgap()` и още 21).
* Замърсяване на въздуха и отпечатъкът на едно изчисление: разсейване на
  замърсител, приписаната му здравна тежест, и енергийната и въглеродната
  цена на изпълнението на един анализ (`plmfld()`, `attrfrac()`,
  `mortdisp()`, `polbrdn()`, `polbrdarea()` и още 6).
* Експозиция на околната среда и престъпност: дизайни, които оценяват
  ефекта от експозиция на околната среда върху престъпността (`ppmlfe()`,
  `ivfe()`, `ppmlcf()`, `expgmm()`, `windiv()` и още 19).
* Престъпления срещу околната среда, панелни данни и търсене и спасяване:
  панелни модели и тестове, използвани за престъпленията срещу околната
  среда, и теорията на търсенето зад план за търсене и спасяване
  (`lmdix()`, `fepnl()`, `pcdtst()`, `gmmpnl()`, `wsctst()` и още 3).
* Скалиране и идеални точки: показатели за съгласие и методите на
  скалиране, които поставят избиратели, съдии или айтеми върху права или в
  равнина (`votagr()`, `amscal()`, `bbscal()`, `optcls()`, `ordocl()` и
  още 58).
* Многомерно скалиране и неговата неопределеност: класическо, метрично и
  ординално скалиране, сравнение по Прокруст, индивидуални различия и
  bootstrap неопределеност (`procrs()`, `indscl()`, `scboot()`).
* Доклади на органите за надзор над полицията и отворени данни: четене на
  текста на доклади за надзор над полицията в полета, и зареждане на
  таблици от услугата за отворени данни на проекта (`ovrtxt()`, `ovrdte()`,
  `ovrsch()`, `ovrpar()`, `ovrsoc()` и още 8).
* Следи от обувки, изображения и сравнение на глас: сравнение на следи от
  обувки и на изображения, и отношенията на правдоподобие при
  криминалистичното сравнение на глас (`pngrd()`, `svgpng()`, `pnmrd()`,
  `shprep()`, `thrbin()` и още 11).
* Полицейски операции, движение и модели на пътнотранспортни произшествия:
  оперативни данни и данни за движението на полицейска служба, скрининг на
  пътната безопасност и моделите на броя и тежестта на произшествията
  (`erlq()`, `erlcmp()`, `erlcyc()`, `erlinf()`, `erlrel()` и още 46).
* Помощни функции за графики, доказателства и останалото: общите помощни
  функции за графики на пакета, теоремите зад една функция, и функциите,
  които не се съдържат в никое друго ръководство (`plotevgrid()`,
  `plotcoh()`, `proof()`, `updchk()`, `hwpwr()`).

## Алгоритми

Всеки метод тук е публикуван и е цитиран на страницата си за помощ. Това,
което пакетът добавя, е грижлива реализация на всеки от тях: аргументите
се проверяват в R и отново в компилираните ядра, величините, които в
очевидната формула препълват или претърпяват взаимно унищожаване, се
изчисляват в устойчива форма, а повечето функции се опират на тъждества
или граници, доказани в Lean, които `proof()` посочва.

## Скорост

`dev/bench.R` измерва времето на всяка функция спрямо всеки друг намерен
пакет, който изчислява същата величина, при фиксирани входни данни със
зададен seed и при размери, срещани на практика, след като провери, че
двата дават едни и същи стойности; `dev/bench-net.R` прави същото за
мрежовите функции. Търсенето на тези пакети, с причината, поради която
всеки кандидат изчислява или не изчислява същата величина, е
[inst/bench/counterparts.csv](https://github.com/rootcoder007/crimlab/blob/main/inst/bench/counterparts.csv) (написан
от `dev/cpart.R`). Където никой пакет не изчислява дадена величина,
времето на функцията се измерва спрямо rmorie или спрямо реализация на
формулата в base R. Таблиците, с машината, натоварването ѝ по време на
всяко изпълнение и разсейването при три изпълнения, са
[inst/bench/bench.md](https://github.com/rootcoder007/crimlab/blob/main/inst/bench/bench.md) (и `bench.csv`) и
`inst/bench/net.csv`. Списъците по-долу се пишат от същите скриптове въз
основа на тези таблици. Пространствените функции и обучаващите модели имат
собствени таблици за скорост, `inst/bench/sp.csv` (`dev/bench-sp.R`) и
`inst/bench/dml.csv`; и трите именуват колоните си по един и същи начин.

<!-- bench start: written by dev/bench.R -->
По-бързи, поне с една десета, от всеки друг намерен пакет, който изчислява същата величина, при всеки измерен размер: `gtmp()`, `mixlr()`, `cllr()`, `cllrmin()`, `eceplt()`, `clrsmp()`.

Не по-бързи от друг пакет при някой измерен размер: `kinidx()`, `patidx()`, `lrcal()`.

Не е намерен друг пакет, който изчислява същата величина, затова няма твърдение за скорост спрямо останалите: `vodtst()`, `orrisk()`, `outtst()`, `dspbm()`, `dyadrt()`, `expbnd()`, `misrd()`, `rtmhs()`, `incap()`, `incapr()`, `sellab()`, `losbnd()`, `sntbnd()`, `hzdsel()`, `lrpost()`, `dbsrch()`, `tipplt()`, `proof()`. От тях, в сравнение с rmorie: по-бързи при всеки измерен размер: `vodtst()`, `orrisk()`, `outtst()`, `dspbm()`, `dyadrt()`, `expbnd()`, `misrd()`, `rtmhs()`, `incapr()`, `sellab()`, `losbnd()`, `sntbnd()`, `hzdsel()`; не по-бърза при някой размер: `incap()`. В сравнение с реализация на формулата в base R: по-бързи при всеки измерен размер: `dbsrch()`, `proof()`; не по-бързи при някой размер: `lrpost()`, `tipplt()`.
<!-- bench end -->

<!-- netbench start: written by dev/bench-net.R -->
Мрежи, спрямо igraph, sna, tnet и netmem: по-бързи, поне с една десета, от всеки пакет, който изчислява същата мярка, при всеки измерен размер, като се отчита само мярката върху граф, който другият пакет вече е построил: `ntcls()`, `ntevc()`, `ntcmp()`, `ntlvn()`, `ntmod()`, `ntbrk()`, `coofg()`. Не по-бързи при някой размер при това отчитане: `ntdeg()`, `ntbtw()`, `ntcore()`; от тях, като се отчита и построяването на графа на другия пакет от същите етикети, което времето на crimlab включва, по-бърза при всеки размер: `ntcore()`. Не е намерен друг пакет: `ntchg()`.
<!-- netbench end -->

## Жизнен цикъл

Експериментален: имената на функциите, аргументите и резултатите може да се
променят преди версия 1.0. `NEWS.md` отбелязва всяка промяна.

## Инсталиране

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

За да обновите командата по-късно, изпълнете `crimlab update`: тя обновява
копие от Homebrew с brew, посочва пакетния мениджър, на който принадлежи
всяко друго пакетирано копие, и заменя копие, създадено от инсталационните
скриптове, с най-новото издание, проверено спрямо подписания му
`SHA256SUMS`. Когато GitHub е недостъпен, файловете на изданието се
предоставят и на `https://crimlab.dev/rel` (ежедневно копие на най-новото
издание); `CRIMLAB_BASE=https://crimlab.dev/rel` насочва инсталационните
скриптове натам.

Java (Maven Central): `io.github.rootcoder007:crimlab`. Debian, Ubuntu и openSUSE: [хранилищата на openSUSE Build Service](https://build.opensuse.org/package/show/home:rootcoder007/crimlab) (командите са на `crimlab.dev`).

Пакетът за R изисква компилатор за C++17 и никакъв пакет на R освен тези,
които идват с R.

Програмите на C и C++ се свързват директно със същите ядра — вижте
[Използване от C и C++](#using-it-from-c-and-c) по-долу.

<a id="using-it-from-c-and-c"></a>

## Използване от C и C++

R е един от интерфейсите към ядрата, а не изискване за тях. Всяка
статистика е обикновена C функция в `src/crimlab.h` — никакви изключения
не преминават границата, не се заделя памет от ваше име и нищо в него не
знае за R. Програмата за команден ред и пакетът за R извикват едни и същи
функции.

Два начина за използване:

```bash
# CMake
find_package(crimlab REQUIRED)
target_link_libraries(app PRIVATE crimlab::crimlab)
```

```sh
# pkg-config
cc $(pkg-config --cflags crimlab) app.c $(pkg-config --libs crimlab) -o app
```

И двата изискват библиотеката да бъде компилирана и инсталирана веднъж:

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
sudo cmake --install build            # lib, header, .pc and CMake config
```

`make -C cli install` върши същата работа без CMake и именно него
използват пакетите на дистрибуциите. И двата инсталират `crimlab.h` под
`include/crimlab/`, така че редът за включване е `#include <crimlab.h>`.

Пълна програма, проверена с инсталираната библиотека:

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

Три свойства на интерфейса, всички заявени в заглавния файл и проверени от
теста в `tests/`:

- **Кодове за връщане, не изключения.** `CLAB_OK` и `CLAB_EARG`,
  `CLAB_EDOM`, `CLAB_EINTR`, `CLAB_ENOMEM`; `clab_strerror(code)` дава
  описанието с думи. Грешният аргумент е стойност, която проверявате,
  никога longjmp или throw.
- **Извикващият притежава всеки масив.** Входовете са указатели, които
  подавате, изходите са указатели, които вие заделяте. Библиотеката не
  заделя нищо, което да трябва да освобождавате.
- **Прекъсванията са ваши.** `clab_onintr(f, ev)` приема предикат, който
  дългите цикли проверяват; така Ctrl-C в R достига до ядро за
  повторна извадка (resampling). Хост на C или C++ подава собствен
  предикат, или NULL, за да не спира никога.

`clab_jrun(name, json)` е другата входна точка: цялата повърхност на
командния ред като едно извикване, декларирано в `jrun.h` до него, което
връща отговор в JSON. Използвайте го, когато искате обработката на
аргументи и предварителните настройки на `crimlab`; използвайте функциите
`clab_*`, когато искате числата.

## Примери

### Неравенства в полицейската дейност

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

### Нива на разкриваемост

```r
# both offence types clear better in B, yet B's aggregate rate is lower
clrsmp(clra = c(minor = 90, serious = 20), reca = c(minor = 100, serious = 50),
       clrb = c(minor = 19, serious = 60), recb = c(minor = 20, serious = 140))
```

### Пенитенциарна система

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

### Статистики за ДНК съвпадение

```r
# match probability with the Balding-Nichols correction
gtmp(p = c(D3 = 0.1, vWA = 0.2), q = c(0.3, NA), hom = c(FALSE, TRUE),
     theta = 0.03)

# a likelihood ratio needs a prior before it is a probability
lrpost(lr = 1e6, prior = 1 / 5e6)

# a match found by searching a database
dbsrch(mp = 1e-9, n = 5e6, pop = 3e7)
```

### Родство, бащинство и смеси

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

### Ефективност на отношенията на правдоподобие

```r
same <- c(50, 200, 8, 0.5)
diff <- c(0.01, 0.2, 1.5, 0.001)
cllr(same, diff)
cllrmin(same, diff)
lrcal(same, diff)
tipplt(same, diff)
eceplt(same, diff)
```

### Мрежи на съучастие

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

### Пространствени входни данни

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

Равнинните функции приемат декартови координати в една единица за дължина
и връщат дължини в тази единица; функциите с аргумент `lonlat` сами
проектират географската дължина и ширина в метри (равноплощна проекция
около центъра на точките) и връщат центровете в градуси; функциите, които
приемат правоъгълник на изследването (`win`), приемат само равнинни
координати. Всички са двумерни.

### Горещи точки, пространство-време и пътят към престъплението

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


### Пространствени тегла и автокорелация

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
### Near repeats, горещи точки, сканирания и пространствена регресия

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

### Инструменти за оценка на риска, следи, време и филтриране на данни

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

### Одити на инструменти за оценка на риска и на предиктивната полицейска дейност

```r
d <- fairsim(4000, nareas = 24, bias = 0.5, seed = 1)  # a known disparity
fairdf(d$det, d$group, base = "A")$tab[, c("group", "dp", "di", "dilo", "dihi")]
calaud(d$area, d$risk, d$det, d$group, nperm = 499, seed = 1)$groups
scrdsp(d$risk, d$group)$anova
nsbnd(c(a = 0.35, b = 0.55), a = 0.1, b = 0.2)$pairs   # ordered under noise?
impfpr(p = c(a = 0.3, b = 0.5), ppv = 0.6, fnr = 0.25)  # Chouldechova
oaxbd(d$risk, d$truth, d$group, ref = "A")$dec
```

### Проверка на доклади и входни данни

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

### Доказателства

```r
proof("vodtst")
```

## Проверка на доказателствата

Файловете на Lean 4 са в `inst/lean` (инсталират се под
`system.file("lean", package = "crimlab")`). С инсталиран
[elan](https://github.com/leanprover/elan):

```sh
cd inst/lean
lake exe cache get   # prebuilt Mathlib, about 5 GB
lake build
```

Компилиране без грешка и без `sorry` е проверката.

## Благодарности

crimlab стъпва на раменете на изследователите, които са картографирали
тази област много преди него. Методите са техни, всяка страница за помощ
посочва източника, а там, където тяхната работа е оформила пакета отвъд
онова, което може да предаде едно цитиране, тя е посочена по-долу.

* Оценителите на психичното благополучие на коренното население следват
  концептуалните рамки на професор Suzanne Stewart (Yellowknives Dene First
  Nation) и професор Angela Mashford-Pringle (Timiskaming First Nation) от
  Waakebiness-Bryce Institute for Indigenous Health към Dalla Lana School
  of Public Health на Университета в Торонто. Всяка грешка при
  превръщането на техните рамки в оценители е на пакета, а не тяхна.
* Функциите за оценка на политики и техните графики (изследвания на
  събития, поетапно въвеждане, панелът на Goodman-Bacon, изходи по кохорти,
  проверки leave-one-out и пермутационни проверки) следват дизайните на
  изследванията на професор Ángela Zorro Medina върху реформата на
  наказателния процес (Zorro Medina 2020; Acosta, Mejia и Zorro Medina
  2023).
* `gologt()` напасва ординални логит модели, чиито наклони може да се
  различават по праг, кумулативни или със съседни категории. `acatlg()` и
  `bayord()` (и `gologt(fam = "acat")`) напасват формата със съседни
  категории, чрез максимално правдоподобие и чрез извадки от
  апостериорното разпределение; това е формата, чиито прогнозни
  вероятности възпроизвеждат публикуваните от O'Connell и Laniyonu (2025)
  за нивата на оценка на риска във федералните затвори на Канада.
  Тестовете за пространствена зависимост в остатъците по райони
  (`gmoran()`, `lmspd()`) следват начина, по който професор Ayobami
  Laniyonu (2018) използва I на Моран и тестовете с множител на Лагранж.
* Мерките за наличност и поток на задържаното население (`stkflw()`:
  средно дневно население, средна продължителност на престоя и
  тъждеството, което ги свързва) са тези от *A Manual of Statistical
  Sampling Methods for Corrections Planners* на Lakner (1976).
* `mndla()` разчита настаняванията в изолация спрямо Правилата на Мандела.
  Където са регистрирани часовете извън килията, тя предлага
  операционалното определение, което професор Jane B. Sprott и почетният
  професор Anthony N. Doob прилагат към престоя в Structured Intervention
  Units в Канада ([Sprott и
  Doob 2021](https://www.crimsl.utoronto.ca/sites/www.crimsl.utoronto.ca/files/TortureSolitarySIUsSprottDoob23Feb2021_0.pdf));
  разчитането на таблиците за изолация на Онтарио, които публикуват
  продължителности и предупреждения, е собствено на пакета. Техните
  доклади и работата на Structured Intervention Unit Implementation
  Advisory Panel, председателстван от професор Doob, са в основата на
  анализите на таблиците на Онтарио тук. Предварителните настройки върху
  таблиците от клетвената декларация (affidavit) на професор Doob по делото
  *Canadian Civil Liberties Association et al. v. The Attorney General of
  Canada* (Federal Court file T-539-20, 2020) възпроизвеждат неговите
  анализи на освобождаванията, на потока от затворници и на възрастта
  (`grprr()`, `stkflw()`); неговият въпрос, дали лишаването от свобода
  следва престъпността, се поставя за два реда от `xcser()` и `stpcp()`.
  `rvwtim()`, `entcmp()` и `dmvar()` превръщат в общи функции анализите в
  Sprott и Doob (2021) и в Sprott, Doob и Iftene (2021) на прегледите, на
  часовете извън килията и на решенията на Independent External Decision
  Makers.
* Предварителните настройки четат таблици, публикувани от публични органи:
  Ministry of the Solicitor General на Онтарио (изолация и смъртни случаи
  в ареста, от Offender Tracking Information System), Special
  Investigations Unit, Toronto Police Service, Correctional Service of
  Canada и Statistics Canada. Проверката на докладван контраст спрямо
  всяко етикетиране на таблицата му (`relchk()`) взема своя случай от
  корекцията, публикувана от Ontario Human Rights Commission през 2023 г.
* Резултатите са проверени спрямо тези пакети на R, а скоростта е
  сравнена с тях: bacondecomp, cobalt, DasGuptR, data.table, ddml,
  DemoDecomp, did, DRDID, EValue, Familias, fixest, forensim, forrel,
  geosphere, glmnet, grf, igraph, MatchIt, mlr3, netmem, paramlink,
  pedtools, ranger, relSim, sna, spatstat, spdep, SuperLearner, survey,
  tmle, tnet и WeightIt.

Благодарности и на хората, които отделиха от времето си: на Uwe Ligges и
колегите му в CRAN; на Jeroen Ooms, за R-universe; на Mark Padgham и Mauro
Lepore, в рецензирането на rOpenSci, чиито рецензии и инструменти оформиха
проверките тук; на общността на Fedora, и особено на системните ѝ
администратори, за помощта с COPR; на поддържащите CRAN Task Views и
пакетните колекции на дистрибуциите, които отговориха на заявките и ги
прегледаха; и на всички, които рецензираха тази работа, преди тя да стане
пакет.

Благодарности на University of Toronto Libraries за достъпа до
литературата, на която се опира този пакет.

И на Томас (Том) Бъкли-Хюстън, чийто Tattoy тласка текстовите интерфейси по-далеч, отколкото повечето от нас опитват; на Рене Ребе, чийто T2 SDE поддържа жива независима дистрибуция; и на Франк Леманшик, чийто Awesome-OS прояви интерес да пакетира тази работа: за това, че държат в движение неудобния, независим край на тази екосистема, и за разговорите, които започват, когато библиотеката се появи там.


## Цитиране

> Ruhela, V. S. *crimlab: Statistical Toolkit for Criminology and Sociolegal Research.*
> R package. <https://github.com/rootcoder007/crimlab>

`citation("crimlab")` дава този запис с годината и версията на
инсталирания пакет.

## Лиценз

Copyright 2026 Vansh Singh Ruhela (`rootcoder007`). GNU General Public
License, version 3 or later; вижте `COPYING`. Идентификаторът по SPDX е
`GPL-3.0-or-later`.

## Python и други езици

`py/` съдържа пакет за Python, също наречен crimlab, който компилира същите
ядра от `src/` и предоставя същите функции, имена на аргументи и
резултати, с изключение на четири функции, които са само в R: `frmdl()`,
`lrmdl()`, `gaopt()` и `rfimp()`. Тестовете му проверяват всяко число
спрямо пакета за R. Няма зависимости по време на изпълнение. Инсталирайте
го с `pip install crimlab`, или от клонинг с `pip install ./py`; вижте
`py/README.md` за това как входните данни се съпоставят по име и за малкото
разлики спрямо R.

Документацията на всяка функция на всеки език е нейната страница за помощ
в R: `help(crimlab.vodtst)` в Python (формули в LaTeX, `.. math::`),
`go doc crimlab.Vodtst`, Javadoc на `Fns.vodtst(json)`, типизираният
експорт по подразбиране на пакета за npm и документацията за Rust (формули,
набрани с KaTeX на docs.rs) съдържат нейните означения, формули, дисперсия,
алгоритъм, допускания и литература; `crimlab help FN` ги отпечатва за
командния ред, а `man crimlab-fn` ги съдържа всички.

`cli/` изгражда програмата за команден ред `crimlab` и библиотеката
libcrimlab, чиято единствена входна точка `clab_jrun()` (`cli/jrun.h`)
изпълнява функция на пакета по името ѝ в R, с аргументите ѝ като JSON
обект, и връща резултата ѝ като JSON, с проверките и съобщенията на R.
Пакетите за Go, Rust, Java и JavaScript в `bindings/` я извикват, както и
повечето функции на пакета за Python. Тя съдържа всяка експортирана
функция на пакета за R освен седем, които са само в R: `frmdl()`,
`lrmdl()`, `gaopt()`, `rfimp()` и сесийният регистър на оперативните
предварителни настройки (`opsreg()`, `opsdel()`, `opswr()`). `plot()` на
резултат също е само в R; останалите функции за графики връщат на всеки
език данните, които изчертават. `plotsvg` ги изчертава като SVG, а
`plotpng` като PNG (`scale`, `dpi`, `file`), със собствения растеризатор и
щрихов шрифт (stroke font) на пакета; `svgpng` превръща SVG текста на тези
графики в PNG. `crimlab -l` изброява функциите, които съдържа, и техните
аргументи, а `cli/test.tsv` съдържа стойностите, които пакетът за R дава за
тях (`dev/clref.R`), спрямо които се тества всеки интерфейс.
Предупреждение, което R би дал, се връща в резултата като `warnings`, масив
от съобщенията му. Извън R матрицата е масив от редовете ѝ, без имена на
редове или колони, така че резултатът именува колоните си така, както R
го прави за матрица без имена; а аргумент, който R приема като функция
(`stat` на `bandx()`), няма съответствие.

    crimlab orrisk --or 2 --rate 0.1 --share 0.3
    echo '{"from": ["a", "a", "b"], "to": ["b", "c", "c"]}' | crimlab ntdeg -j

Функция, чийто резултат е случаен, приема `seed` извън R, където няма
генератор на R, от който да се изтегли.

<!-- source: README.md SHA256 4bd7302bcbdd3f507002e010dbe43d7d60b5bb97c26eb599228d1018b0031e0b -->
