# crimlab <img src="https://raw.githubusercontent.com/rootcoder007/crimlab/main/man/figures/logo.png" align="right" height="139" alt="шестиугольный логотип crimlab" />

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

[English](https://github.com/rootcoder007/crimlab/blob/main/README.md) · [简体中文](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_zh.md) · [繁體中文](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_zh-TW.md) · [日本語](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ja.md) · [한국어](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ko.md) · [Türkçe](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_tr.md) · **Русский** · [Tiếng Việt](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_vi.md) · [ไทย](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_th.md) · [Deutsch](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_de.md) · [Español](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_es.md) · [Français](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_fr.md) · [Українська](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_uk.md) · [Polski](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_pl.md) · [Português (Brasil)](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_pt-BR.md) · [العربية](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ar.md) · [فارسی](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_fa.md) · [Bahasa Indonesia](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_id.md) · [Italiano](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_it.md)
· [Ελληνικά](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_el.md) · [മലയാളം](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ml.md) · [Roman Urdu](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ur-Latn.md) · [Română](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ro.md) · [Български](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_bg.md)

*Этот перевод может отставать от английского README; авторитетной является английская версия.*

</div>

</div>

Оценки, тесты и проверки для данных полиции, судов, тюрем, виктимизационных опросов и судебно-экспертных лабораторий. Вычисления выполняются в скомпилированном ядре на C++17 с простым интерфейсом на C (`src/crimlab.h`); функции R проверяют свои аргументы и вызывают его. Если для тождества или границы есть машинно проверенное доказательство в Lean, `proof()` называет соответствующую теорему.

![crimlab за одну минуту: таблица «завесы темноты» (veil of darkness), опубликованное отношение шансов, проверенное против каждой разметки его таблицы, парадокс раскрываемости, аудит категориальных данных, таблица сопряжённости с интервалом для меры связи, частота переводов (placement volatility), апостериорная вероятность из отношения правдоподобия, горячие точки, пространственная автокорреляция, программа командной строки и теоремы, на которых основана функция](https://raw.githubusercontent.com/rootcoder007/crimlab/main/man/figures/demo.svg)

С его помощью можно проверить журнал остановок на диспропорцию (disparity), взвесить ДНК-доказательства и доказательства на основе оценочных баллов, оценить меру политики или испытание, провести аудит шкалы риска, оценить виктимизацию по данным NCVS, а также описать приговоры, преступные карьеры, содержание под стражей и места преступлений. `vignette("crimlab")` знакомит с несколькими семействами функций (диспропорции, криминалистика, полиция, исполнение наказаний, сети, места, инструменты оценки риска, пресеты, здоровье коренных народов, графики и доказательства); остальные руководства на сайте рассматривают каждое семейство по очереди.

## Входные данные

Большинство функций работает со сводными данными; другие принимают записи (одна строка на человека, дело, инцидент, транзакцию или интервью):

* численность по группам: остановки, обыски, применения силы, зарегистрированные и раскрытые преступления, жители, правонарушители и потерпевшие;
* индивидуальные исходы, закодированные как 0 или 1, с группой или решением для каждого человека: освобождение, приговор, повторное осуждение;
* частоты аллелей и генотипы в одном или нескольких локусах;
* отношения правдоподобия из валидационных сравнений, источник которых известен;
* сети в виде списков рёбер между метками (кто совершал преступления вместе с кем, кто что кому передал) или таблицы инцидентов, перечисляющие правонарушителей каждого инцидента;
* точечные координаты инцидентов, плоские или в долготе и широте (векторы, таблицы или точки sf), со временем, весами или численностью по территориям;
* шкалы риска с исходами и группами, измерения следов, временные окна событий, опубликованные показатели, разности в сопоставленных парах и численность во времени.

## Охват

Каждое руководство посвящено одному семейству функций и показывает их с примерами и графиками; `vignette("crimlab")` — обзорная экскурсия. Ниже перечислены руководства с первыми функциями, которые в них показаны.
* Диспропорции, эталоны и проверка опубликованного числа: тесты на диспропорцию в остановках и исходах и проверки того, что опубликованное отношение или таблица говорят то, что им приписывают (`vodtst()`, `orrisk()`, `outtst()`, `thrtst()`, `ibench()` и ещё 6).
* Судебные доказательства и судебно-бухгалтерская экспертиза: отношения правдоподобия для экспертных сравнений, насколько хорошо откалибрована выдающая их система, графики, которые это показывают, и тесты финансовой отчётности и бухгалтерских книг (`gtmp()`, `lrpost()`, `cllr()`, `cllrmin()`, `lrcal()` и ещё 55).
* Судебная статистика: методы *Handbook of Forensic Statistics* (Banks, Kafadar, Kaye и Tackett, ред., 2020, CRC) в порядке его глав, как их вычисляет crimlab (`smlci()`, `bbxerr()`, `rndtst()`, `lrdec()`, `scrlr()` и ещё 6).
* Опознание очевидцами, токсикология и тафономия: качество предъявления для опознания, калибровка токсикологического метода, посмертное перераспределение и давность наступления смерти, употребление алкоголя и наркотиков (`lnroc()`, `lnsize()`, `txcal()`, `lodimp()`, `pmrrat()` и ещё 10).
* Полиция, зарегистрированная полицией преступность и сдерживание: раскрываемость, границы экспозиции, тяжесть преступности и сообщаемость, а также сдерживающее действие риска проверки или ареста (`clrsmp()`, `expbnd()`, `misrd()`, `rtmhs()`, `crsev()` и ещё 8).
* Очереди, укомплектование и распределение патрулей: сколько операторов приёма вызовов, диспетчеров и патрульных требует кривая спроса (`erlq()`, `erlstf()`, `erlpri()`, `ptstaf()`, `shmin()` и ещё 2).
* Безопасность дорожного движения: экспозиция, скрининг и сравнение «до и после»: контроль за дорожным движением и анализ безопасности дорожного движения по *Highway Safety Manual* AASHTO (1-е изд., 2010) (`trfx()`, `trfgr()`, `crtrt()`, `crsev()`, `nbreg()` и ещё 3).
* Исполнение наказаний, содержание под стражей и движение дел в судах: изоляция (incapacitation), границы эффектов наказания, запас и поток в местах заключения и в судебных завалах, а также одиночное содержание в свете Правил Нельсона Манделы (Mandela Rules) (`incap()`, `incapr()`, `sellab()`, `losbnd()`, `sntbnd()` и ещё 12).
* Частота переводов и сложность отметок: как часто человека под стражей переводят в течение года, сколько отметок (alerts) содержит его дело и что из этого следует (`plcvol()`, `alrtcx()`, `otpyr()`, `cntmix()`, `cxvol()` и ещё 3).
* Смешанные модели: случайный свободный член для непрерывного исхода, наряду с моделями для счётных и бинарных исходов (`hlmfit()`, `cntmix()`, `mlvlgt()`).
* Суды, назначение наказания и жизненный путь: дизайны на основе мягкости судей, модели назначения наказания, кривая «возраст — преступность», накопленный риск и путь через систему правосудия (`jdgiv()`, `jmono()`, `mmshr()`, `pscred()`, `gologt()` и ещё 21).
* Сети соучастия: построение сети соучастия и измерение того, кто в ней занимает центральное положение (`coofg()`, `ntdeg()`, `ntbtw()`, `ntcls()`, `ntevc()` и ещё 6).
* Пространственная геометрия и центрография: расстояния, проекции, центры, эллипсы и прочая геометрия, с которой начинается пространственный анализ преступности (`hvdist()`, `cgstat()`, `cgmedn()`, `webpt()`, `sdell()` и ещё 29).
* Точечная геометрия и карты: координаты в формате WKT и спецификация карты, отрисованная как один самодостаточный HTML-файл, который открывается вообще без сети (`ptwkt()`, `svgmap()`, `lfspec()`).
* Пространственный анализ преступности: горячие точки, кластеры и близкие повторы (near repeats): горячие точки, кластеризация, сканирующие статистики, тесты близких повторов и поверхности плотности преступности (`knxnr()`, `kdsurf()`, `dbscn()`, `hsper()`, `ebshr()` и ещё 33).
* Пространственный анализ в духе CrimeStat: процедуры руководства Левина *CrimeStat IV* (версия 4.02, National Institute of Justice), глава за главой, на одном смоделированном наборе инцидентов (`cgstat()`, `gmoran()`, `nnidx()`, `fzmode()`, `nnhclu()` и ещё 5).
* Геостатистика и пространственная эпидемиология: вариограммы и кригинг, а также модели показателей на уровне территорий с пространственной зависимостью (`vgemp()`, `vgfit()`, `okrge()`, `bkrig()`, `krigcv()` и ещё 19).
* Инструменты оценки риска и предиктивная полицейская деятельность: справедливость шкалы риска между группами, её калибровка и аудит правила предиктивной полицейской деятельности (`fairdf()`, `tmpaud()`, `calaud()`, `scrdsp()`, `lipaud()` и ещё 32).
* Прогнозы риска методами статистического обучения: прогноз бинарного исхода (неудача после освобождения) по предикторам криминальной истории с помощью процедур Берка (Berk, 2016) (`cartr()`, `rfcls()`, `cnftab()`, `sgbst()`, `xpimp()` и ещё 1).
* Счётные данные, показатели, концентрация и опубликованные таблицы: счётная регрессия, стандартизованные показатели, таблицы сопряжённости, концентрация преступности, латентная преступность и таблицы, опубликованные по интервалам (`cntreg()`, `grprr()`, `dastd()`, `sirex()`, `ctabx()` и ещё 11).
* Таблицы изменений, дрейф между выпусками и карты регионов: таблицы «год к году» в нескольких форматах, тесты того, что новый выпуск данных всё ещё похож на предыдущий, и проверки карты регионов (`yoysmry()`, `yoywr()`, `drftks()`, `drftpsi()`, `drftchisq()` и ещё 4).
* Описание таблицы и сохранность её категорий: профили data frame, таблицы частот и корреляций и защита от категорий, которые незаметно меняются (`profcols()`, `inlhist()`, `freqtbl()`, `cortbl()`, `topcors()` и ещё 20).
* Алгоритмы обучения, пресеты и данные больше памяти: регрессия со штрафом и случайные леса, написанные в самом пакете, проверки до подгонки модели и сводки данных, прочитанных за один проход (`enpath()`, `lgtreg()`, `rfor()`, `suplrn()`, `cartr()` и ещё 31).
* Причинные оценки и разрывная регрессия: double machine learning, балансировка, чувствительность оценки к неизмеренному и разрывная регрессия (`dmlx()`, `ulcate()`, `cbatt()`, `smdbal()`, `evlx()` и ещё 22).
* Эксперименты и оценка политики: рандомизация, мощность, фальсификационные тесты, разность разностей, событийные исследования и синтетический контроль (`rndalc()`, `blkprm()`, `pwranv()`, `pwrsim()`, `falsctl()` и ещё 16).
* События во времени: заражение, тренды и оперативная работа: самовозбуждающиеся процессы, тренды, точки изменения, анализ выживаемости, прогнозы и другие методы для событий во времени (`hwkfit()`, `hwkres()`, `hwksim()`, `trndrr()`, `stpcp()` и ещё 29).
* Внешние таблицы: одиннадцать столбцов таблицы crimedata, прочитанные в собственный формат пакета, причём любой отсутствующий столбец называется в сообщении об ошибке (`crimesch()`, `clncolnms()`).
* Опросы и сводные статистики: оценки по опросам с учётом их дизайна и сводные статистики, на которых построена остальная часть пакета (`svymx()`, `svypci()`, `svyqual()`, `rscchi()`, `strsmp()` и ещё 21).
* Здоровье и благополучие коренных народов: таблицы здоровья и благополучия Первых наций, инуитов и метисов (`sctidy()`, `scests()`, `qltyrcd()`, `limfrom()`, `indgap()` и ещё 21).
* Загрязнение воздуха и след вычислений: рассеивание загрязнителя, приписываемое ему бремя болезней, а также затраты энергии и углерода на выполнение анализа (`plmfld()`, `attrfrac()`, `mortdisp()`, `polbrdn()`, `polbrdarea()` и ещё 6).
* Воздействие окружающей среды и преступность: дизайны, оценивающие эффект воздействия окружающей среды на преступность (`ppmlfe()`, `ivfe()`, `ppmlcf()`, `expgmm()`, `windiv()` и ещё 19).
* Экологические преступления, панельные данные и поисково-спасательные работы: панельные модели и тесты, применяемые к экологическим преступлениям, и теория поиска, лежащая в основе плана поисково-спасательной операции (`lmdix()`, `fepnl()`, `pcdtst()`, `gmmpnl()`, `wsctst()` и ещё 3).
* Шкалирование и идеальные точки: показатели согласия и методы шкалирования, размещающие избирателей, судей или пункты на прямой или на плоскости (`votagr()`, `amscal()`, `bbscal()`, `optcls()`, `ordocl()` и ещё 58).
* Многомерное шкалирование и его неопределённость: классическое, метрическое и порядковое шкалирование, сравнение Прокруста, индивидуальные различия и бутстреп-оценка неопределённости (`procrs()`, `indscl()`, `scboot()`).
* Отчёты органов надзора за полицией и открытые данные: разбор текста отчётов надзорных органов по полям и загрузка таблиц из сервиса открытых данных проекта (`ovrtxt()`, `ovrdte()`, `ovrsch()`, `ovrpar()`, `ovrsoc()` и ещё 8).
* Следы обуви, изображения и сравнение голоса: сравнение следов обуви и изображений и отношения правдоподобия в судебной фоноскопии (`pngrd()`, `svgpng()`, `pnmrd()`, `shprep()`, `thrbin()` и ещё 11).
* Оперативная деятельность полиции, дорожное движение и модели ДТП: оперативные данные и данные о дорожном движении полицейской службы, скрининг безопасности дорожного движения и модели числа и тяжести ДТП (`erlq()`, `erlcmp()`, `erlcyc()`, `erlinf()`, `erlrel()` и ещё 46).
* Вспомогательные функции для графиков, доказательства и прочее: общие для пакета вспомогательные функции для графиков, теоремы, на которых основана функция, и функции, не вошедшие ни в одно другое руководство (`plotevgrid()`, `plotcoh()`, `proof()`, `updchk()`, `hwpwr()`).

## Алгоритмы

Каждый метод здесь опубликован и процитирован на своей странице справки. Пакет добавляет к каждому тщательную реализацию: аргументы проверяются в R и ещё раз в скомпилированных ядрах, величины, которые в очевидной формуле переполняются или теряют точность из-за вычитания близких чисел, вычисляются в устойчивой форме, а большинство функций опирается на тождества или границы, доказанные в Lean, которые называет `proof()`.

## Скорость

`dev/bench.R` замеряет время каждой функции в сравнении со всеми найденными пакетами, вычисляющими ту же величину, на фиксированных входных данных с заданным seed и на размерах, встречающихся на практике, предварительно проверив, что оба дают одинаковые значения; `dev/bench-net.R` делает то же для сетевых функций. Поиск этих пакетов, с указанием причины, по которой каждый кандидат вычисляет или не вычисляет ту же величину, приведён в [inst/bench/counterparts.csv](https://github.com/rootcoder007/crimlab/blob/main/inst/bench/counterparts.csv) (создаётся `dev/cpart.R`). Если ни один пакет не вычисляет величину, функция сравнивается по времени с rmorie или с реализацией формулы на базовом R. Таблицы, с машиной, её загрузкой во время каждого прогона и разбросом по трём прогонам, — это [inst/bench/bench.md](https://github.com/rootcoder007/crimlab/blob/main/inst/bench/bench.md) (и `bench.csv`) и `inst/bench/net.csv`. Списки ниже создаются теми же скриптами по этим таблицам. У пространственных функций и алгоритмов обучения есть собственные таблицы скорости, `inst/bench/sp.csv` (`dev/bench-sp.R`) и `inst/bench/dml.csv`; все три называют свои столбцы одинаково.

Быстрее, не менее чем на десятую часть, любого другого найденного пакета, вычисляющего ту же величину, на каждом замеренном размере: `gtmp()`, `mixlr()`, `cllr()`, `cllrmin()`, `eceplt()`, `clrsmp()`.

Не быстрее другого пакета хотя бы на одном замеренном размере: `kinidx()`, `patidx()`, `lrcal()`.

Не найдено другого пакета, вычисляющего ту же величину, поэтому нет утверждения о скорости по сравнению с другими: `vodtst()`, `orrisk()`, `outtst()`, `dspbm()`, `dyadrt()`, `expbnd()`, `misrd()`, `rtmhs()`, `incap()`, `incapr()`, `sellab()`, `losbnd()`, `sntbnd()`, `hzdsel()`, `lrpost()`, `dbsrch()`, `tipplt()`, `proof()`. Из них в сравнении с rmorie: быстрее на каждом замеренном размере: `vodtst()`, `orrisk()`, `outtst()`, `dspbm()`, `dyadrt()`, `expbnd()`, `misrd()`, `rtmhs()`, `incapr()`, `sellab()`, `losbnd()`, `sntbnd()`, `hzdsel()`; не быстрее хотя бы на одном размере: `incap()`. В сравнении с реализацией формулы на базовом R: быстрее на каждом замеренном размере: `dbsrch()`, `proof()`; не быстрее хотя бы на одном размере: `lrpost()`, `tipplt()`.

Сети, в сравнении с igraph, sna, tnet и netmem: быстрее, не менее чем на десятую часть, любого пакета, вычисляющего ту же меру, на каждом замеренном размере, если учитывать только вычисление меры на графе, который другой пакет уже построил: `ntcls()`, `ntevc()`, `ntcmp()`, `ntlvn()`, `ntmod()`, `ntbrk()`, `coofg()`. Не быстрее хотя бы на одном размере по этому подсчёту: `ntdeg()`, `ntbtw()`, `ntcore()`; из них, если учитывать построение графа другого пакета из тех же меток, которое входит во время crimlab, быстрее на каждом размере: `ntcore()`. Другого пакета не найдено: `ntchg()`.

## Жизненный цикл

Экспериментальный: имена функций, аргументы и результаты могут измениться до версии 1.0. `NEWS.md` фиксирует каждое изменение.

## Установка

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

Чтобы позже обновить команду, выполните `crimlab update`: она обновляет копию из Homebrew с помощью brew, называет пакетный менеджер, которому принадлежит любая другая пакетированная копия, и заменяет копию, установленную скриптами установки, новейшим выпуском, проверенным по его подписанному `SHA256SUMS`. Если GitHub недоступен, файлы выпуска также раздаются по адресу `https://crimlab.dev/rel` (ежедневная копия последнего выпуска); `CRIMLAB_BASE=https://crimlab.dev/rel` направляет туда скрипты установки.

Java (Maven Central): `io.github.rootcoder007:crimlab`. Debian, Ubuntu и openSUSE: [репозитории openSUSE Build Service](https://build.opensuse.org/package/show/home:rootcoder007/crimlab) (команды на `crimlab.dev`).

Пакету R нужен компилятор C++17 и никакие пакеты R, кроме поставляемых вместе с R.

Программы на C и C++ компонуются с теми же ядрами напрямую — см. [Использование из C и C++](#using-it-from-c-and-c) ниже.

<a id="using-it-from-c-and-c"></a>

## Использование из C и C++

R — лишь один из интерфейсов к ядрам, а не условие их использования. Каждая статистика — это простая функция C в `src/crimlab.h`: никакие исключения не пересекают границу, никакая память не выделяется за вас, и ничто в ней не знает об R. Программа командной строки и пакет R вызывают одни и те же функции.

Два способа подключения:

```bash
# CMake
find_package(crimlab REQUIRED)
target_link_libraries(app PRIVATE crimlab::crimlab)
```

```sh
# pkg-config
cc $(pkg-config --cflags crimlab) app.c $(pkg-config --libs crimlab) -o app
```

Оба требуют один раз собрать и установить библиотеку:

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
sudo cmake --install build            # lib, header, .pc and CMake config
```

`make -C cli install` делает то же самое без CMake, и именно это используют пакеты дистрибутивов. Оба способа устанавливают `crimlab.h` в `include/crimlab/`, поэтому строка подключения — `#include <crimlab.h>`.

Полная программа, проверенная с установленной библиотекой:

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

Три свойства интерфейса; все они указаны в заголовочном файле и проверяются тестом в `tests/`:

- **Коды возврата, а не исключения.** `CLAB_OK` и `CLAB_EARG`, `CLAB_EDOM`, `CLAB_EINTR`, `CLAB_ENOMEM`; `clab_strerror(code)` даёт текстовое описание. Неверный аргумент — это значение, которое вы проверяете, а не longjmp или throw.
- **Каждым массивом владеет вызывающая сторона.** Входные данные — это указатели, которые вы передаёте, выходные — указатели, память под которые выделяете вы. Библиотека не выделяет ничего, что вам пришлось бы освобождать.
- **Прерывания — в ваших руках.** `clab_onintr(f, ev)` принимает предикат, который опрашивают длинные циклы; именно так Ctrl-C в R достигает ядра повторной выборки (resampling). Хост на C или C++ передаёт свой предикат или NULL, чтобы никогда не останавливаться.

`clab_jrun(name, json)` — другая точка входа: весь интерфейс командной строки в одном вызове, объявленный рядом в `jrun.h` и возвращающий ответ в JSON. Используйте его, если нужны обработка аргументов и пресеты `crimlab`; используйте функции `clab_*`, если нужны числа.

## Примеры

### Диспропорции в работе полиции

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

### Раскрываемость

```r
# both offence types clear better in B, yet B's aggregate rate is lower
clrsmp(clra = c(minor = 90, serious = 20), reca = c(minor = 100, serious = 50),
       clrb = c(minor = 19, serious = 60), recb = c(minor = 20, serious = 140))
```

### Исполнение наказаний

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

### Статистика совпадения ДНК

```r
# match probability with the Balding-Nichols correction
gtmp(p = c(D3 = 0.1, vWA = 0.2), q = c(0.3, NA), hom = c(FALSE, TRUE),
     theta = 0.03)

# a likelihood ratio needs a prior before it is a probability
lrpost(lr = 1e6, prior = 1 / 5e6)

# a match found by searching a database
dbsrch(mp = 1e-9, n = 5e6, pop = 3e7)
```

### Родство, отцовство и смеси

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

### Качество отношений правдоподобия

```r
same <- c(50, 200, 8, 0.5)
diff <- c(0.01, 0.2, 1.5, 0.001)
cllr(same, diff)
cllrmin(same, diff)
lrcal(same, diff)
tipplt(same, diff)
eceplt(same, diff)
```

### Сети соучастия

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

### Пространственные входные данные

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

Плоские функции предполагают декартовы координаты в одной единице длины и возвращают длины в этой единице; функции с аргументом `lonlat` сами проецируют долготу и широту в метры (равновеликая проекция относительно центра точек) и возвращают центры в градусах; функции, принимающие прямоугольник исследования (`win`), принимают только плоские координаты. Все они двумерные.

### Горячие точки, пространство-время и путь к преступлению (journey to crime)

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

### Пространственные веса и автокорреляция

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

### Близкие повторы, горячие точки, сканирование и пространственная регрессия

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

### Инструменты оценки риска, следы, время и проверки данных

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

### Аудит инструментов оценки риска и предиктивной полицейской деятельности

```r
d <- fairsim(4000, nareas = 24, bias = 0.5, seed = 1)  # a known disparity
fairdf(d$det, d$group, base = "A")$tab[, c("group", "dp", "di", "dilo", "dihi")]
calaud(d$area, d$risk, d$det, d$group, nperm = 499, seed = 1)$groups
scrdsp(d$risk, d$group)$anova
nsbnd(c(a = 0.35, b = 0.55), a = 0.1, b = 0.2)$pairs   # ordered under noise?
impfpr(p = c(a = 0.3, b = 0.5), ppv = 0.6, fnr = 0.25)  # Chouldechova
oaxbd(d$risk, d$truth, d$group, ref = "A")$dec
```

### Проверка отчётов и входных данных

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

### Доказательства

```r
proof("vodtst")
```

## Проверка доказательств

Файлы Lean 4 находятся в `inst/lean` (устанавливаются в `system.file("lean", package = "crimlab")`). При установленном [elan](https://github.com/leanprover/elan):

```sh
cd inst/lean
lake exe cache get   # prebuilt Mathlib, about 5 GB
lake build
```

Сборка без ошибок и без `sorry` и есть проверка.

## Благодарности

crimlab стоит на плечах исследователей, которые нанесли эту область на карту задолго до него. Методы принадлежат им, каждая страница справки называет источник, а там, где их работа повлияла на пакет сильнее, чем может передать цитата, она названа ниже.

* Оценки психического благополучия коренных народов следуют концептуальным рамкам профессора Сюзанн Стюарт (Suzanne Stewart; Первая нация йеллоунайф-дене) и профессора Анджелы Машфорд-Прингл (Angela Mashford-Pringle; Первая нация Тимискаминг) из Waakebiness-Bryce Institute for Indigenous Health при Dalla Lana School of Public Health Университета Торонто. Любая ошибка при превращении их концепций в оценки — ошибка пакета, а не их.
* Функции оценки политики и их графики (событийные исследования, поэтапное внедрение, панель Гудмана-Бэкона, исходы по когортам, проверки с исключением по одному (leave-one-out) и перестановочные проверки) следуют дизайнам исследований профессора Анхелы Сорро Медины (Ángela Zorro Medina) о реформе уголовного процесса (Zorro Medina 2020; Acosta, Mejia и Zorro Medina 2023).
* `gologt()` подгоняет порядковые логит-модели, наклоны которых могут различаться по порогам, — кумулятивные или по смежным категориям. `acatlg()` и `bayord()` (и `gologt(fam = "acat")`) подгоняют форму со смежными категориями методом максимального правдоподобия и с помощью апостериорных выборок; это та форма, предсказанные вероятности которой воспроизводят опубликованные O'Connell и Laniyonu (2025) для уровней оценки риска в федеральных тюрьмах Канады. Тесты пространственной зависимости в остатках по территориальным единицам (`gmoran()`, `lmspd()`) следуют тому, как профессор Айобами Ланийону (Ayobami Laniyonu, 2018) использовал I Морана и тесты множителей Лагранжа.
* Меры запаса и потока для контингента мест заключения (`stkflw()`: средняя суточная численность, средняя продолжительность пребывания и связывающее их тождество) взяты из книги Лакнера *A Manual of Statistical Sampling Methods for Corrections Planners* (1976).
* `mndla()` оценивает помещения в одиночное содержание в свете Правил Нельсона Манделы (Mandela Rules). Если часы вне камеры записаны, функция предлагает операциональное определение, которое профессор Джейн Б. Спротт (Jane B. Sprott) и почётный профессор Энтони Н. Дуб (Anthony N. Doob) применили к пребыванию в Structured Intervention Units Канады ([Sprott и Doob 2021](https://www.crimsl.utoronto.ca/sites/www.crimsl.utoronto.ca/files/TortureSolitarySIUsSprottDoob23Feb2021_0.pdf)); прочтение таблиц одиночного содержания Онтарио, в которых публикуются продолжительности и отметки, принадлежит самому пакету. Их доклады и работа Structured Intervention Unit Implementation Advisory Panel, которую возглавлял профессор Дуб, легли в основу приведённых здесь анализов таблиц Онтарио. Пресеты по таблицам аффидевита профессора Дуба по делу *Canadian Civil Liberties Association et al. v. The Attorney General of Canada* (Федеральный суд, дело T-539-20, 2020) воспроизводят его анализы освобождений, потока заключённых и возраста (`grprr()`, `stkflw()`); его вопрос — следует ли лишение свободы за преступностью — `xcser()` и `stpcp()` задают двум рядам. `rvwtim()`, `entcmp()` и `dmvar()` превращают в общие функции анализы из Sprott и Doob (2021) и из Sprott, Doob и Iftene (2021), касающиеся пересмотров, часов вне камеры и решений Independent External Decision Makers.
* Пресеты читают таблицы, которые публикуют государственные органы: Министерство генерального солиситора (Ministry of the Solicitor General) Онтарио (одиночное содержание и смерти под стражей, из Offender Tracking Information System), Special Investigations Unit, Toronto Police Service, Correctional Service of Canada и Statistics Canada. Проверка опубликованного контраста против каждой разметки его таблицы (`relchk()`) берёт свой пример из исправления, опубликованного Ontario Human Rights Commission в 2023 году.
* Результаты были проверены по этим пакетам R, и с ними же сравнивалась скорость: bacondecomp, cobalt, DasGuptR, data.table, ddml, DemoDecomp, did, DRDID, EValue, Familias, fixest, forensim, forrel, geosphere, glmnet, grf, igraph, MatchIt, mlr3, netmem, paramlink, pedtools, ranger, relSim, sna, spatstat, spdep, SuperLearner, survey, tmle, tnet и WeightIt.

Спасибо также людям, которые уделили своё время: Уве Лиггесу (Uwe Ligges) и его коллегам в CRAN; Йерону Оомсу (Jeroen Ooms) — за R-universe; Марку Пэдхэму (Mark Padgham) и Мауро Лепоре (Mauro Lepore) в рецензировании rOpenSci, чьи рецензии и инструменты сформировали здешние проверки; сообществу Fedora, и особенно его системным администраторам, — за помощь с COPR; сопровождающим CRAN Task Views и коллекций пакетов дистрибутивов, которые отвечали на запросы и рассматривали их; и всем, кто рецензировал эту работу до того, как она стала пакетом.

Спасибо библиотекам Университета Торонто за доступ к литературе, на которую опирается этот пакет.

И Томасу (Тому) Бакли-Хьюстону, чей Tattoy продвигает текстовые интерфейсы дальше, чем большинство из нас пытается; Рене Ребе, чей T2 SDE поддерживает жизнь независимого дистрибутива; и Франку Леманщику, чей Awesome-OS заинтересовался упаковкой этой работы: за то, что они держат на плаву неудобный, независимый край этой экосистемы, и за разговоры, которые начинаются, когда библиотека там появляется.


## Цитирование

> Ruhela, V. S. *crimlab: Statistical Toolkit for Criminology and Sociolegal Research.*
> R package. <https://github.com/rootcoder007/crimlab>

`citation("crimlab")` выдаёт эту запись с годом и версией установленного пакета.

## Лицензия

Copyright 2026 Vansh Singh Ruhela (`rootcoder007`). GNU General Public License, версия 3 или более поздняя; см. `COPYING`. Идентификатор SPDX — `GPL-3.0-or-later`.

## Python и другие языки

`py/` содержит пакет Python, также называемый crimlab, который компилирует те же ядра из `src/` и предоставляет те же функции, имена аргументов и результаты, за исключением четырёх функций, доступных только в R: `frmdl()`, `lrmdl()`, `gaopt()` и `rfimp()`. Его тесты сверяют каждое число с пакетом R. У него нет зависимостей времени выполнения. Установите его с помощью `pip install crimlab` или из клона с помощью `pip install ./py`; см. `py/README.md` о том, как входные данные сопоставляются по именам, и о немногих отличиях от R.

Документация каждой функции на любом языке — это её страница справки R: `help(crimlab.vodtst)` в Python (формулы в LaTeX, `.. math::`), `go doc crimlab.Vodtst`, Javadoc для `Fns.vodtst(json)`, типизированный экспорт по умолчанию пакета npm и документация Rust (формулы набраны KaTeX на docs.rs) содержат её обозначения, формулы, дисперсию, алгоритм, допущения и ссылки; `crimlab help FN` выводит их в командной строке, а `man crimlab-fn` содержит их все.

`cli/` собирает программу командной строки `crimlab` и библиотеку libcrimlab, единственная точка входа которой `clab_jrun()` (`cli/jrun.h`) запускает функцию пакета по её имени в R с аргументами в виде объекта JSON и возвращает результат в JSON, с проверками и сообщениями R. Её вызывают пакеты Go, Rust, Java и JavaScript в `bindings/`, а также большинство функций пакета Python. Она содержит все экспортируемые функции пакета R, кроме семи, доступных только в R: `frmdl()`, `lrmdl()`, `gaopt()`, `rfimp()` и сеансовый реестр оперативных пресетов (`opsreg()`, `opsdel()`, `opswr()`). `plot()` для результата тоже есть только в R; остальные графические функции на любом языке возвращают данные, которые они рисуют. `plotsvg` рисует их в SVG, а `plotpng` — в PNG (`scale`, `dpi`, `file`), собственным растеризатором и штриховым шрифтом пакета; `svgpng` превращает SVG-текст этих графиков в PNG. `crimlab -l` перечисляет содержащиеся функции и их аргументы, а `cli/test.tsv` содержит значения, которые для них даёт пакет R (`dev/clref.R`), и с ними сверяется каждый интерфейс. Предупреждение, которое выдал бы R, возвращается в результате как `warnings` — массив его сообщений. Вне R матрица — это массив её строк, без имён строк и столбцов, поэтому результат называет свои столбцы так же, как R для безымянной матрицы; а у аргумента, который R принимает как функцию (`stat` в `bandx()`), аналога нет.

    crimlab orrisk --or 2 --rate 0.1 --share 0.3
    echo '{"from": ["a", "a", "b"], "to": ["b", "c", "c"]}' | crimlab ntdeg -j

Функция со случайным результатом принимает `seed` вне R, где нет генератора R, из которого его можно было бы взять.

<!-- source: README.md SHA256 4bd7302bcbdd3f507002e010dbe43d7d60b5bb97c26eb599228d1018b0031e0b -->
