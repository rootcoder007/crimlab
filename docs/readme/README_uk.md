# crimlab <img src="https://raw.githubusercontent.com/rootcoder007/crimlab/main/man/figures/logo.png" align="right" height="139" alt="шестикутний логотип crimlab" />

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

[English](https://github.com/rootcoder007/crimlab/blob/main/README.md) · [简体中文](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_zh.md) · [繁體中文](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_zh-TW.md) · [日本語](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ja.md) · [한국어](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ko.md) · [Türkçe](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_tr.md) · [Русский](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ru.md) · [Tiếng Việt](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_vi.md) · [ไทย](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_th.md) · [Deutsch](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_de.md) · [Español](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_es.md) · [Français](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_fr.md) · **Українська** · [Polski](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_pl.md) · [Português (Brasil)](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_pt-BR.md) · [العربية](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ar.md) · [فارسی](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_fa.md) · [Bahasa Indonesia](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_id.md) · [Italiano](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_it.md)
· [Ελληνικά](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_el.md) · [മലയാളം](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ml.md) · [Roman Urdu](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ur-Latn.md) · [Română](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ro.md) · [Български](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_bg.md)

*Цей переклад може відставати від англійського README; чинною є англійська версія.*

</div>

</div>

Оцінювачі, тести й перевірки для даних поліції, судів, в'язниць, віктимізаційних опитувань і судово-експертних лабораторій. Обчислення виконуються в скомпільованому ядрі на C++17 із простим інтерфейсом C (`src/crimlab.h`); функції R перевіряють свої аргументи й викликають його. Якщо для тотожності чи межі є машинно перевірене доведення в Lean, `proof()` називає відповідну теорему.

![crimlab за одну хвилину: таблиця «завіси темряви» (veil of darkness), опубліковане відношення шансів, перевірене проти кожного маркування його таблиці, парадокс розкриття, аудит категорійних даних, таблиця спряженості з інтервалом для міри зв'язку, частота переведень (placement volatility), апостеріорна ймовірність із відношення правдоподібності, гарячі точки, просторова автокореляція, програма командного рядка та теореми, на яких ґрунтується функція](https://raw.githubusercontent.com/rootcoder007/crimlab/main/man/figures/demo.svg)

З його допомогою можна перевірити журнал зупинок на диспропорцію (disparity), зважити ДНК-докази та докази на основі оцінкових балів, оцінити захід політики чи випробування, провести аудит шкали ризику, оцінити віктимізацію за даними NCVS, а також описати вироки, кримінальні кар'єри, тримання під вартою та місця злочинів. `vignette("crimlab")` знайомить із кількома родинами функцій (диспропорції, криміналістика, поліція, виконання покарань, мережі, місця, інструменти оцінювання ризику, пресети, здоров'я корінних народів, графіки й доведення); решта посібників на сайті розглядає кожну родину по черзі.

## Вхідні дані

Більшість функцій працює зі зведеними даними; інші приймають записи (один рядок на особу, справу, інцидент, транзакцію чи інтерв'ю):

* кількості за групами: зупинки, обшуки, застосування сили, зареєстровані та розкриті правопорушення, мешканці, правопорушники та потерпілі;
* індивідуальні результати, закодовані як 0 або 1, із групою чи рішенням для кожної особи: звільнення, вирок, повторне засудження;
* частоти алелів і генотипи в одному чи кількох локусах;
* відношення правдоподібності з валідаційних порівнянь, джерело яких відоме;
* мережі у вигляді списків ребер між мітками (хто вчиняв правопорушення разом із ким, хто що кому передав) або таблиці інцидентів, що перелічують правопорушників кожного інциденту;
* точкові розташування інцидентів, площинні або в довготі й широті (вектори, таблиці чи точки sf), із часом, вагами чи кількостями за територіями;
* шкали ризику з результатами та групами, вимірювання слідів, часові вікна подій, опубліковані показники, різниці в зіставлених парах і кількості в часі.

## Обсяг

Кожен посібник присвячено одній родині функцій, показаних із прикладами та графіками; `vignette("crimlab")` — оглядова екскурсія. Нижче — кожен посібник із першими функціями, які він показує.
* Диспропорції, еталони й перевірка опублікованого числа: тести на диспропорцію в зупинках і результатах та перевірки того, що опубліковане відношення чи таблиця кажуть те, що їм приписують (`vodtst()`, `orrisk()`, `outtst()`, `thrtst()`, `ibench()` і ще 6).
* Судові докази й судово-бухгалтерська експертиза: відношення правдоподібності для експертних порівнянь, наскільки добре відкалібровано систему, що їх видає, графіки, які це показують, і тести фінансової звітності та облікових книг (`gtmp()`, `lrpost()`, `cllr()`, `cllrmin()`, `lrcal()` і ще 55).
* Судова статистика: методи *Handbook of Forensic Statistics* (Banks, Kafadar, Kaye і Tackett, ред., 2020, CRC) в порядку його розділів, як їх обчислює crimlab (`smlci()`, `bbxerr()`, `rndtst()`, `lrdec()`, `scrlr()` і ще 6).
* Упізнання очевидцями, токсикологія й тафономія: якість пред'явлення для впізнання, калібрування токсикологічного методу, посмертний перерозподіл і давність настання смерті, вживання алкоголю й наркотиків (`lnroc()`, `lnsize()`, `txcal()`, `lodimp()`, `pmrrat()` і ще 10).
* Поліція, зареєстрована поліцією злочинність і стримування: рівень розкриття, межі експозиції, тяжкість злочинності й повідомлюваність, а також стримувальна дія ризику перевірки чи арешту (`clrsmp()`, `expbnd()`, `misrd()`, `rtmhs()`, `crsev()` і ще 8).
* Черги, укомплектування й розподіл патрулів: скільки операторів прийому викликів, диспетчерів і патрульних потребує крива попиту (`erlq()`, `erlstf()`, `erlpri()`, `ptstaf()`, `shmin()` і ще 2).
* Безпека дорожнього руху: експозиція, скринінг і порівняння «до і після»: контроль за дорожнім рухом і аналіз безпеки дорожнього руху за *Highway Safety Manual* AASHTO (1-ше вид., 2010) (`trfx()`, `trfgr()`, `crtrt()`, `crsev()`, `nbreg()` і ще 3).
* Виконання покарань, тримання під вартою та рух справ у судах: ізоляція (incapacitation), межі ефектів покарання, запас і потік у місцях позбавлення волі та в судових завалах, а також одиночне тримання у світлі Правил Нельсона Мандели (Mandela Rules) (`incap()`, `incapr()`, `sellab()`, `losbnd()`, `sntbnd()` і ще 12).
* Частота переведень і складність позначок: як часто особу під вартою переводять протягом року, скільки позначок (alerts) містить її справа і що з цього випливає (`plcvol()`, `alrtcx()`, `otpyr()`, `cntmix()`, `cxvol()` і ще 3).
* Змішані моделі: випадковий вільний член для неперервного результату поряд із моделями для лічильних і бінарних результатів (`hlmfit()`, `cntmix()`, `mlvlgt()`).
* Суди, призначення покарання й життєвий шлях: дизайни на основі м'якості суддів, моделі призначення покарання, крива «вік — злочинність», накопичений ризик і шлях крізь систему правосуддя (`jdgiv()`, `jmono()`, `mmshr()`, `pscred()`, `gologt()` і ще 21).
* Мережі співучасті: побудова мережі співучасті й вимірювання того, хто в ній посідає центральне місце (`coofg()`, `ntdeg()`, `ntbtw()`, `ntcls()`, `ntevc()` і ще 6).
* Просторова геометрія й центрографія: відстані, проєкції, центри, еліпси та інша геометрія, з якої починається просторовий аналіз злочинності (`hvdist()`, `cgstat()`, `cgmedn()`, `webpt()`, `sdell()` і ще 29).
* Точкова геометрія й карти: координати у форматі WKT і специфікація карти, намальована як один самодостатній HTML-файл, що відкривається взагалі без мережі (`ptwkt()`, `svgmap()`, `lfspec()`).
* Просторовий аналіз злочинності: гарячі точки, кластери й близькі повтори (near repeats): гарячі точки, кластеризація, сканувальні статистики, тести близьких повторів і поверхні щільності злочинності (`knxnr()`, `kdsurf()`, `dbscn()`, `hsper()`, `ebshr()` і ще 33).
* Просторовий аналіз у стилі CrimeStat: процедури посібника Левайна *CrimeStat IV* (версія 4.02, National Institute of Justice), розділ за розділом, на одному змодельованому наборі інцидентів (`cgstat()`, `gmoran()`, `nnidx()`, `fzmode()`, `nnhclu()` і ще 5).
* Геостатистика й просторова епідеміологія: варіограми й кригінг, а також моделі показників на рівні територій із просторовою залежністю (`vgemp()`, `vgfit()`, `okrge()`, `bkrig()`, `krigcv()` і ще 19).
* Інструменти оцінювання ризику й предиктивна поліцейська діяльність: справедливість шкали ризику між групами, її калібрування та аудит правила предиктивної поліцейської діяльності (`fairdf()`, `tmpaud()`, `calaud()`, `scrdsp()`, `lipaud()` і ще 32).
* Прогнози ризику методами статистичного навчання: прогноз бінарного результату (невдача після звільнення) за предикторами кримінальної історії процедурами Берка (Berk, 2016) (`cartr()`, `rfcls()`, `cnftab()`, `sgbst()`, `xpimp()` і ще 1).
* Лічильні дані, показники, концентрація й опубліковані таблиці: лічильна регресія, стандартизовані показники, таблиці спряженості, концентрація злочинності, латентна злочинність і таблиці, опубліковані за інтервалами (`cntreg()`, `grprr()`, `dastd()`, `sirex()`, `ctabx()` і ще 11).
* Таблиці змін, дрейф між випусками й карти регіонів: таблиці «рік до року» в кількох форматах, тести того, що новий випуск даних досі схожий на попередній, і перевірки карти регіонів (`yoysmry()`, `yoywr()`, `drftks()`, `drftpsi()`, `drftchisq()` і ще 4).
* Опис таблиці та збереження її категорій: профілі data frame, таблиці частот і кореляцій і захист від категорій, які непомітно змінюються (`profcols()`, `inlhist()`, `freqtbl()`, `cortbl()`, `topcors()` і ще 20).
* Алгоритми навчання, пресети й дані, більші за пам'ять: регресія зі штрафом і випадкові ліси, написані в самому пакеті, перевірки перед підгонкою моделі та зведення даних, прочитаних за один прохід (`enpath()`, `lgtreg()`, `rfor()`, `suplrn()`, `cartr()` і ще 31).
* Причинні оцінки й регресійний розрив: double machine learning, балансування, чутливість оцінки до невиміряного та регресійний розрив (`dmlx()`, `ulcate()`, `cbatt()`, `smdbal()`, `evlx()` і ще 22).
* Експерименти й оцінювання політики: рандомізація, потужність, фальсифікаційні тести, різниця різниць, подієві дослідження й синтетичний контроль (`rndalc()`, `blkprm()`, `pwranv()`, `pwrsim()`, `falsctl()` і ще 16).
* Події в часі: зараження, тренди й оперативна робота: самозбудні процеси, тренди, точки зміни, аналіз виживаності, прогнози та інші методи для подій у часі (`hwkfit()`, `hwkres()`, `hwksim()`, `trndrr()`, `stpcp()` і ще 29).
* Зовнішні таблиці: одинадцять стовпців таблиці crimedata, прочитані у власну форму пакета, причому кожен відсутній стовпець названо в повідомленні про помилку (`crimesch()`, `clncolnms()`).
* Опитування й зведені статистики: оцінки за опитуваннями з урахуванням їхнього дизайну та зведені статистики, на яких побудовано решту пакета (`svymx()`, `svypci()`, `svyqual()`, `rscchi()`, `strsmp()` і ще 21).
* Здоров'я й добробут корінних народів: таблиці здоров'я й добробуту Перших націй, інуїтів і метисів (`sctidy()`, `scests()`, `qltyrcd()`, `limfrom()`, `indgap()` і ще 21).
* Забруднення повітря й слід обчислень: розсіювання забрудника, приписаний йому тягар хвороб, а також витрати енергії та вуглецю на виконання аналізу (`plmfld()`, `attrfrac()`, `mortdisp()`, `polbrdn()`, `polbrdarea()` і ще 6).
* Вплив довкілля та злочинність: дизайни, що оцінюють ефект впливу довкілля на злочинність (`ppmlfe()`, `ivfe()`, `ppmlcf()`, `expgmm()`, `windiv()` і ще 19).
* Екологічні злочини, панельні дані й пошуково-рятувальні роботи: панельні моделі й тести, що застосовуються до екологічних злочинів, і теорія пошуку, на якій ґрунтується план пошуково-рятувальної операції (`lmdix()`, `fepnl()`, `pcdtst()`, `gmmpnl()`, `wsctst()` і ще 3).
* Шкалювання й ідеальні точки: показники згоди та методи шкалювання, що розміщують виборців, суддів чи пункти на прямій або на площині (`votagr()`, `amscal()`, `bbscal()`, `optcls()`, `ordocl()` і ще 58).
* Багатовимірне шкалювання та його невизначеність: класичне, метричне й порядкове шкалювання, порівняння Прокруста, індивідуальні відмінності та бутстреп-оцінка невизначеності (`procrs()`, `indscl()`, `scboot()`).
* Звіти органів нагляду за поліцією та відкриті дані: розбір тексту звітів наглядових органів за полями й завантаження таблиць із сервісу відкритих даних проєкту (`ovrtxt()`, `ovrdte()`, `ovrsch()`, `ovrpar()`, `ovrsoc()` і ще 8).
* Сліди взуття, зображення й порівняння голосу: порівняння слідів взуття та зображень і відношення правдоподібності в судовій фоноскопії (`pngrd()`, `svgpng()`, `pnmrd()`, `shprep()`, `thrbin()` і ще 11).
* Оперативна діяльність поліції, дорожній рух і моделі ДТП: оперативні дані й дані про дорожній рух поліцейської служби, скринінг безпеки дорожнього руху та моделі кількості й тяжкості ДТП (`erlq()`, `erlcmp()`, `erlcyc()`, `erlinf()`, `erlrel()` і ще 46).
* Допоміжні функції для графіків, доведення й решта: спільні для пакета допоміжні функції для графіків, теореми, на яких ґрунтується функція, і функції, що не ввійшли до жодного іншого посібника (`plotevgrid()`, `plotcoh()`, `proof()`, `updchk()`, `hwpwr()`).

## Алгоритми

Кожен метод тут опубліковано й процитовано на його сторінці довідки. Пакет додає до кожного ретельну реалізацію: аргументи перевіряються в R і ще раз у скомпільованих ядрах, величини, що в очевидній формулі переповнюються або втрачають точність через віднімання близьких чисел, обчислюються в стійкій формі, а більшість функцій спирається на тотожності чи межі, доведені в Lean, які називає `proof()`.

## Швидкість

`dev/bench.R` вимірює час кожної функції порівняно з усіма знайденими пакетами, що обчислюють ту саму величину, на фіксованих вхідних даних із заданим seed і на розмірах, що трапляються на практиці, попередньо перевіривши, що обидва дають однакові значення; `dev/bench-net.R` робить те саме для мережевих функцій. Пошук цих пакетів, із поясненням, чому кожен кандидат обчислює чи не обчислює ту саму величину, наведено в [inst/bench/counterparts.csv](https://github.com/rootcoder007/crimlab/blob/main/inst/bench/counterparts.csv) (створюється `dev/cpart.R`). Якщо жоден пакет не обчислює величину, функцію порівнюють за часом із rmorie або з реалізацією формули на базовому R. Таблиці, з машиною, її навантаженням під час кожного запуску та розкидом за трьома запусками, — це [inst/bench/bench.md](https://github.com/rootcoder007/crimlab/blob/main/inst/bench/bench.md) (і `bench.csv`) та `inst/bench/net.csv`. Списки нижче створюють ті самі скрипти з цих таблиць. Просторові функції та алгоритми навчання мають власні таблиці швидкості, `inst/bench/sp.csv` (`dev/bench-sp.R`) і `inst/bench/dml.csv`; усі три називають свої стовпці однаково.

Швидші, щонайменше на десяту частину, за будь-який інший знайдений пакет, що обчислює ту саму величину, на кожному виміряному розмірі: `gtmp()`, `mixlr()`, `cllr()`, `cllrmin()`, `eceplt()`, `clrsmp()`.

Не швидші за інший пакет принаймні на одному виміряному розмірі: `kinidx()`, `patidx()`, `lrcal()`.

Не знайдено іншого пакета, що обчислює ту саму величину, тож немає твердження про швидкість порівняно з іншими: `vodtst()`, `orrisk()`, `outtst()`, `dspbm()`, `dyadrt()`, `expbnd()`, `misrd()`, `rtmhs()`, `incap()`, `incapr()`, `sellab()`, `losbnd()`, `sntbnd()`, `hzdsel()`, `lrpost()`, `dbsrch()`, `tipplt()`, `proof()`. З них порівняно з rmorie: швидші на кожному виміряному розмірі: `vodtst()`, `orrisk()`, `outtst()`, `dspbm()`, `dyadrt()`, `expbnd()`, `misrd()`, `rtmhs()`, `incapr()`, `sellab()`, `losbnd()`, `sntbnd()`, `hzdsel()`; не швидша принаймні на одному розмірі: `incap()`. Порівняно з реалізацією формули на базовому R: швидші на кожному виміряному розмірі: `dbsrch()`, `proof()`; не швидші принаймні на одному розмірі: `lrpost()`, `tipplt()`.

Мережі, порівняно з igraph, sna, tnet і netmem: швидші, щонайменше на десяту частину, за будь-який пакет, що обчислює ту саму міру, на кожному виміряному розмірі, якщо враховувати лише обчислення міри на графі, який інший пакет уже побудував: `ntcls()`, `ntevc()`, `ntcmp()`, `ntlvn()`, `ntmod()`, `ntbrk()`, `coofg()`. Не швидші принаймні на одному розмірі за цим підрахунком: `ntdeg()`, `ntbtw()`, `ntcore()`; з них, якщо враховувати побудову графа іншого пакета з тих самих міток, яку включає час crimlab, швидша на кожному розмірі: `ntcore()`. Іншого пакета не знайдено: `ntchg()`.

## Життєвий цикл

Експериментальний: назви функцій, аргументи й результати можуть змінитися до версії 1.0. `NEWS.md` фіксує кожну зміну.

## Встановлення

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

Щоб пізніше оновити команду, виконайте `crimlab update`: вона оновлює копію з Homebrew за допомогою brew, називає пакетний менеджер, якому належить будь-яка інша пакетована копія, і замінює копію, встановлену скриптами встановлення, найновішим випуском, перевіреним за його підписаним `SHA256SUMS`. Якщо GitHub недоступний, файли випуску також роздаються за адресою `https://crimlab.dev/rel` (щоденна копія останнього випуску); `CRIMLAB_BASE=https://crimlab.dev/rel` спрямовує туди скрипти встановлення.

Java (Maven Central): `io.github.rootcoder007:crimlab`. Debian, Ubuntu та openSUSE: [репозиторії openSUSE Build Service](https://build.opensuse.org/package/show/home:rootcoder007/crimlab) (команди на `crimlab.dev`).

Пакетові R потрібен компілятор C++17 і жодних пакетів R, крім тих, що постачаються разом із R.

Програми на C і C++ компонуються з тими самими ядрами напряму — див. [Використання з C і C++](#using-it-from-c-and-c) нижче.

<a id="using-it-from-c-and-c"></a>

## Використання з C і C++

R — лише один із інтерфейсів до ядер, а не умова їх використання. Кожна статистика — це проста функція C у `src/crimlab.h`: жодні винятки не перетинають межу, жодна пам'ять не виділяється за вас, і ніщо в ній не знає про R. Програма командного рядка й пакет R викликають ті самі функції.

Два способи підключення:

```bash
# CMake
find_package(crimlab REQUIRED)
target_link_libraries(app PRIVATE crimlab::crimlab)
```

```sh
# pkg-config
cc $(pkg-config --cflags crimlab) app.c $(pkg-config --libs crimlab) -o app
```

Обидва потребують один раз зібрати й встановити бібліотеку:

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
sudo cmake --install build            # lib, header, .pc and CMake config
```

`make -C cli install` робить те саме без CMake, і саме це використовують пакети дистрибутивів. Обидва способи встановлюють `crimlab.h` до `include/crimlab/`, тож рядок підключення — `#include <crimlab.h>`.

Повна програма, перевірена зі встановленою бібліотекою:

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

Три властивості інтерфейсу; усі вони зазначені в заголовковому файлі й перевіряються тестом у `tests/`:

- **Коди повернення, а не винятки.** `CLAB_OK` і `CLAB_EARG`, `CLAB_EDOM`, `CLAB_EINTR`, `CLAB_ENOMEM`; `clab_strerror(code)` дає текстовий опис. Хибний аргумент — це значення, яке ви перевіряєте, а не longjmp чи throw.
- **Кожним масивом володіє сторона, що викликає.** Вхідні дані — це вказівники, які ви передаєте, вихідні — вказівники, пам'ять під які виділяєте ви. Бібліотека не виділяє нічого, що вам довелося б звільняти.
- **Переривання — у ваших руках.** `clab_onintr(f, ev)` приймає предикат, який опитують довгі цикли; саме так Ctrl-C у R досягає ядра повторної вибірки (resampling). Хост на C чи C++ передає власний предикат або NULL, щоб ніколи не зупинятися.

`clab_jrun(name, json)` — інша точка входу: увесь інтерфейс командного рядка в одному виклику, оголошений поряд у `jrun.h`, що повертає відповідь у JSON. Використовуйте його, якщо потрібні обробка аргументів і пресети `crimlab`; використовуйте функції `clab_*`, якщо потрібні числа.

## Приклади

### Диспропорції в роботі поліції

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

### Рівень розкриття

```r
# both offence types clear better in B, yet B's aggregate rate is lower
clrsmp(clra = c(minor = 90, serious = 20), reca = c(minor = 100, serious = 50),
       clrb = c(minor = 19, serious = 60), recb = c(minor = 20, serious = 140))
```

### Виконання покарань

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

### Статистика збігу ДНК

```r
# match probability with the Balding-Nichols correction
gtmp(p = c(D3 = 0.1, vWA = 0.2), q = c(0.3, NA), hom = c(FALSE, TRUE),
     theta = 0.03)

# a likelihood ratio needs a prior before it is a probability
lrpost(lr = 1e6, prior = 1 / 5e6)

# a match found by searching a database
dbsrch(mp = 1e-9, n = 5e6, pop = 3e7)
```

### Спорідненість, батьківство й суміші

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

### Якість відношень правдоподібності

```r
same <- c(50, 200, 8, 0.5)
diff <- c(0.01, 0.2, 1.5, 0.001)
cllr(same, diff)
cllrmin(same, diff)
lrcal(same, diff)
tipplt(same, diff)
eceplt(same, diff)
```

### Мережі співучасті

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

### Просторові вхідні дані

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

Площинні функції припускають декартові координати в одній одиниці довжини й повертають довжини в цій одиниці; функції з аргументом `lonlat` самі проєктують довготу й широту в метри (рівновелика проєкція відносно центру точок) і повертають центри в градусах; функції, що приймають прямокутник дослідження (`win`), приймають лише площинні координати. Усі вони двовимірні.

### Гарячі точки, простір-час і шлях до злочину (journey to crime)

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

### Просторові ваги й автокореляція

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

### Близькі повтори, гарячі точки, сканування й просторова регресія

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

### Інструменти оцінювання ризику, сліди, час і перевірки даних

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

### Аудит інструментів оцінювання ризику й предиктивної поліцейської діяльності

```r
d <- fairsim(4000, nareas = 24, bias = 0.5, seed = 1)  # a known disparity
fairdf(d$det, d$group, base = "A")$tab[, c("group", "dp", "di", "dilo", "dihi")]
calaud(d$area, d$risk, d$det, d$group, nperm = 499, seed = 1)$groups
scrdsp(d$risk, d$group)$anova
nsbnd(c(a = 0.35, b = 0.55), a = 0.1, b = 0.2)$pairs   # ordered under noise?
impfpr(p = c(a = 0.3, b = 0.5), ppv = 0.6, fnr = 0.25)  # Chouldechova
oaxbd(d$risk, d$truth, d$group, ref = "A")$dec
```

### Перевірка звітів і вхідних даних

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

### Доведення

```r
proof("vodtst")
```

## Перевірка доведень

Файли Lean 4 містяться в `inst/lean` (встановлюються до `system.file("lean", package = "crimlab")`). Зі встановленим [elan](https://github.com/leanprover/elan):

```sh
cd inst/lean
lake exe cache get   # prebuilt Mathlib, about 5 GB
lake build
```

Збірка без помилок і без `sorry` і є перевіркою.

## Подяки

crimlab стоїть на плечах дослідниць і дослідників, які нанесли цю царину на карту задовго до нього. Методи належать їм, кожна сторінка довідки називає джерело, а там, де їхня праця вплинула на пакет більше, ніж може передати цитата, її названо нижче.

* Оцінювачі психічного благополуччя корінних народів ґрунтуються на концептуальних рамках професорки Сюзанн Стюарт (Suzanne Stewart; Перша нація єллоунайф-дене) і професорки Анджели Машфорд-Прінгл (Angela Mashford-Pringle; Перша нація Тіміскамінг) з Waakebiness-Bryce Institute for Indigenous Health при Dalla Lana School of Public Health Торонтського університету. Будь-яка помилка в перетворенні їхніх рамок на оцінювачі — помилка пакета, а не їхня.
* Функції оцінювання політики та їхні графіки (подієві дослідження, поетапне впровадження, панель Гудмена-Бейкона, результати за когортами, перевірки з вилученням по одному (leave-one-out) і перестановні перевірки) наслідують дизайни досліджень професорки Анхели Сорро Медіни (Ángela Zorro Medina) щодо реформи кримінального процесу (Zorro Medina 2020; Acosta, Mejia і Zorro Medina 2023).
* `gologt()` підганяє порядкові логіт-моделі, нахили яких можуть різнитися за порогами, — кумулятивні або за суміжними категоріями. `acatlg()` і `bayord()` (і `gologt(fam = "acat")`) підганяють форму із суміжними категоріями методом максимальної правдоподібності та за допомогою апостеріорних вибірок; це та форма, передбачені ймовірності якої відтворюють опубліковані O'Connell і Laniyonu (2025) для рівнів оцінювання ризику у федеральних в'язницях Канади. Тести просторової залежності в залишках за територіальними одиницями (`gmoran()`, `lmspd()`) наслідують те, як професор Айобамі Ланійону (Ayobami Laniyonu, 2018) використав I Морана та тести множників Лагранжа.
* Міри запасу й потоку для контингенту місць позбавлення волі (`stkflw()`: середня добова чисельність, середня тривалість перебування й тотожність, що їх пов'язує) взято з книги Лакнера *A Manual of Statistical Sampling Methods for Corrections Planners* (1976).
* `mndla()` оцінює поміщення в одиночне тримання у світлі Правил Нельсона Мандели (Mandela Rules). Якщо години поза камерою записано, функція пропонує операційне визначення, яке професорка Джейн Б. Спротт (Jane B. Sprott) і почесний професор Ентоні Н. Дуб (Anthony N. Doob) застосували до перебування в Structured Intervention Units Канади ([Sprott і Doob 2021](https://www.crimsl.utoronto.ca/sites/www.crimsl.utoronto.ca/files/TortureSolitarySIUsSprottDoob23Feb2021_0.pdf)); прочитання таблиць одиночного тримання Онтаріо, у яких публікуються тривалості й позначки, належить самому пакету. Їхні доповіді та робота Structured Intervention Unit Implementation Advisory Panel, яку очолював професор Дуб, лягли в основу наведених тут аналізів таблиць Онтаріо. Пресети за таблицями афідевіта професора Дуба у справі *Canadian Civil Liberties Association et al. v. The Attorney General of Canada* (Федеральний суд, справа T-539-20, 2020) відтворюють його аналізи звільнень, потоку ув'язнених і віку (`grprr()`, `stkflw()`); його запитання — чи йде позбавлення волі слідом за злочинністю — `xcser()` і `stpcp()` ставлять двом рядам. `rvwtim()`, `entcmp()` і `dmvar()` перетворюють на загальні функції аналізи із Sprott і Doob (2021) та із Sprott, Doob і Iftene (2021), що стосуються переглядів, годин поза камерою й рішень Independent External Decision Makers.
* Пресети читають таблиці, які публікують державні органи: Міністерство генерального соліситора (Ministry of the Solicitor General) Онтаріо (одиночне тримання та смерті під вартою, з Offender Tracking Information System), Special Investigations Unit, Toronto Police Service, Correctional Service of Canada і Statistics Canada. Перевірка опублікованого контрасту проти кожного маркування його таблиці (`relchk()`) бере свій приклад із виправлення, опублікованого Ontario Human Rights Commission у 2023 році.
* Результати було перевірено за цими пакетами R, і з ними ж порівнювалася швидкість: bacondecomp, cobalt, DasGuptR, data.table, ddml, DemoDecomp, did, DRDID, EValue, Familias, fixest, forensim, forrel, geosphere, glmnet, grf, igraph, MatchIt, mlr3, netmem, paramlink, pedtools, ranger, relSim, sna, spatstat, spdep, SuperLearner, survey, tmle, tnet і WeightIt.

Дякуємо також людям, які приділили свій час: Уве Лігґесу (Uwe Ligges) та його колегам у CRAN; Єруну Оомсу (Jeroen Ooms) — за R-universe; Маркові Педгему (Mark Padgham) і Мауро Лепоре (Mauro Lepore) в рецензуванні rOpenSci, чиї рецензії та інструменти сформували тутешні перевірки; спільноті Fedora, і особливо її системним адміністраторам, — за допомогу з COPR; супровідникам CRAN Task Views і колекцій пакетів дистрибутивів, які відповідали на запити й розглядали їх; і всім, хто рецензував цю роботу до того, як вона стала пакетом.

Дякуємо бібліотекам Торонтського університету за доступ до літератури, на яку спирається цей пакет.

І Томасу (Тому) Баклі-Г'юстону, чий Tattoy просуває текстові інтерфейси далі, ніж більшість із нас наважується; Рене Ребе, чий T2 SDE тримає живою незалежну дистрибуцію; і Франку Леманщику, чий Awesome-OS зацікавився пакуванням цієї роботи: за те, що вони тримають на плаву незручний, незалежний край цієї екосистеми, і за розмови, що починаються, коли бібліотека там з'являється.


## Цитування

> Ruhela, V. S. *crimlab: Statistical Toolkit for Criminology and Sociolegal Research.*
> R package. <https://github.com/rootcoder007/crimlab>

`citation("crimlab")` видає цей запис із роком і версією встановленого пакета.

## Ліцензія

Copyright 2026 Vansh Singh Ruhela (`rootcoder007`). GNU General Public License, версія 3 або пізніша; див. `COPYING`. Ідентифікатор SPDX — `GPL-3.0-or-later`.

## Python та інші мови

`py/` містить пакет Python, також названий crimlab, який компілює ті самі ядра з `src/` і надає ті самі функції, назви аргументів і результати, за винятком чотирьох функцій, доступних лише в R: `frmdl()`, `lrmdl()`, `gaopt()` і `rfimp()`. Його тести звіряють кожне число з пакетом R. Він не має залежностей часу виконання. Встановіть його за допомогою `pip install crimlab` або з клону за допомогою `pip install ./py`; див. `py/README.md` про те, як вхідні дані зіставляються за іменами, і про нечисленні відмінності від R.

Документація кожної функції будь-якою мовою — це її сторінка довідки R: `help(crimlab.vodtst)` у Python (формули в LaTeX, `.. math::`), `go doc crimlab.Vodtst`, Javadoc для `Fns.vodtst(json)`, типізований експорт за замовчуванням пакета npm і документація Rust (формули набрано KaTeX на docs.rs) містять її позначення, формули, дисперсію, алгоритм, припущення й посилання; `crimlab help FN` виводить їх у командному рядку, а `man crimlab-fn` містить їх усі.

`cli/` збирає програму командного рядка `crimlab` і бібліотеку libcrimlab, єдина точка входу якої `clab_jrun()` (`cli/jrun.h`) запускає функцію пакета за її іменем у R з аргументами у вигляді об'єкта JSON і повертає результат у JSON, із перевірками й повідомленнями R. Її викликають пакети Go, Rust, Java і JavaScript у `bindings/`, а також більшість функцій пакета Python. Вона містить усі експортовані функції пакета R, крім семи, доступних лише в R: `frmdl()`, `lrmdl()`, `gaopt()`, `rfimp()` і сеансовий реєстр оперативних пресетів (`opsreg()`, `opsdel()`, `opswr()`). `plot()` для результату теж є лише в R; решта графічних функцій будь-якою мовою повертає дані, які вони малюють. `plotsvg` малює їх у SVG, а `plotpng` — у PNG (`scale`, `dpi`, `file`), власним растеризатором і штриховим шрифтом пакета; `svgpng` перетворює SVG-текст цих графіків на PNG. `crimlab -l` перелічує наявні функції та їхні аргументи, а `cli/test.tsv` містить значення, які для них дає пакет R (`dev/clref.R`), і з ними звіряється кожен інтерфейс. Попередження, яке видав би R, повертається в результаті як `warnings` — масив його повідомлень. Поза R матриця — це масив її рядків, без назв рядків і стовпців, тож результат називає свої стовпці так само, як R для безіменної матриці; а аргумент, який R приймає як функцію (`stat` у `bandx()`), не має відповідника.

    crimlab orrisk --or 2 --rate 0.1 --share 0.3
    echo '{"from": ["a", "a", "b"], "to": ["b", "c", "c"]}' | crimlab ntdeg -j

Функція з випадковим результатом приймає `seed` поза R, де немає генератора R, з якого його можна було б узяти.

<!-- source: README.md SHA256 4bd7302bcbdd3f507002e010dbe43d7d60b5bb97c26eb599228d1018b0031e0b -->
