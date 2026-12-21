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

[English](https://github.com/rootcoder007/crimlab/blob/main/README.md) · [简体中文](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_zh.md) · [繁體中文](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_zh-TW.md) · [日本語](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ja.md) · [한국어](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ko.md) · [Türkçe](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_tr.md) · [Русский](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ru.md) · [Tiếng Việt](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_vi.md) · [ไทย](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_th.md) · [Deutsch](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_de.md) · [Español](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_es.md) · [Français](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_fr.md) · [Українська](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_uk.md) · [Polski](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_pl.md) · [Português (Brasil)](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_pt-BR.md) · **العربية** · [فارسی](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_fa.md) · [Bahasa Indonesia](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_id.md) · [Italiano](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_it.md)
· [Ελληνικά](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_el.md) · [മലയാളം](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ml.md) · [Roman Urdu](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ur-Latn.md) · [Română](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ro.md) · [Български](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_bg.md)

*قد تتأخر هذه الترجمة عن ملف README الإنجليزي؛ والنسخة الإنجليزية هي المرجع المعتمد.*

</div>

</div>

مقدِّرات واختبارات وفحوص لبيانات أجهزة الشرطة والمحاكم والسجون ومسوح
الإيذاء الجنائي (victimisation surveys) والمختبرات الجنائية. تجري
الحسابات في نواة مُصرَّفة بلغة C++17 ذات واجهة C بسيطة (`src/crimlab.h`)؛
وتتحقق دوال R من وسائطها ثم تستدعيها. وحيث يكون لمتطابقة أو حدٍّ برهانٌ
متحقَّق منه آليًا في Lean، تذكر `proof()` اسم المبرهنة.

![crimlab في دقيقة واحدة: جدول veil of darkness، ونسبة أرجحية منشورة تُفحص مقابل كل تسمية ممكنة لجدولها، ومفارقة في معدلات الحل، وتدقيق للفئات، وجدول متقاطع مع فترة لمقدار الارتباط فيه، وتقلّب الإيداع، وتوزيع لاحق من نسبة أرجحية، والبؤر الساخنة، والارتباط الذاتي المكاني، وبرنامج سطر الأوامر، والمبرهنات التي تقوم عليها دالة](https://raw.githubusercontent.com/rootcoder007/crimlab/main/man/figures/demo.svg)

استخدمه لاختبار سجلٍّ لعمليات الإيقاف بحثًا عن التفاوت، ولوزن أدلة الحمض
النووي والأدلة القائمة على الدرجات (score-based)، ولتقييم سياسة أو تجربة،
ولتدقيق درجة خطورة، ولتقدير الإيذاء الجنائي من NCVS، ولوصف الأحكام
والمسارات الإجرامية والاحتجاز وأماكن الجريمة. يستعرض
`vignette("crimlab")` بعض العائلات (التفاوتات، والعلوم الجنائية، والعمل
الشرطي، والمؤسسات الإصلاحية، والشبكات، والأماكن، وأدوات تقييم الخطورة،
والإعدادات المسبقة (presets)، وصحة الشعوب الأصلية، والرسوم والبراهين)؛
أما الأدلة الأخرى، على الموقع الإلكتروني، فتتناول كل عائلة على حدة.

## بيانات الإدخال

تعمل معظم الدوال على بيانات مُلخَّصة؛ وتأخذ أخرى سجلات (صفٌّ واحد لكل
شخص أو قضية أو واقعة أو معاملة أو مقابلة):

* أعداد حسب المجموعة: عمليات الإيقاف، والتفتيش، واستخدام القوة، والجرائم
  المسجلة والمحلولة، والسكان، والجناة والضحايا؛
* نتائج فردية مرمَّزة 0 أو 1، مع مجموعة أو قرار لكل شخص: الإفراج، والحكم،
  والإدانة من جديد؛
* ترددات الأليلات والأنماط الجينية في موضع واحد أو أكثر (loci)؛
* نسب أرجحية من مقارنات تحقق معروفة المصدر؛
* شبكات في صورة قوائم حواف من التسميات (من ارتكب الجريمة مع من، ومن مرّر
  ماذا إلى من)، أو جداول وقائع تسرد الجناة في كل واقعة؛
* مواقع نقطية للوقائع، مستوية أو بخطوط الطول والعرض (متجهات أو جداول أو
  نقاط sf)، مع الأوقات أو الأوزان أو الأعداد حسب المنطقة؛
* درجات خطورة مع النتائج والمجموعات، وقياسات الأدلة الأثرية، ونوافذ زمنية
  للأحداث، وأرقام منشورة، وفروق بين أزواج متطابقة، وأعداد عبر الزمن.

## النطاق

يتناول كل دليل عائلة واحدة من الدوال، معروضةً مع أمثلتها ورسومها؛
و`vignette("crimlab")` هو الجولة العامة. فيما يلي كل دليل مع أولى الدوال
التي يعرضها.
* التفاوتات والمعايير المرجعية وفحص رقم منشور: اختبارات التفاوت في عمليات
  الإيقاف ونتائجها، وفحوص للتأكد من أن نسبة أو جدولًا منشورًا يقول ما يُفهم
  منه (`vodtst()`، `orrisk()`، `outtst()`، `thrtst()`، `ibench()` و6 أخرى).
* الأدلة الجنائية والمحاسبة الجنائية: نسب الأرجحية للمقارنات الجنائية،
  ومدى معايرة النظام الذي يصدرها، والرسوم التي تُظهر ذلك، واختبارات القوائم
  المالية والدفاتر (`gtmp()`، `lrpost()`، `cllr()`، `cllrmin()`، `lrcal()`
  و55 أخرى).
* الإحصاء الجنائي: طرائق كتاب *Handbook of Forensic Statistics* (Banks
  وKafadar وKaye وTackett، محررون، 2020، CRC)، بترتيب فصوله، كما يحسبها
  crimlab (`smlci()`، `bbxerr()`، `rndtst()`، `lrdec()`، `scrlr()` و6
  أخرى).
* تعرّف شهود العيان، وعلم السموم، وعلم التحلّل (taphonomy): أداء طوابير
  العرض (lineups)، ومعايرة طريقة سُمّية، وإعادة التوزيع بعد الوفاة والزمن
  المنقضي منذ الوفاة، وتعاطي الكحول والمخدرات (`lnroc()`، `lnsize()`،
  `txcal()`، `lodimp()`، `pmrrat()` و10 أخرى).
* العمل الشرطي، والجريمة المسجلة لدى الشرطة، والردع: معدلات حل الجرائم،
  وحدود التعرض، وجسامة الجريمة والإبلاغ عنها، وكيف يردع خطر التفتيش أو
  القبض (`clrsmp()`، `expbnd()`، `misrd()`، `rtmhs()`، `crsev()` و8 أخرى).
* الطوابير والتوظيف وتوزيع الدوريات: كم متلقي بلاغات ومُرسِل وضابط دورية
  يحتاج إليه منحنى طلب معيّن (`erlq()`، `erlstf()`، `erlpri()`، `ptstaf()`،
  `shmin()` و2 أخريان).
* السلامة المرورية: التعرض والفرز وتحليل قبل-بعد: إنفاذ قوانين المرور
  وتحليل السلامة المرورية كما في *Highway Safety Manual* الصادر عن AASHTO
  (الطبعة الأولى، 2010) (`trfx()`، `trfgr()`، `crtrt()`، `crsev()`،
  `nbreg()` و3 أخرى).
* المؤسسات الإصلاحية والاحتجاز وتدفق القضايا في المحاكم: التعطيل
  (incapacitation)، وحدود آثار الأحكام، والمخزون والتدفق في الاحتجاز وفي
  تراكم القضايا، والعزل (segregation) في ضوء قواعد مانديلا (`incap()`،
  `incapr()`، `sellab()`، `losbnd()`، `sntbnd()` و12 أخرى).
* تقلّب الإيداع وتعقّد التنبيهات: كم مرة يُنقل الشخص المحتجز خلال سنة، وكم
  تنبيهًا يحمل سجله، وما الذي يترتب على الأمرين (`plcvol()`، `alrtcx()`،
  `otpyr()`، `cntmix()`، `cxvol()` و3 أخرى).
* النماذج المختلطة: مقطع عشوائي لمتغير نتيجة متصل، إلى جانب نماذج الأعداد
  والنماذج الثنائية (`hlmfit()`، `cntmix()`، `mlvlgt()`).
* المحاكم وإصدار الأحكام ومسار الحياة: تصاميم تعتمد على تساهل القضاة،
  ونماذج إصدار الأحكام، ومنحنى العمر والجريمة، والخطر التراكمي، ومسار
  منظومة العدالة (`jdgiv()`، `jmono()`، `mmshr()`، `pscred()`، `gologt()`
  و21 أخرى).
* شبكات الاشتراك الجنائي: بناء شبكة اشتراك جنائي وقياس من يحتل موقعًا
  مركزيًا فيها (`coofg()`، `ntdeg()`، `ntbtw()`، `ntcls()`، `ntevc()` و6
  أخرى).
* الهندسة المكانية والقياس المركزي (centrography): المسافات، والإسقاطات،
  والمراكز، والقطوع الناقصة، وسائر الهندسة التي ينطلق منها التحليل المكاني
  للجريمة (`hvdist()`، `cgstat()`، `cgmedn()`، `webpt()`، `sdell()` و29
  أخرى).
* هندسة النقاط والخرائط: إحداثيات مكتوبة بصيغة WKT، ومواصفة الخريطة
  مرسومة في ملف HTML واحد مكتفٍ بذاته يُفتح دون أي اتصال بالشبكة
  (`ptwkt()`، `svgmap()`، `lfspec()`).
* التحليل المكاني للجريمة: البؤر الساخنة والعناقيد والتكرار القريب (near
  repeats): البؤر الساخنة، والتجميع العنقودي، وإحصاءات المسح، واختبارات
  التكرار القريب، وأسطح كثافة الجريمة (`knxnr()`، `kdsurf()`، `dbscn()`،
  `hsper()`، `ebshr()` و33 أخرى).
* التحليل المكاني على نمط CrimeStat: إجراءات دليل *CrimeStat IV* لـLevine
  (الإصدار 4.02، National Institute of Justice)، فصلًا فصلًا، على نمط
  وقائع محاكى واحد (`cgstat()`، `gmoran()`، `nnidx()`، `fzmode()`،
  `nnhclu()` و5 أخرى).
* الإحصاء الجغرافي والوبائيات المكانية: المخططات التباينية (variograms)
  والكريغينغ (kriging)، ونماذج المعدلات على مستوى المناطق مع الاعتماد
  المكاني (`vgemp()`، `vgfit()`، `okrge()`، `bkrig()`، `krigcv()` و19
  أخرى).
* أدوات تقييم الخطورة والشرطة التنبؤية: إنصاف درجة الخطورة بين المجموعات،
  ومعايرتها، وتدقيقات قاعدة من قواعد الشرطة التنبؤية (`fairdf()`،
  `tmpaud()`، `calaud()`، `scrdsp()`، `lipaud()` و32 أخرى).
* التنبؤ بالخطورة بالتعلم الإحصائي: التنبؤ بنتيجة ثنائية (الإخفاق بعد
  الإفراج) من متنبئات السوابق الجنائية بإجراءات Berk (2016) (`cartr()`،
  `rfcls()`، `cnftab()`، `sgbst()`، `xpimp()` و1 أخرى).
* الأعداد والمعدلات والتركّز والجداول المنشورة: انحدار الأعداد، والمعدلات
  المعيارية، والجداول المتقاطعة، وتركّز الجريمة، والرقم الأسود (dark
  figure)، والجداول المنشورة في فئات (`cntreg()`، `grprr()`، `dastd()`،
  `sirex()`، `ctabx()` و11 أخرى).
* جداول التغير، والانجراف بين الإصدارات، وخرائط المناطق: جداول سنة بسنة
  بعدة صيغ، واختبارات لكون الإصدار الجديد من البيانات لا يزال يشبه
  سابقه، وفحوص خريطة المناطق (`yoysmry()`، `yoywr()`، `drftks()`،
  `drftpsi()`، `drftchisq()` و4 أخرى).
* وصف جدول والحفاظ على فئاته سليمة: ملامح إطار البيانات، وجداول التكرار
  والارتباط، وضمانات ضد الفئات التي تتغير بصمت (`profcols()`، `inlhist()`،
  `freqtbl()`، `cortbl()`، `topcors()` و20 أخرى).
* نماذج التعلم والإعدادات المسبقة والبيانات الأكبر من الذاكرة: الانحدار
  المعاقَب والغابات مكتوبة داخل الحزمة، وفحوص قبل ملاءمة النموذج، وملخصات
  لبيانات تُقرأ في مرور واحد (`enpath()`، `lgtreg()`، `rfor()`، `suplrn()`،
  `cartr()` و31 أخرى).
* التقديرات السببية وانحدار الانقطاع: double machine learning، والموازنة،
  وحساسية التقدير لما لم يُقَس، وانحدار الانقطاع (regression
  discontinuity) (`dmlx()`، `ulcate()`، `cbatt()`، `smdbal()`، `evlx()`
  و22 أخرى).
* التجارب وتقييم السياسات: التوزيع العشوائي، والقوة الإحصائية، واختبارات
  التفنيد، والفرق في الفروق، ودراسات الحدث، والضوابط التركيبية
  (`rndalc()`، `blkprm()`، `pwranv()`، `pwrsim()`، `falsctl()` و16 أخرى).
* الأحداث عبر الزمن: العدوى والاتجاهات والعمليات: العمليات ذاتية الإثارة،
  والاتجاهات، ونقاط التغير، وتحليل البقاء، والتنبؤات، وسائر طرائق الأحداث
  عبر الزمن (`hwkfit()`، `hwkres()`، `hwksim()`، `trndrr()`، `stpcp()` و29
  أخرى).
* جداول من الخارج: الأعمدة الأحد عشر لجدول crimedata مقروءة إلى الصيغة
  الخاصة بالحزمة، مع تسمية أي عمود مفقود في رسالة الخطأ (`crimesch()`،
  `clncolnms()`).
* المسوح والإحصاءات الوصفية: تقديرات المسوح مع تصميمها، والإحصاءات
  الوصفية التي يُبنى عليها باقي الحزمة (`svymx()`، `svypci()`،
  `svyqual()`، `rscchi()`، `strsmp()` و21 أخرى).
* صحة الشعوب الأصلية ورفاهها: جداول صحة ورفاه الأمم الأولى (First
  Nations) والإنويت والميتيس (`sctidy()`، `scests()`، `qltyrcd()`،
  `limfrom()`، `indgap()` و21 أخرى).
* تلوث الهواء والبصمة الحسابية: انتشار ملوِّث، والعبء الصحي المنسوب إليه،
  وتكلفة الطاقة والكربون لإجراء تحليل (`plmfld()`، `attrfrac()`،
  `mortdisp()`، `polbrdn()`، `polbrdarea()` و6 أخرى).
* التعرض البيئي والجريمة: تصاميم تقدّر أثر التعرض البيئي في الجريمة
  (`ppmlfe()`، `ivfe()`، `ppmlcf()`، `expgmm()`، `windiv()` و19 أخرى).
* الجرائم البيئية، والبيانات الطولية (panels)، والبحث والإنقاذ: نماذج
  واختبارات البيانات الطولية المستخدمة في الجرائم البيئية، ونظرية البحث
  التي تقوم عليها خطة بحث وإنقاذ (`lmdix()`، `fepnl()`، `pcdtst()`،
  `gmmpnl()`، `wsctst()` و3 أخرى).
* القياس والنقاط المثالية (ideal points): درجات الاتفاق وطرائق القياس التي
  تضع الناخبين أو القضاة أو البنود على خط أو في مستوى (`votagr()`،
  `amscal()`، `bbscal()`، `optcls()`، `ordocl()` و58 أخرى).
* القياس متعدد الأبعاد وعدم اليقين فيه: القياس الكلاسيكي والمتري والترتيبي،
  ومقارنة Procrustes، والفروق الفردية، وعدم اليقين بالمعاينة التمهيدية
  (bootstrap) (`procrs()`، `indscl()`، `scboot()`).
* تقارير الرقابة على الشرطة والبيانات المفتوحة: قراءة نص تقارير الرقابة على
  الشرطة إلى حقول، وتحميل جداول من خدمة البيانات المفتوحة للمشروع
  (`ovrtxt()`، `ovrdte()`، `ovrsch()`، `ovrpar()`، `ovrsoc()` و8 أخرى).
* آثار الأحذية والصور ومقارنة الأصوات: مقارنة آثار الأحذية والصور، ونسب
  الأرجحية في المقارنة الجنائية للأصوات (`pngrd()`، `svgpng()`، `pnmrd()`،
  `shprep()`، `thrbin()` و11 أخرى).
* العمليات الشرطية والمرور ونماذج الحوادث: بيانات العمليات والمرور لجهاز
  شرطة، وفرز السلامة المرورية، ونماذج أعداد الحوادث وجسامتها (`erlq()`،
  `erlcmp()`، `erlcyc()`، `erlinf()`، `erlrel()` و46 أخرى).
* أدوات الرسم المساعدة والبراهين وما تبقى: أدوات الرسم المساعدة المشتركة في
  الحزمة، والمبرهنات التي تقوم عليها دالة، والدوال التي لا يضمّها أي دليل
  آخر (`plotevgrid()`، `plotcoh()`، `proof()`، `updchk()`، `hwpwr()`).

## الخوارزميات

كل طريقة هنا طريقة منشورة، يُستشهد بها في صفحة المساعدة الخاصة بها. وما
تضيفه الحزمة هو تنفيذ متأنٍّ لكل منها: تُفحص الوسائط في R ثم مرة أخرى في
النوى المُصرَّفة، وتُحسب الكميات التي تفيض أو يحدث فيها إلغاء عددي في الصيغة
البديهية بصيغة مستقرة، وتستند معظم الدوال إلى متطابقات أو حدود مُبرهَنة في
Lean، تذكرها `proof()`.

## السرعة

يقيس `dev/bench.R` زمن كل دالة مقابل كل حزمة أخرى وُجدت تحسب الكمية
نفسها، على مدخلات ثابتة مولَّدة من بذرة وبأحجام تُصادَف في الممارسة، بعد
التحقق من أن الاثنتين تعطيان القيم نفسها؛ ويفعل `dev/bench-net.R` الشيء
نفسه لدوال الشبكات. ونتيجة البحث عن تلك الحزم، مع سبب كون كل مرشحة تحسب
الكمية نفسها أو لا تحسبها، موجودة في
[inst/bench/counterparts.csv](https://github.com/rootcoder007/crimlab/blob/main/inst/bench/counterparts.csv) (يكتبه
`dev/cpart.R`). وحيث لا تحسب أي حزمة كميةً ما، يُقاس زمن الدالة مقابل
rmorie أو مقابل تنفيذ للصيغة بـbase R. والجداول، مع الجهاز وحمله أثناء كل
تشغيل والتشتت عبر ثلاثة تشغيلات، هي
[inst/bench/bench.md](https://github.com/rootcoder007/crimlab/blob/main/inst/bench/bench.md) (و`bench.csv`)
و`inst/bench/net.csv`. والقوائم أدناه تكتبها السكربتات نفسها من تلك
الجداول. وللدوال المكانية ونماذج التعلم جداول سرعة خاصة بها،
`inst/bench/sp.csv` (`dev/bench-sp.R`) و`inst/bench/dml.csv`؛ وتسمّي
الجداول الثلاثة أعمدتها بالطريقة نفسها.

<!-- bench start: written by dev/bench.R -->
أسرع، بعُشر على الأقل، من كل حزمة أخرى وُجدت تحسب الكمية نفسها، في كل حجم قيس: `gtmp()`، `mixlr()`، `cllr()`، `cllrmin()`، `eceplt()`، `clrsmp()`.

ليست أسرع من حزمة أخرى في حجم ما من الأحجام المقيسة: `kinidx()`، `patidx()`، `lrcal()`.

لم توجد حزمة أخرى تحسب الكمية نفسها، فلا ادعاء بالسرعة مقارنةً بغيرها: `vodtst()`، `orrisk()`، `outtst()`، `dspbm()`، `dyadrt()`، `expbnd()`، `misrd()`، `rtmhs()`، `incap()`، `incapr()`، `sellab()`، `losbnd()`، `sntbnd()`، `hzdsel()`، `lrpost()`، `dbsrch()`، `tipplt()`، `proof()`. ومن بين هذه، مقارنةً بـrmorie: أسرع في كل حجم قيس: `vodtst()`، `orrisk()`، `outtst()`، `dspbm()`، `dyadrt()`، `expbnd()`، `misrd()`، `rtmhs()`، `incapr()`، `sellab()`، `losbnd()`، `sntbnd()`، `hzdsel()`؛ ليست أسرع في حجم ما: `incap()`. ومقارنةً بتنفيذ للصيغة بـbase R: أسرع في كل حجم قيس: `dbsrch()`، `proof()`؛ ليست أسرع في حجم ما: `lrpost()`، `tipplt()`.
<!-- bench end -->

<!-- netbench start: written by dev/bench-net.R -->
الشبكات، مقابل igraph وsna وtnet وnetmem: أسرع، بعُشر على الأقل، من كل حزمة تحسب المقياس نفسه، في كل حجم قيس، مع احتساب المقياس فقط على رسم بياني بنته الحزمة الأخرى مسبقًا: `ntcls()`، `ntevc()`، `ntcmp()`، `ntlvn()`، `ntmod()`، `ntbrk()`، `coofg()`. ليست أسرع في حجم ما بهذا الاحتساب: `ntdeg()`، `ntbtw()`، `ntcore()`؛ ومن بين هذه، مع احتساب بناء رسم الحزمة الأخرى من التسميات نفسها، وهو ما يتضمنه زمن crimlab، أسرع في كل حجم: `ntcore()`. لم توجد حزمة أخرى: `ntchg()`.
<!-- netbench end -->

## دورة الحياة

تجريبية: قد تتغير أسماء الدوال ووسائطها ونتائجها قبل الإصدار 1.0. ويسجّل
`NEWS.md` كل تغيير.

## التثبيت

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

لتحديث الأمر لاحقًا، شغّل `crimlab update`: فهو يرقّي نسخة Homebrew عبر
brew، ويذكر اسم مدير الحزم الذي يملك أي نسخة محزَّمة أخرى، ويستبدل
بالنسخة التي أنشأتها سكربتات التثبيت أحدثَ إصدار، بعد التحقق منه مقابل
ملف `SHA256SUMS` الموقَّع الخاص به. وحين يتعذر الوصول إلى GitHub، تُقدَّم
ملفات الإصدار أيضًا على `https://crimlab.dev/rel` (نسخة يومية من أحدث
إصدار)؛ ويوجّه `CRIMLAB_BASE=https://crimlab.dev/rel` سكربتات التثبيت إلى
هناك.

Java (Maven Central): `io.github.rootcoder007:crimlab`. Debian وUbuntu وopenSUSE: [مستودعات openSUSE Build Service](https://build.opensuse.org/package/show/home:rootcoder007/crimlab) (الأوامر على `crimlab.dev`).

تحتاج حزمة R إلى مُصرِّف C++17، ولا تحتاج إلى أي حزمة R غير تلك التي تأتي
مع R.

تربط برامج C وC++ النوى نفسها مباشرة — انظر
[استخدامه من C وC++](#using-it-from-c-and-c) أدناه.

<a id="using-it-from-c-and-c"></a>

## استخدامه من C وC++

R واجهة أمامية واحدة للنوى، وليس شرطًا لها. كل إحصاءة دالة C بسيطة في
`src/crimlab.h` — لا تعبر أي استثناءات الحدود، ولا تُحجز أي ذاكرة نيابةً
عنك، ولا شيء فيها يعرف عن R. ويستدعي برنامج سطر الأوامر وحزمة R الدوال
نفسها.

طريقتان لاستخدامه:

```bash
# CMake
find_package(crimlab REQUIRED)
target_link_libraries(app PRIVATE crimlab::crimlab)
```

```sh
# pkg-config
cc $(pkg-config --cflags crimlab) app.c $(pkg-config --libs crimlab) -o app
```

تحتاج كلتاهما إلى بناء المكتبة وتثبيتها مرة واحدة:

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
sudo cmake --install build            # lib, header, .pc and CMake config
```

يؤدي `make -C cli install` المهمة نفسها دون CMake، وهو ما تستخدمه حزم
التوزيعات. وكلاهما يثبّت `crimlab.h` تحت `include/crimlab/`، لذا يكون سطر
التضمين `#include <crimlab.h>`.

برنامج كامل، متحقَّق منه مقابل المكتبة المثبتة:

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

ثلاث خصائص للواجهة، ينص عليها الملف الرأسي كلها ويختبرها الاختبار الموجود
في `tests/`:

- **رموز إرجاع، لا استثناءات.** `CLAB_OK` و`CLAB_EARG` و`CLAB_EDOM`
  و`CLAB_EINTR` و`CLAB_ENOMEM`؛ وتعطي `clab_strerror(code)` وصفها بالكلمات.
  الوسيط الخاطئ قيمة تفحصها أنت، وليس أبدًا longjmp أو throw.
- **المستدعي يملك كل مصفوفة.** المدخلات مؤشرات تمررها أنت، والمخرجات
  مؤشرات تحجزها أنت. لا تحجز المكتبة شيئًا يلزمك تحريره.
- **المقاطعات بيدك.** تأخذ `clab_onintr(f, ev)` دالة شرطية تستطلعها الحلقات
  الطويلة، وبهذه الطريقة يصل Ctrl-C في R إلى نواة إعادة المعاينة. ويمرر
  المضيف المكتوب بـC أو C++ دالته الخاصة، أو NULL كي لا يتوقف أبدًا.

`clab_jrun(name, json)` هي نقطة الدخول الأخرى: واجهة سطر الأوامر كلها في
استدعاء واحد، مُصرَّح بها في `jrun.h` بجوارها، وتعيد إجابة بصيغة JSON.
استخدمها حين تريد معالجة `crimlab` للوسائط وإعداداته المسبقة؛ واستخدم دوال
`clab_*` حين تريد الأرقام.

## أمثلة

### التفاوتات في العمل الشرطي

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

### معدلات حل الجرائم

```r
# both offence types clear better in B, yet B's aggregate rate is lower
clrsmp(clra = c(minor = 90, serious = 20), reca = c(minor = 100, serious = 50),
       clrb = c(minor = 19, serious = 60), recb = c(minor = 20, serious = 140))
```

### المؤسسات الإصلاحية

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

### إحصاءات تطابق الحمض النووي

```r
# match probability with the Balding-Nichols correction
gtmp(p = c(D3 = 0.1, vWA = 0.2), q = c(0.3, NA), hom = c(FALSE, TRUE),
     theta = 0.03)

# a likelihood ratio needs a prior before it is a probability
lrpost(lr = 1e6, prior = 1 / 5e6)

# a match found by searching a database
dbsrch(mp = 1e-9, n = 5e6, pop = 3e7)
```

### القرابة والأبوة والخلائط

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

### أداء نسب الأرجحية

```r
same <- c(50, 200, 8, 0.5)
diff <- c(0.01, 0.2, 1.5, 0.001)
cllr(same, diff)
cllrmin(same, diff)
lrcal(same, diff)
tipplt(same, diff)
eceplt(same, diff)
```

### شبكات الاشتراك الجنائي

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

### المدخلات المكانية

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

تفترض الدوال المستوية إحداثيات ديكارتية بوحدة طول واحدة وتعيد الأطوال بتلك
الوحدة؛ أما الدوال التي لها وسيط `lonlat` فتُسقط خطوط الطول والعرض إلى
أمتار بنفسها (بإسقاط متساوي المساحة حول مركز النقاط) وتعيد المراكز
بالدرجات؛ والدوال التي تأخذ مستطيل دراسة (`win`) لا تقبل إلا إحداثيات
مستوية. وكلها ثنائية الأبعاد.

### البؤر الساخنة والزمكان والرحلة إلى الجريمة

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


### الأوزان المكانية والارتباط الذاتي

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
### التكرار القريب والبؤر الساخنة والمسوح والانحدار المكاني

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

### أدوات تقييم الخطورة والأدلة الأثرية والزمن وفرز البيانات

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

### تدقيقات أدوات تقييم الخطورة والشرطة التنبؤية

```r
d <- fairsim(4000, nareas = 24, bias = 0.5, seed = 1)  # a known disparity
fairdf(d$det, d$group, base = "A")$tab[, c("group", "dp", "di", "dilo", "dihi")]
calaud(d$area, d$risk, d$det, d$group, nperm = 499, seed = 1)$groups
scrdsp(d$risk, d$group)$anova
nsbnd(c(a = 0.35, b = 0.55), a = 0.1, b = 0.2)$pairs   # ordered under noise?
impfpr(p = c(a = 0.3, b = 0.5), ppv = 0.6, fnr = 0.25)  # Chouldechova
oaxbd(d$risk, d$truth, d$group, ref = "A")$dec
```

### فحص التقارير والمدخلات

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

### البراهين

```r
proof("vodtst")
```

## التحقق من البراهين

ملفات Lean 4 موجودة في `inst/lean` (وتُثبَّت تحت
`system.file("lean", package = "crimlab")`). مع تثبيت
[elan](https://github.com/leanprover/elan):

```sh
cd inst/lean
lake exe cache get   # prebuilt Mathlib, about 5 GB
lake build
```

البناء دون أي خطأ ودون `sorry` هو التحقق.

## شكر وتقدير

يقف crimlab على أكتاف الباحثين الذين رسموا خريطة هذا الميدان قبله بزمن
طويل. فالطرائق طرائقهم، وكل صفحة مساعدة تذكر المصدر، وحيث شكّل عملهم
الحزمة بما يتجاوز ما يمكن لاستشهاد أن يحمله، فهو مذكور أدناه.

* تتبع مقدِّرات العافية النفسية لدى الشعوب الأصلية أُطرَ البروفيسورة Suzanne
  Stewart (Yellowknives Dene First Nation) والبروفيسورة Angela
  Mashford-Pringle (Timiskaming First Nation)، من Waakebiness-Bryce
  Institute for Indigenous Health في Dalla Lana School of Public Health
  بجامعة تورنتو. وأي خطأ في تحويل أطرهما إلى مقدِّرات يقع على الحزمة لا
  عليهما.
* تتبع دوال تقييم السياسات ورسومها (دراسات الحدث، والتبني المتدرج، ولوحة
  Goodman-Bacon، ونتائج الأفواج، وفحوص leave-one-out والتبديل) تصاميمَ
  دراسات البروفيسورة Ángela Zorro Medina حول إصلاح الإجراءات الجنائية
  (Zorro Medina 2020؛ Acosta وMejia وZorro Medina 2023).
* تلائم `gologt()` نماذج لوجيت ترتيبية قد تختلف ميولها بحسب العتبة، تراكمية
  أو ذات فئات متجاورة. وتلائم `acatlg()` و`bayord()` (و`gologt(fam = "acat")`)
  صيغة الفئات المتجاورة، بالأرجحية العظمى وبسحوبات من التوزيع
  اللاحق؛ وهي الصيغة التي تعيد احتمالاتُها المتنبأ بها إنتاجَ ما ينشره
  O'Connell وLaniyonu (2025) لمستويات تقييم الخطورة في السجون الفدرالية
  الكندية. وتتبع اختبارات الاعتماد المكاني في بواقي المناطق (`gmoran()`،
  `lmspd()`) الاستخدامَ الذي قام به البروفيسور Ayobami Laniyonu (2018)
  لمؤشر Moran's I ولاختبارات مضاعف لاغرانج.
* مقاييس المخزون والتدفق لمجتمع المحتجزين (`stkflw()`: متوسط عدد النزلاء
  اليومي، ومتوسط مدة الإقامة، والمتطابقة التي تربط بينهما) هي مقاييس كتاب
  Lakner *A Manual of Statistical Sampling Methods for Corrections
  Planners* (1976).
* تقرأ `mndla()` إيداعات العزل في ضوء قواعد مانديلا. وحيث تكون الساعات خارج
  الزنزانة مسجلة، تقدّم التعريف الإجرائي الذي طبّقته البروفيسورة Jane B.
  Sprott والبروفيسور الفخري Anthony N. Doob على فترات الإقامة في Structured
  Intervention Units في كندا ([Sprott و
  Doob 2021](https://www.crimsl.utoronto.ca/sites/www.crimsl.utoronto.ca/files/TortureSolitarySIUsSprottDoob23Feb2021_0.pdf))؛
  أما قراءة جداول العزل في أونتاريو، التي تنشر المدد والتنبيهات، فهي من
  عمل الحزمة نفسها. وقد أثرت تقاريرهما، وعمل Structured Intervention Unit
  Implementation Advisory Panel الذي ترأسه البروفيسور Doob، في تحليلات
  جداول أونتاريو هنا. وتعيد الإعدادات المسبقة المبنية على جداول الإفادة
  المشفوعة باليمين (affidavit) للبروفيسور Doob في قضية *Canadian Civil
  Liberties Association et al. v. The Attorney General of Canada* (Federal
  Court file T-539-20, 2020) إنتاجَ تحليلاته للإفراجات ولتدفق السجناء
  وللعمر (`grprr()`، `stkflw()`)؛ أما سؤاله، هل يتبع السجنُ الجريمةَ،
  فتطرحه `xcser()` و`stpcp()` على سلسلتين. وتجعل `rvwtim()` و`entcmp()`
  و`dmvar()` من تحليلات Sprott وDoob (2021) وSprott وDoob وIftene (2021)
  للمراجعات وللساعات خارج الزنزانة ولقرارات Independent External Decision
  Makers دوالَّ عامة.
* تقرأ الإعدادات المسبقة جداول تنشرها جهات عامة: وزارة Solicitor General
  في أونتاريو (العزل والوفيات في الاحتجاز، من Offender Tracking
  Information System)، وSpecial Investigations Unit، وToronto Police
  Service، وCorrectional Service of Canada، وStatistics Canada. ويأخذ فحص
  تباين منشور مقابل كل تسمية ممكنة لجدوله (`relchk()`) حالته من التصحيح
  الذي نشرته Ontario Human Rights Commission عام 2023.
* تم التحقق من النتائج مقابل حزم R هذه، وقورنت السرعة بها: bacondecomp،
  cobalt، DasGuptR، data.table، ddml، DemoDecomp، did، DRDID، EValue،
  Familias، fixest، forensim، forrel، geosphere، glmnet، grf، igraph،
  MatchIt، mlr3، netmem، paramlink، pedtools، ranger، relSim، sna،
  spatstat، spdep، SuperLearner، survey، tmle، tnet وWeightIt.

والشكر أيضًا للأشخاص الذين منحوا من وقتهم: Uwe Ligges وزملاؤه في CRAN؛
وJeroen Ooms، على R-universe؛ وMark Padgham وMauro Lepore، في مراجعة
rOpenSci، اللذان شكّلت مراجعاتهما وأدواتهما الفحوصَ هنا؛ ومجتمع Fedora،
وبخاصة مديرو أنظمته، على مساعدتهم في COPR؛ ومشرفو CRAN Task Views
ومجموعات حزم التوزيعات الذين ردّوا على الطلبات وراجعوها؛ وكل من راجع هذا
العمل قبل أن يصبح حزمة.

والشكر لمكتبات جامعة تورنتو (University of Toronto Libraries) على إتاحة
الوصول إلى الأدبيات التي تستند إليها هذه الحزمة.

وشكرًا لتوماس (توم) باكلي-هيوستن، الذي يدفع Tattoy واجهات النص إلى أبعد مما يحاوله معظمنا؛ ورينيه رِيبه، الذي يُبقي T2 SDE توزيعةً مستقلة على قيد الحياة؛ وفرانك ليمانشيك، الذي أبدى Awesome-OS اهتمامًا بحزم هذا العمل: لأنهم يُبقون الطرف المستقل والعصيّ على هذا النظام البيئي قائمًا، وللأحاديث التي تبدأ حين تظهر المكتبة هناك.


## الاستشهاد

> Ruhela, V. S. *crimlab: Statistical Toolkit for Criminology and Sociolegal Research.*
> R package. <https://github.com/rootcoder007/crimlab>

يعطي `citation("crimlab")` هذا المدخل مع سنة الحزمة المثبتة وإصدارها.

## الترخيص

Copyright 2026 Vansh Singh Ruhela (`rootcoder007`). GNU General Public
License, version 3 or later؛ انظر `COPYING`. ومعرّف SPDX هو
`GPL-3.0-or-later`.

## Python ولغات أخرى

يحتوي `py/` على حزمة Python، اسمها crimlab أيضًا، تُصرِّف النوى نفسها من
`src/` وتقدّم الدوال نفسها وأسماء الوسائط نفسها والنتائج نفسها، باستثناء
أربع دوال موجودة في R فقط: `frmdl()` و`lrmdl()` و`gaopt()` و`rfimp()`.
وتتحقق اختباراتها من كل رقم مقابل حزمة R. وليست لها اعتماديات وقت تشغيل.
ثبّتها بالأمر `pip install crimlab`، أو من نسخة مستنسخة بالأمر `pip install
./py`؛ وانظر `py/README.md` لمعرفة كيفية مطابقة المدخلات بالاسم والفروق
القليلة عن R.

وثائق كل دالة في كل لغة هي صفحة مساعدتها في R: إن `help(crimlab.vodtst)`
في Python (الصيغ بـLaTeX، `.. math::`)، و`go doc crimlab.Vodtst`، وJavadoc
الخاص بـ`Fns.vodtst(json)`، والتصدير الافتراضي المُنمَّط لحزمة npm، ووثائق
Rust (الصيغ منضَّدة بـKaTeX على docs.rs) تحمل ترميزها وصيغها وتباينها
وخوارزميتها وافتراضاتها ومراجعها؛ ويطبعها `crimlab help FN` في سطر الأوامر،
ويضمها `man crimlab-fn` جميعًا.

يبني `cli/` برنامج سطر الأوامر `crimlab` والمكتبة libcrimlab، التي تشغّل
نقطةُ دخولها الوحيدة `clab_jrun()` (`cli/jrun.h`) دالةً من الحزمة باسمها في
R ووسائطها في كائن JSON، وتعيد نتيجتها بصيغة JSON، مع فحوص R ورسائله.
وتستدعيها حزم Go وRust وJava وJavaScript الموجودة تحت `bindings/`، وكذلك
معظم دوال حزمة Python. وهي تضم كل دالة مُصدَّرة من حزمة R باستثناء سبع
موجودة في R فقط: `frmdl()` و`lrmdl()` و`gaopt()` و`rfimp()` وسجلّ الجلسة
للإعدادات المسبقة للعمليات (`opsreg()`، `opsdel()`، `opswr()`). و`plot()`
لنتيجةٍ ما خاصة بـR كذلك؛ أما دوال الرسم الأخرى فتعيد في كل لغة البيانات
التي ترسمها. ويرسمها `plotsvg` بصيغة SVG و`plotpng` بصيغة PNG (`scale`،
`dpi`، `file`)، بالمُنقِّط (rasteriser) والخط الخطّي (stroke font) الخاصين بالحزمة؛ ويحوّل
`svgpng` نص SVG لهذه الرسوم إلى PNG. ويسرد `crimlab -l` الدوال التي يضمها
ووسائطها، ويحتوي `cli/test.tsv` على القيم التي تعطيها حزمة R لها
(`dev/clref.R`)، والتي تُختبر مقابلها كل واجهة أمامية. والتحذير الذي كان R
سيصدره يُعاد في النتيجة بوصفه `warnings`، وهي مصفوفة من رسائله. وخارج R،
تكون المصفوفة (matrix) مصفوفةً (array) من صفوفها، دون أسماء صفوف أو أعمدة،
لذا تسمّي النتيجة أعمدتها كما يفعل R لمصفوفة غير مسماة؛ والوسيط الذي يأخذه
R على أنه دالة (`stat` في `bandx()`) لا مقابل له.

    crimlab orrisk --or 2 --rate 0.1 --share 0.3
    echo '{"from": ["a", "a", "b"], "to": ["b", "c", "c"]}' | crimlab ntdeg -j

الدالة التي تكون نتيجتها عشوائية تأخذ `seed` خارج R، حيث لا يوجد مولّد من
مولّدات R لاستخراجه منه.

<!-- source: README.md SHA256 4bd7302bcbdd3f507002e010dbe43d7d60b5bb97c26eb599228d1018b0031e0b -->
