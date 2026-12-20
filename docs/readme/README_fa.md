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

[English](https://github.com/rootcoder007/crimlab/blob/main/README.md) · [简体中文](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_zh.md) · [繁體中文](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_zh-TW.md) · [日本語](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ja.md) · [한국어](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ko.md) · [Türkçe](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_tr.md) · [Русский](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ru.md) · [Tiếng Việt](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_vi.md) · [ไทย](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_th.md) · [Deutsch](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_de.md) · [Español](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_es.md) · [Français](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_fr.md) · [Українська](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_uk.md) · [Polski](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_pl.md) · [Português (Brasil)](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_pt-BR.md) · [العربية](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ar.md) · **فارسی** · [Bahasa Indonesia](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_id.md) · [Italiano](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_it.md)
· [Ελληνικά](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_el.md) · [മലയാളം](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ml.md) · [Roman Urdu](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ur-Latn.md) · [Română](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ro.md) · [Български](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_bg.md)

*ممکن است این ترجمه از README انگلیسی عقب باشد؛ نسخهٔ انگلیسی معتبر است.*

</div>

</div>

برآوردگرها، آزمون‌ها و بررسی‌هایی برای داده‌های پلیس، دادگاه‌ها، زندان‌ها،
پیمایش‌های بزه‌دیدگی (victimisation surveys) و آزمایشگاه‌های پزشکی قانونی و
جنایی. محاسبات در یک هستهٔ کامپایل‌شدهٔ C++17 با یک رابط سادهٔ C
(`src/crimlab.h`) اجرا می‌شوند؛ تابع‌های R آرگومان‌های خود را بررسی می‌کنند و
آن را فرا می‌خوانند. هرجا یک اتحاد یا یک کران اثباتی ماشین‌وارسی‌شده در Lean
داشته باشد، `proof()` نام قضیه را می‌آورد.

![crimlab در یک دقیقه: یک جدول veil of darkness، یک نسبت شانس گزارش‌شده که در برابر همهٔ برچسب‌گذاری‌های ممکن جدولش بررسی می‌شود، یک پارادوکس نرخ کشف، یک ممیزی رده‌ها، یک جدول متقاطع با بازه‌ای برای میزان وابستگی‌اش، ناپایداری جابه‌جایی، یک توزیع پسین از یک نسبت درست‌نمایی، کانون‌های جرم، خودهمبستگی فضایی، برنامهٔ خط فرمان و قضیه‌های پشت یک تابع](https://raw.githubusercontent.com/rootcoder007/crimlab/main/man/figures/demo.svg)

از آن برای آزمودن نابرابری در یک پروندهٔ توقف‌ها، سنجیدن شواهد DNA و شواهد
مبتنی بر امتیاز (score-based)، ارزیابی یک سیاست یا یک کارآزمایی، ممیزی یک
امتیاز ریسک، برآورد بزه‌دیدگی از NCVS، و توصیف احکام، کارنامه‌های مجرمانه،
بازداشت و مکان‌های جرم استفاده کنید. `vignette("crimlab")` چند خانواده را
مرور می‌کند (نابرابری‌ها، علوم جنایی، پلیس‌داری، نظام زندان، شبکه‌ها، مکان‌ها،
ابزارهای ارزیابی ریسک، پیش‌تنظیم‌ها (presets)، سلامت بومیان، نمودارها و
اثبات‌ها)؛ راهنماهای دیگر، در وب‌سایت، هر خانواده را جداگانه بررسی می‌کنند.

## داده‌های ورودی

بیشتر تابع‌ها روی داده‌های خلاصه‌شده کار می‌کنند؛ برخی دیگر رکورد می‌گیرند (یک
سطر برای هر فرد، پرونده، رخداد، تراکنش یا مصاحبه):

* شمارش‌ها بر حسب گروه: توقف‌ها، بازرسی‌ها، موارد استفاده از زور، جرایم ثبت‌شده
  و کشف‌شده، ساکنان، مجرمان و بزه‌دیدگان؛
* پیامدهای فردی با کد 0 یا 1، همراه با یک گروه یا یک تصمیم برای هر فرد:
  آزادی، حکم، محکومیت دوباره؛
* بسامدهای آللی و ژنوتیپ‌ها در یک یا چند جایگاه ژنی (loci)؛
* نسبت‌های درست‌نمایی از مقایسه‌های اعتبارسنجی با منبع معلوم؛
* شبکه‌ها به‌صورت فهرست یال‌هایی از برچسب‌ها (چه کسی با چه کسی مرتکب جرم شد،
  چه کسی چه چیزی را به چه کسی داد)، یا جدول‌های رخداد که مجرمان هر رخداد را
  فهرست می‌کنند؛
* مکان‌های نقطه‌ای رخدادها، مسطح یا به‌صورت طول و عرض جغرافیایی (بردارها،
  جدول‌ها یا نقاط sf)، با زمان‌ها، وزن‌ها یا شمارش‌ها بر حسب ناحیه؛
* امتیازهای ریسک همراه با پیامدها و گروه‌ها، اندازه‌گیری‌های آثار، پنجره‌های
  زمانی رخدادها، ارقام گزارش‌شده، تفاضل‌های جفت‌های همتا و شمارش‌ها در طول
  زمان.

## دامنه

هر راهنما یک خانواده از تابع‌ها را با مثال‌ها و نمودارهایشان نشان می‌دهد؛
`vignette("crimlab")` گشت کلی است. در ادامه، هر راهنما با نخستین تابع‌هایی
که نشان می‌دهد.
* نابرابری‌ها، معیارهای مرجع و بررسی یک عدد گزارش‌شده: آزمون‌های نابرابری در
  توقف‌ها و پیامدها، و بررسی این‌که یک نسبت یا جدول منتشرشده همان چیزی را
  می‌گوید که از آن برداشت می‌شود (`vodtst()`، `orrisk()`، `outtst()`،
  `thrtst()`، `ibench()` و 6 تابع دیگر).
* شواهد جنایی و حسابداری قضایی: نسبت‌های درست‌نمایی برای مقایسه‌های جنایی،
  میزان کالیبره بودن سامانه‌ای که آن‌ها را گزارش می‌کند، نمودارهایی که این را
  نشان می‌دهند، و آزمون‌های صورت‌های مالی و دفاتر حساب (`gtmp()`،
  `lrpost()`، `cllr()`، `cllrmin()`، `lrcal()` و 55 تابع دیگر).
* آمار جنایی: روش‌های *Handbook of Forensic Statistics* (Banks، Kafadar،
  Kaye و Tackett، ویراستاران، 2020، CRC)، به ترتیب فصل‌هایش، آن‌گونه که
  crimlab محاسبه‌شان می‌کند (`smlci()`، `bbxerr()`، `rndtst()`، `lrdec()`،
  `scrlr()` و 6 تابع دیگر).
* شناسایی توسط شاهدان عینی، سم‌شناسی و تافونومی: عملکرد صف‌های شناسایی
  (lineups)، کالیبراسیون یک روش سم‌شناسی، بازتوزیع پس از مرگ و زمان سپری‌شده
  از مرگ، و مصرف الکل و مواد (`lnroc()`، `lnsize()`، `txcal()`، `lodimp()`،
  `pmrrat()` و 10 تابع دیگر).
* پلیس‌داری، جرایم ثبت‌شده توسط پلیس و بازدارندگی: نرخ‌های کشف، کران‌های
  مواجهه، شدت جرم و گزارش‌دهی، و این‌که خطر بازرسی یا دستگیری چگونه بازمی‌دارد
  (`clrsmp()`، `expbnd()`، `misrd()`، `rtmhs()`، `crsev()` و 8 تابع دیگر).
* صف‌ها، نیروی انسانی و تخصیص گشت: یک منحنی تقاضا به چند تلفن‌گیر، اعزام‌گر و
  مأمور گشت نیاز دارد (`erlq()`، `erlstf()`، `erlpri()`، `ptstaf()`،
  `shmin()` و 2 تابع دیگر).
* ایمنی جاده‌ای: مواجهه، غربالگری و پیش-پس: اجرای قوانین رانندگی و تحلیل
  ایمنی جاده‌ای مطابق *Highway Safety Manual* انجمن AASHTO (ویرایش اول،
  2010) (`trfx()`، `trfgr()`، `crtrt()`، `crsev()`، `nbreg()` و 3 تابع
  دیگر).
* نظام زندان، بازداشت و جریان پرونده‌ها در دادگاه: ناتوان‌سازی
  (incapacitation)، کران‌های اثر حکم، موجودی و جریان در بازداشت و انباشت
  پرونده‌های دادگاه، و انفرادی (segregation) در پرتو قواعد ماندلا
  (`incap()`، `incapr()`، `sellab()`، `losbnd()`، `sntbnd()` و 12 تابع دیگر).
* ناپایداری جابه‌جایی و پیچیدگی هشدارها: فرد بازداشتی در یک سال چند بار جابه‌جا
  می‌شود، یک رکورد چند هشدار دارد، و از هر دو چه نتیجه‌ای حاصل می‌شود
  (`plcvol()`، `alrtcx()`، `otpyr()`، `cntmix()`، `cxvol()` و 3 تابع دیگر).
* مدل‌های آمیخته: یک عرض از مبدأ تصادفی برای پیامد پیوسته، در کنار مدل‌های
  شمارشی و دودویی (`hlmfit()`، `cntmix()`، `mlvlgt()`).
* دادگاه‌ها، صدور حکم و مسیر زندگی: طرح‌های مبتنی بر سهل‌گیری قاضی، مدل‌های
  صدور حکم، منحنی سن-جرم، ریسک تجمعی و مسیر نظام عدالت (`jdgiv()`،
  `jmono()`، `mmshr()`، `pscred()`، `gologt()` و 21 تابع دیگر).
* شبکه‌های هم‌دستی در جرم: ساختن یک شبکهٔ هم‌دستی و سنجیدن این‌که چه کسی در آن
  مرکزی است (`coofg()`، `ntdeg()`، `ntbtw()`، `ntcls()`، `ntevc()` و 6 تابع
  دیگر).
* هندسهٔ فضایی و مرکزنگاری (centrography): فاصله‌ها، تصویرها، مراکز، بیضی‌ها و
  دیگر هندسه‌ای که تحلیل فضایی جرم از آن آغاز می‌شود (`hvdist()`،
  `cgstat()`، `cgmedn()`، `webpt()`، `sdell()` و 29 تابع دیگر).
* هندسهٔ نقاط و نقشه‌ها: مختصات نوشته‌شده به‌صورت WKT، و مشخصات نقشه که در
  قالب یک فایل HTML خودبسنده ترسیم می‌شود و بدون هیچ شبکه‌ای باز می‌شود
  (`ptwkt()`، `svgmap()`، `lfspec()`).
* تحلیل فضایی جرم: کانون‌های جرم، خوشه‌ها و تکرارهای نزدیک (near repeats):
  کانون‌های جرم، خوشه‌بندی، آماره‌های پویش، آزمون‌های تکرار نزدیک و سطوح چگالی
  جرم (`knxnr()`، `kdsurf()`، `dbscn()`، `hsper()`، `ebshr()` و 33 تابع
  دیگر).
* تحلیل فضایی به سبک CrimeStat: روال‌های راهنمای *CrimeStat IV* اثر Levine
  (نسخهٔ 4.02، National Institute of Justice)، فصل به فصل، روی یک الگوی
  رخداد شبیه‌سازی‌شده (`cgstat()`، `gmoran()`، `nnidx()`، `fzmode()`،
  `nnhclu()` و 5 تابع دیگر).
* زمین‌آمار و اپیدمیولوژی فضایی: واریوگرام‌ها و کریجینگ، و مدل‌های نرخ در سطح
  ناحیه با وابستگی فضایی (`vgemp()`، `vgfit()`، `okrge()`، `bkrig()`،
  `krigcv()` و 19 تابع دیگر).
* ابزارهای ارزیابی ریسک و پلیس پیش‌بین: انصاف یک امتیاز ریسک میان گروه‌ها،
  کالیبراسیون آن، و ممیزی‌های یک قاعدهٔ پلیس پیش‌بین (`fairdf()`، `tmpaud()`،
  `calaud()`، `scrdsp()`، `lipaud()` و 32 تابع دیگر).
* پیش‌بینی ریسک با یادگیری آماری: پیش‌بینی یک پیامد دودویی (شکست پس از آزادی)
  از پیش‌بین‌های سابقهٔ کیفری با رویه‌های Berk (2016) (`cartr()`، `rfcls()`،
  `cnftab()`، `sgbst()`، `xpimp()` و 1 تابع دیگر).
* شمارش‌ها، نرخ‌ها، تمرکز و جدول‌های منتشرشده: رگرسیون شمارشی، نرخ‌های
  استانداردشده، جدول‌های متقاطع، تمرکز جرم، رقم سیاه (dark figure) و
  جدول‌هایی که در بازه‌ها منتشر می‌شوند (`cntreg()`، `grprr()`، `dastd()`،
  `sirex()`، `ctabx()` و 11 تابع دیگر).
* جدول‌های تغییر، رانش میان انتشارها و نقشه‌های مناطق: جدول‌های سال‌به‌سال در
  چند قالب، آزمون‌هایی که نشان دهند انتشار تازهٔ داده‌ها هنوز به انتشار قبلی
  شبیه است، و بررسی‌های یک نقشهٔ مناطق (`yoysmry()`، `yoywr()`، `drftks()`،
  `drftpsi()`، `drftchisq()` و 4 تابع دیگر).
* توصیف یک جدول و دست‌نخورده نگه داشتن رده‌های آن: نیم‌رخ‌های یک data frame،
  جدول‌های فراوانی و همبستگی، و محافظ‌هایی در برابر رده‌هایی که بی‌صدا تغییر
  می‌کنند (`profcols()`، `inlhist()`، `freqtbl()`، `cortbl()`، `topcors()`
  و 20 تابع دیگر).
* یادگیرنده‌ها، پیش‌تنظیم‌ها و داده‌های بزرگ‌تر از حافظه: رگرسیون جریمه‌شده و
  جنگل‌هایی که در خود بسته نوشته شده‌اند، بررسی‌ها پیش از برازش یک مدل، و
  خلاصه‌های داده‌هایی که در یک گذر خوانده می‌شوند (`enpath()`، `lgtreg()`،
  `rfor()`، `suplrn()`، `cartr()` و 31 تابع دیگر).
* برآوردهای علّی و رگرسیون ناپیوستگی: double machine learning، توازن،
  حساسیت یک برآورد به آنچه اندازه‌گیری نشده، و رگرسیون ناپیوستگی
  (regression discontinuity) (`dmlx()`، `ulcate()`، `cbatt()`، `smdbal()`،
  `evlx()` و 22 تابع دیگر).
* آزمایش‌ها و ارزیابی سیاست: تصادفی‌سازی، توان آزمون، آزمون‌های ابطال،
  تفاضل در تفاضل‌ها، مطالعات رویداد و کنترل‌های ترکیبی (`rndalc()`،
  `blkprm()`، `pwranv()`، `pwrsim()`، `falsctl()` و 16 تابع دیگر).
* رویدادها در زمان: سرایت، روندها و عملیات: فرایندهای خودبرانگیخته، روندها،
  نقاط تغییر، تحلیل بقا، پیش‌بینی‌ها و دیگر روش‌ها برای رویدادها در زمان
  (`hwkfit()`، `hwkres()`، `hwksim()`، `trndrr()`، `stpcp()` و 29 تابع
  دیگر).
* جدول‌های بیرونی: یازده ستون یک جدول crimedata که به قالب خود بسته خوانده
  می‌شوند، و نام هر ستون غایب در پیام خطا آورده می‌شود (`crimesch()`،
  `clncolnms()`).
* پیمایش‌ها و آماره‌های خلاصه: برآوردهای پیمایشی همراه با طرح آن‌ها، و
  آماره‌های خلاصه‌ای که باقی بسته بر آن‌ها بنا شده است (`svymx()`،
  `svypci()`، `svyqual()`، `rscchi()`، `strsmp()` و 21 تابع دیگر).
* سلامت و بهزیستی بومیان: جدول‌های سلامت و بهزیستی ملت‌های نخستین (First
  Nations)، اینوئیت‌ها و متیس‌ها (`sctidy()`، `scests()`، `qltyrcd()`،
  `limfrom()`، `indgap()` و 21 تابع دیگر).
* آلودگی هوا و ردپای یک محاسبه: پراکنش یک آلاینده، بار سلامتی منتسب به آن، و
  هزینهٔ انرژی و کربن اجرای یک تحلیل (`plmfld()`، `attrfrac()`،
  `mortdisp()`، `polbrdn()`، `polbrdarea()` و 6 تابع دیگر).
* مواجههٔ محیطی و جرم: طرح‌هایی که اثر یک مواجههٔ محیطی بر جرم را برآورد
  می‌کنند (`ppmlfe()`، `ivfe()`، `ppmlcf()`، `expgmm()`، `windiv()` و 19
  تابع دیگر).
* جرایم زیست‌محیطی، داده‌های تابلویی و جست‌وجو و نجات: مدل‌ها و آزمون‌های
  تابلویی (panel) که برای جرایم زیست‌محیطی به کار می‌روند، و نظریهٔ جست‌وجو
  که پشتوانهٔ یک طرح جست‌وجو و نجات است (`lmdix()`، `fepnl()`، `pcdtst()`،
  `gmmpnl()`، `wsctst()` و 3 تابع دیگر).
* مقیاس‌بندی و نقاط آرمانی (ideal points): امتیازهای توافق و روش‌های
  مقیاس‌بندی که رأی‌دهندگان، قاضیان یا گویه‌ها را روی یک خط یا در یک صفحه قرار
  می‌دهند (`votagr()`، `amscal()`، `bbscal()`، `optcls()`، `ordocl()` و 58
  تابع دیگر).
* مقیاس‌بندی چندبعدی و عدم قطعیت آن: مقیاس‌بندی کلاسیک، متریک و ترتیبی،
  مقایسهٔ پروکروستس، تفاوت‌های فردی و عدم قطعیت بوت‌استرپ (`procrs()`،
  `indscl()`، `scboot()`).
* گزارش‌های نظارت بر پلیس و داده‌های باز: خواندن متن گزارش‌های نظارت بر پلیس
  به‌صورت فیلد، و بارگذاری جدول‌های سرویس دادهٔ باز پروژه (`ovrtxt()`،
  `ovrdte()`، `ovrsch()`، `ovrpar()`، `ovrsoc()` و 8 تابع دیگر).
* ردپای کفش، تصاویر و مقایسهٔ صدا: مقایسهٔ ردپای کفش و تصویر، و نسبت‌های
  درست‌نمایی مقایسهٔ جنایی صدا (`pngrd()`، `svgpng()`، `pnmrd()`، `shprep()`،
  `thrbin()` و 11 تابع دیگر).
* عملیات پلیس، ترافیک و مدل‌های تصادف: داده‌های عملیاتی و ترافیکی یک سازمان
  پلیس، غربالگری ایمنی جاده‌ای، و مدل‌های تعداد و شدت تصادف‌ها (`erlq()`،
  `erlcmp()`، `erlcyc()`، `erlinf()`، `erlrel()` و 46 تابع دیگر).
* ابزارهای کمکی نمودار، اثبات‌ها و باقی: ابزارهای کمکی نمودار که در بسته
  مشترک‌اند، قضیه‌های پشت یک تابع، و تابع‌هایی که در هیچ راهنمای دیگری نیامده‌اند
  (`plotevgrid()`، `plotcoh()`، `proof()`، `updchk()`، `hwpwr()`).

## الگوریتم‌ها

هر روشی در اینجا روشی منتشرشده است که در صفحهٔ راهنمای خود ارجاع داده شده است.
آنچه بسته می‌افزاید پیاده‌سازی دقیق هرکدام است: آرگومان‌ها در R و دوباره در
هسته‌های کامپایل‌شده بررسی می‌شوند، کمیت‌هایی که در فرمول بدیهی سرریز می‌کنند
یا دچار حذف عددی می‌شوند به شکلی پایدار محاسبه می‌شوند، و بیشتر تابع‌ها بر
اتحادها یا کران‌هایی تکیه دارند که در Lean اثبات شده‌اند و `proof()` نامشان را
می‌آورد.

## سرعت

`dev/bench.R` زمان هر تابع را در برابر هر بستهٔ دیگری که یافت شده و همان کمیت
را محاسبه می‌کند، روی ورودی‌های ثابت با بذر مشخص و در اندازه‌هایی که در عمل
پیش می‌آیند، می‌سنجد، پس از آن‌که بررسی کند هر دو مقادیر یکسانی می‌دهند؛
`dev/bench-net.R` همین کار را برای تابع‌های شبکه انجام می‌دهد. جست‌وجوی این
بسته‌ها، همراه با دلیل این‌که هر نامزد همان کمیت را محاسبه می‌کند یا نه، در
[inst/bench/counterparts.csv](https://github.com/rootcoder007/crimlab/blob/main/inst/bench/counterparts.csv) است (نوشتهٔ
`dev/cpart.R`). هرجا هیچ بسته‌ای کمیتی را محاسبه نکند، زمان تابع در برابر
rmorie یا یک پیاده‌سازی فرمول در base R سنجیده می‌شود. جدول‌ها، همراه با
دستگاه، بار آن در هر اجرا و پراکندگی در سه اجرا، عبارت‌اند از
[inst/bench/bench.md](https://github.com/rootcoder007/crimlab/blob/main/inst/bench/bench.md) (و `bench.csv`) و
`inst/bench/net.csv`. فهرست‌های زیر را همان اسکریپت‌ها از روی این جدول‌ها
می‌نویسند. تابع‌های فضایی و یادگیرنده‌ها جدول‌های سرعت جداگانه دارند،
`inst/bench/sp.csv` (`dev/bench-sp.R`) و `inst/bench/dml.csv`؛ هر سه ستون‌های
خود را یکسان نام‌گذاری می‌کنند.

<!-- bench start: written by dev/bench.R -->
سریع‌تر، دست‌کم به اندازهٔ یک‌دهم، از هر بستهٔ دیگری که یافت شده و همان کمیت را محاسبه می‌کند، در همهٔ اندازه‌های سنجیده‌شده: `gtmp()`، `mixlr()`، `cllr()`، `cllrmin()`، `eceplt()`، `clrsmp()`.

در برخی از اندازه‌های سنجیده‌شده سریع‌تر از بستهٔ دیگری نیست: `kinidx()`، `patidx()`، `lrcal()`.

هیچ بستهٔ دیگری که همان کمیت را محاسبه کند یافت نشد، پس ادعایی دربارهٔ سرعت نسبت به دیگران نیست: `vodtst()`، `orrisk()`، `outtst()`، `dspbm()`، `dyadrt()`، `expbnd()`، `misrd()`، `rtmhs()`، `incap()`، `incapr()`، `sellab()`، `losbnd()`، `sntbnd()`، `hzdsel()`، `lrpost()`، `dbsrch()`، `tipplt()`، `proof()`. از میان این‌ها، در مقایسه با rmorie: سریع‌تر در همهٔ اندازه‌های سنجیده‌شده: `vodtst()`، `orrisk()`، `outtst()`، `dspbm()`، `dyadrt()`، `expbnd()`، `misrd()`، `rtmhs()`، `incapr()`، `sellab()`، `losbnd()`، `sntbnd()`، `hzdsel()`؛ در برخی اندازه‌ها سریع‌تر نیست: `incap()`. در مقایسه با یک پیاده‌سازی فرمول در base R: سریع‌تر در همهٔ اندازه‌های سنجیده‌شده: `dbsrch()`، `proof()`؛ در برخی اندازه‌ها سریع‌تر نیست: `lrpost()`، `tipplt()`.
<!-- bench end -->

<!-- netbench start: written by dev/bench-net.R -->
شبکه‌ها، در برابر igraph، sna، tnet و netmem: سریع‌تر، دست‌کم به اندازهٔ یک‌دهم، از هر بسته‌ای که همان سنجه را محاسبه می‌کند، در همهٔ اندازه‌های سنجیده‌شده، با احتساب فقط خود سنجه روی گرافی که بستهٔ دیگر از پیش ساخته است: `ntcls()`، `ntevc()`، `ntcmp()`، `ntlvn()`، `ntmod()`، `ntbrk()`، `coofg()`. با این شیوهٔ احتساب، در برخی اندازه‌ها سریع‌تر نیست: `ntdeg()`، `ntbtw()`، `ntcore()`؛ از میان این‌ها، با احتساب ساختن گراف بستهٔ دیگر از همان برچسب‌ها، که زمان crimlab آن را در بر دارد، سریع‌تر در همهٔ اندازه‌ها: `ntcore()`. هیچ بستهٔ دیگری یافت نشد: `ntchg()`.
<!-- netbench end -->

## چرخهٔ عمر

آزمایشی: نام تابع‌ها، آرگومان‌ها و نتایج ممکن است پیش از نسخهٔ 1.0 تغییر کنند.
`NEWS.md` هر تغییر را ثبت می‌کند.

## نصب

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

برای به‌روزرسانی فرمان در آینده، `crimlab update` را اجرا کنید: این فرمان نسخهٔ
Homebrew را با brew ارتقا می‌دهد، نام مدیر بسته‌ای را که مالک هر نسخهٔ
بسته‌بندی‌شدهٔ دیگری است اعلام می‌کند، و نسخه‌ای را که اسکریپت‌های نصب ساخته‌اند
با تازه‌ترین انتشار جایگزین می‌کند، پس از بررسی آن در برابر `SHA256SUMS`
امضاشده‌اش. هنگامی که GitHub در دسترس نیست، فایل‌های انتشار در
`https://crimlab.dev/rel` نیز ارائه می‌شوند (رونوشتی روزانه از تازه‌ترین
انتشار)؛ `CRIMLAB_BASE=https://crimlab.dev/rel` اسکریپت‌های نصب را به آنجا
هدایت می‌کند.

Java (Maven Central): `io.github.rootcoder007:crimlab`. Debian، Ubuntu و openSUSE: [مخزن‌های openSUSE Build Service](https://build.opensuse.org/package/show/home:rootcoder007/crimlab) (فرمان‌ها در `crimlab.dev`).

بستهٔ R به یک کامپایلر C++17 نیاز دارد و به هیچ بستهٔ R دیگری جز آن‌هایی که
همراه R ارائه می‌شوند نیاز ندارد.

برنامه‌های C و C++ مستقیماً به همان هسته‌ها پیوند می‌خورند — بنگرید به
[استفاده از آن در C و C++](#using-it-from-c-and-c) در ادامه.

<a id="using-it-from-c-and-c"></a>

## استفاده از آن در C و C++

R یکی از واسط‌های هسته‌هاست، نه پیش‌نیاز آن‌ها. هر آماره یک تابع سادهٔ C در
`src/crimlab.h` است — هیچ استثنایی از مرز عبور نمی‌کند، هیچ حافظه‌ای از طرف شما
تخصیص داده نمی‌شود، و هیچ چیز در آن از R خبر ندارد. برنامهٔ خط فرمان و بستهٔ R
هر دو همان تابع‌ها را فرا می‌خوانند.

دو راه برای استفاده از آن:

```bash
# CMake
find_package(crimlab REQUIRED)
target_link_libraries(app PRIVATE crimlab::crimlab)
```

```sh
# pkg-config
cc $(pkg-config --cflags crimlab) app.c $(pkg-config --libs crimlab) -o app
```

هر دو نیاز دارند که کتابخانه یک بار ساخته و نصب شود:

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
sudo cmake --install build            # lib, header, .pc and CMake config
```

`make -C cli install` همین کار را بدون CMake انجام می‌دهد و همان چیزی است که
بسته‌های توزیع‌ها به کار می‌برند. هر دو `crimlab.h` را در `include/crimlab/` نصب
می‌کنند، پس خط include چنین است: `#include <crimlab.h>`.

یک برنامهٔ کامل، بررسی‌شده در برابر کتابخانهٔ نصب‌شده:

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

سه ویژگی رابط، که فایل سرآیند همهٔ آن‌ها را بیان می‌کند و آزمون موجود در
`tests/` آن‌ها را می‌آزماید:

- **کدهای بازگشتی، نه استثنا.** `CLAB_OK` و `CLAB_EARG`، `CLAB_EDOM`،
  `CLAB_EINTR`، `CLAB_ENOMEM`؛ `clab_strerror(code)` شرح آن را به زبان می‌دهد.
  آرگومان نادرست مقداری است که شما بررسی می‌کنید، هرگز یک longjmp یا throw.
- **هر آرایه از آنِ فراخواننده است.** ورودی‌ها اشاره‌گرهایی‌اند که شما می‌دهید،
  خروجی‌ها اشاره‌گرهایی‌اند که شما تخصیص می‌دهید. کتابخانه هیچ چیزی تخصیص
  نمی‌دهد که شما مجبور به آزادسازی‌اش باشید.
- **وقفه‌ها در اختیار شماست.** `clab_onintr(f, ev)` یک گزاره (predicate)
  می‌گیرد که حلقه‌های طولانی آن را وارسی می‌کنند؛ Ctrl-C در R این‌گونه به یک
  هستهٔ بازنمونه‌گیری می‌رسد. میزبان C یا C++ گزارهٔ خود را می‌دهد، یا NULL تا
  هرگز متوقف نشود.

`clab_jrun(name, json)` نقطهٔ ورود دیگر است: تمام سطح خط فرمان در یک فراخوانی،
که در `jrun.h` در کنار آن اعلان شده و پاسخی به‌صورت JSON برمی‌گرداند. وقتی
پردازش آرگومان‌ها و پیش‌تنظیم‌های `crimlab` را می‌خواهید از آن استفاده کنید؛ وقتی
عددها را می‌خواهید از تابع‌های `clab_*` استفاده کنید.

## مثال‌ها

### نابرابری‌ها در پلیس‌داری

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

### نرخ‌های کشف جرم

```r
# both offence types clear better in B, yet B's aggregate rate is lower
clrsmp(clra = c(minor = 90, serious = 20), reca = c(minor = 100, serious = 50),
       clrb = c(minor = 19, serious = 60), recb = c(minor = 20, serious = 140))
```

### نظام زندان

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

### آماره‌های تطابق DNA

```r
# match probability with the Balding-Nichols correction
gtmp(p = c(D3 = 0.1, vWA = 0.2), q = c(0.3, NA), hom = c(FALSE, TRUE),
     theta = 0.03)

# a likelihood ratio needs a prior before it is a probability
lrpost(lr = 1e6, prior = 1 / 5e6)

# a match found by searching a database
dbsrch(mp = 1e-9, n = 5e6, pop = 3e7)
```

### خویشاوندی، پدری و مخلوط‌ها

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

### عملکرد نسبت‌های درست‌نمایی

```r
same <- c(50, 200, 8, 0.5)
diff <- c(0.01, 0.2, 1.5, 0.001)
cllr(same, diff)
cllrmin(same, diff)
lrcal(same, diff)
tipplt(same, diff)
eceplt(same, diff)
```

### شبکه‌های هم‌دستی در جرم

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

### ورودی فضایی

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

تابع‌های مسطح مختصات دکارتی را در یک یکای طول فرض می‌کنند و طول‌ها را در همان
یکا برمی‌گردانند؛ تابع‌هایی که آرگومان `lonlat` دارند خودشان طول و عرض
جغرافیایی را به متر تصویر می‌کنند (با یک تصویر هم‌مساحت حول مرکز نقاط) و مراکز
را به درجه برمی‌گردانند؛ تابع‌هایی که یک مستطیل مطالعه (`win`) می‌گیرند فقط
مختصات مسطح می‌پذیرند. همهٔ آن‌ها دوبعدی‌اند.

### کانون‌های جرم، فضا-زمان و مسیر رسیدن به جرم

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


### وزن‌های فضایی و خودهمبستگی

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
### تکرارهای نزدیک، کانون‌های جرم، پویش‌ها و رگرسیون فضایی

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

### ابزارهای ارزیابی ریسک، آثار، زمان و غربال داده‌ها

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

### ممیزی ابزارهای ارزیابی ریسک و پلیس پیش‌بین

```r
d <- fairsim(4000, nareas = 24, bias = 0.5, seed = 1)  # a known disparity
fairdf(d$det, d$group, base = "A")$tab[, c("group", "dp", "di", "dilo", "dihi")]
calaud(d$area, d$risk, d$det, d$group, nperm = 499, seed = 1)$groups
scrdsp(d$risk, d$group)$anova
nsbnd(c(a = 0.35, b = 0.55), a = 0.1, b = 0.2)$pairs   # ordered under noise?
impfpr(p = c(a = 0.3, b = 0.5), ppv = 0.6, fnr = 0.25)  # Chouldechova
oaxbd(d$risk, d$truth, d$group, ref = "A")$dec
```

### بررسی گزارش‌ها و ورودی‌ها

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

### اثبات‌ها

```r
proof("vodtst")
```

## بررسی اثبات‌ها

فایل‌های Lean 4 در `inst/lean` هستند (و در
`system.file("lean", package = "crimlab")` نصب می‌شوند). با نصب
[elan](https://github.com/leanprover/elan):

```sh
cd inst/lean
lake exe cache get   # prebuilt Mathlib, about 5 GB
lake build
```

ساختی بدون هیچ خطا و بدون `sorry` همان بررسی است.

## سپاسگزاری

crimlab بر شانه‌های پژوهشگرانی ایستاده است که مدت‌ها پیش از آن این قلمرو را
نقشه‌برداری کردند. روش‌ها از آنِ ایشان است، هر صفحهٔ راهنما منبع را نام می‌برد، و
هرجا که آن کارها بسته را فراتر از آنچه یک ارجاع می‌تواند برساند شکل داده‌اند، در
زیر از آن‌ها یاد شده است.

* برآوردگرهای سلامت روان بومیان از چارچوب‌های پروفسور Suzanne Stewart
  (Yellowknives Dene First Nation) و پروفسور Angela Mashford-Pringle
  (Timiskaming First Nation)، از Waakebiness-Bryce Institute for Indigenous
  Health در Dalla Lana School of Public Health دانشگاه تورنتو، پیروی
  می‌کنند. هر خطایی در تبدیل چارچوب‌های ایشان به برآوردگر بر عهدهٔ بسته است، نه
  ایشان.
* تابع‌های ارزیابی سیاست و نمودارهایشان (مطالعات رویداد، پذیرش پلکانی، تابلوی
  Goodman-Bacon، پیامدهای کوهورت، بررسی‌های leave-one-out و جایگشتی) از
  طرح‌های مطالعات پروفسور Ángela Zorro Medina دربارهٔ اصلاح آیین دادرسی کیفری
  پیروی می‌کنند (Zorro Medina 2020؛ Acosta، Mejia و Zorro Medina 2023).
* `gologt()` لاجیت‌های ترتیبی‌ای را برازش می‌دهد که شیب‌هایشان ممکن است بر حسب
  آستانه متفاوت باشد، به شکل تجمعی یا رده‌های مجاور. `acatlg()` و `bayord()`
  (و `gologt(fam = "acat")`) شکل رده‌های مجاور را برازش می‌دهند، با بیشینهٔ
  درست‌نمایی و با نمونه‌های پسین؛ این همان شکلی است که احتمال‌های پیش‌بینی‌شده‌اش
  ارقامی را بازتولید می‌کند که O'Connell و Laniyonu (2025) برای سطوح ارزیابی
  ریسک در زندان‌های فدرال کانادا منتشر کرده‌اند. آزمون‌های وابستگی فضایی در
  باقی‌مانده‌های ناحیه‌ای (`gmoran()`، `lmspd()`) از کاربردی پیروی می‌کنند که
  پروفسور Ayobami Laniyonu (2018) از I موران و آزمون‌های ضریب لاگرانژ داشت.
* سنجه‌های موجودی و جریان جمعیت زندانی (`stkflw()`: میانگین جمعیت روزانه،
  میانگین مدت اقامت و اتحادی که آن‌ها را به هم پیوند می‌دهد) همان سنجه‌های
  *A Manual of Statistical Sampling Methods for Corrections Planners* اثر
  Lakner (1976) هستند.
* `mndla()` جای‌دهی‌های انفرادی را در پرتو قواعد ماندلا می‌خواند. هرجا ساعت‌های
  بیرون از سلول ثبت شده باشد، تعریف عملیاتی‌ای را ارائه می‌کند که پروفسور Jane
  B. Sprott و پروفسور بازنشسته Anthony N. Doob برای اقامت‌ها در Structured
  Intervention Units کانادا به کار بردند ([Sprott و
  Doob 2021](https://www.crimsl.utoronto.ca/sites/www.crimsl.utoronto.ca/files/TortureSolitarySIUsSprottDoob23Feb2021_0.pdf))؛
  خوانش جدول‌های انفرادی انتاریو، که مدت‌ها و هشدارها را منتشر می‌کنند، از آنِ
  خود بسته است. گزارش‌های ایشان، و کار Structured Intervention Unit
  Implementation Advisory Panel که پروفسور Doob ریاستش را بر عهده داشت،
  پشتوانهٔ تحلیل‌های جدول‌های انتاریو در اینجا بوده‌اند. پیش‌تنظیم‌های مبتنی بر
  جدول‌های سوگندنامهٔ (affidavit) پروفسور Doob در پروندهٔ *Canadian Civil
  Liberties Association et al. v. The Attorney General of Canada* (Federal
  Court file T-539-20, 2020) تحلیل‌های او از آزادی‌ها، جریان زندانیان و سن را
  بازتولید می‌کنند (`grprr()`، `stkflw()`)؛ پرسش او، این‌که آیا زندانی‌کردن از
  جرم پیروی می‌کند، با `xcser()` و `stpcp()` دربارهٔ دو سری زمانی مطرح می‌شود.
  `rvwtim()`، `entcmp()` و `dmvar()` تحلیل‌های Sprott و Doob (2021) و Sprott،
  Doob و Iftene (2021) دربارهٔ بازبینی‌ها، ساعت‌های بیرون از سلول و تصمیم‌های
  Independent External Decision Makers را به تابع‌های عمومی تبدیل می‌کنند.
* پیش‌تنظیم‌ها جدول‌هایی را می‌خوانند که نهادهای عمومی منتشر می‌کنند: وزارت
  Solicitor General انتاریو (انفرادی و مرگ در بازداشت، از Offender Tracking
  Information System)، Special Investigations Unit، Toronto Police
  Service، Correctional Service of Canada و Statistics Canada. بررسی یک
  تقابل گزارش‌شده در برابر همهٔ برچسب‌گذاری‌های ممکن جدولش (`relchk()`) مورد
  خود را از اصلاحیه‌ای گرفته است که Ontario Human Rights Commission در سال
  2023 منتشر کرد.
* نتایج در برابر این بسته‌های R بررسی و سرعت با آن‌ها مقایسه شد: bacondecomp،
  cobalt، DasGuptR، data.table، ddml، DemoDecomp، did، DRDID، EValue،
  Familias، fixest، forensim، forrel، geosphere، glmnet، grf، igraph،
  MatchIt، mlr3، netmem، paramlink، pedtools، ranger، relSim، sna،
  spatstat، spdep، SuperLearner، survey، tmle، tnet و WeightIt.

سپاس نیز از کسانی که وقت خود را گذاشتند: Uwe Ligges و همکارانش در CRAN؛
Jeroen Ooms، برای R-universe؛ Mark Padgham و Mauro Lepore، در داوری
rOpenSci، که داوری‌ها و ابزارهایشان بررسی‌های اینجا را شکل داد؛ جامعهٔ Fedora،
و به‌ویژه مدیران سامانه‌اش، برای کمکشان با COPR؛ نگه‌دارندگان CRAN Task Views
و مجموعه‌های بستهٔ توزیع‌ها که به درخواست‌ها پاسخ دادند و آن‌ها را بازبینی
کردند؛ و همهٔ کسانی که این کار را پیش از آن‌که بسته شود بازبینی کردند.

سپاس از University of Toronto Libraries برای دسترسی به ادبیاتی که این بسته
بر آن تکیه دارد.

و سپاس از توماس (تام) باکلی-هیوستون که تاتوی او رابط‌های متنی را بیش از آنچه بیشتر ما می‌کوشیم پیش می‌برد؛ رنه ربه که T2 SDE او یک توزیع مستقل را زنده نگه می‌دارد؛ و فرانک لمانشیک که Awesome-OS او به بسته‌بندی این کار علاقه نشان داده است: برای زنده نگه داشتن آن گوشهٔ ناسازگار و مستقل این زیست‌بوم، و برای گفت‌وگوهایی که وقتی کتابخانه آنجا سر و کله می‌زند آغاز می‌شود.


## ارجاع

> Ruhela, V. S. *crimlab: Statistical Toolkit for Criminology and Sociolegal Research.*
> R package. <https://github.com/rootcoder007/crimlab>

`citation("crimlab")` این مدخل را با سال و نسخهٔ بستهٔ نصب‌شده می‌دهد.

## مجوز

Copyright 2026 Vansh Singh Ruhela (`rootcoder007`). GNU General Public
License, version 3 or later؛ بنگرید به `COPYING`. شناسهٔ SPDX
`GPL-3.0-or-later` است.

## Python و زبان‌های دیگر

`py/` یک بستهٔ Python دارد، که آن هم crimlab نام دارد، همان هسته‌ها را از
`src/` کامپایل می‌کند و همان تابع‌ها، نام آرگومان‌ها و نتایج را ارائه می‌دهد،
به‌جز چهار تابع که فقط در R هستند: `frmdl()`، `lrmdl()`، `gaopt()` و
`rfimp()`. آزمون‌هایش هر عدد را در برابر بستهٔ R بررسی می‌کنند. هیچ وابستگی
زمان اجرا ندارد. آن را با `pip install crimlab` نصب کنید، یا از یک کلون با
`pip install ./py`؛ برای این‌که ورودی‌ها چگونه بر اساس نام تطبیق داده می‌شوند و
اندک تفاوت‌ها با R، بنگرید به `py/README.md`.

مستندات هر تابع در هر زبان همان صفحهٔ راهنمای R آن است: `help(crimlab.vodtst)`
در Python (فرمول‌ها به LaTeX، `.. math::`)، `go doc crimlab.Vodtst`، Javadoc
مربوط به `Fns.vodtst(json)`، خروجی پیش‌فرض نوع‌دار بستهٔ npm و مستندات Rust
(فرمول‌ها با KaTeX در docs.rs حروف‌چینی می‌شوند) نمادگذاری، فرمول‌ها، واریانس،
الگوریتم، فرض‌ها و منابع آن را در بر دارند؛ `crimlab help FN` آن‌ها را در خط
فرمان چاپ می‌کند و `man crimlab-fn` همهٔ آن‌ها را در خود دارد.

`cli/` برنامهٔ خط فرمان `crimlab` و کتابخانهٔ libcrimlab را می‌سازد، که تنها
نقطهٔ ورودش `clab_jrun()` (`cli/jrun.h`) یک تابع بسته را با نام R آن و با
آرگومان‌هایش به‌صورت یک شیء JSON اجرا می‌کند و نتیجه‌اش را به‌صورت JSON، همراه با
بررسی‌ها و پیام‌های R، برمی‌گرداند. بسته‌های Go، Rust، Java و JavaScript در
`bindings/` آن را فرا می‌خوانند، و بیشتر تابع‌های بستهٔ Python نیز چنین‌اند. این
کتابخانه همهٔ تابع‌های صادرشدهٔ بستهٔ R را دارد جز هفت تابع که فقط در R هستند:
`frmdl()`، `lrmdl()`، `gaopt()`، `rfimp()` و دفتر ثبت نشست برای پیش‌تنظیم‌های
عملیات (`opsreg()`، `opsdel()`، `opswr()`). `plot()` یک نتیجه نیز مختص R است؛
دیگر تابع‌های نمودار در هر زبان داده‌هایی را که رسم می‌کنند برمی‌گردانند.
`plotsvg` آن‌ها را به‌صورت SVG و `plotpng` به‌صورت PNG رسم می‌کند (`scale`،
`dpi`، `file`)، با شطرنجی‌ساز (rasteriser) و قلم خطی (stroke font) خود بسته؛
`svgpng` متن SVG این نمودارها را به PNG تبدیل می‌کند. `crimlab -l` تابع‌هایی را
که در بر دارد و آرگومان‌هایشان را فهرست می‌کند، و `cli/test.tsv` مقادیری را که
بستهٔ R برای آن‌ها می‌دهد (`dev/clref.R`) در خود دارد، که هر واسط در برابر آن‌ها
آزموده می‌شود. هشداری که R می‌داد در نتیجه به‌صورت `warnings`، آرایه‌ای از
پیام‌هایش، برگردانده می‌شود. بیرون از R، یک ماتریس آرایه‌ای از سطرهای آن است،
بدون نام سطر یا ستون، پس یک نتیجه ستون‌هایش را همان‌گونه نام می‌گذارد که R برای
یک ماتریس بی‌نام انجام می‌دهد؛ و آرگومانی که R آن را به‌صورت تابع می‌گیرد (`stat`
در `bandx()`) معادلی ندارد.

    crimlab orrisk --or 2 --rate 0.1 --share 0.3
    echo '{"from": ["a", "a", "b"], "to": ["b", "c", "c"]}' | crimlab ntdeg -j

تابعی که نتیجه‌اش تصادفی است بیرون از R آرگومان `seed` را می‌گیرد، چون آنجا
مولدی از R وجود ندارد که بتوان آن را از آن گرفت.

<!-- source: README.md SHA256 4bd7302bcbdd3f507002e010dbe43d7d60b5bb97c26eb599228d1018b0031e0b -->
