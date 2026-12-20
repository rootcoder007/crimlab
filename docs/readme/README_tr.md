# crimlab <img src="https://raw.githubusercontent.com/rootcoder007/crimlab/main/man/figures/logo.png" align="right" height="139" alt="crimlab altıgen logosu" />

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

[English](https://github.com/rootcoder007/crimlab/blob/main/README.md) · [简体中文](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_zh.md) · [繁體中文](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_zh-TW.md) · [日本語](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ja.md) · [한국어](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ko.md) · **Türkçe** · [Русский](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ru.md) · [Tiếng Việt](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_vi.md) · [ไทย](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_th.md) · [Deutsch](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_de.md) · [Español](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_es.md) · [Français](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_fr.md) · [Українська](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_uk.md) · [Polski](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_pl.md) · [Português (Brasil)](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_pt-BR.md) · [العربية](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ar.md) · [فارسی](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_fa.md) · [Bahasa Indonesia](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_id.md) · [Italiano](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_it.md)
· [Ελληνικά](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_el.md) · [മലയാളം](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ml.md) · [Roman Urdu](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ur-Latn.md) · [Română](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ro.md) · [Български](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_bg.md)

*Bu çeviri İngilizce README'nin gerisinde kalabilir; esas alınacak metin İngilizce sürümdür.*

</div>

</div>

Polis teşkilatları, mahkemeler, cezaevleri, mağduriyet anketleri ve adli laboratuvarlardan gelen veriler için kestiriciler, testler ve denetimler. Hesaplamalar, sade bir C arayüzüne (`src/crimlab.h`) sahip derlenmiş bir C++17 çekirdeğinde çalışır; R fonksiyonları argümanlarını denetler ve bu çekirdeği çağırır. Bir özdeşliğin veya sınırın Lean'de makine tarafından doğrulanmış bir ispatı varsa, `proof()` ilgili teoremi adlandırır.

![Bir dakikada crimlab: bir karanlık perdesi (veil of darkness) tablosu, tablosunun her etiketlemesine karşı denetlenen yayımlanmış bir olasılık oranı, bir aydınlatma paradoksu, kategorik bir denetim, ilişkisi için bir aralık içeren bir çapraz tablo, yer değiştirme oynaklığı, bir olabilirlik oranından sonsal olasılık, sıcak noktalar, mekânsal otokorelasyon, komut satırı programı ve bir fonksiyonun arkasındaki teoremler](https://raw.githubusercontent.com/rootcoder007/crimlab/main/man/figures/demo.svg)

Bir durdurma kaydını eşitsizlik (disparity) açısından test etmek, DNA'ya ve skora dayalı delilleri tartmak, bir politikayı veya bir deneyi değerlendirmek, bir risk skorunu denetlemek, NCVS'den mağduriyeti tahmin etmek ve cezaları, suç kariyerlerini, tutukluluğu ve suç mekânlarını betimlemek için kullanılır. `vignette("crimlab")` fonksiyon ailelerinden birkaçını adım adım gösterir (eşitsizlikler, adli bilimler, kolluk, infaz, ağlar, mekânlar, risk araçları, ön ayarlar (presets), Yerli halkların sağlığı, grafikler ve ispatlar); web sitesindeki diğer kılavuzlar her aileyi sırayla ele alır.

## Girdi verileri

Fonksiyonların çoğu özet verilerle çalışır; diğerleri kayıt alır (kişi, dosya, olay, işlem veya görüşme başına bir satır):

* gruba göre sayımlar: durdurmalar, aramalar, güç kullanımları, kaydedilen ve aydınlatılan suçlar, sakinler, failler ve mağdurlar;
* her kişi için bir grup veya bir kararla birlikte 0 ya da 1 olarak kodlanmış bireysel sonuçlar: tahliye, ceza, yeniden mahkûmiyet;
* bir veya daha fazla lokustaki alel frekansları ve genotipler;
* kaynağı bilinen doğrulama karşılaştırmalarından elde edilen olabilirlik oranları;
* etiketlerden oluşan kenar listeleri olarak ağlar (kim kiminle birlikte suç işledi, kim neyi kime aktardı) veya her olayın faillerini listeleyen olay tabloları;
* olayların nokta konumları, düzlemsel ya da boylam ve enlem olarak (vektörler, tablolar veya sf noktaları), zamanlar, ağırlıklar ya da alana göre sayımlarla birlikte;
* sonuçları ve gruplarıyla birlikte risk skorları, iz delili ölçümleri, olay zaman pencereleri, yayımlanmış rakamlar, eşleştirilmiş çift farkları ve zaman içindeki sayımlar.

## Kapsam

Her kılavuz bir fonksiyon ailesini örnekleri ve grafikleriyle birlikte ele alır; `vignette("crimlab")` genel turdur. Aşağıda her kılavuz, gösterdiği ilk fonksiyonlarla birlikte yer alır.
* Eşitsizlikler, kıyas ölçütleri ve yayımlanmış bir sayının denetimi: durdurmalarda ve sonuçlarda eşitsizlik testleri ile yayımlanmış bir oranın veya tablonun, ona atfedilen şeyi söyleyip söylemediğinin denetimleri (`vodtst()`, `orrisk()`, `outtst()`, `thrtst()`, `ibench()` ve 6 tane daha).
* Adli deliller ve adli muhasebe: adli karşılaştırmalar için olabilirlik oranları, bunları raporlayan bir sistemin ne kadar iyi kalibre edildiği, bunu gösteren grafikler ve mali tabloların ve defterlerin testleri (`gtmp()`, `lrpost()`, `cllr()`, `cllrmin()`, `lrcal()` ve 55 tane daha).
* Adli istatistik: *Handbook of Forensic Statistics* (Banks, Kafadar, Kaye ve Tackett, ed., 2020, CRC) kitabındaki yöntemler, bölümlerinin sırasıyla ve crimlab'in hesapladığı biçimde (`smlci()`, `bbxerr()`, `rndtst()`, `lrdec()`, `scrlr()` ve 6 tane daha).
* Görgü tanığı teşhisi, toksikoloji ve tafonomi: teşhis sıralamalarının başarımı, bir toksikoloji yönteminin kalibrasyonu, ölüm sonrası yeniden dağılım ve ölümden bu yana geçen süre ile alkol ve madde kullanımı (`lnroc()`, `lnsize()`, `txcal()`, `lodimp()`, `pmrrat()` ve 10 tane daha).
* Kolluk, polise kayıtlı suç ve caydırıcılık: aydınlatma oranları, maruziyet sınırları, suçun ağırlığı ve bildirimi ile denetim veya yakalanma riskinin nasıl caydırdığı (`clrsmp()`, `expbnd()`, `misrd()`, `rtmhs()`, `crsev()` ve 8 tane daha).
* Kuyruklar, personel planlaması ve devriye tahsisi: bir talep eğrisinin kaç çağrı karşılayıcı, sevk görevlisi ve devriye polisi gerektirdiği (`erlq()`, `erlstf()`, `erlpri()`, `ptstaf()`, `shmin()` ve 2 tane daha).
* Yol güvenliği: maruziyet, tarama ve önce-sonra: AASHTO *Highway Safety Manual* (1. baskı, 2010) çizgisinde trafik denetimi ve yol güvenliği analizi (`trfx()`, `trfgr()`, `crtrt()`, `crsev()`, `nbreg()` ve 3 tane daha).
* İnfaz, tutukluluk ve mahkeme akışı: etkisizleştirme (incapacitation), ceza etkileri üzerine sınırlar, tutuklulukta ve mahkeme birikimlerinde stok ve akış ile Mandela Kuralları'na (Mandela Rules) göre ayrı tutma (`incap()`, `incapr()`, `sellab()`, `losbnd()`, `sntbnd()` ve 12 tane daha).
* Yer değiştirme oynaklığı ve uyarı karmaşıklığı: tutuklu bir kişinin bir yıl içinde ne sıklıkta nakledildiği, bir kaydın kaç uyarı (alert) taşıdığı ve her ikisinden ne çıktığı (`plcvol()`, `alrtcx()`, `otpyr()`, `cntmix()`, `cxvol()` ve 3 tane daha).
* Karma modeller: sayım ve ikili sonuç modellerinin yanında, sürekli bir sonuç için rastgele sabit terim (`hlmfit()`, `cntmix()`, `mlvlgt()`).
* Mahkemeler, cezalandırma ve yaşam seyri: hâkim hoşgörüsüne dayalı tasarımlar, cezalandırma modelleri, yaş-suç eğrisi, birikimli risk ve adalet süreci (`jdgiv()`, `jmono()`, `mmshr()`, `pscred()`, `gologt()` ve 21 tane daha).
* Birlikte suç işleme ağları: bir birlikte suç işleme ağı kurmak ve içinde kimin merkezi olduğunu ölçmek (`coofg()`, `ntdeg()`, `ntbtw()`, `ntcls()`, `ntevc()` ve 6 tane daha).
* Mekânsal geometri ve merkezografi: mesafeler, projeksiyonlar, merkezler, elipsler ve suçun mekânsal analizinin dayandığı diğer geometri (`hvdist()`, `cgstat()`, `cgmedn()`, `webpt()`, `sdell()` ve 29 tane daha).
* Nokta geometrisi ve haritalar: WKT olarak yazılmış koordinatlar ve hiçbir ağ bağlantısı olmadan açılan, kendi içinde eksiksiz tek bir HTML dosyası olarak çizilen harita belirtimi (`ptwkt()`, `svgmap()`, `lfspec()`).
* Mekânsal suç analizi: sıcak noktalar, kümeler ve yakın tekrarlar (near repeats): sıcak noktalar, kümeleme, tarama istatistikleri, yakın tekrar testleri ve suç yoğunluğu yüzeyleri (`knxnr()`, `kdsurf()`, `dbscn()`, `hsper()`, `ebshr()` ve 33 tane daha).
* CrimeStat tarzı mekânsal analiz: Levine'in *CrimeStat IV* kılavuzunun (sürüm 4.02, National Institute of Justice) rutinleri, bölüm bölüm, simüle edilmiş tek bir olay örüntüsü üzerinde (`cgstat()`, `gmoran()`, `nnidx()`, `fzmode()`, `nnhclu()` ve 5 tane daha).
* Jeoistatistik ve mekânsal epidemiyoloji: variogramlar ve kriging ile mekânsal bağımlılık içeren alan düzeyinde oran modelleri (`vgemp()`, `vgfit()`, `okrge()`, `bkrig()`, `krigcv()` ve 19 tane daha).
* Risk araçları ve öngörücü kolluk: bir risk skorunun gruplar arasındaki adilliği, kalibrasyonu ve bir öngörücü kolluk kuralının denetimleri (`fairdf()`, `tmpaud()`, `calaud()`, `scrdsp()`, `lipaud()` ve 32 tane daha).
* İstatistiksel öğrenmeyle risk tahminleri: Berk'in (2016) yöntemleriyle sabıka geçmişi öngörücülerinden ikili bir sonucun (tahliye sonrası başarısızlık) tahmini (`cartr()`, `rfcls()`, `cnftab()`, `sgbst()`, `xpimp()` ve 1 tane daha).
* Sayımlar, oranlar, yoğunlaşma ve yayımlanmış tablolar: sayım regresyonu, standartlaştırılmış oranlar, çapraz tablolar, suçun yoğunlaşması, karanlık sayı ve aralıklar hâlinde yayımlanmış tablolar (`cntreg()`, `grprr()`, `dastd()`, `sirex()`, `ctabx()` ve 11 tane daha).
* Değişim tabloları, yayımlar arası kayma ve bölge haritaları: birkaç biçimde yıldan yıla tablolar, yeni bir veri yayımının hâlâ öncekine benzediğinin testleri ve bir bölge haritasının denetimleri (`yoysmry()`, `yoywr()`, `drftks()`, `drftpsi()`, `drftchisq()` ve 4 tane daha).
* Bir tabloyu betimlemek ve kategorilerini bütün tutmak: bir data frame'in profilleri, frekans ve korelasyon tabloları ve sessizce değişen kategorilere karşı korumalar (`profcols()`, `inlhist()`, `freqtbl()`, `cortbl()`, `topcors()` ve 20 tane daha).
* Öğreniciler, ön ayarlar ve bellekten büyük veriler: pakette yazılmış cezalı regresyon ve ormanlar, bir model kurulmadan önceki denetimler ve tek geçişte okunan verilerin özetleri (`enpath()`, `lgtreg()`, `rfor()`, `suplrn()`, `cartr()` ve 31 tane daha).
* Nedensel tahminler ve regresyon süreksizliği: double machine learning, denge, bir tahminin ölçülmeyene duyarlılığı ve regresyon süreksizliği (`dmlx()`, `ulcate()`, `cbatt()`, `smdbal()`, `evlx()` ve 22 tane daha).
* Deneyler ve politika değerlendirmesi: rastgele atama, güç, yanlışlama testleri, farkların farkı, olay çalışmaları ve sentetik kontroller (`rndalc()`, `blkprm()`, `pwranv()`, `pwrsim()`, `falsctl()` ve 16 tane daha).
* Zaman içindeki olaylar: bulaşma, eğilimler ve operasyonlar: kendi kendini uyaran süreçler, eğilimler, değişim noktaları, sağkalım, tahminler ve zaman içindeki olaylar için diğer yöntemler (`hwkfit()`, `hwkres()`, `hwksim()`, `trndrr()`, `stpcp()` ve 29 tane daha).
* Dışarıdan gelen tablolar: bir crimedata tablosunun on bir sütununun paketin kendi biçimine okunması; eksik her sütun hata mesajında adlandırılır (`crimesch()`, `clncolnms()`).
* Anketler ve özet istatistikler: tasarımlarıyla birlikte anket tahminleri ve paketin geri kalanının üzerine kurulduğu özet istatistikler (`svymx()`, `svypci()`, `svyqual()`, `rscchi()`, `strsmp()` ve 21 tane daha).
* Yerli halkların sağlığı ve iyi oluşu: First Nations, Inuit ve Métis halklarının sağlık ve iyi oluş tabloları (`sctidy()`, `scests()`, `qltyrcd()`, `limfrom()`, `indgap()` ve 21 tane daha).
* Hava kirliliği ve bir hesaplamanın ayak izi: bir kirleticinin yayılımı, ona atfedilen sağlık yükü ve bir analizi çalıştırmanın enerji ve karbon maliyeti (`plmfld()`, `attrfrac()`, `mortdisp()`, `polbrdn()`, `polbrdarea()` ve 6 tane daha).
* Çevresel maruziyet ve suç: bir çevresel maruziyetin suç üzerindeki etkisini tahmin eden tasarımlar (`ppmlfe()`, `ivfe()`, `ppmlcf()`, `expgmm()`, `windiv()` ve 19 tane daha).
* Çevre suçları, panel verileri ve arama kurtarma: çevre suçları için kullanılan panel modelleri ve testler ile bir arama kurtarma planının arkasındaki arama kuramı (`lmdix()`, `fepnl()`, `pcdtst()`, `gmmpnl()`, `wsctst()` ve 3 tane daha).
* Ölçekleme ve ideal noktalar: uyum puanları ile seçmenleri, hâkimleri veya maddeleri bir doğru üzerine ya da bir düzleme yerleştiren ölçekleme yöntemleri (`votagr()`, `amscal()`, `bbscal()`, `optcls()`, `ordocl()` ve 58 tane daha).
* Çok boyutlu ölçekleme ve belirsizliği: klasik, metrik ve sıralı ölçekleme, Procrustes karşılaştırması, bireysel farklılıklar ve bootstrap belirsizliği (`procrs()`, `indscl()`, `scboot()`).
* Polis denetim raporları ve açık veri: polis denetim raporlarının metnini alanlara okumak ve projenin açık veri hizmetinden tablolar yüklemek (`ovrtxt()`, `ovrdte()`, `ovrsch()`, `ovrpar()`, `ovrsoc()` ve 8 tane daha).
* Ayakkabı izleri, görüntüler ve ses karşılaştırması: ayakkabı izi ve görüntü karşılaştırması ile adli ses karşılaştırmasının olabilirlik oranları (`pngrd()`, `svgpng()`, `pnmrd()`, `shprep()`, `thrbin()` ve 11 tane daha).
* Polis operasyonları, trafik ve kaza modelleri: bir polis teşkilatının operasyon ve trafik verileri, yol güvenliği taraması ve kaza sayıları ile ağırlığına ilişkin modeller (`erlq()`, `erlcmp()`, `erlcyc()`, `erlinf()`, `erlrel()` ve 46 tane daha).
* Grafik yardımcıları, ispatlar ve geri kalanı: paketin ortak grafik yardımcıları, bir fonksiyonun arkasındaki teoremler ve başka hiçbir kılavuzun kapsamadığı fonksiyonlar (`plotevgrid()`, `plotcoh()`, `proof()`, `updchk()`, `hwpwr()`).

## Algoritmalar

Buradaki her yöntem yayımlanmış bir yöntemdir ve yardım sayfasında kaynağı gösterilir. Paketin kattığı şey her birinin özenli bir uygulamasıdır: argümanlar R'de ve derlenmiş çekirdeklerde yeniden denetlenir, bariz formülde taşan veya sayısal iptale uğrayan büyüklükler kararlı bir biçimde hesaplanır ve fonksiyonların çoğu, `proof()` fonksiyonunun adlandırdığı, Lean'de ispatlanmış özdeşliklere veya sınırlara dayanır.

## Hız

`dev/bench.R`, her fonksiyonu aynı büyüklüğü hesapladığı bulunan diğer her pakete karşı, sabit tohumlu girdiler üzerinde ve pratikte karşılaşılan boyutlarda, ikisinin aynı değerleri verdiğini denetledikten sonra zamanlar; `dev/bench-net.R` aynısını ağ fonksiyonları için yapar. Bu paketlerin araştırması, her adayın aynı büyüklüğü neden hesapladığı ya da hesaplamadığıyla birlikte, [inst/bench/counterparts.csv](https://github.com/rootcoder007/crimlab/blob/main/inst/bench/counterparts.csv) dosyasındadır (`dev/cpart.R` tarafından yazılır). Bir büyüklüğü hiçbir paket hesaplamıyorsa, fonksiyon rmorie'ye veya formülün temel R (base R) uygulamasına karşı zamanlanır. Makineyi, her çalıştırma sırasındaki yükünü ve üç çalıştırmadaki yayılımı içeren tablolar [inst/bench/bench.md](https://github.com/rootcoder007/crimlab/blob/main/inst/bench/bench.md) (ve `bench.csv`) ile `inst/bench/net.csv` dosyalarıdır. Aşağıdaki listeler aynı betikler tarafından bu tablolardan yazılır. Mekânsal fonksiyonların ve öğrenicilerin kendi hız tabloları vardır, `inst/bench/sp.csv` (`dev/bench-sp.R`) ve `inst/bench/dml.csv`; üçü de sütunlarını aynı biçimde adlandırır.

Aynı büyüklüğü hesapladığı bulunan diğer her paketten, zamanlanan her boyutta, en az onda bir oranında daha hızlı: `gtmp()`, `mixlr()`, `cllr()`, `cllrmin()`, `eceplt()`, `clrsmp()`.

Zamanlanan boyutlardan en az birinde başka bir paketten daha hızlı değil: `kinidx()`, `patidx()`, `lrcal()`.

Aynı büyüklüğü hesaplayan başka bir paket bulunamadı, bu nedenle diğerlerine karşı bir hız iddiası yok: `vodtst()`, `orrisk()`, `outtst()`, `dspbm()`, `dyadrt()`, `expbnd()`, `misrd()`, `rtmhs()`, `incap()`, `incapr()`, `sellab()`, `losbnd()`, `sntbnd()`, `hzdsel()`, `lrpost()`, `dbsrch()`, `tipplt()`, `proof()`. Bunlardan rmorie ile karşılaştırıldığında: zamanlanan her boyutta daha hızlı: `vodtst()`, `orrisk()`, `outtst()`, `dspbm()`, `dyadrt()`, `expbnd()`, `misrd()`, `rtmhs()`, `incapr()`, `sellab()`, `losbnd()`, `sntbnd()`, `hzdsel()`; en az bir boyutta daha hızlı değil: `incap()`. Formülün temel R uygulamasıyla karşılaştırıldığında: zamanlanan her boyutta daha hızlı: `dbsrch()`, `proof()`; en az bir boyutta daha hızlı değil: `lrpost()`, `tipplt()`.

Ağlar, igraph, sna, tnet ve netmem'e karşı: yalnızca diğer paketin zaten kurmuş olduğu bir grafik üzerindeki ölçü hesaba katıldığında, aynı ölçüyü hesaplayan her paketten, zamanlanan her boyutta, en az onda bir oranında daha hızlı: `ntcls()`, `ntevc()`, `ntcmp()`, `ntlvn()`, `ntmod()`, `ntbrk()`, `coofg()`. Bu hesaba göre en az bir boyutta daha hızlı değil: `ntdeg()`, `ntbtw()`, `ntcore()`; bunlardan, diğer paketin grafiğinin aynı etiketlerden kurulması da hesaba katıldığında (crimlab'in süresi bunu içerir), her boyutta daha hızlı: `ntcore()`. Başka paket bulunamadı: `ntchg()`.

## Yaşam döngüsü

Deneysel: fonksiyon adları, argümanlar ve sonuçlar 1.0 sürümünden önce değişebilir. `NEWS.md` her değişikliği kaydeder.

## Kurulum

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

Komutu daha sonra güncellemek için `crimlab update` çalıştırın: Homebrew kopyasını brew ile yükseltir, paketlenmiş diğer kopyaların sahibi olan paket yöneticisini adlandırır ve kurulum betiklerinin oluşturduğu kopyayı, imzalı `SHA256SUMS` dosyasına karşı denetlenmiş en yeni sürümle değiştirir. GitHub'a erişilemediğinde sürüm dosyaları `https://crimlab.dev/rel` adresinden de sunulur (en son sürümün günlük bir kopyası); `CRIMLAB_BASE=https://crimlab.dev/rel` kurulum betiklerini oraya yönlendirir.

Java (Maven Central): `io.github.rootcoder007:crimlab`. Debian, Ubuntu ve openSUSE: [openSUSE Build Service depoları](https://build.opensuse.org/package/show/home:rootcoder007/crimlab) (komutlar `crimlab.dev` üzerinde).

R paketi bir C++17 derleyicisi gerektirir ve R ile birlikte gelenlerin ötesinde hiçbir R paketi gerektirmez.

C ve C++ programları aynı çekirdeklere doğrudan bağlanır; aşağıdaki [C ve C++'tan kullanım](#using-it-from-c-and-c) bölümüne bakın.

<a id="using-it-from-c-and-c"></a>

## C ve C++'tan kullanım

R, çekirdeklerin ön yüzlerinden yalnızca biridir, onlar için bir gereklilik değildir. Her istatistik `src/crimlab.h` içinde sade bir C fonksiyonudur: hiçbir istisna sınırı geçmez, sizin adınıza hiç bellek ayrılmaz ve içindeki hiçbir şey R'den haberdar değildir. Komut satırı programı ve R paketi aynı fonksiyonları çağırır.

Kullanmanın iki yolu:

```bash
# CMake
find_package(crimlab REQUIRED)
target_link_libraries(app PRIVATE crimlab::crimlab)
```

```sh
# pkg-config
cc $(pkg-config --cflags crimlab) app.c $(pkg-config --libs crimlab) -o app
```

Her ikisi de kütüphanenin bir kez derlenip kurulmasını gerektirir:

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
sudo cmake --install build            # lib, header, .pc and CMake config
```

`make -C cli install` aynı işi CMake olmadan yapar ve dağıtım paketlerinin kullandığı da budur. Her ikisi de `crimlab.h` dosyasını `include/crimlab/` altına kurar, dolayısıyla include satırı `#include <crimlab.h>` olur.

Kurulu kütüphaneye karşı denetlenmiş eksiksiz bir program:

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

Arayüzün üç özelliği; hepsi başlık dosyasında belirtilir ve `tests/` içindeki test tarafından sınanır:

- **İstisnalar değil, dönüş kodları.** `CLAB_OK` ve `CLAB_EARG`, `CLAB_EDOM`, `CLAB_EINTR`, `CLAB_ENOMEM`; `clab_strerror(code)` açıklamasını verir. Hatalı bir argüman, denetlediğiniz bir değerdir; asla bir longjmp ya da throw değildir.
- **Her diziye çağıran taraf sahiptir.** Girdiler sizin geçirdiğiniz işaretçilerdir, çıktılar sizin ayırdığınız işaretçilerdir. Kütüphane, serbest bırakmanız gereken hiçbir şey ayırmaz.
- **Kesmeler sizindir.** `clab_onintr(f, ev)`, uzun döngülerin yokladığı bir yüklem alır; R'deki Ctrl-C bir yeniden örnekleme (resampling) çekirdeğine bu yolla ulaşır. Bir C veya C++ ana programı kendi yüklemini ya da hiç durmamak için NULL geçirir.

`clab_jrun(name, json)` diğer giriş noktasıdır: komut satırı arayüzünün tamamı tek bir çağrıda, hemen yanında `jrun.h` içinde bildirilmiş, JSON bir yanıt döndürür. `crimlab`'in argüman işlemesini ve ön ayarlarını istediğinizde onu, sayıları istediğinizde `clab_*` fonksiyonlarını kullanın.

## Örnekler

### Kolluk faaliyetlerinde eşitsizlikler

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

### Aydınlatma oranları

```r
# both offence types clear better in B, yet B's aggregate rate is lower
clrsmp(clra = c(minor = 90, serious = 20), reca = c(minor = 100, serious = 50),
       clrb = c(minor = 19, serious = 60), recb = c(minor = 20, serious = 140))
```

### İnfaz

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

### DNA eşleşme istatistikleri

```r
# match probability with the Balding-Nichols correction
gtmp(p = c(D3 = 0.1, vWA = 0.2), q = c(0.3, NA), hom = c(FALSE, TRUE),
     theta = 0.03)

# a likelihood ratio needs a prior before it is a probability
lrpost(lr = 1e6, prior = 1 / 5e6)

# a match found by searching a database
dbsrch(mp = 1e-9, n = 5e6, pop = 3e7)
```

### Akrabalık, babalık ve karışımlar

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

### Olabilirlik oranlarının başarımı

```r
same <- c(50, 200, 8, 0.5)
diff <- c(0.01, 0.2, 1.5, 0.001)
cllr(same, diff)
cllrmin(same, diff)
lrcal(same, diff)
tipplt(same, diff)
eceplt(same, diff)
```

### Birlikte suç işleme ağları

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

### Mekânsal girdi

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

Düzlemsel fonksiyonlar tek bir uzunluk birimindeki Kartezyen koordinatları varsayar ve uzunlukları o birimde döndürür; `lonlat` argümanı olan fonksiyonlar boylam ve enlemi kendileri metreye izdüşürür (noktaların merkezi etrafında eşit alanlı bir projeksiyon) ve merkezleri derece olarak döndürür; bir çalışma dikdörtgeni (`win`) alan fonksiyonlar yalnızca düzlemsel koordinat kabul eder. Hepsi iki boyutludur.

### Sıcak noktalar, uzay-zaman ve suça yolculuk (journey to crime)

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

### Mekânsal ağırlıklar ve otokorelasyon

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

### Yakın tekrarlar, sıcak noktalar, taramalar ve mekânsal regresyon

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

### Risk araçları, iz delilleri, zaman ve veri taramaları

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

### Risk araçlarının ve öngörücü kolluğun denetimleri

```r
d <- fairsim(4000, nareas = 24, bias = 0.5, seed = 1)  # a known disparity
fairdf(d$det, d$group, base = "A")$tab[, c("group", "dp", "di", "dilo", "dihi")]
calaud(d$area, d$risk, d$det, d$group, nperm = 499, seed = 1)$groups
scrdsp(d$risk, d$group)$anova
nsbnd(c(a = 0.35, b = 0.55), a = 0.1, b = 0.2)$pairs   # ordered under noise?
impfpr(p = c(a = 0.3, b = 0.5), ppv = 0.6, fnr = 0.25)  # Chouldechova
oaxbd(d$risk, d$truth, d$group, ref = "A")$dec
```

### Raporları ve girdileri denetlemek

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

### İspatlar

```r
proof("vodtst")
```

## İspatları denetlemek

Lean 4 dosyaları `inst/lean` içindedir (`system.file("lean", package = "crimlab")` altına kurulur). [elan](https://github.com/leanprover/elan) kuruluyken:

```sh
cd inst/lean
lake exe cache get   # prebuilt Mathlib, about 5 GB
lake build
```

Hatasız ve `sorry` içermeyen bir derleme, denetimin kendisidir.

## Teşekkürler

crimlab, bu alanı kendisinden çok önce haritalandıran araştırmacıların omuzlarında durur. Yöntemler onlarındır, her yardım sayfası kaynağı belirtir ve bu çalışmaların paketi bir atfın taşıyabileceğinin ötesinde biçimlendirdiği yerlerde aşağıda adları anılır.

* Yerli halkların ruhsal iyi oluşuna ilişkin kestiriciler, University of Toronto Dalla Lana School of Public Health bünyesindeki Waakebiness-Bryce Institute for Indigenous Health'ten Profesör Suzanne Stewart'ın (Yellowknives Dene First Nation) ve Profesör Angela Mashford-Pringle'ın (Timiskaming First Nation) çerçevelerini izler. Onların çerçevelerini kestiricilere dönüştürürken yapılan her hata onların değil, paketindir.
* Politika değerlendirme fonksiyonları ve grafikleri (olay çalışmaları, kademeli benimseme, Goodman-Bacon paneli, kohort sonuçları, birini dışarıda bırakma (leave-one-out) ve permütasyon denetimleri), Profesör Ángela Zorro Medina'nın ceza muhakemesi reformu üzerine çalışmalarının tasarımlarını izler (Zorro Medina 2020; Acosta, Mejia ve Zorro Medina 2023).
* `gologt()`, eğimleri eşiğe göre farklılaşabilen, birikimli ya da komşu kategorili sıralı logitler kurar. `acatlg()` ve `bayord()` (ve `gologt(fam = "acat")`) komşu kategorili biçimi en çok olabilirlikle ve sonsal çekilişlerle kurar; bu, öngörülen olasılıkları O'Connell ve Laniyonu'nun (2025) Kanada federal cezaevlerindeki risk değerlendirme düzeyleri için yayımladıklarını yeniden üreten biçimdir. Alan verilerinin artıklarındaki mekânsal bağımlılık testleri (`gmoran()`, `lmspd()`), Profesör Ayobami Laniyonu'nun (2018) Moran I'sını ve Lagrange çarpanı testlerini kullanış biçimini izler.
* Bir cezaevi nüfusunun stok ve akış ölçüleri (`stkflw()`: ortalama günlük nüfus, ortalama kalış süresi ve bunları bağlayan özdeşlik) Lakner'in *A Manual of Statistical Sampling Methods for Corrections Planners* (1976) kitabındakilerdir.
* `mndla()`, ayrı tutma yerleştirmelerini Mandela Kuralları'na (Mandela Rules) göre okur. Hücre dışında geçen saatler kaydedilmişse, Profesör Jane B. Sprott ile Emekli Profesör Anthony N. Doob'un Kanada'nın Structured Intervention Units birimlerindeki kalışlara uyguladığı işlemsel tanımı sunar ([Sprott ve Doob 2021](https://www.crimsl.utoronto.ca/sites/www.crimsl.utoronto.ca/files/TortureSolitarySIUsSprottDoob23Feb2021_0.pdf)); süreleri ve uyarıları yayımlayan Ontario ayrı tutma tablolarının okunuşu ise paketin kendisine aittir. Onların raporları ve Profesör Doob'un başkanlık ettiği Structured Intervention Unit Implementation Advisory Panel'in çalışmaları, buradaki Ontario tablolarının analizlerine ışık tutmuştur. Profesör Doob'un *Canadian Civil Liberties Association et al. v. The Attorney General of Canada* davasındaki (Federal Mahkeme, dosya T-539-20, 2020) yeminli beyanının (affidavit) tablolarına ilişkin ön ayarlar, tahliyelere, mahpus akışına ve yaşa dair analizlerini yeniden üretir (`grprr()`, `stkflw()`); onun sorusu, yani hapsetmenin suçu izleyip izlemediği, `xcser()` ve `stpcp()` tarafından iki seriye sorulur. `rvwtim()`, `entcmp()` ve `dmvar()`, Sprott ve Doob (2021) ile Sprott, Doob ve Iftene (2021) çalışmalarındaki incelemeler, hücre dışında geçen saatler ve Independent External Decision Makers kararlarına ilişkin analizleri genel fonksiyonlara dönüştürür.
* Ön ayarlar kamu kurumlarının yayımladığı tabloları okur: Ontario Ministry of the Solicitor General (Offender Tracking Information System'den ayrı tutma ve gözaltında ölümler), Special Investigations Unit, Toronto Police Service, Correctional Service of Canada ve Statistics Canada. Yayımlanmış bir karşıtlığın tablosunun her etiketlemesine karşı denetimi (`relchk()`), örnek olayını Ontario Human Rights Commission'ın 2023'te yayımladığı düzeltmeden alır.
* Sonuçlar şu R paketlerine karşı denetlenmiş ve hız bunlarla karşılaştırılmıştır: bacondecomp, cobalt, DasGuptR, data.table, ddml, DemoDecomp, did, DRDID, EValue, Familias, fixest, forensim, forrel, geosphere, glmnet, grf, igraph, MatchIt, mlr3, netmem, paramlink, pedtools, ranger, relSim, sna, spatstat, spdep, SuperLearner, survey, tmle, tnet ve WeightIt.

Zamanını ayıran kişilere de teşekkürler: Uwe Ligges'e ve CRAN'daki meslektaşlarına; R-universe için Jeroen Ooms'a; rOpenSci incelemesinde, incelemeleri ve araçları buradaki denetimleri biçimlendiren Mark Padgham ve Mauro Lepore'ye; COPR konusundaki yardımları için Fedora topluluğuna ve özellikle sistem yöneticilerine; talepleri yanıtlayan ve inceleyen CRAN Task Views ile dağıtımların paket koleksiyonlarının bakımcılarına; ve bu çalışmayı bir paket olmadan önce inceleyen herkese.

Bu paketin dayandığı literatüre erişim sağladığı için University of Toronto Libraries'e teşekkürler.

Ve metin arayüzlerini çoğumuzun denemeye cesaret edemeyeceği kadar ileri götüren Tattoy'un yaratıcısı Thomas (Tom) Buckley-Houston'a; bağımsız bir dağıtımı ayakta tutan T2 SDE'nin René Rebe'sine; ve bu işi paketlemeye ilgi göstermiş Awesome-OS'un Frank Lemanschik'ine: bu ekosistemin tuhaf, bağımsız ucunu ayakta tuttukları ve kütüphane oraya düştüğünde başlayan sohbetler için.


## Atıf

> Ruhela, V. S. *crimlab: Statistical Toolkit for Criminology and Sociolegal Research.*
> R package. <https://github.com/rootcoder007/crimlab>

`citation("crimlab")` bu girdiyi kurulu paketin yılı ve sürümüyle birlikte verir.

## Lisans

Copyright 2026 Vansh Singh Ruhela (`rootcoder007`). GNU General Public License, sürüm 3 veya sonrası; bkz. `COPYING`. SPDX tanımlayıcısı `GPL-3.0-or-later`'dır.

## Python ve diğer diller

`py/`, yine crimlab adlı bir Python paketi içerir; bu paket `src/` içindeki aynı çekirdekleri derler ve yalnızca R'de bulunan dört fonksiyon dışında aynı fonksiyonları, argüman adlarını ve sonuçları sunar: `frmdl()`, `lrmdl()`, `gaopt()` ve `rfimp()`. Testleri her sayıyı R paketine karşı denetler. Hiçbir çalışma zamanı bağımlılığı yoktur. `pip install crimlab` ile ya da bir klondan `pip install ./py` ile kurun; girdilerin adla nasıl eşleştirildiği ve R'den birkaç farkı için `py/README.md` dosyasına bakın.

Her fonksiyonun her dildeki belgesi onun R yardım sayfasıdır: Python'da `help(crimlab.vodtst)` (LaTeX formüller, `.. math::`), `go doc crimlab.Vodtst`, `Fns.vodtst(json)` için Javadoc, npm paketinin tipli varsayılan dışa aktarımı ve Rust belgeleri (formüller docs.rs üzerinde KaTeX ile dizilir) onun gösterimini, formüllerini, varyansını, algoritmasını, varsayımlarını ve kaynaklarını taşır; `crimlab help FN` bunları komut satırı için yazdırır ve `man crimlab-fn` hepsini içerir.

`cli/`, `crimlab` komut satırı programını ve libcrimlab kütüphanesini derler; kütüphanenin tek giriş noktası olan `clab_jrun()` (`cli/jrun.h`), paketin bir fonksiyonunu R adıyla, argümanlarını bir JSON nesnesi olarak alarak çalıştırır ve sonucunu, R'nin denetimleri ve mesajlarıyla birlikte JSON olarak döndürür. `bindings/` altındaki Go, Rust, Java ve JavaScript paketleri ve Python paketinin fonksiyonlarının çoğu onu çağırır. R paketinin dışa aktarılan her fonksiyonunu içerir; yalnızca R'de bulunan yedisi hariç: `frmdl()`, `lrmdl()`, `gaopt()`, `rfimp()` ve operasyon ön ayarlarının oturum kaydı (`opsreg()`, `opsdel()`, `opswr()`). Bir sonucun `plot()` çıktısı da yalnızca R'dedir; diğer grafik fonksiyonları her dilde çizdikleri verileri döndürür. `plotsvg` bunları SVG olarak, `plotpng` ise PNG olarak (`scale`, `dpi`, `file`) paketin kendi tarama dönüştürücüsü ve çizgi yazı tipiyle çizer; `svgpng` bu grafiklerin SVG metnini PNG'ye dönüştürür. `crimlab -l` içerdiği fonksiyonları ve argümanlarını listeler, `cli/test.tsv` ise R paketinin bunlar için verdiği değerleri (`dev/clref.R`) tutar ve her ön yüz bunlara karşı test edilir. R'nin vereceği bir uyarı, sonuçta mesajlarından oluşan bir dizi olarak `warnings` içinde döndürülür. R dışında bir matris, satır veya sütun adları olmadan satırlarının dizisidir; bu nedenle bir sonuç sütunlarını R'nin adsız bir matris için yaptığı gibi adlandırır; R'nin fonksiyon olarak aldığı bir argümanın (`bandx()` fonksiyonunun `stat` argümanı) ise karşılığı yoktur.

    crimlab orrisk --or 2 --rate 0.1 --share 0.3
    echo '{"from": ["a", "a", "b"], "to": ["b", "c", "c"]}' | crimlab ntdeg -j

Sonucu rastgele olan bir fonksiyon, R dışında `seed` alır; çünkü orada onu çekebileceği bir R üreteci yoktur.

<!-- source: README.md SHA256 4bd7302bcbdd3f507002e010dbe43d7d60b5bb97c26eb599228d1018b0031e0b -->
