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

[English](https://github.com/rootcoder007/crimlab/blob/main/README.md) · [简体中文](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_zh.md) · [繁體中文](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_zh-TW.md) · [日本語](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ja.md) · [한국어](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ko.md) · [Türkçe](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_tr.md) · [Русский](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ru.md) · [Tiếng Việt](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_vi.md) · [ไทย](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_th.md) · [Deutsch](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_de.md) · [Español](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_es.md) · [Français](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_fr.md) · [Українська](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_uk.md) · [Polski](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_pl.md) · [Português (Brasil)](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_pt-BR.md) · [العربية](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ar.md) · [فارسی](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_fa.md) · **Bahasa Indonesia** · [Italiano](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_it.md)
· [Ελληνικά](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_el.md) · [മലയാളം](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ml.md) · [Roman Urdu](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ur-Latn.md) · [Română](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ro.md) · [Български](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_bg.md)

*Terjemahan ini mungkin tertinggal dari README berbahasa Inggris; versi bahasa Inggris yang berlaku.*

</div>

</div>

Penaksir, uji, dan pemeriksaan untuk data dari kepolisian, pengadilan,
lembaga pemasyarakatan, survei viktimisasi, dan laboratorium forensik.
Komputasi berjalan di inti C++17 terkompilasi dengan antarmuka C sederhana
(`src/crimlab.h`); fungsi-fungsi R memeriksa argumennya lalu memanggil inti
tersebut. Bila sebuah identitas atau batas memiliki bukti yang diperiksa
mesin di Lean, `proof()` menyebutkan nama teoremanya.

![crimlab dalam satu menit: tabel veil of darkness, rasio odds yang dilaporkan diperiksa terhadap setiap pelabelan tabelnya, paradoks tingkat penyelesaian perkara, audit kategori, tabulasi silang dengan interval untuk asosiasinya, volatilitas penempatan, posterior dari rasio kemungkinan, hot spot, autokorelasi spasial, program baris perintah, dan teorema di balik sebuah fungsi](https://raw.githubusercontent.com/rootcoder007/crimlab/main/man/figures/demo.svg)

Gunakan paket ini untuk menguji disparitas dalam catatan penghentian
(stop), menimbang bukti DNA dan bukti berbasis skor (score-based),
mengevaluasi kebijakan atau uji coba, mengaudit skor risiko, menaksir
viktimisasi dari NCVS, serta mendeskripsikan hukuman, karier kriminal,
penahanan, dan tempat kejahatan. `vignette("crimlab")` menelusuri beberapa
keluarga fungsi (disparitas, forensik, pemolisian, pemasyarakatan, jaringan,
tempat, instrumen risiko, preset, kesehatan masyarakat adat, plot, dan
bukti); panduan lainnya, di situs web, membahas tiap keluarga secara
bergiliran.

## Data masukan

Sebagian besar fungsi bekerja pada data ringkasan; yang lain menerima
catatan (satu baris per orang, perkara, insiden, transaksi, atau
wawancara):

* hitungan per kelompok: penghentian, penggeledahan, penggunaan kekuatan,
  tindak pidana yang tercatat dan terselesaikan, penduduk, pelaku, dan
  korban;
* hasil individual berkode 0 atau 1, dengan kelompok atau keputusan untuk
  tiap orang: pembebasan, hukuman, penghukuman ulang;
* frekuensi alel dan genotipe pada satu atau lebih lokus;
* rasio kemungkinan dari perbandingan validasi yang sumbernya diketahui;
* jaringan sebagai daftar sisi berlabel (siapa melakukan kejahatan bersama
  siapa, siapa menyerahkan apa kepada siapa), atau tabel insiden yang
  mencantumkan pelaku setiap insiden;
* lokasi titik insiden, planar atau bujur dan lintang (vektor, tabel, atau
  titik sf), dengan waktu, bobot, atau hitungan per wilayah;
* skor risiko beserta hasil dan kelompok, pengukuran bukti jejak, jendela
  waktu peristiwa, angka yang dilaporkan, selisih pasangan yang dicocokkan,
  dan hitungan dari waktu ke waktu.

## Cakupan

Setiap panduan membahas satu keluarga fungsi, ditampilkan dengan contoh dan
plotnya; `vignette("crimlab")` adalah penelusuran umumnya. Di bawah ini,
setiap panduan beserta fungsi-fungsi pertama yang ditampilkannya.
* Disparitas, tolok ukur, dan pemeriksaan angka yang dilaporkan: uji
  disparitas dalam penghentian dan hasilnya, serta pemeriksaan bahwa rasio
  atau tabel yang diterbitkan memang menyatakan apa yang dianggap
  dinyatakannya (`vodtst()`, `orrisk()`, `outtst()`, `thrtst()`, `ibench()`
  dan 6 lainnya).
* Bukti forensik dan akuntansi forensik: rasio kemungkinan untuk
  perbandingan forensik, seberapa baik sistem yang melaporkannya
  terkalibrasi, plot yang menunjukkannya, serta uji laporan keuangan dan
  buku besar (`gtmp()`, `lrpost()`, `cllr()`, `cllrmin()`, `lrcal()` dan 55
  lainnya).
* Statistika forensik: metode-metode *Handbook of Forensic Statistics*
  (Banks, Kafadar, Kaye, dan Tackett, ed., 2020, CRC), sesuai urutan babnya,
  sebagaimana dihitung oleh crimlab (`smlci()`, `bbxerr()`, `rndtst()`,
  `lrdec()`, `scrlr()` dan 6 lainnya).
* Identifikasi saksi mata, toksikologi, dan tafonomi: kinerja barisan
  identifikasi (lineup), kalibrasi metode toksikologi, redistribusi
  pascakematian dan waktu sejak kematian, serta penggunaan alkohol dan
  narkoba (`lnroc()`, `lnsize()`, `txcal()`, `lodimp()`, `pmrrat()` dan 10
  lainnya).
* Pemolisian, kejahatan yang dilaporkan polisi, dan efek jera: tingkat
  penyelesaian perkara, batas paparan, tingkat keparahan dan pelaporan
  kejahatan, serta bagaimana risiko pemeriksaan atau penangkapan menimbulkan
  efek jera (`clrsmp()`, `expbnd()`, `misrd()`, `rtmhs()`, `crsev()` dan 8
  lainnya).
* Antrean, kebutuhan personel, dan alokasi patroli: berapa banyak penerima
  panggilan, petugas dispatch, dan petugas patroli yang dibutuhkan oleh
  suatu kurva permintaan (`erlq()`, `erlstf()`, `erlpri()`, `ptstaf()`,
  `shmin()` dan 2 lainnya).
* Keselamatan jalan: paparan, penyaringan, dan sebelum-sesudah: penegakan
  hukum lalu lintas dan analisis keselamatan jalan seperti dalam *Highway
  Safety Manual* AASHTO (ed. ke-1, 2010) (`trfx()`, `trfgr()`, `crtrt()`,
  `crsev()`, `nbreg()` dan 3 lainnya).
* Pemasyarakatan, penahanan, dan arus perkara pengadilan: inkapasitasi,
  batas efek hukuman, stok dan arus dalam penahanan dan tunggakan perkara
  pengadilan, serta pengasingan (segregation) berdasarkan Mandela Rules
  (`incap()`, `incapr()`, `sellab()`, `losbnd()`, `sntbnd()` dan 12
  lainnya).
* Volatilitas penempatan dan kompleksitas peringatan: seberapa sering orang
  dalam tahanan dipindahkan dalam setahun, berapa banyak peringatan yang
  dimuat sebuah catatan, dan apa akibat dari keduanya (`plcvol()`,
  `alrtcx()`, `otpyr()`, `cntmix()`, `cxvol()` dan 3 lainnya).
* Model campuran: intersep acak untuk hasil kontinu, di samping model hitung
  dan biner (`hlmfit()`, `cntmix()`, `mlvlgt()`).
* Pengadilan, pemidanaan, dan perjalanan hidup: desain berbasis kelonggaran
  hakim (judge leniency), model pemidanaan, kurva usia-kejahatan, risiko
  kumulatif, dan alur sistem peradilan (`jdgiv()`, `jmono()`, `mmshr()`,
  `pscred()`, `gologt()` dan 21 lainnya).
* Jaringan pelaku bersama (co-offending): membangun jaringan pelaku bersama
  dan mengukur siapa yang sentral di dalamnya (`coofg()`, `ntdeg()`,
  `ntbtw()`, `ntcls()`, `ntevc()` dan 6 lainnya).
* Geometri spasial dan sentrografi: jarak, proyeksi, pusat, elips, dan
  geometri lain yang menjadi titik awal analisis spasial kejahatan
  (`hvdist()`, `cgstat()`, `cgmedn()`, `webpt()`, `sdell()` dan 29
  lainnya).
* Geometri titik dan peta: koordinat yang ditulis sebagai WKT, dan
  spesifikasi peta yang digambar sebagai satu berkas HTML mandiri yang
  terbuka tanpa jaringan sama sekali (`ptwkt()`, `svgmap()`, `lfspec()`).
* Analisis spasial kejahatan: hot spot, klaster, dan near repeat: hot spot,
  pengklasteran, statistik pemindaian, uji near-repeat, dan permukaan
  kepadatan kejahatan (`knxnr()`, `kdsurf()`, `dbscn()`, `hsper()`,
  `ebshr()` dan 33 lainnya).
* Analisis spasial gaya CrimeStat: rutin-rutin dari manual *CrimeStat IV*
  karya Levine (versi 4.02, National Institute of Justice), bab demi bab,
  pada satu pola insiden simulasi (`cgstat()`, `gmoran()`, `nnidx()`,
  `fzmode()`, `nnhclu()` dan 5 lainnya).
* Geostatistika dan epidemiologi spasial: variogram dan kriging, serta
  model tingkat (rate) pada level wilayah dengan ketergantungan spasial
  (`vgemp()`, `vgfit()`, `okrge()`, `bkrig()`, `krigcv()` dan 19 lainnya).
* Instrumen risiko dan pemolisian prediktif: keadilan (fairness) skor risiko
  antarkelompok, kalibrasinya, dan audit aturan pemolisian prediktif
  (`fairdf()`, `tmpaud()`, `calaud()`, `scrdsp()`, `lipaud()` dan 32
  lainnya).
* Prakiraan risiko dengan pembelajaran statistik: memprakirakan hasil biner
  (kegagalan setelah pembebasan) dari prediktor riwayat kriminal dengan
  prosedur Berk (2016) (`cartr()`, `rfcls()`, `cnftab()`, `sgbst()`,
  `xpimp()` dan 1 lainnya).
* Hitungan, tingkat, konsentrasi, dan tabel yang diterbitkan: regresi
  hitungan, tingkat terstandardisasi, tabulasi silang, konsentrasi
  kejahatan, angka gelap (dark figure), dan tabel yang diterbitkan dalam
  rentang (`cntreg()`, `grprr()`, `dastd()`, `sirex()`, `ctabx()` dan 11
  lainnya).
* Tabel perubahan, pergeseran antarrilis, dan peta wilayah: tabel tahun ke
  tahun dalam beberapa format, uji bahwa rilis data yang baru masih
  menyerupai rilis sebelumnya, dan pemeriksaan peta wilayah (`yoysmry()`,
  `yoywr()`, `drftks()`, `drftpsi()`, `drftchisq()` dan 4 lainnya).
* Mendeskripsikan tabel dan menjaga keutuhan kategorinya: profil data frame,
  tabel frekuensi dan korelasi, serta pengaman terhadap kategori yang
  berubah diam-diam (`profcols()`, `inlhist()`, `freqtbl()`, `cortbl()`,
  `topcors()` dan 20 lainnya).
* Learner, preset, dan data yang lebih besar dari memori: regresi
  berpenalti dan hutan acak yang ditulis di dalam paket, pemeriksaan
  sebelum model diestimasi, dan ringkasan data yang dibaca dalam satu kali
  lintasan (`enpath()`, `lgtreg()`, `rfor()`, `suplrn()`, `cartr()` dan 31
  lainnya).
* Estimasi kausal dan regresi diskontinuitas: double machine learning,
  keseimbangan, sensitivitas estimasi terhadap hal yang tidak diukur, dan
  regresi diskontinuitas (`dmlx()`, `ulcate()`, `cbatt()`, `smdbal()`,
  `evlx()` dan 22 lainnya).
* Eksperimen dan evaluasi kebijakan: randomisasi, kuasa uji, uji
  falsifikasi, difference-in-differences, event study, dan kontrol sintetis
  (`rndalc()`, `blkprm()`, `pwranv()`, `pwrsim()`, `falsctl()` dan 16
  lainnya).
* Peristiwa dalam waktu: penularan, tren, dan operasi: proses
  self-exciting, tren, titik perubahan, analisis survival, prakiraan, dan
  metode lain untuk peristiwa dalam waktu (`hwkfit()`, `hwkres()`,
  `hwksim()`, `trndrr()`, `stpcp()` dan 29 lainnya).
* Tabel dari luar: sebelas kolom tabel crimedata dibaca ke dalam bentuk
  milik paket, dengan setiap kolom yang hilang disebutkan dalam pesan galat
  (`crimesch()`, `clncolnms()`).
* Survei dan statistik ringkasan: estimasi survei beserta desainnya, dan
  statistik ringkasan yang menjadi dasar bagian lain paket ini (`svymx()`,
  `svypci()`, `svyqual()`, `rscchi()`, `strsmp()` dan 21 lainnya).
* Kesehatan dan kesejahteraan masyarakat adat: tabel kesehatan dan
  kesejahteraan First Nations, Inuit, dan Métis (`sctidy()`, `scests()`,
  `qltyrcd()`, `limfrom()`, `indgap()` dan 21 lainnya).
* Polusi udara dan jejak sebuah komputasi: dispersi polutan, beban
  kesehatan yang diatribusikan kepadanya, serta biaya energi dan karbon
  dari menjalankan sebuah analisis (`plmfld()`, `attrfrac()`, `mortdisp()`,
  `polbrdn()`, `polbrdarea()` dan 6 lainnya).
* Paparan lingkungan dan kejahatan: desain yang menaksir efek paparan
  lingkungan terhadap kejahatan (`ppmlfe()`, `ivfe()`, `ppmlcf()`,
  `expgmm()`, `windiv()` dan 19 lainnya).
* Kejahatan lingkungan, data panel, serta pencarian dan pertolongan: model
  dan uji panel yang digunakan untuk kejahatan lingkungan, serta teori
  pencarian di balik rencana pencarian dan pertolongan (`lmdix()`,
  `fepnl()`, `pcdtst()`, `gmmpnl()`, `wsctst()` dan 3 lainnya).
* Penskalaan dan titik ideal: skor kesepakatan dan metode penskalaan yang
  menempatkan pemilih, hakim, atau butir pada sebuah garis atau bidang
  (`votagr()`, `amscal()`, `bbscal()`, `optcls()`, `ordocl()` dan 58
  lainnya).
* Penskalaan multidimensi dan ketidakpastiannya: penskalaan klasik, metrik,
  dan ordinal, perbandingan Procrustes, perbedaan individual, dan
  ketidakpastian bootstrap (`procrs()`, `indscl()`, `scboot()`).
* Laporan pengawasan polisi dan data terbuka: membaca teks laporan
  pengawasan polisi ke dalam kolom-kolom, dan memuat tabel dari layanan data
  terbuka proyek ini (`ovrtxt()`, `ovrdte()`, `ovrsch()`, `ovrpar()`,
  `ovrsoc()` dan 8 lainnya).
* Jejak sepatu, citra, dan perbandingan suara: perbandingan jejak sepatu dan
  citra, serta rasio kemungkinan dalam perbandingan suara forensik
  (`pngrd()`, `svgpng()`, `pnmrd()`, `shprep()`, `thrbin()` dan 11
  lainnya).
* Operasi kepolisian, lalu lintas, dan model kecelakaan: data operasional
  dan lalu lintas sebuah kepolisian, penyaringan keselamatan jalan, serta
  model jumlah dan keparahan kecelakaan (`erlq()`, `erlcmp()`, `erlcyc()`,
  `erlinf()`, `erlrel()` dan 46 lainnya).
* Pembantu plot, bukti, dan sisanya: fungsi pembantu plot yang dipakai
  bersama di paket ini, teorema di balik sebuah fungsi, dan fungsi-fungsi
  yang tidak dimuat panduan lain (`plotevgrid()`, `plotcoh()`, `proof()`,
  `updchk()`, `hwpwr()`).

## Algoritma

Setiap metode di sini adalah metode yang telah diterbitkan, dan dikutip di
halaman bantuannya. Yang ditambahkan paket ini adalah satu implementasi
yang cermat untuk masing-masing: argumen diperiksa di R dan sekali lagi di
kernel terkompilasi, besaran yang meluap (overflow) atau saling meniadakan
dalam rumus yang langsung dihitung dalam bentuk yang stabil, dan sebagian
besar fungsi bersandar pada identitas atau batas yang dibuktikan di Lean,
yang disebutkan oleh `proof()`.

## Kecepatan

`dev/bench.R` mengukur waktu setiap fungsi terhadap setiap paket lain yang
ditemukan menghitung besaran yang sama, pada masukan tetap dengan seed dan
pada ukuran yang dijumpai dalam praktik, setelah memeriksa bahwa keduanya
memberi nilai yang sama; `dev/bench-net.R` melakukan hal yang sama untuk
fungsi jaringan. Hasil pencarian paket-paket tersebut, beserta alasan
setiap kandidat menghitung atau tidak menghitung besaran yang sama, ada di
[inst/bench/counterparts.csv](https://github.com/rootcoder007/crimlab/blob/main/inst/bench/counterparts.csv) (ditulis
oleh `dev/cpart.R`). Bila tidak ada paket yang menghitung suatu besaran,
waktu fungsi diukur terhadap rmorie atau implementasi rumusnya dalam base
R. Tabel-tabelnya, dengan mesin, bebannya selama setiap putaran, dan
sebaran atas tiga putaran, ada di
[inst/bench/bench.md](https://github.com/rootcoder007/crimlab/blob/main/inst/bench/bench.md) (dan `bench.csv`) serta
`inst/bench/net.csv`. Daftar di bawah ini ditulis oleh skrip yang sama dari
tabel-tabel tersebut. Fungsi spasial dan learner memiliki tabel kecepatan
sendiri, `inst/bench/sp.csv` (`dev/bench-sp.R`) dan `inst/bench/dml.csv`;
ketiganya menamai kolomnya dengan cara yang sama.

<!-- bench start: written by dev/bench.R -->
Lebih cepat, setidaknya sepersepuluh, daripada setiap paket lain yang ditemukan menghitung besaran yang sama, pada setiap ukuran yang diukur: `gtmp()`, `mixlr()`, `cllr()`, `cllrmin()`, `eceplt()`, `clrsmp()`.

Tidak lebih cepat daripada paket lain pada suatu ukuran yang diukur: `kinidx()`, `patidx()`, `lrcal()`.

Tidak ditemukan paket lain yang menghitung besaran yang sama, sehingga tidak ada klaim kecepatan terhadap paket lain: `vodtst()`, `orrisk()`, `outtst()`, `dspbm()`, `dyadrt()`, `expbnd()`, `misrd()`, `rtmhs()`, `incap()`, `incapr()`, `sellab()`, `losbnd()`, `sntbnd()`, `hzdsel()`, `lrpost()`, `dbsrch()`, `tipplt()`, `proof()`. Di antaranya, dibandingkan dengan rmorie: lebih cepat pada setiap ukuran yang diukur: `vodtst()`, `orrisk()`, `outtst()`, `dspbm()`, `dyadrt()`, `expbnd()`, `misrd()`, `rtmhs()`, `incapr()`, `sellab()`, `losbnd()`, `sntbnd()`, `hzdsel()`; tidak lebih cepat pada suatu ukuran: `incap()`. Dibandingkan dengan implementasi rumus dalam base R: lebih cepat pada setiap ukuran yang diukur: `dbsrch()`, `proof()`; tidak lebih cepat pada suatu ukuran: `lrpost()`, `tipplt()`.
<!-- bench end -->

<!-- netbench start: written by dev/bench-net.R -->
Jaringan, terhadap igraph, sna, tnet, dan netmem: lebih cepat, setidaknya sepersepuluh, daripada setiap paket yang menghitung ukuran yang sama, pada setiap ukuran yang diukur, dengan hanya menghitung ukuran tersebut pada graf yang sudah dibangun paket lain: `ntcls()`, `ntevc()`, `ntcmp()`, `ntlvn()`, `ntmod()`, `ntbrk()`, `coofg()`. Tidak lebih cepat pada suatu ukuran menurut perhitungan itu: `ntdeg()`, `ntbtw()`, `ntcore()`; di antaranya, dengan ikut menghitung pembangunan graf paket lain dari label yang sama, yang sudah termasuk dalam waktu crimlab, lebih cepat pada setiap ukuran: `ntcore()`. Tidak ditemukan paket lain: `ntchg()`.
<!-- netbench end -->

## Siklus hidup

Eksperimental: nama fungsi, argumen, dan hasil dapat berubah sebelum versi
1.0. `NEWS.md` mencatat setiap perubahan.

## Instalasi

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

Untuk memperbarui perintahnya nanti, jalankan `crimlab update`: perintah ini
meningkatkan salinan Homebrew dengan brew, menyebutkan manajer paket yang
memiliki salinan terpaket lainnya, dan mengganti salinan yang dibuat oleh
skrip instalasi dengan rilis terbaru, yang diperiksa terhadap `SHA256SUMS`
bertanda tangannya. Bila GitHub tidak dapat dijangkau, berkas rilis juga
disajikan di `https://crimlab.dev/rel` (salinan harian dari rilis terbaru);
`CRIMLAB_BASE=https://crimlab.dev/rel` mengarahkan skrip instalasi ke sana.

Java (Maven Central): `io.github.rootcoder007:crimlab`. Debian, Ubuntu, dan openSUSE: [repositori openSUSE Build Service](https://build.opensuse.org/package/show/home:rootcoder007/crimlab) (perintahnya di `crimlab.dev`).

Paket R memerlukan kompilator C++17 dan tidak memerlukan paket R apa pun
selain yang disertakan bersama R.

Program C dan C++ menautkan kernel yang sama secara langsung — lihat
[Menggunakannya dari C dan C++](#using-it-from-c-and-c) di bawah.

<a id="using-it-from-c-and-c"></a>

## Menggunakannya dari C dan C++

R adalah salah satu antarmuka ke kernel, bukan prasyarat bagi kernel
tersebut. Setiap statistik adalah fungsi C biasa di `src/crimlab.h` — tidak
ada eksepsi yang melintasi batas, tidak ada memori yang dialokasikan atas
nama Anda, dan tidak ada apa pun di dalamnya yang mengenal R. Program baris
perintah dan paket R sama-sama memanggil fungsi yang sama.

Dua cara menggunakannya:

```bash
# CMake
find_package(crimlab REQUIRED)
target_link_libraries(app PRIVATE crimlab::crimlab)
```

```sh
# pkg-config
cc $(pkg-config --cflags crimlab) app.c $(pkg-config --libs crimlab) -o app
```

Keduanya memerlukan pustaka yang dibangun dan dipasang sekali:

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
sudo cmake --install build            # lib, header, .pc and CMake config
```

`make -C cli install` melakukan pekerjaan yang sama tanpa CMake dan itulah
yang digunakan paket-paket distribusi. Keduanya memasang `crimlab.h` di
bawah `include/crimlab/`, sehingga baris include-nya adalah
`#include <crimlab.h>`.

Program lengkap, diperiksa terhadap pustaka yang terpasang:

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

Tiga sifat antarmuka, yang semuanya dinyatakan oleh header dan diuji oleh
tes di `tests/`:

- **Kode kembali, bukan eksepsi.** `CLAB_OK` dan `CLAB_EARG`, `CLAB_EDOM`,
  `CLAB_EINTR`, `CLAB_ENOMEM`; `clab_strerror(code)` memberikan
  keterangannya dalam kata-kata. Argumen yang salah adalah nilai yang Anda
  periksa, tidak pernah longjmp atau throw.
- **Pemanggil memiliki setiap array.** Masukan adalah pointer yang Anda
  berikan, keluaran adalah pointer yang Anda alokasikan. Pustaka tidak
  mengalokasikan apa pun yang harus Anda bebaskan.
- **Interupsi ada di tangan Anda.** `clab_onintr(f, ev)` menerima predikat
  yang diperiksa oleh loop panjang; dengan cara inilah Ctrl-C di R mencapai
  kernel resampling. Host C atau C++ memberikan predikatnya sendiri, atau
  NULL agar tidak pernah berhenti.

`clab_jrun(name, json)` adalah titik masuk yang lain: seluruh antarmuka
baris perintah sebagai satu panggilan, dideklarasikan di `jrun.h` di
sebelahnya, yang mengembalikan jawaban JSON. Gunakan bila Anda menginginkan
penanganan argumen dan preset `crimlab`; gunakan fungsi `clab_*` bila Anda
menginginkan angkanya.

## Contoh

### Disparitas dalam pemolisian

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

### Tingkat penyelesaian perkara

```r
# both offence types clear better in B, yet B's aggregate rate is lower
clrsmp(clra = c(minor = 90, serious = 20), reca = c(minor = 100, serious = 50),
       clrb = c(minor = 19, serious = 60), recb = c(minor = 20, serious = 140))
```

### Pemasyarakatan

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

### Statistik kecocokan DNA

```r
# match probability with the Balding-Nichols correction
gtmp(p = c(D3 = 0.1, vWA = 0.2), q = c(0.3, NA), hom = c(FALSE, TRUE),
     theta = 0.03)

# a likelihood ratio needs a prior before it is a probability
lrpost(lr = 1e6, prior = 1 / 5e6)

# a match found by searching a database
dbsrch(mp = 1e-9, n = 5e6, pop = 3e7)
```

### Kekerabatan, paternitas, dan campuran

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

### Kinerja rasio kemungkinan

```r
same <- c(50, 200, 8, 0.5)
diff <- c(0.01, 0.2, 1.5, 0.001)
cllr(same, diff)
cllrmin(same, diff)
lrcal(same, diff)
tipplt(same, diff)
eceplt(same, diff)
```

### Jaringan pelaku bersama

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

### Masukan spasial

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

Fungsi planar mengasumsikan koordinat Kartesius dalam satu satuan panjang
dan mengembalikan panjang dalam satuan itu; fungsi dengan argumen `lonlat`
memproyeksikan sendiri bujur dan lintang ke meter (proyeksi luas-sama di
sekitar pusat titik-titik) dan mengembalikan pusat dalam derajat; fungsi
yang menerima persegi panjang wilayah studi (`win`) hanya menerima
koordinat planar. Semuanya dua dimensi.

### Hot spot, ruang-waktu, dan perjalanan menuju kejahatan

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


### Bobot spasial dan autokorelasi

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
### Near repeat, hot spot, pemindaian, dan regresi spasial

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

### Instrumen risiko, bukti jejak, waktu, dan penyaringan data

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

### Audit instrumen risiko dan pemolisian prediktif

```r
d <- fairsim(4000, nareas = 24, bias = 0.5, seed = 1)  # a known disparity
fairdf(d$det, d$group, base = "A")$tab[, c("group", "dp", "di", "dilo", "dihi")]
calaud(d$area, d$risk, d$det, d$group, nperm = 499, seed = 1)$groups
scrdsp(d$risk, d$group)$anova
nsbnd(c(a = 0.35, b = 0.55), a = 0.1, b = 0.2)$pairs   # ordered under noise?
impfpr(p = c(a = 0.3, b = 0.5), ppv = 0.6, fnr = 0.25)  # Chouldechova
oaxbd(d$risk, d$truth, d$group, ref = "A")$dec
```

### Memeriksa laporan dan masukan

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

### Bukti

```r
proof("vodtst")
```

## Memeriksa bukti

Berkas Lean 4 ada di `inst/lean` (terpasang di bawah
`system.file("lean", package = "crimlab")`). Dengan
[elan](https://github.com/leanprover/elan) terpasang:

```sh
cd inst/lean
lake exe cache get   # prebuilt Mathlib, about 5 GB
lake build
```

Build tanpa galat dan tanpa `sorry` adalah pemeriksaannya.

## Ucapan terima kasih

crimlab berdiri di atas bahu para peneliti yang telah memetakan bidang ini
jauh sebelumnya. Metodenya milik mereka, setiap halaman bantuan menyebutkan
sumbernya, dan bila karya itu membentuk paket ini melampaui apa yang dapat
dibawa oleh sebuah kutipan, karya tersebut disebutkan di bawah.

* Penaksir kesejahteraan mental masyarakat adat mengikuti kerangka
  Profesor Suzanne Stewart (Yellowknives Dene First Nation) dan Profesor
  Angela Mashford-Pringle (Timiskaming First Nation), dari Waakebiness-Bryce
  Institute for Indigenous Health di Dalla Lana School of Public Health,
  University of Toronto. Setiap kesalahan dalam mengubah kerangka mereka
  menjadi penaksir adalah kesalahan paket ini, bukan mereka.
* Fungsi evaluasi kebijakan dan plotnya (event study, adopsi bertahap, panel
  Goodman-Bacon, hasil kohort, pemeriksaan leave-one-out dan permutasi)
  mengikuti desain studi Profesor Ángela Zorro Medina tentang reformasi
  hukum acara pidana (Zorro Medina 2020; Acosta, Mejia, dan Zorro Medina
  2023).
* `gologt()` mengestimasi logit ordinal yang kemiringannya dapat berbeda
  menurut ambang, kumulatif atau kategori bersebelahan. `acatlg()` dan
  `bayord()` (serta `gologt(fam = "acat")`) mengestimasi bentuk kategori
  bersebelahan, dengan kemungkinan maksimum dan dengan penarikan dari
  posterior; inilah bentuk yang probabilitas prediksinya mereproduksi
  probabilitas yang diterbitkan O'Connell dan Laniyonu (2025) untuk tingkat
  penilaian risiko di penjara federal Kanada. Uji ketergantungan spasial
  pada residual wilayah (`gmoran()`, `lmspd()`) mengikuti penggunaan
  Moran's I dan uji pengali Lagrange oleh Profesor Ayobami Laniyonu (2018).
* Ukuran stok dan arus populasi tahanan (`stkflw()`: populasi harian
  rata-rata, rata-rata lama tinggal, dan identitas yang mengikat keduanya)
  adalah ukuran dari *A Manual of Statistical Sampling Methods for
  Corrections Planners* karya Lakner (1976).
* `mndla()` membaca penempatan pengasingan berdasarkan Mandela Rules. Bila
  jam di luar sel tercatat, fungsi ini menawarkan definisi operasional yang
  diterapkan Profesor Jane B. Sprott dan Profesor Emeritus Anthony N. Doob
  pada masa tinggal di Structured Intervention Units Kanada ([Sprott dan
  Doob 2021](https://www.crimsl.utoronto.ca/sites/www.crimsl.utoronto.ca/files/TortureSolitarySIUsSprottDoob23Feb2021_0.pdf));
  pembacaan tabel pengasingan Ontario, yang menerbitkan durasi dan
  peringatan, adalah milik paket ini sendiri. Laporan-laporan mereka, dan
  kerja Structured Intervention Unit Implementation Advisory Panel yang
  diketuai Profesor Doob, menjadi dasar analisis tabel Ontario di sini.
  Preset pada tabel-tabel affidavit Profesor Doob dalam perkara *Canadian
  Civil Liberties Association et al. v. The Attorney General of Canada*
  (Federal Court file T-539-20, 2020) mereproduksi analisisnya tentang
  pembebasan, arus narapidana, dan usia (`grprr()`, `stkflw()`);
  pertanyaannya, apakah pemenjaraan mengikuti kejahatan, diajukan pada dua
  deret oleh `xcser()` dan `stpcp()`. `rvwtim()`, `entcmp()`, dan `dmvar()`
  menjadikan fungsi umum analisis dalam Sprott dan Doob (2021) dan dalam
  Sprott, Doob, dan Iftene (2021) tentang peninjauan, jam di luar sel, dan
  keputusan Independent External Decision Makers.
* Preset membaca tabel yang diterbitkan badan publik: Ministry of the
  Solicitor General Ontario (pengasingan dan kematian dalam tahanan, dari
  Offender Tracking Information System), Special Investigations Unit,
  Toronto Police Service, Correctional Service of Canada, dan Statistics
  Canada. Pemeriksaan kontras yang dilaporkan terhadap setiap pelabelan
  tabelnya (`relchk()`) mengambil kasusnya dari koreksi yang diterbitkan
  Ontario Human Rights Commission pada 2023.
* Hasil diperiksa terhadap paket-paket R berikut, dan kecepatannya
  dibandingkan dengannya: bacondecomp, cobalt, DasGuptR, data.table, ddml,
  DemoDecomp, did, DRDID, EValue, Familias, fixest, forensim, forrel,
  geosphere, glmnet, grf, igraph, MatchIt, mlr3, netmem, paramlink,
  pedtools, ranger, relSim, sna, spatstat, spdep, SuperLearner, survey,
  tmle, tnet, dan WeightIt.

Terima kasih juga kepada orang-orang yang telah meluangkan waktunya: Uwe
Ligges dan rekan-rekannya di CRAN; Jeroen Ooms, untuk R-universe; Mark
Padgham dan Mauro Lepore, dalam tinjauan rOpenSci, yang tinjauan dan
perangkatnya membentuk pemeriksaan di sini; komunitas Fedora, terutama
para administrator sistemnya, atas bantuan mereka dengan COPR; para
pemelihara CRAN Task Views dan koleksi paket distribusi yang menjawab dan
meninjau permohonan; serta semua orang yang meninjau karya ini sebelum
menjadi sebuah paket.

Terima kasih kepada University of Toronto Libraries atas akses ke
literatur yang menjadi sumber paket ini.

Dan kepada Thomas (Tom) Buckley-Houston, yang Tattoy-nya mendorong antarmuka berbasis teks lebih jauh daripada yang dicoba sebagian besar dari kami; René Rebe, yang T2 SDE-nya menjaga distribusi independen tetap hidup; dan Frank Lemanschik, yang Awesome-OS-nya tertarik mengemas karya ini: karena menjaga ujung ekosistem ini yang canggung dan independen tetap berjalan, dan untuk percakapan yang menyusul ketika pustaka ini muncul di sana.


## Sitasi

> Ruhela, V. S. *crimlab: Statistical Toolkit for Criminology and Sociolegal Research.*
> R package. <https://github.com/rootcoder007/crimlab>

`citation("crimlab")` memberikan entri ini beserta tahun dan versi paket
yang terpasang.

## Lisensi

Copyright 2026 Vansh Singh Ruhela (`rootcoder007`). GNU General Public
License, version 3 or later; lihat `COPYING`. Pengenal SPDX-nya adalah
`GPL-3.0-or-later`.

## Python dan bahasa lain

`py/` berisi paket Python, juga bernama crimlab, yang mengompilasi kernel
yang sama dari `src/` dan memberikan fungsi, nama argumen, dan hasil yang
sama, kecuali empat fungsi yang hanya ada di R: `frmdl()`, `lrmdl()`,
`gaopt()`, dan `rfimp()`. Tesnya memeriksa setiap angka terhadap paket R.
Paket ini tidak memiliki dependensi runtime. Pasang dengan `pip install
crimlab`, atau dari klon dengan `pip install ./py`; lihat `py/README.md`
tentang cara masukan dicocokkan berdasarkan nama dan sedikit perbedaannya
dari R.

Dokumentasi setiap fungsi dalam setiap bahasa adalah halaman bantuan R-nya:
`help(crimlab.vodtst)` di Python (rumus dalam LaTeX, `.. math::`), `go doc
crimlab.Vodtst`, Javadoc dari `Fns.vodtst(json)`, ekspor default bertipe
dari paket npm, dan dokumentasi Rust (rumus disusun oleh KaTeX di docs.rs)
memuat notasi, rumus, varians, algoritma, asumsi, dan referensinya;
`crimlab help FN` mencetaknya untuk baris perintah, dan `man crimlab-fn`
memuat semuanya.

`cli/` membangun program baris perintah `crimlab` dan pustaka libcrimlab,
yang satu-satunya titik masuknya, `clab_jrun()` (`cli/jrun.h`), menjalankan
sebuah fungsi paket berdasarkan nama R-nya dengan argumennya sebagai objek
JSON dan mengembalikan hasilnya sebagai JSON, dengan pemeriksaan dan pesan
R. Paket Go, Rust, Java, dan JavaScript di bawah `bindings/` memanggilnya,
begitu pula sebagian besar fungsi paket Python. Pustaka ini memuat setiap
fungsi yang diekspor paket R kecuali tujuh yang hanya ada di R: `frmdl()`,
`lrmdl()`, `gaopt()`, `rfimp()`, dan registri sesi preset operasi
(`opsreg()`, `opsdel()`, `opswr()`). `plot()` dari sebuah hasil juga hanya
milik R; fungsi plot lainnya mengembalikan data yang digambarnya dalam
setiap bahasa. `plotsvg` menggambarnya sebagai SVG dan `plotpng` sebagai
PNG (`scale`, `dpi`, `file`), dengan rasterizer dan fon goresan (stroke
font) milik paket sendiri; `svgpng` mengubah teks SVG dari plot-plot ini
menjadi PNG. `crimlab -l` mencantumkan fungsi yang dimuatnya beserta
argumennya, dan `cli/test.tsv` memuat nilai yang diberikan paket R untuk
fungsi-fungsi itu (`dev/clref.R`), yang menjadi acuan pengujian setiap
antarmuka. Peringatan yang akan diberikan R dikembalikan dalam hasil
sebagai `warnings`, sebuah array berisi pesannya. Di luar R, sebuah matriks
adalah array dari baris-barisnya, tanpa nama baris atau kolom, sehingga
sebuah hasil menamai kolomnya seperti R menamai kolom matriks tanpa nama;
dan argumen yang diterima R sebagai fungsi (`stat` dari `bandx()`) tidak
memiliki padanan.

    crimlab orrisk --or 2 --rate 0.1 --share 0.3
    echo '{"from": ["a", "a", "b"], "to": ["b", "c", "c"]}' | crimlab ntdeg -j

Fungsi yang hasilnya acak menerima `seed` di luar R, karena di sana tidak
ada generator R untuk mengambilnya.

<!-- source: README.md SHA256 4bd7302bcbdd3f507002e010dbe43d7d60b5bb97c26eb599228d1018b0031e0b -->
