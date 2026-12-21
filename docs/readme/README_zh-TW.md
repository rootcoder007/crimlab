# crimlab <img src="https://raw.githubusercontent.com/rootcoder007/crimlab/main/man/figures/logo.png" align="right" height="139" alt="crimlab 六角形標誌" />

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

[English](https://github.com/rootcoder007/crimlab/blob/main/README.md) · [简体中文](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_zh.md) · **繁體中文** · [日本語](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ja.md) · [한국어](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ko.md) · [Türkçe](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_tr.md) · [Русский](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ru.md) · [Tiếng Việt](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_vi.md) · [ไทย](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_th.md) · [Deutsch](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_de.md) · [Español](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_es.md) · [Français](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_fr.md) · [Українська](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_uk.md) · [Polski](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_pl.md) · [Português (Brasil)](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_pt-BR.md) · [العربية](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ar.md) · [فارسی](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_fa.md) · [Bahasa Indonesia](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_id.md) · [Italiano](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_it.md)
· [Ελληνικά](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_el.md) · [മലയാളം](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ml.md) · [Roman Urdu](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ur-Latn.md) · [Română](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ro.md) · [Български](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_bg.md)

*本譯文可能落後於英文 README；以英文版本為準。*

</div>

</div>

針對警察機關、法院、監獄、被害調查與鑑識實驗室資料的估計量、檢定與查核。計算在一個編譯後的 C++17 核心中執行，該核心提供簡潔的 C 介面（`src/crimlab.h`）；R 函式檢查各自的引數後呼叫它。凡是某個恆等式或界限在 Lean 中有經機器驗證的證明，`proof()` 都會指出該定理的名稱。

![一分鐘認識 crimlab：一張「黑暗之幕」（veil of darkness）表、一個已發表的勝算比與其表格每種標註方式的核對、一個破案率悖論、一次類別變數稽核、一張附關聯程度區間的交叉表、收容調動波動性、由概似比得到的事後機率、熱點、空間自我相關、命令列程式，以及某個函式背後的定理](https://raw.githubusercontent.com/rootcoder007/crimlab/main/man/figures/demo.svg)

可以用它檢定攔停紀錄是否存在差異（disparity），權衡 DNA 證據與以分數為基礎的證據，評估一項政策或一次試驗，稽核風險分數，依據 NCVS 估計被害情形，以及描述刑罰、犯罪生涯、羈押與犯罪地點。`vignette("crimlab")` 介紹其中幾個函式族（差異、鑑識科學、警政、矯正、網絡、地點、風險工具、預設組（presets）、原住民健康、圖形與證明）；網站上的其他指南則逐一介紹每個函式族。

## 輸入資料

大多數函式處理彙總資料；其他函式接受個別紀錄（每人、每案、每起事件、每筆交易或每次訪談一列）：

* 依群體的計數：攔停、搜索、使用武力、登錄與破獲的犯罪、居民、犯罪人與被害人；
* 編碼為 0 或 1 的個人結果，並附有每個人的群體或決定：釋放、判刑、再次定罪；
* 一個或多個基因座上的對偶基因頻率與基因型；
* 來源已知的驗證比對所得的概似比；
* 以標籤邊列表表示的網絡（誰與誰共同犯罪、誰把什麼交給了誰），或列出每起事件犯罪人的事件表；
* 事件的點位置，平面座標或經緯度（向量、表格或 sf 點），附有時間、權重或依區域的計數；
* 附結果與群體的風險分數、跡證測量值、事件時間窗、已發表的數字、配對差值，以及隨時間變化的計數。

## 範圍

每份指南介紹一個函式族，並附有範例與圖形；`vignette("crimlab")` 是整體導覽。以下列出每份指南及其最先介紹的函式。
* 差異、基準與已發表數字的查核：攔停與結果中的差異檢定，以及查核已發表的比率或表格是否真的表達了一般所理解的意思（`vodtst()`、`orrisk()`、`outtst()`、`thrtst()`、`ibench()` 及另外 6 個）。
* 鑑識證據與鑑識會計：鑑識比對的概似比、回報概似比的系統校準得如何、呈現這一點的圖形，以及財務報表與帳簿的檢定（`gtmp()`、`lrpost()`、`cllr()`、`cllrmin()`、`lrcal()` 及另外 55 個）。
* 鑑識統計：*Handbook of Forensic Statistics*（Banks、Kafadar、Kaye 與 Tackett 編，2020，CRC）中的方法，依其章節順序，以 crimlab 的計算方式呈現（`smlci()`、`bbxerr()`、`rndtst()`、`lrdec()`、`scrlr()` 及另外 6 個）。
* 目擊證人指認、毒物學與埋藏學：列隊指認的表現、毒物學方法的校準、死後再分布與死亡時間，以及酒精與藥物使用（`lnroc()`、`lnsize()`、`txcal()`、`lodimp()`、`pmrrat()` 及另外 10 個）。
* 警政、警方登錄的犯罪與嚇阻：破案率、暴露界限、犯罪嚴重程度與報案，以及檢查或逮捕風險如何產生嚇阻（`clrsmp()`、`expbnd()`、`misrd()`、`rtmhs()`、`crsev()` 及另外 8 個）。
* 等候線、人力配置與巡邏分派：一條需求曲線需要多少受理報案員、派遣員與巡邏員警（`erlq()`、`erlstf()`、`erlpri()`、`ptstaf()`、`shmin()` 及另外 2 個）。
* 道路安全：暴露、篩檢與前後比較：依循 AASHTO *Highway Safety Manual*（第 1 版，2010）的交通執法與道路安全分析（`trfx()`、`trfgr()`、`crtrt()`、`crsev()`、`nbreg()` 及另外 3 個）。
* 矯正、羈押與法院案件流動：隔離無害化（incapacitation）、刑罰效果的界限、羈押與法院積案中的存量與流量，以及對照《曼德拉規則》（Mandela Rules）的隔離監禁（`incap()`、`incapr()`、`sellab()`、`losbnd()`、`sntbnd()` 及另外 12 個）。
* 調動波動性與警示複雜度：受羈押者一年內被調動的頻率、一份紀錄帶有多少條警示（alerts），以及兩者帶來的後果（`plcvol()`、`alrtcx()`、`otpyr()`、`cntmix()`、`cxvol()` 及另外 3 個）。
* 混合模型：連續結果的隨機截距，與計數及二元結果的模型並列（`hlmfit()`、`cntmix()`、`mlvlgt()`）。
* 法院、量刑與生命歷程：法官寬嚴度設計、量刑模型、年齡—犯罪曲線、累積風險與司法流程（`jdgiv()`、`jmono()`、`mmshr()`、`pscred()`、`gologt()` 及另外 21 個）。
* 共同犯罪網絡：建構共同犯罪網絡並測量其中誰居於中心位置（`coofg()`、`ntdeg()`、`ntbtw()`、`ntcls()`、`ntevc()` 及另外 6 個）。
* 空間幾何與中心描述：距離、投影、中心、橢圓，以及犯罪空間分析所依據的其他幾何（`hvdist()`、`cgstat()`、`cgmedn()`、`webpt()`、`sdell()` 及另外 29 個）。
* 點幾何與地圖：以 WKT 寫出的座標，以及繪製成單一自足 HTML 檔、完全不需網路即可開啟的地圖規格（`ptwkt()`、`svgmap()`、`lfspec()`）。
* 犯罪空間分析：熱點、群集與近重複（near repeats）：熱點、群集分析、掃描統計量、近重複檢定與犯罪密度曲面（`knxnr()`、`kdsurf()`、`dbscn()`、`hsper()`、`ebshr()` 及另外 33 個）。
* CrimeStat 風格的空間分析：Levine 的 *CrimeStat IV* 手冊（4.02 版，National Institute of Justice）中的常式，逐章套用於同一個模擬事件型態（`cgstat()`、`gmoran()`、`nnidx()`、`fzmode()`、`nnhclu()` 及另外 5 個）。
* 地理統計與空間流行病學：變異圖與克利金法，以及具空間相依性的區域層級比率模型（`vgemp()`、`vgfit()`、`okrge()`、`bkrig()`、`krigcv()` 及另外 19 個）。
* 風險工具與預測性警政：風險分數在不同群體間的公平性、其校準，以及對預測性警政規則的稽核（`fairdf()`、`tmpaud()`、`calaud()`、`scrdsp()`、`lipaud()` 及另外 32 個）。
* 以統計學習進行風險預測：以 Berk（2016）的程序，由犯罪史預測變數預測二元結果（釋放後失敗）（`cartr()`、`rfcls()`、`cnftab()`、`sgbst()`、`xpimp()` 及另外 1 個）。
* 計數、比率、集中度與已發表的表格：計數迴歸、標準化比率、交叉表、犯罪集中度、犯罪黑數，以及依區間發布的表格（`cntreg()`、`grprr()`、`dastd()`、`sirex()`、`ctabx()` 及另外 11 個）。
* 變化表、版本間漂移與區域地圖：多種格式的逐年比較表、檢定新發布的資料是否仍與前一版相似，以及區域地圖的查核（`yoysmry()`、`yoywr()`、`drftks()`、`drftpsi()`、`drftchisq()` 及另外 4 個）。
* 描述表格並保持其類別完整：data frame 的概況、次數表與相關表，以及防止類別悄悄改變的防護措施（`profcols()`、`inlhist()`、`freqtbl()`、`cortbl()`、`topcors()` 及另外 20 個）。
* 學習器、預設組與超出記憶體的資料：在套件內實作的懲罰迴歸與隨機森林、模型配適前的檢查，以及單次掃描讀入資料的摘要（`enpath()`、`lgtreg()`、`rfor()`、`suplrn()`、`cartr()` 及另外 31 個）。
* 因果估計與斷點迴歸：雙重機器學習（double machine learning）、平衡性、估計值對未測量因素的敏感度，以及斷點迴歸（`dmlx()`、`ulcate()`、`cbatt()`、`smdbal()`、`evlx()` 及另外 22 個）。
* 實驗與政策評估：隨機化、檢定力、否證檢定、差異中的差異、事件研究與合成控制（`rndalc()`、`blkprm()`、`pwranv()`、`pwrsim()`、`falsctl()` 及另外 16 個）。
* 時間中的事件：傳染、趨勢與勤務運作：自激過程、趨勢、變點、存活分析、預測，以及其他處理時間事件的方法（`hwkfit()`、`hwkres()`、`hwksim()`、`trndrr()`、`stpcp()` 及另外 29 個）。
* 外部表格：把 crimedata 表的十一個欄位讀入本套件自己的格式，缺少的任何欄位都會在錯誤訊息中指明（`crimesch()`、`clncolnms()`）。
* 調查與摘要統計：考慮抽樣設計的調查估計，以及本套件其餘部分所依據的摘要統計（`svymx()`、`svypci()`、`svyqual()`、`rscchi()`、`strsmp()` 及另外 21 個）。
* 原住民健康與福祉：第一民族、因紐特人與梅蒂斯人的健康與福祉表格（`sctidy()`、`scests()`、`qltyrcd()`、`limfrom()`、`indgap()` 及另外 21 個）。
* 空氣污染與運算的足跡：污染物的擴散、歸因於污染物的健康負擔，以及執行一次分析的能源與碳成本（`plmfld()`、`attrfrac()`、`mortdisp()`、`polbrdn()`、`polbrdarea()` 及另外 6 個）。
* 環境暴露與犯罪：估計環境暴露對犯罪影響的研究設計（`ppmlfe()`、`ivfe()`、`ppmlcf()`、`expgmm()`、`windiv()` 及另外 19 個）。
* 環境犯罪、追蹤資料與搜救：用於環境犯罪的追蹤資料模型與檢定，以及搜救計畫背後的搜尋理論（`lmdix()`、`fepnl()`、`pcdtst()`、`gmmpnl()`、`wsctst()` 及另外 3 個）。
* 量尺化與理想點：一致性分數，以及把投票者、法官或題項置於一條直線或一個平面上的量尺化方法（`votagr()`、`amscal()`、`bbscal()`、`optcls()`、`ordocl()` 及另外 58 個）。
* 多元尺度法及其不確定性：古典、計量與順序尺度法，Procrustes 比較，個別差異以及 bootstrap 不確定性（`procrs()`、`indscl()`、`scboot()`）。
* 警察監督報告與開放資料：把警察監督報告的文字讀取為欄位，以及載入本專案開放資料服務中的表格（`ovrtxt()`、`ovrdte()`、`ovrsch()`、`ovrpar()`、`ovrsoc()` 及另外 8 個）。
* 鞋印、影像與語音比對：鞋印與影像比對，以及鑑識語音比對的概似比（`pngrd()`、`svgpng()`、`pnmrd()`、`shprep()`、`thrbin()` 及另外 11 個）。
* 警察勤務、交通與事故模型：警察機關的勤務與交通資料、道路安全篩檢，以及事故件數與嚴重程度的模型（`erlq()`、`erlcmp()`、`erlcyc()`、`erlinf()`、`erlrel()` 及另外 46 個）。
* 繪圖輔助、證明及其他：本套件共用的繪圖輔助函式、某個函式背後的定理，以及其他指南未收錄的函式（`plotevgrid()`、`plotcoh()`、`proof()`、`updchk()`、`hwpwr()`）。

## 演算法

這裡的每種方法都是已發表的方法，並在其說明頁中註明出處。本套件所增加的是對每種方法的一份嚴謹實作：引數先在 R 中檢查，再於編譯後的核心中檢查一次；在直觀公式中會溢位或發生相消的量以數值穩定的形式計算；大多數函式建立在 Lean 中已證明的恆等式或界限之上，由 `proof()` 指出其名稱。

## 速度

`dev/bench.R` 在以固定種子產生的輸入上、以實務中常見的規模，將每個函式與找到的所有計算同一個量的其他套件進行計時比較，並事先核對兩者給出相同的值；`dev/bench-net.R` 對網絡函式做同樣的事。對這些套件的搜尋，以及每個候選套件為何計算或不計算同一個量的理由，見 [inst/bench/counterparts.csv](https://github.com/rootcoder007/crimlab/blob/main/inst/bench/counterparts.csv)（由 `dev/cpart.R` 產生）。若沒有任何套件計算某個量，則將該函式與 rmorie 或該公式的 base R 實作進行計時比較。包含機器資訊、每次執行時的負載以及三次執行間離散程度的表格為 [inst/bench/bench.md](https://github.com/rootcoder007/crimlab/blob/main/inst/bench/bench.md)（及 `bench.csv`）與 `inst/bench/net.csv`。下列清單由同樣的指令稿依據這些表格產生。空間函式與學習器有各自的速度表，`inst/bench/sp.csv`（`dev/bench-sp.R`）與 `inst/bench/dml.csv`；三者的欄位名稱相同。

在每個計時規模上，都比找到的所有計算同一個量的其他套件快至少十分之一：`gtmp()`、`mixlr()`、`cllr()`、`cllrmin()`、`eceplt()`、`clrsmp()`。

在某個計時規模上不比另一個套件快：`kinidx()`、`patidx()`、`lrcal()`。

未找到計算同一個量的其他套件，因此不對其他套件作速度宣稱：`vodtst()`、`orrisk()`、`outtst()`、`dspbm()`、`dyadrt()`、`expbnd()`、`misrd()`、`rtmhs()`、`incap()`、`incapr()`、`sellab()`、`losbnd()`、`sntbnd()`、`hzdsel()`、`lrpost()`、`dbsrch()`、`tipplt()`、`proof()`。其中與 rmorie 相比：在每個計時規模上都較快的有 `vodtst()`、`orrisk()`、`outtst()`、`dspbm()`、`dyadrt()`、`expbnd()`、`misrd()`、`rtmhs()`、`incapr()`、`sellab()`、`losbnd()`、`sntbnd()`、`hzdsel()`；在某個規模上不較快的有 `incap()`。與該公式的 base R 實作相比：在每個計時規模上都較快的有 `dbsrch()`、`proof()`；在某個規模上不較快的有 `lrpost()`、`tipplt()`。

網絡函式，與 igraph、sna、tnet 及 netmem 相比：僅計算在對方套件已建好的圖上求該量度的時間時，在每個計時規模上都比計算同一量度的所有套件快至少十分之一：`ntcls()`、`ntevc()`、`ntcmp()`、`ntlvn()`、`ntmod()`、`ntbrk()`、`coofg()`。依此口徑在某個規模上不較快：`ntdeg()`、`ntbtw()`、`ntcore()`；其中，若把對方套件由相同標籤建構圖的時間也計入（crimlab 的時間包含這一步），在每個規模上都較快的有 `ntcore()`。未找到其他套件：`ntchg()`。

## 生命週期

實驗性：在 1.0 版之前，函式名稱、引數與結果都可能改變。`NEWS.md` 記錄每一項變更。

## 安裝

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

日後要更新該指令，請執行 `crimlab update`：它會用 brew 升級 Homebrew 安裝的副本，指出其他封裝副本所屬的套件管理器，並將安裝指令稿安裝的副本替換為最新版本，且依其已簽署的 `SHA256SUMS` 進行驗證。無法連上 GitHub 時，發行檔案也在 `https://crimlab.dev/rel` 提供（最新版本的每日副本）；`CRIMLAB_BASE=https://crimlab.dev/rel` 可讓安裝指令稿指向該處。

Java（Maven Central）：`io.github.rootcoder007:crimlab`。Debian、Ubuntu 與 openSUSE：[openSUSE Build Service 軟體庫](https://build.opensuse.org/package/show/home:rootcoder007/crimlab)（指令見 `crimlab.dev`）。

R 套件需要一個 C++17 編譯器，除了 R 隨附的套件之外不需要其他任何 R 套件。

C 與 C++ 程式可以直接連結相同的核心——見下文的[在 C 與 C++ 中使用](#using-it-from-c-and-c)。

<a id="using-it-from-c-and-c"></a>

## 在 C 與 C++ 中使用

R 只是核心的一個前端，而不是使用核心的前提。每個統計量都是 `src/crimlab.h` 中的一個普通 C 函式——沒有例外會跨越邊界，不會替你配置記憶體，其中也沒有任何部分知道 R 的存在。命令列程式與 R 套件呼叫的是同一批函式。

兩種使用方式：

```bash
# CMake
find_package(crimlab REQUIRED)
target_link_libraries(app PRIVATE crimlab::crimlab)
```

```sh
# pkg-config
cc $(pkg-config --cflags crimlab) app.c $(pkg-config --libs crimlab) -o app
```

兩者都需要先建置並安裝一次函式庫：

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
sudo cmake --install build            # lib, header, .pc and CMake config
```

`make -C cli install` 不需 CMake 即可完成同樣的工作，發行版的套件使用的正是它。兩者都會把 `crimlab.h` 安裝到 `include/crimlab/` 之下，因此 include 敘述為 `#include <crimlab.h>`。

一個完整的程式，已針對安裝好的函式庫驗證：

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

介面的三項特性，均在標頭檔中說明，並由 `tests/` 中的測試加以檢驗：

- **回傳碼，而非例外。** `CLAB_OK` 以及 `CLAB_EARG`、`CLAB_EDOM`、`CLAB_EINTR`、`CLAB_ENOMEM`；`clab_strerror(code)` 提供文字說明。錯誤的引數是你要檢查的一個值，絕不會是 longjmp 或 throw。
- **每個陣列都歸呼叫端所有。** 輸入是你傳入的指標，輸出是你配置的指標。函式庫不會配置任何需要你釋放的記憶體。
- **中斷由你掌控。** `clab_onintr(f, ev)` 接受一個述詞，長迴圈會輪詢它，R 的 Ctrl-C 正是藉此抵達重抽樣（resampling）核心。C 或 C++ 宿主程式可傳入自己的述詞，或傳入 NULL 以永不停止。

`clab_jrun(name, json)` 是另一個進入點：把整個命令列介面當作一次呼叫，宣告於旁邊的 `jrun.h`，回傳 JSON 結果。需要 `crimlab` 的引數處理與預設組時用它；需要數值時用 `clab_*` 函式。

## 範例

### 警政中的差異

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

### 破案率

```r
# both offence types clear better in B, yet B's aggregate rate is lower
clrsmp(clra = c(minor = 90, serious = 20), reca = c(minor = 100, serious = 50),
       clrb = c(minor = 19, serious = 60), recb = c(minor = 20, serious = 140))
```

### 矯正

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

### DNA 比對統計

```r
# match probability with the Balding-Nichols correction
gtmp(p = c(D3 = 0.1, vWA = 0.2), q = c(0.3, NA), hom = c(FALSE, TRUE),
     theta = 0.03)

# a likelihood ratio needs a prior before it is a probability
lrpost(lr = 1e6, prior = 1 / 5e6)

# a match found by searching a database
dbsrch(mp = 1e-9, n = 5e6, pop = 3e7)
```

### 親緣關係、親子鑑定與混合檢體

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

### 概似比的表現

```r
same <- c(50, 200, 8, 0.5)
diff <- c(0.01, 0.2, 1.5, 0.001)
cllr(same, diff)
cllrmin(same, diff)
lrcal(same, diff)
tipplt(same, diff)
eceplt(same, diff)
```

### 共同犯罪網絡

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

### 空間輸入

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

平面函式假定使用同一長度單位的笛卡兒座標，並以該單位回傳長度；具有 `lonlat` 引數的函式會自行把經緯度投影為公尺（以各點中心為中心的等積投影），並以度為單位回傳中心；接受研究矩形（`win`）的函式只接受平面座標。所有函式都是二維的。

### 熱點、時空與犯罪旅程（journey to crime）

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

### 空間權重與自我相關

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

### 近重複、熱點、掃描與空間迴歸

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

### 風險工具、跡證、時間與資料篩檢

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

### 風險工具與預測性警政的稽核

```r
d <- fairsim(4000, nareas = 24, bias = 0.5, seed = 1)  # a known disparity
fairdf(d$det, d$group, base = "A")$tab[, c("group", "dp", "di", "dilo", "dihi")]
calaud(d$area, d$risk, d$det, d$group, nperm = 499, seed = 1)$groups
scrdsp(d$risk, d$group)$anova
nsbnd(c(a = 0.35, b = 0.55), a = 0.1, b = 0.2)$pairs   # ordered under noise?
impfpr(p = c(a = 0.3, b = 0.5), ppv = 0.6, fnr = 0.25)  # Chouldechova
oaxbd(d$risk, d$truth, d$group, ref = "A")$dec
```

### 查核報告與輸入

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

### 證明

```r
proof("vodtst")
```

## 檢查證明

Lean 4 檔案位於 `inst/lean`（安裝於 `system.file("lean", package = "crimlab")` 之下）。安裝 [elan](https://github.com/leanprover/elan) 後：

```sh
cd inst/lean
lake exe cache get   # prebuilt Mathlib, about 5 GB
lake build
```

建置沒有錯誤且沒有 `sorry`，即為通過檢查。

## 致謝

crimlab 站在早已開拓這一領域的研究者的肩膀上。方法屬於他們，每個說明頁都註明了出處；凡是這些工作對本套件的影響超出引文所能承載者，均於下文列出。

* 原住民心理健康福祉的估計量依循多倫多大學 Dalla Lana 公共衛生學院 Waakebiness-Bryce Institute for Indigenous Health 的 Suzanne Stewart 教授（Yellowknives Dene First Nation）與 Angela Mashford-Pringle 教授（Timiskaming First Nation）的框架。將她們的框架轉化為估計量時出現的任何錯誤，責任在本套件，而不在她們。
* 政策評估函式及其圖形（事件研究、交錯採行、Goodman-Bacon 面板（panel）、世代結果、留一法（leave-one-out）與排列檢定）依循 Ángela Zorro Medina 教授關於刑事訴訟改革研究的設計（Zorro Medina 2020；Acosta、Mejia 與 Zorro Medina 2023）。
* `gologt()` 配適斜率可隨閾值而不同的順序 logit 模型，可以是累積型或相鄰類別型。`acatlg()` 與 `bayord()`（以及 `gologt(fam = "acat")`）分別以最大概似法與事後抽樣配適相鄰類別形式；正是這種形式的預測機率重現了 O'Connell 與 Laniyonu（2025）針對加拿大聯邦監獄風險評估等級所發表的機率。區域殘差空間相依性檢定（`gmoran()`、`lmspd()`）依循 Ayobami Laniyonu 教授（2018）對 Moran's I 與拉格朗日乘數檢定的運用。
* 收容人口的存量與流量指標（`stkflw()`：每日平均收容人數、平均收容期間以及連結二者的恆等式）取自 Lakner 的 *A Manual of Statistical Sampling Methods for Corrections Planners*（1976）。
* `mndla()` 對照《曼德拉規則》（Mandela Rules）解讀隔離監禁安置。若記錄了離開舍房的時數，它提供 Jane B. Sprott 教授與榮譽教授 Anthony N. Doob 在加拿大 Structured Intervention Units 中的收容上所採用的操作型定義（[Sprott 與 Doob 2021](https://www.crimsl.utoronto.ca/sites/www.crimsl.utoronto.ca/files/TortureSolitarySIUsSprottDoob23Feb2021_0.pdf)）；對安大略省發布期間與警示的隔離表格之解讀，則是本套件自己的。他們的報告，以及由 Doob 教授擔任主席的 Structured Intervention Unit Implementation Advisory Panel 的工作，為本套件對安大略省表格的分析提供了依據。以 Doob 教授在 *Canadian Civil Liberties Association et al. v. The Attorney General of Canada*（聯邦法院案號 T-539-20，2020）中宣誓書（affidavit）表格為基礎的預設組，重現了其關於釋放、受刑人流動與年齡的分析（`grprr()`、`stkflw()`）；其問題——監禁是否隨犯罪而變動——由 `xcser()` 與 `stpcp()` 針對兩個序列提出。`rvwtim()`、`entcmp()` 與 `dmvar()` 把 Sprott 與 Doob（2021）以及 Sprott、Doob 與 Iftene（2021）中關於審查、離開舍房時數與 Independent External Decision Makers 決定的分析，做成了通用函式。
* 預設組讀取公部門發布的表格：安大略省 Ministry of the Solicitor General（來自 Offender Tracking Information System 的隔離與羈押期間死亡資料）、Special Investigations Unit、Toronto Police Service、Correctional Service of Canada 與 Statistics Canada。對已發表對比與其表格每種標註方式的查核（`relchk()`）以 Ontario Human Rights Commission 於 2023 年發布的更正為案例。
* 結果已與下列 R 套件核對，速度也與之比較：bacondecomp、cobalt、DasGuptR、data.table、ddml、DemoDecomp、did、DRDID、EValue、Familias、fixest、forensim、forrel、geosphere、glmnet、grf、igraph、MatchIt、mlr3、netmem、paramlink、pedtools、ranger、relSim、sna、spatstat、spdep、SuperLearner、survey、tmle、tnet 與 WeightIt。

也感謝付出時間的人們：Uwe Ligges 及其在 CRAN 的同事；Jeroen Ooms，感謝 R-universe；在 rOpenSci 審查中的 Mark Padgham 與 Mauro Lepore，他們的審查與工具形塑了這裡的檢查；Fedora 社群，尤其是其系統管理員，感謝他們在 COPR 方面的協助；回覆並審查相關請求的 CRAN Task Views 維護者與各發行版套件集合的維護者；以及在本專案成為套件之前審閱過它的每一個人。

感謝多倫多大學圖書館為本套件所依據的文獻提供取用管道。

也感謝 Thomas（Tom）Buckley-Houston，他的 Tattoy 把純文字介面推得比我們大多數人敢嘗試的更遠；感謝 René Rebe，他的 T2 SDE 讓一個獨立的發行版活了下來；並感謝 Frank Lemanschik，他的 Awesome-OS 對打包這項工作產生了興趣：感謝他們讓這個生態裡彆扭而獨立的那一端繼續運轉，也感謝當這個函式庫出現在那裡時隨之而來的對話。


## 引用

> Ruhela, V. S. *crimlab: Statistical Toolkit for Criminology and Sociolegal Research.*
> R package. <https://github.com/rootcoder007/crimlab>

`citation("crimlab")` 會提供這一筆條目，並附上已安裝套件的年份與版本。

## 授權

Copyright 2026 Vansh Singh Ruhela (`rootcoder007`)。GNU General Public License 第 3 版或更新版本；見 `COPYING`。SPDX 識別碼為 `GPL-3.0-or-later`。

## Python 及其他語言

`py/` 中有一個同樣名為 crimlab 的 Python 套件，它從 `src/` 編譯相同的核心，提供相同的函式、引數名稱與結果，只有四個函式僅在 R 中提供：`frmdl()`、`lrmdl()`、`gaopt()` 與 `rfimp()`。它的測試把每個數字都與 R 套件核對。它沒有執行期相依套件。以 `pip install crimlab` 安裝，或從複製的儲存庫以 `pip install ./py` 安裝；輸入如何依名稱對應以及與 R 的少數差異，見 `py/README.md`。

每個函式在各語言中的文件都是它的 R 說明頁：Python 中的 `help(crimlab.vodtst)`（公式為 LaTeX，`.. math::`）、`go doc crimlab.Vodtst`、`Fns.vodtst(json)` 的 Javadoc、npm 套件的具型別預設匯出，以及 Rust 文件（公式在 docs.rs 上由 KaTeX 排版），都載有其記號、公式、變異數、演算法、假設與參考文獻；`crimlab help FN` 在命令列中印出它們，`man crimlab-fn` 收錄了全部內容。

`cli/` 建置命令列程式 `crimlab` 與函式庫 libcrimlab，後者唯一的進入點 `clab_jrun()`（`cli/jrun.h`）依 R 函式名稱執行本套件的一個函式，引數以 JSON 物件傳入，結果以 JSON 回傳，並帶有 R 的檢查與訊息。`bindings/` 下的 Go、Rust、Java 與 JavaScript 套件都呼叫它，Python 套件的大多數函式也是如此。它包含 R 套件的所有匯出函式，只有七個僅在 R 中提供：`frmdl()`、`lrmdl()`、`gaopt()`、`rfimp()` 以及勤務預設組的工作階段登錄（`opsreg()`、`opsdel()`、`opswr()`）。對結果呼叫 `plot()` 同樣只在 R 中提供；其他繪圖函式在每種語言中都回傳它們所繪製的資料。`plotsvg` 把它們繪製為 SVG，`plotpng` 繪製為 PNG（`scale`、`dpi`、`file`），使用本套件自己的點陣化器與筆畫字型；`svgpng` 把這些圖形的 SVG 文字轉換為 PNG。`crimlab -l` 列出其中的函式及其引數，`cli/test.tsv` 存有 R 套件對這些函式給出的值（`dev/clref.R`），每個前端都據此測試。R 會發出的警告在結果中以 `warnings` 回傳，它是由警告訊息組成的陣列。在 R 之外，矩陣是由其各列組成的陣列，沒有列名或欄名，因此結果的欄名與 R 對無名矩陣的命名方式一致；而 R 以函式形式接受的引數（`bandx()` 的 `stat`）沒有對應項。

    crimlab orrisk --or 2 --rate 0.1 --share 0.3
    echo '{"from": ["a", "a", "b"], "to": ["b", "c", "c"]}' | crimlab ntdeg -j

結果具隨機性的函式在 R 之外接受 `seed` 引數，因為那裡沒有可供抽取的 R 亂數產生器。

<!-- source: README.md SHA256 4bd7302bcbdd3f507002e010dbe43d7d60b5bb97c26eb599228d1018b0031e0b -->
