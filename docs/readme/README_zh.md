# crimlab <img src="https://raw.githubusercontent.com/rootcoder007/crimlab/main/man/figures/logo.png" align="right" height="139" alt="crimlab 六边形标志" />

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

[English](https://github.com/rootcoder007/crimlab/blob/main/README.md) · **简体中文** · [繁體中文](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_zh-TW.md) · [日本語](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ja.md) · [한국어](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ko.md) · [Türkçe](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_tr.md) · [Русский](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ru.md) · [Tiếng Việt](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_vi.md) · [ไทย](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_th.md) · [Deutsch](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_de.md) · [Español](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_es.md) · [Français](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_fr.md) · [Українська](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_uk.md) · [Polski](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_pl.md) · [Português (Brasil)](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_pt-BR.md) · [العربية](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ar.md) · [فارسی](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_fa.md) · [Bahasa Indonesia](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_id.md) · [Italiano](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_it.md)
· [Ελληνικά](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_el.md) · [മലയാളം](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ml.md) · [Roman Urdu](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ur-Latn.md) · [Română](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ro.md) · [Български](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_bg.md)

*本译文可能落后于英文 README；以英文版本为准。*

</div>

</div>

面向警务机构、法院、监狱、被害调查和法庭科学实验室数据的估计量、检验与核查。计算在一个编译后的 C++17 内核中运行，该内核提供简单的 C 接口（`src/crimlab.h`）；R 函数检查各自的参数后调用它。凡是某个恒等式或界在 Lean 中有经机器验证的证明，`proof()` 都会给出该定理的名称。

![一分钟了解 crimlab：一张“黑暗之幕”（veil of darkness）表、一个已发表的优势比与其表格每种标注方式的核对、一个破案率悖论、一次分类变量审计、一张带关联度区间的交叉表、羁押调动波动性、由似然比得到的后验概率、热点、空间自相关、命令行程序，以及某个函数背后的定理](https://raw.githubusercontent.com/rootcoder007/crimlab/main/man/figures/demo.svg)

可以用它检验拦截记录中是否存在差异（disparity），权衡 DNA 证据和基于评分的证据，评估一项政策或一次试验，审计风险评分，根据 NCVS 估计被害情况，以及描述判决、犯罪生涯、羁押和犯罪地点。`vignette("crimlab")` 介绍了其中几个函数族（差异、法庭科学、警务、矫正、网络、地点、风险工具、预设（presets）、原住民健康、图形与证明）；网站上的其他指南则逐一介绍每个函数族。

## 输入数据

大多数函数处理汇总数据；其他函数接受记录（每人、每案、每起事件、每笔交易或每次访谈一行）：

* 按群体的计数：拦截、搜查、使用武力、登记和侦破的犯罪、居民、犯罪人和被害人；
* 编码为 0 或 1 的个体结果，并附有每个人的群体或决定：释放、判决、再次定罪；
* 一个或多个位点上的等位基因频率和基因型；
* 来源已知的验证比对所得的似然比；
* 以标签边列表表示的网络（谁与谁共同犯罪，谁把什么交给了谁），或列出每起事件犯罪人的事件表；
* 事件的点位置，平面坐标或经纬度（向量、表格或 sf 点），附有时间、权重或按区域的计数；
* 带结果和群体的风险评分、痕迹物证测量值、事件时间窗、已发表的数字、配对差值以及随时间变化的计数。

## 范围

每份指南介绍一个函数族，并配有示例和图形；`vignette("crimlab")` 是总体导览。下面列出每份指南及其首先介绍的函数。
* 差异、基准与已发表数字的核查：拦截和结果中的差异检验，以及核查已发表的比率或表格是否真的表达了人们所理解的含义（`vodtst()`、`orrisk()`、`outtst()`、`thrtst()`、`ibench()` 等另外 6 个）。
* 法庭科学证据与法务会计：法庭科学比对的似然比、报告似然比的系统校准得如何、展示这一点的图形，以及财务报表和账簿的检验（`gtmp()`、`lrpost()`、`cllr()`、`cllrmin()`、`lrcal()` 等另外 55 个）。
* 法庭统计学：*Handbook of Forensic Statistics*（Banks、Kafadar、Kaye 和 Tackett 编，2020，CRC）中的方法，按其章节顺序，以 crimlab 的计算方式呈现（`smlci()`、`bbxerr()`、`rndtst()`、`lrdec()`、`scrlr()` 等另外 6 个）。
* 目击证人辨认、毒理学与埋藏学：列队辨认的表现、毒理学方法的校准、死后再分布与死亡时间，以及酒精和药物使用（`lnroc()`、`lnsize()`、`txcal()`、`lodimp()`、`pmrrat()` 等另外 10 个）。
* 警务、警方记录的犯罪与威慑：破案率、暴露界、犯罪严重程度与报案，以及检查或逮捕风险如何产生威慑（`clrsmp()`、`expbnd()`、`misrd()`、`rtmhs()`、`crsev()` 等另外 8 个）。
* 排队、人员配置与巡逻分配：一条需求曲线需要多少接警员、调度员和巡逻警员（`erlq()`、`erlstf()`、`erlpri()`、`ptstaf()`、`shmin()` 等另外 2 个）。
* 道路安全：暴露、筛查与前后对比：按照 AASHTO *Highway Safety Manual*（第 1 版，2010）进行的交通执法和道路安全分析（`trfx()`、`trfgr()`、`crtrt()`、`crsev()`、`nbreg()` 等另外 3 个）。
* 矫正、羁押与法院案件流转：剥夺犯罪能力（incapacitation）、判决效应的界、羁押与法院积案中的存量与流量，以及对照《纳尔逊·曼德拉规则》（Mandela Rules）的隔离监禁（`incap()`、`incapr()`、`sellab()`、`losbnd()`、`sntbnd()` 等另外 12 个）。
* 调动波动性与警示复杂度：被羁押者一年内被调动的频率、一份记录带有多少条警示（alerts），以及两者带来的后果（`plcvol()`、`alrtcx()`、`otpyr()`、`cntmix()`、`cxvol()` 等另外 3 个）。
* 混合模型：连续结果的随机截距，与计数和二元结果的模型并列（`hlmfit()`、`cntmix()`、`mlvlgt()`）。
* 法院、量刑与生命历程：法官宽严度设计、量刑模型、年龄—犯罪曲线、累积风险和司法流程（`jdgiv()`、`jmono()`、`mmshr()`、`pscred()`、`gologt()` 等另外 21 个）。
* 共同犯罪网络：构建共同犯罪网络并测量其中谁处于中心位置（`coofg()`、`ntdeg()`、`ntbtw()`、`ntcls()`、`ntevc()` 等另外 6 个）。
* 空间几何与中心描述：距离、投影、中心、椭圆，以及犯罪空间分析所依据的其他几何（`hvdist()`、`cgstat()`、`cgmedn()`、`webpt()`、`sdell()` 等另外 29 个）。
* 点几何与地图：以 WKT 写出的坐标，以及绘制成单个自包含 HTML 文件、完全无需网络即可打开的地图规范（`ptwkt()`、`svgmap()`、`lfspec()`）。
* 犯罪空间分析：热点、聚类与近重复（near repeats）：热点、聚类、扫描统计量、近重复检验以及犯罪密度曲面（`knxnr()`、`kdsurf()`、`dbscn()`、`hsper()`、`ebshr()` 等另外 33 个）。
* CrimeStat 风格的空间分析：Levine 的 *CrimeStat IV* 手册（4.02 版，National Institute of Justice）中的例程，逐章应用于同一个模拟事件格局（`cgstat()`、`gmoran()`、`nnidx()`、`fzmode()`、`nnhclu()` 等另外 5 个）。
* 地统计与空间流行病学：变异函数与克里金插值，以及带空间依赖的区域层面比率模型（`vgemp()`、`vgfit()`、`okrge()`、`bkrig()`、`krigcv()` 等另外 19 个）。
* 风险工具与预测性警务：风险评分在不同群体间的公平性、其校准，以及对预测性警务规则的审计（`fairdf()`、`tmpaud()`、`calaud()`、`scrdsp()`、`lipaud()` 等另外 32 个）。
* 基于统计学习的风险预测：用 Berk（2016）的程序，由犯罪史预测变量预测二元结果（释放后失败）（`cartr()`、`rfcls()`、`cnftab()`、`sgbst()`、`xpimp()` 等另外 1 个）。
* 计数、比率、集中度与已发表的表格：计数回归、标准化比率、交叉表、犯罪集中度、犯罪黑数，以及按区间发布的表格（`cntreg()`、`grprr()`、`dastd()`、`sirex()`、`ctabx()` 等另外 11 个）。
* 变化表、版本间漂移与区域地图：多种格式的同比表、检验新发布的数据是否仍与上一版相似，以及区域地图的核查（`yoysmry()`、`yoywr()`、`drftks()`、`drftpsi()`、`drftchisq()` 等另外 4 个）。
* 描述表格并保持其类别完整：data frame 的概况、频数表和相关表，以及防止类别悄然改变的保护措施（`profcols()`、`inlhist()`、`freqtbl()`、`cortbl()`、`topcors()` 等另外 20 个）。
* 学习器、预设与超出内存的数据：在包内实现的惩罚回归和随机森林、模型拟合前的检查，以及一次遍历读取的数据摘要（`enpath()`、`lgtreg()`、`rfor()`、`suplrn()`、`cartr()` 等另外 31 个）。
* 因果估计与断点回归：双重机器学习（double machine learning）、平衡性、估计值对未测量因素的敏感性，以及断点回归（`dmlx()`、`ulcate()`、`cbatt()`、`smdbal()`、`evlx()` 等另外 22 个）。
* 实验与政策评估：随机化、统计功效、证伪检验、双重差分、事件研究和合成控制（`rndalc()`、`blkprm()`、`pwranv()`、`pwrsim()`、`falsctl()` 等另外 16 个）。
* 时间中的事件：传染、趋势与警务运作：自激过程、趋势、变点、生存分析、预测，以及其他时间事件方法（`hwkfit()`、`hwkres()`、`hwksim()`、`trndrr()`、`stpcp()` 等另外 29 个）。
* 外部表格：把 crimedata 表的十一列读入本包自己的格式，缺失的任何列都会在错误信息中指明（`crimesch()`、`clncolnms()`）。
* 调查与汇总统计：考虑抽样设计的调查估计，以及本包其余部分所依赖的汇总统计（`svymx()`、`svypci()`、`svyqual()`、`rscchi()`、`strsmp()` 等另外 21 个）。
* 原住民健康与福祉：第一民族、因纽特人和梅蒂斯人的健康与福祉表格（`sctidy()`、`scests()`、`qltyrcd()`、`limfrom()`、`indgap()` 等另外 21 个）。
* 空气污染与计算的足迹：污染物的扩散、归因于污染物的健康负担，以及运行一次分析的能源和碳成本（`plmfld()`、`attrfrac()`、`mortdisp()`、`polbrdn()`、`polbrdarea()` 等另外 6 个）。
* 环境暴露与犯罪：估计环境暴露对犯罪影响的研究设计（`ppmlfe()`、`ivfe()`、`ppmlcf()`、`expgmm()`、`windiv()` 等另外 19 个）。
* 环境犯罪、面板数据与搜救：用于环境犯罪的面板模型和检验，以及搜救计划背后的搜索理论（`lmdix()`、`fepnl()`、`pcdtst()`、`gmmpnl()`、`wsctst()` 等另外 3 个）。
* 标度与理想点：一致性得分，以及把投票者、法官或题项置于一条直线或一个平面上的标度方法（`votagr()`、`amscal()`、`bbscal()`、`optcls()`、`ordocl()` 等另外 58 个）。
* 多维标度及其不确定性：经典、度量和序数标度，Procrustes 比较，个体差异以及 bootstrap 不确定性（`procrs()`、`indscl()`、`scboot()`）。
* 警务监督报告与开放数据：把警务监督报告的文本读取为字段，以及加载本项目开放数据服务中的表格（`ovrtxt()`、`ovrdte()`、`ovrsch()`、`ovrpar()`、`ovrsoc()` 等另外 8 个）。
* 鞋印、图像与语音比对：鞋印和图像比对，以及法庭语音比对的似然比（`pngrd()`、`svgpng()`、`pnmrd()`、`shprep()`、`thrbin()` 等另外 11 个）。
* 警务运作、交通与事故模型：警务机构的运作和交通数据、道路安全筛查，以及事故数量和严重程度的模型（`erlq()`、`erlcmp()`、`erlcyc()`、`erlinf()`、`erlrel()` 等另外 46 个）。
* 绘图辅助、证明及其他：本包共用的绘图辅助函数、某个函数背后的定理，以及其他指南未收录的函数（`plotevgrid()`、`plotcoh()`、`proof()`、`updchk()`、`hwpwr()`）。

## 算法

这里的每种方法都是已发表的方法，并在其帮助页中注明出处。本包所增加的是对每种方法的一份细致实现：参数先在 R 中检查，再在编译后的内核中检查一次；在直观公式中会溢出或发生相消的量以数值稳定的形式计算；大多数函数建立在 Lean 中已证明的恒等式或界之上，由 `proof()` 给出其名称。

## 速度

`dev/bench.R` 在固定种子生成的输入上、以实际中常见的规模，把每个函数与找到的所有计算同一个量的其他包进行计时比较，并事先核对两者给出相同的值；`dev/bench-net.R` 对网络函数做同样的事。对这些包的检索，以及每个候选包为何计算或不计算同一个量的理由，见 [inst/bench/counterparts.csv](https://github.com/rootcoder007/crimlab/blob/main/inst/bench/counterparts.csv)（由 `dev/cpart.R` 生成）。如果没有任何包计算某个量，则把该函数与 rmorie 或该公式的 base R 实现进行计时比较。包含机器信息、每次运行时的负载以及三次运行间离散程度的表格为 [inst/bench/bench.md](https://github.com/rootcoder007/crimlab/blob/main/inst/bench/bench.md)（及 `bench.csv`）和 `inst/bench/net.csv`。下面的列表由同样的脚本根据这些表格生成。空间函数和学习器有各自的速度表，`inst/bench/sp.csv`（`dev/bench-sp.R`）和 `inst/bench/dml.csv`；三者的列名相同。

在每个计时规模上，都比找到的所有计算同一个量的其他包快至少十分之一：`gtmp()`、`mixlr()`、`cllr()`、`cllrmin()`、`eceplt()`、`clrsmp()`。

在某个计时规模上不比另一个包快：`kinidx()`、`patidx()`、`lrcal()`。

未找到计算同一个量的其他包，因此不对其他包作速度声明：`vodtst()`、`orrisk()`、`outtst()`、`dspbm()`、`dyadrt()`、`expbnd()`、`misrd()`、`rtmhs()`、`incap()`、`incapr()`、`sellab()`、`losbnd()`、`sntbnd()`、`hzdsel()`、`lrpost()`、`dbsrch()`、`tipplt()`、`proof()`。其中与 rmorie 相比：在每个计时规模上都更快的有 `vodtst()`、`orrisk()`、`outtst()`、`dspbm()`、`dyadrt()`、`expbnd()`、`misrd()`、`rtmhs()`、`incapr()`、`sellab()`、`losbnd()`、`sntbnd()`、`hzdsel()`；在某个规模上不更快的有 `incap()`。与该公式的 base R 实现相比：在每个计时规模上都更快的有 `dbsrch()`、`proof()`；在某个规模上不更快的有 `lrpost()`、`tipplt()`。

网络函数，与 igraph、sna、tnet 和 netmem 相比：仅计算在对方包已构建好的图上求该度量的时间时，在每个计时规模上都比计算同一度量的所有包快至少十分之一：`ntcls()`、`ntevc()`、`ntcmp()`、`ntlvn()`、`ntmod()`、`ntbrk()`、`coofg()`。按此口径在某个规模上不更快：`ntdeg()`、`ntbtw()`、`ntcore()`；其中，若把对方包由相同标签构建图的时间也计算在内（crimlab 的时间包含这一步），在每个规模上都更快的有 `ntcore()`。未找到其他包：`ntchg()`。

## 生命周期

实验性：在 1.0 版之前，函数名、参数和结果都可能改变。`NEWS.md` 记录每一项改动。

## 安装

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

以后要更新该命令，运行 `crimlab update`：它会用 brew 升级 Homebrew 安装的副本，指出其他打包副本所属的包管理器，并把安装脚本安装的副本替换为最新版本，且根据其已签名的 `SHA256SUMS` 进行校验。当无法访问 GitHub 时，发布文件也在 `https://crimlab.dev/rel` 提供（最新版本的每日副本）；`CRIMLAB_BASE=https://crimlab.dev/rel` 可让安装脚本指向那里。

Java（Maven Central）：`io.github.rootcoder007:crimlab`。Debian、Ubuntu 和 openSUSE：[openSUSE Build Service 软件源](https://build.opensuse.org/package/show/home:rootcoder007/crimlab)（命令见 `crimlab.dev`）。

R 包需要一个 C++17 编译器，除了 R 自带的包之外不需要其他任何 R 包。

C 和 C++ 程序可以直接链接同样的内核——见下文的[在 C 和 C++ 中使用](#using-it-from-c-and-c)。

<a id="using-it-from-c-and-c"></a>

## 在 C 和 C++ 中使用

R 只是内核的一个前端，而不是使用内核的前提。每个统计量都是 `src/crimlab.h` 中的一个普通 C 函数——没有异常跨越边界，不会替你分配内存，其中也没有任何东西依赖 R。命令行程序和 R 包调用的是同一批函数。

两种使用方式：

```bash
# CMake
find_package(crimlab REQUIRED)
target_link_libraries(app PRIVATE crimlab::crimlab)
```

```sh
# pkg-config
cc $(pkg-config --cflags crimlab) app.c $(pkg-config --libs crimlab) -o app
```

两者都需要先构建并安装一次库：

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
sudo cmake --install build            # lib, header, .pc and CMake config
```

`make -C cli install` 无需 CMake 即可完成同样的工作，发行版的软件包使用的正是它。两者都把 `crimlab.h` 安装到 `include/crimlab/` 下，因此包含语句为 `#include <crimlab.h>`。

一个完整的程序，已针对安装好的库验证：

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

接口的三项特性，均在头文件中说明，并由 `tests/` 中的测试加以检验：

- **返回码，而非异常。** `CLAB_OK` 以及 `CLAB_EARG`、`CLAB_EDOM`、`CLAB_EINTR`、`CLAB_ENOMEM`；`clab_strerror(code)` 给出文字说明。错误的参数是你要检查的一个值，绝不会是 longjmp 或 throw。
- **每个数组都归调用者所有。** 输入是你传入的指针，输出是你分配的指针。库不会分配任何需要你释放的内存。
- **中断由你掌控。** `clab_onintr(f, ev)` 接受一个谓词，长循环会轮询它，R 的 Ctrl-C 正是借此到达重抽样（resampling）内核的。C 或 C++ 宿主可以传入自己的谓词，或传入 NULL 以永不停止。

`clab_jrun(name, json)` 是另一个入口：把整个命令行接口作为一次调用，声明在旁边的 `jrun.h` 中，返回 JSON 结果。需要 `crimlab` 的参数处理和预设时用它；需要数值时用 `clab_*` 函数。

## 示例

### 警务中的差异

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

### 矫正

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

### DNA 匹配统计

```r
# match probability with the Balding-Nichols correction
gtmp(p = c(D3 = 0.1, vWA = 0.2), q = c(0.3, NA), hom = c(FALSE, TRUE),
     theta = 0.03)

# a likelihood ratio needs a prior before it is a probability
lrpost(lr = 1e6, prior = 1 / 5e6)

# a match found by searching a database
dbsrch(mp = 1e-9, n = 5e6, pop = 3e7)
```

### 亲缘关系、亲子鉴定与混合样本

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

### 似然比的性能

```r
same <- c(50, 200, 8, 0.5)
diff <- c(0.01, 0.2, 1.5, 0.001)
cllr(same, diff)
cllrmin(same, diff)
lrcal(same, diff)
tipplt(same, diff)
eceplt(same, diff)
```

### 共同犯罪网络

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

### 空间输入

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

平面函数假定使用同一长度单位的笛卡尔坐标，并以该单位返回长度；带 `lonlat` 参数的函数会自行把经纬度投影为米（以点的中心为中心的等积投影），并以度为单位返回中心；接受研究矩形（`win`）的函数只接受平面坐标。所有函数都是二维的。

### 热点、时空与犯罪行程（journey to crime）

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

### 空间权重与自相关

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

### 近重复、热点、扫描与空间回归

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

### 风险工具、痕迹物证、时间与数据筛查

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

### 风险工具与预测性警务的审计

```r
d <- fairsim(4000, nareas = 24, bias = 0.5, seed = 1)  # a known disparity
fairdf(d$det, d$group, base = "A")$tab[, c("group", "dp", "di", "dilo", "dihi")]
calaud(d$area, d$risk, d$det, d$group, nperm = 499, seed = 1)$groups
scrdsp(d$risk, d$group)$anova
nsbnd(c(a = 0.35, b = 0.55), a = 0.1, b = 0.2)$pairs   # ordered under noise?
impfpr(p = c(a = 0.3, b = 0.5), ppv = 0.6, fnr = 0.25)  # Chouldechova
oaxbd(d$risk, d$truth, d$group, ref = "A")$dec
```

### 核查报告与输入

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

### 证明

```r
proof("vodtst")
```

## 检查证明

Lean 4 文件位于 `inst/lean`（安装在 `system.file("lean", package = "crimlab")` 下）。安装 [elan](https://github.com/leanprover/elan) 后：

```sh
cd inst/lean
lake exe cache get   # prebuilt Mathlib, about 5 GB
lake build
```

构建没有错误且没有 `sorry`，即为通过检查。

## 致谢

crimlab 站在早已开拓这一领域的研究者的肩膀上。方法属于他们，每个帮助页都注明了出处；凡是这些工作对本包的影响超出引文所能承载的，均在下文列出。

* 原住民心理健康福祉的估计量遵循多伦多大学 Dalla Lana 公共卫生学院 Waakebiness-Bryce Institute for Indigenous Health 的 Suzanne Stewart 教授（Yellowknives Dene First Nation）和 Angela Mashford-Pringle 教授（Timiskaming First Nation）的框架。把她们的框架转化为估计量时出现的任何错误，责任在本包，而不在她们。
* 政策评估函数及其图形（事件研究、交错采纳、Goodman-Bacon 面板、队列结果、留一法（leave-one-out）和置换检验）遵循 Ángela Zorro Medina 教授关于刑事诉讼改革研究的设计（Zorro Medina 2020；Acosta、Mejia 和 Zorro Medina 2023）。
* `gologt()` 拟合斜率可随阈值而不同的有序 logit 模型，可以是累积型或相邻类别型。`acatlg()` 和 `bayord()`（以及 `gologt(fam = "acat")`）分别用最大似然和后验抽样拟合相邻类别形式；正是这种形式的预测概率重现了 O'Connell 和 Laniyonu（2025）针对加拿大联邦监狱风险评估等级所发表的概率。区域残差空间依赖检验（`gmoran()`、`lmspd()`）遵循 Ayobami Laniyonu 教授（2018）对 Moran's I 和拉格朗日乘数检验的运用。
* 羁押人口的存量与流量指标（`stkflw()`：日均在押人数、平均羁押时长以及联系二者的恒等式）取自 Lakner 的 *A Manual of Statistical Sampling Methods for Corrections Planners*（1976）。
* `mndla()` 对照《纳尔逊·曼德拉规则》（Mandela Rules）解读隔离监禁安置。若记录了离开监室的时长，它提供 Jane B. Sprott 教授和荣休教授 Anthony N. Doob 在加拿大 Structured Intervention Units 中的羁押上所采用的操作性定义（[Sprott 和 Doob 2021](https://www.crimsl.utoronto.ca/sites/www.crimsl.utoronto.ca/files/TortureSolitarySIUsSprottDoob23Feb2021_0.pdf)）；对安大略省发布时长和警示的隔离表格的解读，则是本包自己的。他们的报告，以及由 Doob 教授担任主席的 Structured Intervention Unit Implementation Advisory Panel 的工作，为本包对安大略省表格的分析提供了依据。基于 Doob 教授在 *Canadian Civil Liberties Association et al. v. The Attorney General of Canada*（联邦法院案卷 T-539-20，2020）中宣誓证词（affidavit）表格的预设，重现了其关于释放、在押人员流动和年龄的分析（`grprr()`、`stkflw()`）；其问题——监禁是否跟随犯罪而变化——由 `xcser()` 和 `stpcp()` 针对两个序列提出。`rvwtim()`、`entcmp()` 和 `dmvar()` 把 Sprott 和 Doob（2021）以及 Sprott、Doob 和 Iftene（2021）中关于复核、离开监室时长和 Independent External Decision Makers 决定的分析，做成了通用函数。
* 预设读取公共机构发布的表格：安大略省 Ministry of the Solicitor General（来自 Offender Tracking Information System 的隔离和羁押期间死亡数据）、Special Investigations Unit、Toronto Police Service、Correctional Service of Canada 和 Statistics Canada。对已发表对比与其表格每种标注方式的核查（`relchk()`）以 Ontario Human Rights Commission 于 2023 年发布的更正为案例。
* 结果已与下列 R 包核对，速度也与之比较：bacondecomp、cobalt、DasGuptR、data.table、ddml、DemoDecomp、did、DRDID、EValue、Familias、fixest、forensim、forrel、geosphere、glmnet、grf、igraph、MatchIt、mlr3、netmem、paramlink、pedtools、ranger、relSim、sna、spatstat、spdep、SuperLearner、survey、tmle、tnet 和 WeightIt。

同样感谢付出时间的人们：Uwe Ligges 及其在 CRAN 的同事；Jeroen Ooms，感谢 R-universe；在 rOpenSci 评审中的 Mark Padgham 和 Mauro Lepore，他们的评审和工具塑造了这里的检查；Fedora 社区，尤其是其系统管理员，感谢他们在 COPR 方面的帮助；回答并审核了相关请求的 CRAN Task Views 维护者和各发行版软件包集合的维护者；以及在本项目成为软件包之前审阅过它的每一个人。

感谢多伦多大学图书馆为本包所依据的文献提供访问。

也感谢 Thomas（Tom）Buckley-Houston，他的 Tattoy 把纯文本界面推得比我们大多数人敢尝试的更远；感谢 René Rebe，他的 T2 SDE 让一个独立的发行版活了下来；并感谢 Frank Lemanschik，他的 Awesome-OS 对打包这项工作产生了兴趣：感谢他们让这个生态里别扭而独立的那一端继续运转，也感谢当这个库出现在那里时随之而来的对话。


## 引用

> Ruhela, V. S. *crimlab: Statistical Toolkit for Criminology and Sociolegal Research.*
> R package. <https://github.com/rootcoder007/crimlab>

`citation("crimlab")` 会给出这一条目，并附上已安装包的年份和版本。

## 许可证

Copyright 2026 Vansh Singh Ruhela (`rootcoder007`)。GNU General Public License 第 3 版或更高版本；见 `COPYING`。SPDX 标识符为 `GPL-3.0-or-later`。

## Python 及其他语言

`py/` 中有一个同样名为 crimlab 的 Python 包，它从 `src/` 编译同样的内核，提供相同的函数、参数名和结果，只有四个函数仅在 R 中提供：`frmdl()`、`lrmdl()`、`gaopt()` 和 `rfimp()`。它的测试把每个数字都与 R 包核对。它没有运行时依赖。用 `pip install crimlab` 安装，或从克隆的仓库用 `pip install ./py` 安装；输入如何按名称匹配以及与 R 的少数差异，见 `py/README.md`。

每个函数在各语言中的文档都是它的 R 帮助页：Python 中的 `help(crimlab.vodtst)`（公式为 LaTeX，`.. math::`）、`go doc crimlab.Vodtst`、`Fns.vodtst(json)` 的 Javadoc、npm 包的带类型默认导出，以及 Rust 文档（公式在 docs.rs 上由 KaTeX 排版），都载有其记号、公式、方差、算法、假设和参考文献；`crimlab help FN` 在命令行中打印它们，`man crimlab-fn` 收录了全部内容。

`cli/` 构建命令行程序 `crimlab` 和库 libcrimlab，后者唯一的入口 `clab_jrun()`（`cli/jrun.h`）按 R 函数名运行本包的一个函数，参数以 JSON 对象传入，结果以 JSON 返回，并带有 R 的检查和消息。`bindings/` 下的 Go、Rust、Java 和 JavaScript 包都调用它，Python 包的大多数函数也是如此。它包含 R 包的所有导出函数，只有七个仅在 R 中提供：`frmdl()`、`lrmdl()`、`gaopt()`、`rfimp()` 以及运作预设的会话注册表（`opsreg()`、`opsdel()`、`opswr()`）。对结果调用 `plot()` 同样只在 R 中提供；其他绘图函数在每种语言中都返回它们所绘制的数据。`plotsvg` 把它们绘制为 SVG，`plotpng` 绘制为 PNG（`scale`、`dpi`、`file`），使用本包自己的光栅化器和笔画字体；`svgpng` 把这些图形的 SVG 文本转换为 PNG。`crimlab -l` 列出其中的函数及其参数，`cli/test.tsv` 存有 R 包对这些函数给出的值（`dev/clref.R`），每个前端都据此测试。R 会给出的警告在结果中以 `warnings` 返回，它是由警告消息组成的数组。在 R 之外，矩阵是由其各行组成的数组，没有行名或列名，因此结果的列名与 R 对无名矩阵的命名方式一致；而 R 以函数形式接受的参数（`bandx()` 的 `stat`）没有对应物。

    crimlab orrisk --or 2 --rate 0.1 --share 0.3
    echo '{"from": ["a", "a", "b"], "to": ["b", "c", "c"]}' | crimlab ntdeg -j

结果具有随机性的函数在 R 之外接受 `seed` 参数，因为那里没有可供抽取的 R 随机数生成器。

<!-- source: README.md SHA256 4bd7302bcbdd3f507002e010dbe43d7d60b5bb97c26eb599228d1018b0031e0b -->
