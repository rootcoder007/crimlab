# crimlab <img src="https://raw.githubusercontent.com/rootcoder007/crimlab/main/man/figures/logo.png" align="right" height="139" alt="crimlab の六角形ロゴ" />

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

[English](https://github.com/rootcoder007/crimlab/blob/main/README.md) · [简体中文](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_zh.md) · [繁體中文](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_zh-TW.md) · **日本語** · [한국어](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ko.md) · [Türkçe](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_tr.md) · [Русский](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ru.md) · [Tiếng Việt](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_vi.md) · [ไทย](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_th.md) · [Deutsch](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_de.md) · [Español](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_es.md) · [Français](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_fr.md) · [Українська](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_uk.md) · [Polski](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_pl.md) · [Português (Brasil)](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_pt-BR.md) · [العربية](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ar.md) · [فارسی](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_fa.md) · [Bahasa Indonesia](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_id.md) · [Italiano](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_it.md)
· [Ελληνικά](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_el.md) · [മലയാളം](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ml.md) · [Roman Urdu](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ur-Latn.md) · [Română](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ro.md) · [Български](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_bg.md)

*この翻訳は英語版 README より古い場合があります。正式な内容は英語版です。*

</div>

</div>

警察機関、裁判所、刑務所、犯罪被害調査、法科学研究所のデータのための推定量、検定、チェック。計算は、シンプルな C インターフェース（`src/crimlab.h`）を備えたコンパイル済みの C++17 コアで実行されます。R の関数は引数をチェックしてからこのコアを呼び出します。恒等式や上下界に Lean による機械検証済みの証明がある場合、`proof()` がその定理の名前を示します。

![1 分でわかる crimlab：「暗闇のベール」（veil of darkness）の表、公表されたオッズ比をその表のあらゆるラベル付けと照合した結果、検挙率のパラドックス、カテゴリ変数の監査、関連の区間を付けたクロス表、収容先移動の頻度、尤度比から得た事後確率、ホットスポット、空間的自己相関、コマンドラインプログラム、そして関数の背後にある定理](https://raw.githubusercontent.com/rootcoder007/crimlab/main/man/figures/demo.svg)

職務質問の記録における格差（disparity）の検定、DNA 証拠やスコアに基づく証拠の評価、政策や試験の評価、リスクスコアの監査、NCVS からの犯罪被害の推定、そして刑罰、犯罪経歴、拘禁、犯罪発生場所の記述に使えます。`vignette("crimlab")` ではいくつかの関数ファミリー（格差、法科学、警察活動、矯正、ネットワーク、場所、リスクツール、プリセット（presets）、先住民の健康、グラフ、証明）を順に紹介しています。ウェブサイトにあるほかのガイドでは、各ファミリーを一つずつ取り上げています。

## 入力データ

ほとんどの関数は集計データを扱います。個票データ（1 人、1 事件、1 インシデント、1 取引、または 1 面接につき 1 行）を受け取る関数もあります。

* グループ別の件数：職務質問、捜索、実力行使、認知件数と検挙件数、住民、加害者、被害者
* 0 または 1 で符号化された個人の結果と、各人のグループまたは決定：釈放、刑の言い渡し、再有罪判決
* 1 つ以上の遺伝子座における対立遺伝子頻度と遺伝子型
* 出所が既知の検証用比較から得た尤度比
* ラベルのエッジリストとしてのネットワーク（誰が誰と共犯したか、誰が何を誰に渡したか）、または各インシデントの加害者を列挙したインシデント表
* インシデントの点位置（平面座標または経度・緯度。ベクトル、表、sf の点のいずれか）と、時刻、重み、地域別件数
* 結果とグループを伴うリスクスコア、微物証拠の測定値、イベントの時間窓、公表された数値、マッチドペアの差、時系列の件数

## 対象範囲

各ガイドは 1 つの関数ファミリーを、例とグラフを添えて取り上げます。`vignette("crimlab")` は全体のウォークスルーです。以下に、各ガイドと、そこで最初に示される関数を挙げます。
* 格差、ベンチマーク、公表数値のチェック：職務質問と結果における格差の検定、および公表された比率や表が、そう受け取られている内容を本当に示しているかのチェック（`vodtst()`、`orrisk()`、`outtst()`、`thrtst()`、`ibench()` ほか 6 個）。
* 法科学的証拠とフォレンジック会計：法科学的比較の尤度比、それを報告するシステムの較正の良さ、それを示すグラフ、および財務諸表や元帳の検定（`gtmp()`、`lrpost()`、`cllr()`、`cllrmin()`、`lrcal()` ほか 55 個）。
* 法統計学：*Handbook of Forensic Statistics*（Banks、Kafadar、Kaye、Tackett 編、2020、CRC）の手法を、その章の順に、crimlab での計算方法で（`smlci()`、`bbxerr()`、`rndtst()`、`lrdec()`、`scrlr()` ほか 6 個）。
* 目撃者による識別、毒物学、タフォノミー：面通し（ラインナップ）の性能、毒物学的手法の較正、死後再分布と死後経過時間、アルコールと薬物の使用（`lnroc()`、`lnsize()`、`txcal()`、`lodimp()`、`pmrrat()` ほか 10 個）。
* 警察活動、警察が認知した犯罪、抑止：検挙率、曝露の上下界、犯罪の重大性と通報、および検査や逮捕のリスクがどう抑止するか（`clrsmp()`、`expbnd()`、`misrd()`、`rtmhs()`、`crsev()` ほか 8 個）。
* 待ち行列、人員配置、パトロール配分：需要曲線に対して必要な通報受理員、通信指令員、パトロール警察官の人数（`erlq()`、`erlstf()`、`erlpri()`、`ptstaf()`、`shmin()` ほか 2 個）。
* 交通安全：曝露、スクリーニング、事前事後比較：AASHTO *Highway Safety Manual*（第 1 版、2010）に沿った交通取締りと交通安全分析（`trfx()`、`trfgr()`、`crtrt()`、`crsev()`、`nbreg()` ほか 3 個）。
* 矯正、拘禁、裁判所の事件の流れ：無害化（incapacitation）、刑罰の効果の上下界、拘禁と裁判所の滞留事件におけるストックとフロー、そしてマンデラ・ルール（Mandela Rules）に照らした隔離収容（`incap()`、`incapr()`、`sellab()`、`losbnd()`、`sntbnd()` ほか 12 個）。
* 収容先移動の頻度とアラートの複雑さ：拘禁中の人が 1 年間にどれほど頻繁に移されるか、記録にいくつのアラート（alerts）が付いているか、そして両者から何が導かれるか（`plcvol()`、`alrtcx()`、`otpyr()`、`cntmix()`、`cxvol()` ほか 3 個）。
* 混合モデル：計数データや二値データのモデルと並んで、連続的な結果に対するランダム切片（`hlmfit()`、`cntmix()`、`mlvlgt()`）。
* 裁判所、量刑、ライフコース：裁判官の寛厳を利用したデザイン、量刑モデル、年齢—犯罪曲線、累積リスク、刑事司法のパイプライン（`jdgiv()`、`jmono()`、`mmshr()`、`pscred()`、`gologt()` ほか 21 個）。
* 共犯ネットワーク：共犯ネットワークの構築と、その中で誰が中心的かの測定（`coofg()`、`ntdeg()`、`ntbtw()`、`ntcls()`、`ntevc()` ほか 6 個）。
* 空間幾何とセントログラフィー：距離、投影、中心、楕円など、犯罪の空間分析の出発点となる幾何（`hvdist()`、`cgstat()`、`cgmedn()`、`webpt()`、`sdell()` ほか 29 個）。
* 点の幾何と地図：WKT で書かれた座標と、ネットワークにまったく接続せずに開ける自己完結型の HTML ファイル 1 つとして描かれる地図仕様（`ptwkt()`、`svgmap()`、`lfspec()`）。
* 犯罪の空間分析：ホットスポット、クラスター、近接反復（near repeats）：ホットスポット、クラスタリング、スキャン統計量、近接反復の検定、犯罪密度の曲面（`knxnr()`、`kdsurf()`、`dbscn()`、`hsper()`、`ebshr()` ほか 33 個）。
* CrimeStat 方式の空間分析：Levine の *CrimeStat IV* マニュアル（バージョン 4.02、National Institute of Justice）のルーチンを、章ごとに、シミュレーションした 1 つのインシデントパターンに適用（`cgstat()`、`gmoran()`、`nnidx()`、`fzmode()`、`nnhclu()` ほか 5 個）。
* 地球統計学と空間疫学：バリオグラムとクリギング、および空間依存性をもつ地域レベルの率のモデル（`vgemp()`、`vgfit()`、`okrge()`、`bkrig()`、`krigcv()` ほか 19 個）。
* リスクツールと予測的警察活動：グループ間でのリスクスコアの公平性、その較正、予測的警察活動のルールの監査（`fairdf()`、`tmpaud()`、`calaud()`、`scrdsp()`、`lipaud()` ほか 32 個）。
* 統計的学習によるリスク予測：Berk（2016）の手順により、犯罪歴の予測変数から二値の結果（釈放後の失敗）を予測（`cartr()`、`rfcls()`、`cnftab()`、`sgbst()`、`xpimp()` ほか 1 個）。
* 件数、率、集中、公表された表：計数回帰、標準化率、クロス表、犯罪の集中、暗数、区間で公表された表（`cntreg()`、`grprr()`、`dastd()`、`sirex()`、`ctabx()` ほか 11 個）。
* 変化表、公表版間のドリフト、地域地図：複数の形式での前年比較表、新しい公表データがまだ前回のものに似ているかの検定、地域地図のチェック（`yoysmry()`、`yoywr()`、`drftks()`、`drftpsi()`、`drftchisq()` ほか 4 個）。
* 表の記述とカテゴリの保全：data frame のプロファイル、度数表と相関表、カテゴリが気づかないうちに変わることへの防護（`profcols()`、`inlhist()`、`freqtbl()`、`cortbl()`、`topcors()` ほか 20 個）。
* 学習器、プリセット、メモリより大きなデータ：パッケージ内で実装した罰則付き回帰とフォレスト、モデル当てはめ前のチェック、1 パスで読み込んだデータの要約（`enpath()`、`lgtreg()`、`rfor()`、`suplrn()`、`cartr()` ほか 31 個）。
* 因果推定と回帰不連続デザイン：double machine learning、バランス、測定されなかった要因に対する推定値の感度、回帰不連続デザイン（`dmlx()`、`ulcate()`、`cbatt()`、`smdbal()`、`evlx()` ほか 22 個）。
* 実験と政策評価：ランダム化、検出力、反証テスト、差の差、イベントスタディ、合成コントロール（`rndalc()`、`blkprm()`、`pwranv()`、`pwrsim()`、`falsctl()` ほか 16 個）。
* 時間上のイベント：伝播、トレンド、警察業務：自己励起過程、トレンド、変化点、生存時間、予測など、時間上のイベントのための手法（`hwkfit()`、`hwkres()`、`hwksim()`、`trndrr()`、`stpcp()` ほか 29 個）。
* 外部の表：crimedata の表の 11 列をパッケージ独自の形式に読み込み、欠けている列はエラーメッセージで名前を示す（`crimesch()`、`clncolnms()`）。
* 調査と要約統計量：調査設計を考慮した推定と、パッケージのほかの部分の土台となる要約統計量（`svymx()`、`svypci()`、`svyqual()`、`rscchi()`、`strsmp()` ほか 21 個）。
* 先住民の健康とウェルビーイング：ファースト・ネーションズ、イヌイット、メティスの健康とウェルビーイングの表（`sctidy()`、`scests()`、`qltyrcd()`、`limfrom()`、`indgap()` ほか 21 個）。
* 大気汚染と計算のフットプリント：汚染物質の拡散、それに起因する健康負荷、分析を実行するためのエネルギーと炭素のコスト（`plmfld()`、`attrfrac()`、`mortdisp()`、`polbrdn()`、`polbrdarea()` ほか 6 個）。
* 環境曝露と犯罪：環境曝露が犯罪に与える効果を推定するデザイン（`ppmlfe()`、`ivfe()`、`ppmlcf()`、`expgmm()`、`windiv()` ほか 19 個）。
* 環境犯罪、パネルデータ、捜索救助：環境犯罪に用いるパネルモデルと検定、および捜索救助計画の背後にある探索理論（`lmdix()`、`fepnl()`、`pcdtst()`、`gmmpnl()`、`wsctst()` ほか 3 個）。
* 尺度構成と理想点：一致度スコアと、投票者、裁判官、項目を直線上や平面上に配置する尺度構成法（`votagr()`、`amscal()`、`bbscal()`、`optcls()`、`ordocl()` ほか 58 個）。
* 多次元尺度構成法とその不確実性：古典的、計量的、順序的な尺度構成、プロクラステス比較、個人差、ブートストラップによる不確実性（`procrs()`、`indscl()`、`scboot()`）。
* 警察監察の報告書とオープンデータ：警察監察の報告書の本文をフィールドに読み込み、プロジェクトのオープンデータサービスから表を読み込む（`ovrtxt()`、`ovrdte()`、`ovrsch()`、`ovrpar()`、`ovrsoc()` ほか 8 個）。
* 足跡痕、画像、音声比較：足跡痕と画像の比較、および法科学的音声比較の尤度比（`pngrd()`、`svgpng()`、`pnmrd()`、`shprep()`、`thrbin()` ほか 11 個）。
* 警察業務、交通、事故モデル：警察機関の業務データと交通データ、交通安全のスクリーニング、事故件数と重大度のモデル（`erlq()`、`erlcmp()`、`erlcyc()`、`erlinf()`、`erlrel()` ほか 46 個）。
* 作図ヘルパー、証明、その他：パッケージ共通の作図ヘルパー、関数の背後にある定理、ほかのどのガイドにも含まれない関数（`plotevgrid()`、`plotcoh()`、`proof()`、`updchk()`、`hwpwr()`）。

## アルゴリズム

ここにある手法はすべて公表済みのもので、ヘルプページで出典を示しています。パッケージが加えるのは、それぞれの手法の入念な実装です。引数は R で、さらにコンパイル済みカーネルでもう一度チェックされます。素朴な公式ではオーバーフローや桁落ちを起こす量は安定な形で計算されます。そしてほとんどの関数は Lean で証明された恒等式や上下界に基づいており、`proof()` がそれを示します。

## 速度

`dev/bench.R` は、各関数を、同じ量を計算することが確認できたほかのすべてのパッケージと比べて計時します。入力はシード固定の決まったデータ、サイズは実際によく出会うもので、両者が同じ値を返すことを確認したうえで計測します。`dev/bench-net.R` はネットワーク関数について同じことを行います。これらのパッケージの調査結果は、各候補が同じ量を計算する、またはしない理由とともに [inst/bench/counterparts.csv](https://github.com/rootcoder007/crimlab/blob/main/inst/bench/counterparts.csv) にあります（`dev/cpart.R` が書き出します）。ある量を計算するパッケージがない場合、その関数は rmorie または公式の base R 実装と比べて計時します。マシン、各実行中のその負荷、3 回の実行でのばらつきを含む表は、[inst/bench/bench.md](https://github.com/rootcoder007/crimlab/blob/main/inst/bench/bench.md)（および `bench.csv`）と `inst/bench/net.csv` です。以下のリストは、同じスクリプトがこれらの表から書き出したものです。空間関数と学習器には専用の速度表 `inst/bench/sp.csv`（`dev/bench-sp.R`）と `inst/bench/dml.csv` があり、3 つとも列名は共通です。

同じ量を計算することが確認できたほかのどのパッケージよりも、計時したすべてのサイズで少なくとも 1 割速い：`gtmp()`、`mixlr()`、`cllr()`、`cllrmin()`、`eceplt()`、`clrsmp()`。

計時したいずれかのサイズで、ほかのパッケージより速くない：`kinidx()`、`patidx()`、`lrcal()`。

同じ量を計算するほかのパッケージが見つからないため、ほかとの比較での速度の主張はしない：`vodtst()`、`orrisk()`、`outtst()`、`dspbm()`、`dyadrt()`、`expbnd()`、`misrd()`、`rtmhs()`、`incap()`、`incapr()`、`sellab()`、`losbnd()`、`sntbnd()`、`hzdsel()`、`lrpost()`、`dbsrch()`、`tipplt()`、`proof()`。このうち rmorie と比べると、計時したすべてのサイズで速い：`vodtst()`、`orrisk()`、`outtst()`、`dspbm()`、`dyadrt()`、`expbnd()`、`misrd()`、`rtmhs()`、`incapr()`、`sellab()`、`losbnd()`、`sntbnd()`、`hzdsel()`。いずれかのサイズで速くない：`incap()`。公式の base R 実装と比べると、計時したすべてのサイズで速い：`dbsrch()`、`proof()`。いずれかのサイズで速くない：`lrpost()`、`tipplt()`。

ネットワーク関数（igraph、sna、tnet、netmem との比較）：ほかのパッケージがすでに構築したグラフ上での尺度の計算だけを数えた場合に、同じ尺度を計算するどのパッケージよりも、計時したすべてのサイズで少なくとも 1 割速い：`ntcls()`、`ntevc()`、`ntcmp()`、`ntlvn()`、`ntmod()`、`ntbrk()`、`coofg()`。その数え方で、いずれかのサイズで速くない：`ntdeg()`、`ntbtw()`、`ntcore()`。このうち、同じラベルからほかのパッケージのグラフを構築する時間（crimlab の時間にはこれが含まれる）も数えると、すべてのサイズで速い：`ntcore()`。ほかのパッケージが見つからない：`ntchg()`。

## ライフサイクル

実験的（Experimental）：関数名、引数、結果はバージョン 1.0 より前に変わる可能性があります。`NEWS.md` にすべての変更を記録しています。

## インストール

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

あとでコマンドを更新するには `crimlab update` を実行します。Homebrew でインストールしたものは brew でアップグレードし、ほかのパッケージとしてインストールしたものについては、それを管理するパッケージマネージャーの名前を示し、インストールスクリプトで導入したものは、署名付きの `SHA256SUMS` で検証した最新リリースに置き換えます。GitHub に接続できない場合、リリースファイルは `https://crimlab.dev/rel`（最新リリースの毎日のコピー）からも配布されています。`CRIMLAB_BASE=https://crimlab.dev/rel` を指定すると、インストールスクリプトはそちらを参照します。

Java（Maven Central）：`io.github.rootcoder007:crimlab`。Debian、Ubuntu、openSUSE：[openSUSE Build Service のリポジトリ](https://build.opensuse.org/package/show/home:rootcoder007/crimlab)（コマンドは `crimlab.dev` に記載）。

R パッケージには C++17 コンパイラが必要で、R に同梱されているもの以外の R パッケージは必要ありません。

C や C++ のプログラムは同じカーネルを直接リンクできます。後述の [C と C++ からの利用](#using-it-from-c-and-c) を参照してください。

<a id="using-it-from-c-and-c"></a>

## C と C++ からの利用

R はカーネルのフロントエンドの 1 つであり、カーネルを使うための必須条件ではありません。すべての統計量は `src/crimlab.h` にある普通の C 関数です。境界を越える例外はなく、呼び出し側に代わってメモリが確保されることもなく、R について知っている部分は一切ありません。コマンドラインプログラムと R パッケージは、どちらも同じ関数を呼び出します。

利用方法は 2 つあります。

```bash
# CMake
find_package(crimlab REQUIRED)
target_link_libraries(app PRIVATE crimlab::crimlab)
```

```sh
# pkg-config
cc $(pkg-config --cflags crimlab) app.c $(pkg-config --libs crimlab) -o app
```

どちらの場合も、ライブラリを一度ビルドしてインストールしておく必要があります。

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
sudo cmake --install build            # lib, header, .pc and CMake config
```

`make -C cli install` は CMake を使わずに同じ作業を行い、ディストリビューションのパッケージはこちらを使っています。どちらも `crimlab.h` を `include/crimlab/` 以下にインストールするので、インクルード行は `#include <crimlab.h>` になります。

インストール済みライブラリで確認した、完全なプログラム：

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

インターフェースの 3 つの性質。いずれもヘッダーに明記され、`tests/` のテストで確かめられています。

- **例外ではなく戻り値のコード。** `CLAB_OK` と `CLAB_EARG`、`CLAB_EDOM`、`CLAB_EINTR`、`CLAB_ENOMEM`。`clab_strerror(code)` が説明文を返します。不正な引数は呼び出し側がチェックする値であり、longjmp や throw になることはありません。
- **すべての配列は呼び出し側のもの。** 入力は呼び出し側が渡すポインタ、出力は呼び出し側が確保するポインタです。ライブラリが確保して、呼び出し側が解放しなければならないものはありません。
- **割り込みは呼び出し側が制御する。** `clab_onintr(f, ev)` は、長いループがポーリングする述語を受け取ります。R の Ctrl-C がリサンプリング（resampling）カーネルに届くのはこの仕組みによります。C や C++ のホストは独自の述語を渡すか、決して停止しないなら NULL を渡します。

`clab_jrun(name, json)` はもう 1 つのエントリポイントで、コマンドラインの機能全体を 1 回の呼び出しで提供します。隣の `jrun.h` で宣言され、JSON で結果を返します。`crimlab` の引数処理やプリセットを使いたいときはこちらを、数値が欲しいときは `clab_*` 関数を使ってください。

## 使用例

### 警察活動における格差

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

### 検挙率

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

### DNA 一致統計

```r
# match probability with the Balding-Nichols correction
gtmp(p = c(D3 = 0.1, vWA = 0.2), q = c(0.3, NA), hom = c(FALSE, TRUE),
     theta = 0.03)

# a likelihood ratio needs a prior before it is a probability
lrpost(lr = 1e6, prior = 1 / 5e6)

# a match found by searching a database
dbsrch(mp = 1e-9, n = 5e6, pop = 3e7)
```

### 血縁、父子鑑定、混合試料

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

### 尤度比の性能

```r
same <- c(50, 200, 8, 0.5)
diff <- c(0.01, 0.2, 1.5, 0.001)
cllr(same, diff)
cllrmin(same, diff)
lrcal(same, diff)
tipplt(same, diff)
eceplt(same, diff)
```

### 共犯ネットワーク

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

### 空間データの入力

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

平面用の関数は、1 つの長さの単位による直交座標を前提とし、長さをその単位で返します。`lonlat` 引数をもつ関数は、経度と緯度を自分でメートルに投影し（点の中心を基準とする正積図法）、中心を度で返します。調査範囲の矩形（`win`）を受け取る関数は平面座標のみを受け付けます。いずれも 2 次元です。

### ホットスポット、時空間、犯行移動（journey to crime）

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

### 空間重みと自己相関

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

### 近接反復、ホットスポット、スキャン、空間回帰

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

### リスクツール、微物証拠、時間、データのスクリーニング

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

### リスクツールと予測的警察活動の監査

```r
d <- fairsim(4000, nareas = 24, bias = 0.5, seed = 1)  # a known disparity
fairdf(d$det, d$group, base = "A")$tab[, c("group", "dp", "di", "dilo", "dihi")]
calaud(d$area, d$risk, d$det, d$group, nperm = 499, seed = 1)$groups
scrdsp(d$risk, d$group)$anova
nsbnd(c(a = 0.35, b = 0.55), a = 0.1, b = 0.2)$pairs   # ordered under noise?
impfpr(p = c(a = 0.3, b = 0.5), ppv = 0.6, fnr = 0.25)  # Chouldechova
oaxbd(d$risk, d$truth, d$group, ref = "A")$dec
```

### 報告と入力のチェック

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

### 証明

```r
proof("vodtst")
```

## 証明の検証

Lean 4 のファイルは `inst/lean` にあります（`system.file("lean", package = "crimlab")` 以下にインストールされます）。[elan](https://github.com/leanprover/elan) をインストールした状態で：

```sh
cd inst/lean
lake exe cache get   # prebuilt Mathlib, about 5 GB
lake build
```

エラーも `sorry` もなくビルドが終われば、検証は完了です。

## 謝辞

crimlab は、はるか以前からこの分野を切り拓いてきた研究者たちの肩の上に立っています。手法は彼らのものであり、各ヘルプページは出典を示しています。そして、その研究が引用だけでは伝えきれないほどこのパッケージを形づくった場合には、以下にその名を記します。

* 先住民のメンタルウェルネスの推定量は、トロント大学 Dalla Lana School of Public Health の Waakebiness-Bryce Institute for Indigenous Health に所属する Suzanne Stewart 教授（Yellowknives Dene First Nation）と Angela Mashford-Pringle 教授（Timiskaming First Nation）の枠組みに従っています。その枠組みを推定量に落とし込む際の誤りは、すべてパッケージの責任であり、両教授の責任ではありません。
* 政策評価の関数とそのグラフ（イベントスタディ、段階的導入、Goodman-Bacon のパネル、コホート別の結果、一つ抜き（leave-one-out）と並べ替えによるチェック）は、刑事手続改革に関する Ángela Zorro Medina 教授の研究のデザインに従っています（Zorro Medina 2020；Acosta、Mejia、Zorro Medina 2023）。
* `gologt()` は、傾きが閾値ごとに異なってよい順序ロジットを、累積型または隣接カテゴリ型で当てはめます。`acatlg()` と `bayord()`（および `gologt(fam = "acat")`）は、隣接カテゴリ型を最尤法と事後分布からのドローによって当てはめます。これは、カナダ連邦刑務所のリスク評価レベルについて O'Connell と Laniyonu（2025）が公表している予測確率を再現する形式です。地域データの残差における空間依存性の検定（`gmoran()`、`lmspd()`）は、Ayobami Laniyonu 教授（2018）による Moran の I とラグランジュ乗数検定の使い方に従っています。
* 被収容者人口のストックとフローの指標（`stkflw()`：1 日平均収容人員、平均在所期間、それらを結ぶ恒等式）は、Lakner の *A Manual of Statistical Sampling Methods for Corrections Planners*（1976）によるものです。
* `mndla()` は、隔離収容をマンデラ・ルール（Mandela Rules）に照らして読み取ります。居室外で過ごした時間が記録されている場合には、Jane B. Sprott 教授と Anthony N. Doob 名誉教授がカナダの Structured Intervention Units での収容に適用した操作的定義を提供します（[Sprott と Doob 2021](https://www.crimsl.utoronto.ca/sites/www.crimsl.utoronto.ca/files/TortureSolitarySIUsSprottDoob23Feb2021_0.pdf)）。期間とアラートを公表しているオンタリオ州の隔離収容の表の読み方は、パッケージ独自のものです。両教授の報告書と、Doob 教授が議長を務めた Structured Intervention Unit Implementation Advisory Panel の活動は、ここでのオンタリオ州の表の分析の土台となりました。*Canadian Civil Liberties Association et al. v. The Attorney General of Canada*（連邦裁判所事件番号 T-539-20、2020）における Doob 教授の宣誓供述書（affidavit）の表に基づくプリセットは、釈放、被収容者の流れ、年齢に関するその分析を再現します（`grprr()`、`stkflw()`）。拘禁は犯罪に追随するのかというその問いは、`xcser()` と `stpcp()` が 2 つの系列に対して問いかけます。`rvwtim()`、`entcmp()`、`dmvar()` は、Sprott と Doob（2021）および Sprott、Doob、Iftene（2021）における、審査、居室外の時間、Independent External Decision Makers の決定に関する分析を、汎用の関数にしたものです。
* プリセットは公的機関が公表する表を読み込みます：オンタリオ州 Ministry of the Solicitor General（Offender Tracking Information System に基づく隔離収容と拘禁中の死亡）、Special Investigations Unit、Toronto Police Service、Correctional Service of Canada、Statistics Canada。公表された対比をその表のあらゆるラベル付けと照合するチェック（`relchk()`）は、Ontario Human Rights Commission が 2023 年に公表した訂正を事例としています。
* 結果は以下の R パッケージと照合され、速度もこれらと比較しています：bacondecomp、cobalt、DasGuptR、data.table、ddml、DemoDecomp、did、DRDID、EValue、Familias、fixest、forensim、forrel、geosphere、glmnet、grf、igraph、MatchIt、mlr3、netmem、paramlink、pedtools、ranger、relSim、sna、spatstat、spdep、SuperLearner、survey、tmle、tnet、WeightIt。

時間を割いてくださった方々にも感謝します。Uwe Ligges 氏と CRAN の同僚の皆さん。R-universe について Jeroen Ooms 氏。rOpenSci のレビューで、レビューとツールによってここでのチェックを形づくってくださった Mark Padgham 氏と Mauro Lepore 氏。COPR についてご支援くださった Fedora コミュニティ、とりわけそのシステム管理者の皆さん。要望に応え、審査してくださった CRAN Task Views とディストリビューションのパッケージコレクションのメンテナーの皆さん。そして、この成果がパッケージになる前にレビューしてくださったすべての方々。

このパッケージが依拠する文献へのアクセスを提供してくださったトロント大学図書館に感謝します。

また、テキストベースのインターフェースを私たちの多くが試みる以上に押し進める Tattoy の Thomas（Tom）Buckley-Houston 氏、独立したディストリビューションを支え続ける T2 SDE の René Rebe 氏、そしてこの仕事のパッケージ化に関心を寄せてくれた Awesome-OS の Frank Lemanschik 氏にも感謝します。このエコシステムの扱いにくく独立した端を動かし続けてくれていること、そしてこのライブラリがそこに現れたときに始まる対話に感謝します。


## 引用

> Ruhela, V. S. *crimlab: Statistical Toolkit for Criminology and Sociolegal Research.*
> R package. <https://github.com/rootcoder007/crimlab>

`citation("crimlab")` は、インストール済みパッケージの年とバージョンを付けてこの項目を返します。

## ライセンス

Copyright 2026 Vansh Singh Ruhela (`rootcoder007`)。GNU General Public License バージョン 3 またはそれ以降。`COPYING` を参照してください。SPDX 識別子は `GPL-3.0-or-later` です。

## Python とほかの言語

`py/` には、同じく crimlab という名前の Python パッケージがあります。`src/` から同じカーネルをコンパイルし、R のみにある 4 つの関数 `frmdl()`、`lrmdl()`、`gaopt()`、`rfimp()` を除いて、同じ関数、引数名、結果を提供します。そのテストはすべての数値を R パッケージと照合します。実行時の依存関係はありません。`pip install crimlab` でインストールするか、クローンから `pip install ./py` でインストールしてください。入力が名前でどう対応付けられるか、R とのわずかな違いについては `py/README.md` を参照してください。

各関数のドキュメントは、どの言語でもその R のヘルプページです。Python の `help(crimlab.vodtst)`（数式は LaTeX、`.. math::`）、`go doc crimlab.Vodtst`、`Fns.vodtst(json)` の Javadoc、npm パッケージの型付きデフォルトエクスポート、そして Rust のドキュメント（数式は docs.rs 上で KaTeX により組版）が、その記法、数式、分散、アルゴリズム、仮定、参考文献を収めています。`crimlab help FN` はコマンドライン向けにそれらを表示し、`man crimlab-fn` にはそのすべてが収められています。

`cli/` はコマンドラインプログラム `crimlab` とライブラリ libcrimlab をビルドします。libcrimlab の唯一のエントリポイント `clab_jrun()`（`cli/jrun.h`）は、パッケージの関数を R での名前で、引数を JSON オブジェクトとして受け取って実行し、R のチェックとメッセージを伴った結果を JSON で返します。`bindings/` 以下の Go、Rust、Java、JavaScript のパッケージはこれを呼び出し、Python パッケージのほとんどの関数も同様です。R パッケージのエクスポート関数のうち、R のみにある 7 つ、すなわち `frmdl()`、`lrmdl()`、`gaopt()`、`rfimp()` と、業務プリセットのセッション登録（`opsreg()`、`opsdel()`、`opswr()`）を除くすべてを含みます。結果に対する `plot()` も R のみです。ほかの作図関数は、どの言語でも描画するデータを返します。`plotsvg` はそれを SVG として、`plotpng` は PNG として（`scale`、`dpi`、`file`）、パッケージ独自のラスタライザとストロークフォントで描きます。`svgpng` はこれらのグラフの SVG テキストを PNG に変換します。`crimlab -l` は含まれている関数とその引数を一覧表示し、`cli/test.tsv` にはそれらに対して R パッケージが返す値（`dev/clref.R`）が収められており、すべてのフロントエンドがこれに対してテストされます。R が出すはずの警告は、結果の中で `warnings`（メッセージの配列）として返されます。R の外では、行列は行の配列で、行名も列名もありません。そのため結果の列名は、名前のない行列に R が付けるものと同じになります。また、R が関数として受け取る引数（`bandx()` の `stat`）には対応するものがありません。

    crimlab orrisk --or 2 --rate 0.1 --share 0.3
    echo '{"from": ["a", "a", "b"], "to": ["b", "c", "c"]}' | crimlab ntdeg -j

結果が乱数に依存する関数は、R の外では `seed` を受け取ります。そこには乱数を引き出すための R の乱数生成器がないためです。

<!-- source: README.md SHA256 4bd7302bcbdd3f507002e010dbe43d7d60b5bb97c26eb599228d1018b0031e0b -->
