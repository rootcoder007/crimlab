# crimlab <img src="https://raw.githubusercontent.com/rootcoder007/crimlab/main/man/figures/logo.png" align="right" height="139" alt="crimlab 육각형 로고" />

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

[English](https://github.com/rootcoder007/crimlab/blob/main/README.md) · [简体中文](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_zh.md) · [繁體中文](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_zh-TW.md) · [日本語](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ja.md) · **한국어** · [Türkçe](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_tr.md) · [Русский](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ru.md) · [Tiếng Việt](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_vi.md) · [ไทย](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_th.md) · [Deutsch](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_de.md) · [Español](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_es.md) · [Français](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_fr.md) · [Українська](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_uk.md) · [Polski](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_pl.md) · [Português (Brasil)](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_pt-BR.md) · [العربية](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ar.md) · [فارسی](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_fa.md) · [Bahasa Indonesia](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_id.md) · [Italiano](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_it.md)
· [Ελληνικά](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_el.md) · [മലയാളം](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ml.md) · [Roman Urdu](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ur-Latn.md) · [Română](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ro.md) · [Български](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_bg.md)

*이 번역은 영어 README보다 늦게 갱신될 수 있으며, 영어판이 기준입니다.*

</div>

</div>

경찰 기관, 법원, 교도소, 범죄 피해 조사, 법과학 연구소의 데이터를 위한 추정량, 검정, 점검 도구입니다. 계산은 단순한 C 인터페이스(`src/crimlab.h`)를 갖춘 컴파일된 C++17 코어에서 실행되며, R 함수는 인수를 점검한 뒤 이 코어를 호출합니다. 어떤 항등식이나 한계에 Lean으로 기계 검증된 증명이 있으면 `proof()`가 그 정리의 이름을 알려 줍니다.

![1분 만에 보는 crimlab: '어둠의 장막'(veil of darkness) 표, 보고된 오즈비를 그 표의 모든 레이블링과 대조한 결과, 검거율 역설, 범주형 자료 감사, 연관성의 구간을 붙인 교차표, 수용 이동 변동성, 우도비로부터 얻은 사후확률, 핫스폿, 공간 자기상관, 명령줄 프로그램, 그리고 함수의 바탕이 되는 정리들](https://raw.githubusercontent.com/rootcoder007/crimlab/main/man/figures/demo.svg)

검문 기록에서 격차(disparity)를 검정하고, DNA 증거와 점수 기반 증거의 가치를 따지고, 정책이나 시험을 평가하고, 위험 점수를 감사하고, NCVS로 범죄 피해를 추정하고, 형량, 범죄 경력, 구금, 범죄 장소를 기술하는 데 쓸 수 있습니다. `vignette("crimlab")`에서는 몇몇 함수 계열(격차, 법과학, 경찰 활동, 교정, 네트워크, 장소, 위험 도구, 프리셋(presets), 원주민 건강, 그래프와 증명)을 차례로 살펴보며, 웹사이트의 다른 안내서에서는 각 계열을 하나씩 다룹니다.

## 입력 데이터

대부분의 함수는 요약 데이터를 다루며, 일부는 개별 기록(사람, 사건, 사고, 거래, 면접 하나당 한 행)을 받습니다.

* 집단별 건수: 검문, 수색, 물리력 사용, 인지 및 검거된 범죄, 주민, 가해자와 피해자
* 0 또는 1로 코딩된 개인별 결과와 각 사람의 집단 또는 결정: 석방, 선고, 재유죄 판결
* 하나 이상의 유전자좌에서의 대립유전자 빈도와 유전자형
* 출처를 아는 검증 비교에서 얻은 우도비
* 레이블의 간선 목록으로 표현한 네트워크(누가 누구와 함께 범행했는지, 누가 무엇을 누구에게 넘겼는지) 또는 각 사건의 가해자를 나열한 사건 표
* 사건의 점 위치(평면 좌표 또는 경도와 위도; 벡터, 표, sf 점)와 시간, 가중치, 지역별 건수
* 결과와 집단이 붙은 위험 점수, 미세증거 측정값, 사건의 시간 창, 보고된 수치, 짝지은 쌍의 차이, 시간에 따른 건수

## 범위

각 안내서는 하나의 함수 계열을 예제와 그래프와 함께 다루며, `vignette("crimlab")`는 전체 둘러보기입니다. 아래는 각 안내서와 그 안에서 처음 소개하는 함수들입니다.
* 격차, 벤치마크, 보고된 수치 점검: 검문과 결과에서의 격차 검정, 그리고 공표된 비율이나 표가 흔히 받아들여지는 의미를 실제로 담고 있는지에 대한 점검(`vodtst()`, `orrisk()`, `outtst()`, `thrtst()`, `ibench()` 외 6개).
* 법과학 증거와 법회계: 법과학 비교의 우도비, 이를 보고하는 시스템이 얼마나 잘 보정되어 있는지, 이를 보여 주는 그래프, 그리고 재무제표와 원장의 검정(`gtmp()`, `lrpost()`, `cllr()`, `cllrmin()`, `lrcal()` 외 55개).
* 법과학 통계: *Handbook of Forensic Statistics*(Banks, Kafadar, Kaye, Tackett 편, 2020, CRC)의 방법들을 장 순서대로, crimlab이 계산하는 방식으로(`smlci()`, `bbxerr()`, `rndtst()`, `lrdec()`, `scrlr()` 외 6개).
* 목격자 지목, 독성학, 사후변화학(taphonomy): 라인업의 성능, 독성학 방법의 보정, 사후 재분포와 사망 후 경과 시간, 음주와 약물 사용(`lnroc()`, `lnsize()`, `txcal()`, `lodimp()`, `pmrrat()` 외 10개).
* 경찰 활동, 경찰 인지 범죄, 억제: 검거율, 노출 한계, 범죄의 심각도와 신고, 그리고 단속이나 체포의 위험이 어떻게 억제 효과를 내는지(`clrsmp()`, `expbnd()`, `misrd()`, `rtmhs()`, `crsev()` 외 8개).
* 대기열, 인력 배치, 순찰 배분: 수요 곡선에 맞추려면 신고 접수 요원, 출동 지령 요원, 순찰 경찰관이 몇 명 필요한지(`erlq()`, `erlstf()`, `erlpri()`, `ptstaf()`, `shmin()` 외 2개).
* 도로 안전: 노출, 선별, 전후 비교: AASHTO *Highway Safety Manual*(제1판, 2010)에 따른 교통 단속과 도로 안전 분석(`trfx()`, `trfgr()`, `crtrt()`, `crsev()`, `nbreg()` 외 3개).
* 교정, 구금, 법원 사건 흐름: 무력화(incapacitation), 형벌 효과의 한계, 구금과 법원 적체에서의 저량과 유량, 그리고 만델라 규칙(Mandela Rules)에 비춘 격리 수용(`incap()`, `incapr()`, `sellab()`, `losbnd()`, `sntbnd()` 외 12개).
* 수용 이동 변동성과 경보 복잡도: 구금된 사람이 1년 동안 얼마나 자주 옮겨지는지, 기록에 경보(alerts)가 몇 개 붙어 있는지, 그리고 둘에서 무엇이 뒤따르는지(`plcvol()`, `alrtcx()`, `otpyr()`, `cntmix()`, `cxvol()` 외 3개).
* 혼합 모형: 계수형과 이진형 결과의 모형과 나란히, 연속형 결과를 위한 무작위 절편(`hlmfit()`, `cntmix()`, `mlvlgt()`).
* 법원, 양형, 생애 과정: 판사 관대함 설계, 양형 모형, 연령-범죄 곡선, 누적 위험, 형사사법 경로(`jdgiv()`, `jmono()`, `mmshr()`, `pscred()`, `gologt()` 외 21개).
* 공범 네트워크: 공범 네트워크를 구축하고 그 안에서 누가 중심에 있는지 측정(`coofg()`, `ntdeg()`, `ntbtw()`, `ntcls()`, `ntevc()` 외 6개).
* 공간 기하와 중심 기술(centrography): 거리, 투영, 중심, 타원 등 범죄 공간 분석의 출발점이 되는 기하(`hvdist()`, `cgstat()`, `cgmedn()`, `webpt()`, `sdell()` 외 29개).
* 점 기하와 지도: WKT로 쓴 좌표, 그리고 네트워크 연결 없이도 열리는 독립된 HTML 파일 하나로 그린 지도 명세(`ptwkt()`, `svgmap()`, `lfspec()`).
* 범죄 공간 분석: 핫스폿, 군집, 근접 반복(near repeats): 핫스폿, 군집화, 스캔 통계량, 근접 반복 검정, 범죄 밀도 표면(`knxnr()`, `kdsurf()`, `dbscn()`, `hsper()`, `ebshr()` 외 33개).
* CrimeStat 방식의 공간 분석: Levine의 *CrimeStat IV* 매뉴얼(버전 4.02, National Institute of Justice)의 루틴을 장별로, 하나의 모의 사건 패턴에 적용(`cgstat()`, `gmoran()`, `nnidx()`, `fzmode()`, `nnhclu()` 외 5개).
* 지구통계와 공간 역학: 베리오그램과 크리깅, 그리고 공간 의존성을 갖는 지역 단위 비율 모형(`vgemp()`, `vgfit()`, `okrge()`, `bkrig()`, `krigcv()` 외 19개).
* 위험 도구와 예측 치안: 집단 간 위험 점수의 공정성, 그 보정, 예측 치안 규칙의 감사(`fairdf()`, `tmpaud()`, `calaud()`, `scrdsp()`, `lipaud()` 외 32개).
* 통계적 학습을 이용한 위험 예측: Berk(2016)의 절차로 범죄 경력 예측 변수에서 이진 결과(석방 후 실패)를 예측(`cartr()`, `rfcls()`, `cnftab()`, `sgbst()`, `xpimp()` 외 1개).
* 건수, 비율, 집중, 공표된 표: 계수 회귀, 표준화 비율, 교차표, 범죄의 집중, 암수(dark figure), 구간으로 공표된 표(`cntreg()`, `grprr()`, `dastd()`, `sirex()`, `ctabx()` 외 11개).
* 변화표, 공표 간 표류, 지역 지도: 여러 형식의 전년 대비 표, 새로 공표된 데이터가 여전히 이전 것과 비슷한지에 대한 검정, 지역 지도 점검(`yoysmry()`, `yoywr()`, `drftks()`, `drftpsi()`, `drftchisq()` 외 4개).
* 표 기술과 범주 보존: data frame의 프로필, 빈도표와 상관표, 그리고 범주가 소리 없이 바뀌는 것을 막는 장치(`profcols()`, `inlhist()`, `freqtbl()`, `cortbl()`, `topcors()` 외 20개).
* 학습기, 프리셋, 메모리보다 큰 데이터: 패키지 안에서 구현한 벌점 회귀와 포레스트, 모형 적합 전 점검, 한 번의 순회로 읽은 데이터의 요약(`enpath()`, `lgtreg()`, `rfor()`, `suplrn()`, `cartr()` 외 31개).
* 인과 추정과 회귀 불연속: double machine learning, 균형, 측정되지 않은 요인에 대한 추정치의 민감도, 회귀 불연속(`dmlx()`, `ulcate()`, `cbatt()`, `smdbal()`, `evlx()` 외 22개).
* 실험과 정책 평가: 무작위 배정, 검정력, 반증 검정, 이중차분, 사건 연구, 합성 통제(`rndalc()`, `blkprm()`, `pwranv()`, `pwrsim()`, `falsctl()` 외 16개).
* 시간 속의 사건: 전염, 추세, 경찰 운영: 자기 흥분 과정, 추세, 변화점, 생존 분석, 예측 등 시간 속 사건을 다루는 방법들(`hwkfit()`, `hwkres()`, `hwksim()`, `trndrr()`, `stpcp()` 외 29개).
* 외부 표: crimedata 표의 열한 개 열을 패키지 고유의 형식으로 읽어 들이며, 빠진 열은 오류 메시지에 이름을 밝힘(`crimesch()`, `clncolnms()`).
* 조사와 요약 통계: 표본 설계를 반영한 조사 추정치와, 패키지의 나머지 부분이 기반으로 삼는 요약 통계(`svymx()`, `svypci()`, `svyqual()`, `rscchi()`, `strsmp()` 외 21개).
* 원주민의 건강과 웰빙: 퍼스트 네이션, 이누이트, 메티스의 건강과 웰빙 표(`sctidy()`, `scests()`, `qltyrcd()`, `limfrom()`, `indgap()` 외 21개).
* 대기 오염과 계산의 발자국: 오염 물질의 확산, 그에 기인한 건강 부담, 분석을 실행하는 데 드는 에너지와 탄소 비용(`plmfld()`, `attrfrac()`, `mortdisp()`, `polbrdn()`, `polbrdarea()` 외 6개).
* 환경 노출과 범죄: 환경 노출이 범죄에 미치는 효과를 추정하는 설계(`ppmlfe()`, `ivfe()`, `ppmlcf()`, `expgmm()`, `windiv()` 외 19개).
* 환경 범죄, 패널 데이터, 수색 구조: 환경 범죄에 쓰이는 패널 모형과 검정, 그리고 수색 구조 계획의 바탕이 되는 탐색 이론(`lmdix()`, `fepnl()`, `pcdtst()`, `gmmpnl()`, `wsctst()` 외 3개).
* 척도화와 이상점: 일치도 점수와, 투표자, 판사, 문항을 직선이나 평면 위에 배치하는 척도화 방법(`votagr()`, `amscal()`, `bbscal()`, `optcls()`, `ordocl()` 외 58개).
* 다차원 척도법과 그 불확실성: 고전적, 계량적, 서열적 척도법, 프로크루스테스 비교, 개인차, 부트스트랩 불확실성(`procrs()`, `indscl()`, `scboot()`).
* 경찰 감독 보고서와 공공 데이터: 경찰 감독 보고서 본문을 필드로 읽고, 프로젝트의 공공 데이터 서비스에서 표를 불러옴(`ovrtxt()`, `ovrdte()`, `ovrsch()`, `ovrpar()`, `ovrsoc()` 외 8개).
* 족적, 이미지, 음성 비교: 족적과 이미지 비교, 그리고 법과학 음성 비교의 우도비(`pngrd()`, `svgpng()`, `pnmrd()`, `shprep()`, `thrbin()` 외 11개).
* 경찰 운영, 교통, 사고 모형: 경찰 기관의 운영 및 교통 데이터, 도로 안전 선별, 사고 건수와 심각도 모형(`erlq()`, `erlcmp()`, `erlcyc()`, `erlinf()`, `erlrel()` 외 46개).
* 그래프 도우미, 증명, 기타: 패키지가 공유하는 그래프 도우미, 함수의 바탕이 되는 정리, 그리고 다른 어떤 안내서에도 속하지 않는 함수(`plotevgrid()`, `plotcoh()`, `proof()`, `updchk()`, `hwpwr()`).

## 알고리즘

여기의 모든 방법은 출판된 방법이며 해당 도움말 페이지에 출처가 인용되어 있습니다. 패키지가 더하는 것은 각 방법의 신중한 구현입니다. 인수는 R에서, 그리고 컴파일된 커널에서 다시 한 번 점검되고, 단순한 공식에서는 오버플로나 상쇄가 일어나는 양을 안정적인 형태로 계산하며, 대부분의 함수는 Lean으로 증명된 항등식이나 한계에 기반하고 `proof()`가 그 이름을 알려 줍니다.

## 속도

`dev/bench.R`는 각 함수를 같은 양을 계산하는 것으로 확인된 다른 모든 패키지와 비교해 시간을 잽니다. 입력은 시드를 고정한 정해진 데이터이고 크기는 실제로 흔히 만나는 것이며, 두 패키지가 같은 값을 내는지 확인한 뒤에 측정합니다. `dev/bench-net.R`는 네트워크 함수에 대해 같은 일을 합니다. 이 패키지들을 찾은 결과는 각 후보가 같은 양을 계산하는지 여부와 그 이유와 함께 [inst/bench/counterparts.csv](https://github.com/rootcoder007/crimlab/blob/main/inst/bench/counterparts.csv)에 있습니다(`dev/cpart.R`가 작성). 어떤 양을 계산하는 패키지가 없으면, 그 함수는 rmorie 또는 공식의 base R 구현과 비교해 시간을 잽니다. 장비, 각 실행 중의 부하, 세 번 실행의 산포를 담은 표는 [inst/bench/bench.md](https://github.com/rootcoder007/crimlab/blob/main/inst/bench/bench.md)(및 `bench.csv`)와 `inst/bench/net.csv`입니다. 아래 목록은 같은 스크립트가 이 표들로부터 작성합니다. 공간 함수와 학습기는 별도의 속도 표 `inst/bench/sp.csv`(`dev/bench-sp.R`)와 `inst/bench/dml.csv`를 가지며, 세 표는 열 이름이 같습니다.

같은 양을 계산하는 것으로 확인된 다른 모든 패키지보다, 측정한 모든 크기에서 적어도 10분의 1 이상 빠름: `gtmp()`, `mixlr()`, `cllr()`, `cllrmin()`, `eceplt()`, `clrsmp()`.

측정한 어떤 크기에서 다른 패키지보다 빠르지 않음: `kinidx()`, `patidx()`, `lrcal()`.

같은 양을 계산하는 다른 패키지를 찾지 못했으므로, 다른 패키지 대비 속도 주장은 하지 않음: `vodtst()`, `orrisk()`, `outtst()`, `dspbm()`, `dyadrt()`, `expbnd()`, `misrd()`, `rtmhs()`, `incap()`, `incapr()`, `sellab()`, `losbnd()`, `sntbnd()`, `hzdsel()`, `lrpost()`, `dbsrch()`, `tipplt()`, `proof()`. 이 가운데 rmorie와 비교하면, 측정한 모든 크기에서 빠름: `vodtst()`, `orrisk()`, `outtst()`, `dspbm()`, `dyadrt()`, `expbnd()`, `misrd()`, `rtmhs()`, `incapr()`, `sellab()`, `losbnd()`, `sntbnd()`, `hzdsel()`; 어떤 크기에서 빠르지 않음: `incap()`. 공식의 base R 구현과 비교하면, 측정한 모든 크기에서 빠름: `dbsrch()`, `proof()`; 어떤 크기에서 빠르지 않음: `lrpost()`, `tipplt()`.

네트워크 함수(igraph, sna, tnet, netmem과 비교): 다른 패키지가 이미 구축한 그래프에서 측도를 계산하는 시간만 셀 때, 같은 측도를 계산하는 모든 패키지보다 측정한 모든 크기에서 적어도 10분의 1 이상 빠름: `ntcls()`, `ntevc()`, `ntcmp()`, `ntlvn()`, `ntmod()`, `ntbrk()`, `coofg()`. 그 기준으로 어떤 크기에서 빠르지 않음: `ntdeg()`, `ntbtw()`, `ntcore()`; 이 가운데 같은 레이블로 다른 패키지의 그래프를 구축하는 시간까지 세면(crimlab의 시간에는 이것이 포함됨) 모든 크기에서 빠름: `ntcore()`. 다른 패키지를 찾지 못함: `ntchg()`.

## 수명 주기

실험적(Experimental): 함수 이름, 인수, 결과는 버전 1.0 이전에 바뀔 수 있습니다. `NEWS.md`에 모든 변경 사항을 기록합니다.

## 설치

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

나중에 명령을 업데이트하려면 `crimlab update`를 실행하세요. Homebrew로 설치한 사본은 brew로 업그레이드하고, 다른 패키지 형태로 설치한 사본은 그것을 관리하는 패키지 관리자의 이름을 알려 주며, 설치 스크립트로 만든 사본은 서명된 `SHA256SUMS`로 검증한 최신 릴리스로 교체합니다. GitHub에 접속할 수 없을 때는 릴리스 파일을 `https://crimlab.dev/rel`(최신 릴리스의 일일 사본)에서도 제공합니다. `CRIMLAB_BASE=https://crimlab.dev/rel`을 지정하면 설치 스크립트가 그곳을 가리킵니다.

Java(Maven Central): `io.github.rootcoder007:crimlab`. Debian, Ubuntu, openSUSE: [openSUSE Build Service 저장소](https://build.opensuse.org/package/show/home:rootcoder007/crimlab)(명령은 `crimlab.dev`에 있음).

R 패키지에는 C++17 컴파일러가 필요하며, R과 함께 배포되는 패키지 외에는 어떤 R 패키지도 필요하지 않습니다.

C와 C++ 프로그램은 같은 커널을 직접 링크합니다. 아래의 [C와 C++에서 사용하기](#using-it-from-c-and-c)를 참고하세요.

<a id="using-it-from-c-and-c"></a>

## C와 C++에서 사용하기

R은 커널에 대한 프런트엔드 중 하나일 뿐, 커널을 쓰기 위한 필수 조건이 아닙니다. 모든 통계량은 `src/crimlab.h`에 있는 평범한 C 함수입니다. 경계를 넘는 예외가 없고, 호출자를 대신해 메모리를 할당하지 않으며, 그 안의 어떤 것도 R을 알지 못합니다. 명령줄 프로그램과 R 패키지는 모두 같은 함수를 호출합니다.

사용하는 두 가지 방법:

```bash
# CMake
find_package(crimlab REQUIRED)
target_link_libraries(app PRIVATE crimlab::crimlab)
```

```sh
# pkg-config
cc $(pkg-config --cflags crimlab) app.c $(pkg-config --libs crimlab) -o app
```

어느 쪽이든 라이브러리를 한 번 빌드하고 설치해야 합니다.

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
sudo cmake --install build            # lib, header, .pc and CMake config
```

`make -C cli install`은 CMake 없이 같은 일을 하며, 배포판 패키지가 사용하는 방식입니다. 두 방법 모두 `crimlab.h`를 `include/crimlab/` 아래에 설치하므로 include 줄은 `#include <crimlab.h>`입니다.

설치된 라이브러리로 확인한 완전한 프로그램:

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

인터페이스의 세 가지 특성으로, 모두 헤더에 명시되어 있고 `tests/`의 테스트가 확인합니다.

- **예외가 아닌 반환 코드.** `CLAB_OK`와 `CLAB_EARG`, `CLAB_EDOM`, `CLAB_EINTR`, `CLAB_ENOMEM`; `clab_strerror(code)`가 설명 문구를 돌려줍니다. 잘못된 인수는 호출자가 확인하는 값이며, 결코 longjmp나 throw가 아닙니다.
- **모든 배열은 호출자의 것.** 입력은 호출자가 넘기는 포인터이고, 출력은 호출자가 할당한 포인터입니다. 라이브러리는 호출자가 해제해야 할 것을 아무것도 할당하지 않습니다.
- **인터럽트는 호출자의 몫.** `clab_onintr(f, ev)`는 긴 루프가 폴링하는 술어를 받습니다. R의 Ctrl-C가 재표본추출(resampling) 커널에 닿는 방식이 바로 이것입니다. C나 C++ 호스트는 자기 술어를 넘기거나, 절대 멈추지 않으려면 NULL을 넘깁니다.

`clab_jrun(name, json)`은 또 하나의 진입점으로, 명령줄 기능 전체를 한 번의 호출로 제공하며 바로 옆의 `jrun.h`에 선언되어 있고 JSON 응답을 돌려줍니다. `crimlab`의 인수 처리와 프리셋을 원할 때는 이것을, 수치를 원할 때는 `clab_*` 함수를 쓰세요.

## 예제

### 경찰 활동의 격차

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

### 검거율

```r
# both offence types clear better in B, yet B's aggregate rate is lower
clrsmp(clra = c(minor = 90, serious = 20), reca = c(minor = 100, serious = 50),
       clrb = c(minor = 19, serious = 60), recb = c(minor = 20, serious = 140))
```

### 교정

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

### DNA 일치 통계

```r
# match probability with the Balding-Nichols correction
gtmp(p = c(D3 = 0.1, vWA = 0.2), q = c(0.3, NA), hom = c(FALSE, TRUE),
     theta = 0.03)

# a likelihood ratio needs a prior before it is a probability
lrpost(lr = 1e6, prior = 1 / 5e6)

# a match found by searching a database
dbsrch(mp = 1e-9, n = 5e6, pop = 3e7)
```

### 혈연, 친자 관계, 혼합 시료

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

### 우도비의 성능

```r
same <- c(50, 200, 8, 0.5)
diff <- c(0.01, 0.2, 1.5, 0.001)
cllr(same, diff)
cllrmin(same, diff)
lrcal(same, diff)
tipplt(same, diff)
eceplt(same, diff)
```

### 공범 네트워크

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

### 공간 입력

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

평면 함수는 하나의 길이 단위로 된 직교 좌표를 가정하고 길이를 그 단위로 돌려줍니다. `lonlat` 인수가 있는 함수는 경도와 위도를 직접 미터로 투영하고(점들의 중심을 기준으로 한 등적 투영) 중심을 도 단위로 돌려줍니다. 연구 사각형(`win`)을 받는 함수는 평면 좌표만 받습니다. 모두 2차원입니다.

### 핫스폿, 시공간, 범행 이동(journey to crime)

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

### 공간 가중치와 자기상관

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

### 근접 반복, 핫스폿, 스캔, 공간 회귀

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

### 위험 도구, 미세증거, 시간, 데이터 선별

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

### 위험 도구와 예측 치안의 감사

```r
d <- fairsim(4000, nareas = 24, bias = 0.5, seed = 1)  # a known disparity
fairdf(d$det, d$group, base = "A")$tab[, c("group", "dp", "di", "dilo", "dihi")]
calaud(d$area, d$risk, d$det, d$group, nperm = 499, seed = 1)$groups
scrdsp(d$risk, d$group)$anova
nsbnd(c(a = 0.35, b = 0.55), a = 0.1, b = 0.2)$pairs   # ordered under noise?
impfpr(p = c(a = 0.3, b = 0.5), ppv = 0.6, fnr = 0.25)  # Chouldechova
oaxbd(d$risk, d$truth, d$group, ref = "A")$dec
```

### 보고와 입력 점검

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

### 증명

```r
proof("vodtst")
```

## 증명 검사

Lean 4 파일은 `inst/lean`에 있습니다(`system.file("lean", package = "crimlab")` 아래에 설치됨). [elan](https://github.com/leanprover/elan)을 설치한 상태에서:

```sh
cd inst/lean
lake exe cache get   # prebuilt Mathlib, about 5 GB
lake build
```

오류도 `sorry`도 없이 빌드되면 검사를 통과한 것입니다.

## 감사의 말

crimlab은 오래전부터 이 분야를 개척해 온 연구자들의 어깨 위에 서 있습니다. 방법은 그들의 것이며, 모든 도움말 페이지가 출처를 밝히고, 그 연구가 인용만으로는 다 담을 수 없을 만큼 이 패키지를 형성한 경우에는 아래에 이름을 밝힙니다.

* 원주민 정신 웰니스의 추정량은 토론토 대학교 Dalla Lana School of Public Health의 Waakebiness-Bryce Institute for Indigenous Health에 소속된 Suzanne Stewart 교수(Yellowknives Dene First Nation)와 Angela Mashford-Pringle 교수(Timiskaming First Nation)의 틀을 따릅니다. 그 틀을 추정량으로 옮기면서 생긴 오류는 모두 패키지의 책임이며, 두 교수의 책임이 아닙니다.
* 정책 평가 함수와 그 그래프(사건 연구, 시차 도입, Goodman-Bacon 패널, 코호트 결과, 하나씩 빼기(leave-one-out)와 순열 점검)는 형사 절차 개혁에 관한 Ángela Zorro Medina 교수의 연구 설계를 따릅니다(Zorro Medina 2020; Acosta, Mejia, Zorro Medina 2023).
* `gologt()`는 기울기가 임계값마다 달라질 수 있는 순서형 로짓을 누적형 또는 인접 범주형으로 적합합니다. `acatlg()`와 `bayord()`(그리고 `gologt(fam = "acat")`)는 인접 범주형을 최대우도와 사후분포 추출로 적합합니다. 이것은 캐나다 연방 교도소의 위험 평가 등급에 대해 O'Connell과 Laniyonu(2025)가 발표한 예측 확률을 재현하는 형태입니다. 지역 단위 잔차의 공간 의존성 검정(`gmoran()`, `lmspd()`)은 Ayobami Laniyonu 교수(2018)가 Moran의 I와 라그랑주 승수 검정을 사용한 방식을 따릅니다.
* 수용 인구의 저량과 유량 측도(`stkflw()`: 일평균 수용 인원, 평균 수용 기간, 그리고 둘을 잇는 항등식)는 Lakner의 *A Manual of Statistical Sampling Methods for Corrections Planners*(1976)에서 가져왔습니다.
* `mndla()`는 격리 수용 배치를 만델라 규칙(Mandela Rules)에 비추어 읽습니다. 거실 밖에서 보낸 시간이 기록되어 있으면, Jane B. Sprott 교수와 Anthony N. Doob 명예교수가 캐나다 Structured Intervention Units에서의 수용에 적용한 조작적 정의를 제공합니다([Sprott와 Doob 2021](https://www.crimsl.utoronto.ca/sites/www.crimsl.utoronto.ca/files/TortureSolitarySIUsSprottDoob23Feb2021_0.pdf)). 기간과 경보를 공표하는 온타리오주 격리 수용 표의 해석은 패키지 자체의 것입니다. 두 교수의 보고서, 그리고 Doob 교수가 위원장을 맡은 Structured Intervention Unit Implementation Advisory Panel의 활동은 여기서 다루는 온타리오주 표 분석의 바탕이 되었습니다. *Canadian Civil Liberties Association et al. v. The Attorney General of Canada*(연방법원 사건 번호 T-539-20, 2020)에서 Doob 교수가 제출한 선서 진술서(affidavit)의 표에 대한 프리셋은 석방, 수용자의 흐름, 연령에 관한 그 분석을 재현합니다(`grprr()`, `stkflw()`). 구금이 범죄를 따라 움직이는가라는 그 질문은 `xcser()`와 `stpcp()`가 두 계열에 던집니다. `rvwtim()`, `entcmp()`, `dmvar()`는 Sprott와 Doob(2021), 그리고 Sprott, Doob, Iftene(2021)의 심사, 거실 밖 시간, Independent External Decision Makers의 결정에 관한 분석을 일반 함수로 만든 것입니다.
* 프리셋은 공공 기관이 공표하는 표를 읽습니다: 온타리오주 Ministry of the Solicitor General(Offender Tracking Information System에서 나온 격리 수용과 구금 중 사망), Special Investigations Unit, Toronto Police Service, Correctional Service of Canada, Statistics Canada. 보고된 대비를 그 표의 모든 레이블링과 대조하는 점검(`relchk()`)은 Ontario Human Rights Commission이 2023년에 발표한 정정을 사례로 삼습니다.
* 결과는 다음 R 패키지들과 대조했고 속도도 이들과 비교했습니다: bacondecomp, cobalt, DasGuptR, data.table, ddml, DemoDecomp, did, DRDID, EValue, Familias, fixest, forensim, forrel, geosphere, glmnet, grf, igraph, MatchIt, mlr3, netmem, paramlink, pedtools, ranger, relSim, sna, spatstat, spdep, SuperLearner, survey, tmle, tnet, WeightIt.

시간을 내어 준 분들께도 감사드립니다. Uwe Ligges와 CRAN의 동료들, R-universe에 대해 Jeroen Ooms, rOpenSci 리뷰에서 리뷰와 도구로 이곳의 점검을 형성해 준 Mark Padgham과 Mauro Lepore, COPR에 도움을 준 Fedora 커뮤니티와 특히 그 시스템 관리자들, 요청에 답하고 검토해 준 CRAN Task Views와 배포판 패키지 모음의 관리자들, 그리고 이 작업이 패키지가 되기 전에 검토해 준 모든 분께 감사드립니다.

이 패키지가 바탕으로 삼은 문헌에 접근할 수 있게 해 준 토론토 대학교 도서관에 감사드립니다.

또한 텍스트 기반 인터페이스를 우리 대부분이 시도하는 것보다 더 밀어붙이는 Tattoy의 Thomas(Tom) Buckley-Houston, 독립 배포판을 살려 두는 T2 SDE의 René Rebe, 그리고 이 작업을 패키징하는 데 관심을 보여 준 Awesome-OS의 Frank Lemanschik에게 감사합니다. 이 생태계의 불편하고 독립적인 끝을 계속 움직이게 해 주신 것, 그리고 이 라이브러리가 그곳에 나타날 때 시작되는 대화에 감사합니다.


## 인용

> Ruhela, V. S. *crimlab: Statistical Toolkit for Criminology and Sociolegal Research.*
> R package. <https://github.com/rootcoder007/crimlab>

`citation("crimlab")`는 설치된 패키지의 연도와 버전을 붙여 이 항목을 돌려줍니다.

## 라이선스

Copyright 2026 Vansh Singh Ruhela (`rootcoder007`). GNU General Public License 버전 3 이상; `COPYING`을 참고하세요. SPDX 식별자는 `GPL-3.0-or-later`입니다.

## Python과 다른 언어

`py/`에는 역시 crimlab이라는 이름의 Python 패키지가 있습니다. `src/`에서 같은 커널을 컴파일하며, R에만 있는 네 함수 `frmdl()`, `lrmdl()`, `gaopt()`, `rfimp()`를 제외하면 같은 함수, 인수 이름, 결과를 제공합니다. 그 테스트는 모든 수치를 R 패키지와 대조합니다. 런타임 의존성은 없습니다. `pip install crimlab`으로 설치하거나, 클론한 저장소에서 `pip install ./py`로 설치하세요. 입력이 이름으로 어떻게 대응되는지와 R과의 몇 가지 차이는 `py/README.md`를 참고하세요.

각 함수의 문서는 어느 언어에서나 그 R 도움말 페이지입니다. Python의 `help(crimlab.vodtst)`(수식은 LaTeX, `.. math::`), `go doc crimlab.Vodtst`, `Fns.vodtst(json)`의 Javadoc, npm 패키지의 타입이 있는 기본 내보내기, 그리고 Rust 문서(수식은 docs.rs에서 KaTeX로 조판)가 그 표기법, 수식, 분산, 알고리즘, 가정, 참고문헌을 담고 있습니다. `crimlab help FN`은 명령줄에서 이를 출력하고, `man crimlab-fn`에는 그 모두가 담겨 있습니다.

`cli/`는 명령줄 프로그램 `crimlab`과 라이브러리 libcrimlab을 빌드합니다. libcrimlab의 유일한 진입점인 `clab_jrun()`(`cli/jrun.h`)은 패키지의 함수를 R 이름으로, 인수를 JSON 객체로 받아 실행하고, R의 점검과 메시지를 포함한 결과를 JSON으로 돌려줍니다. `bindings/` 아래의 Go, Rust, Java, JavaScript 패키지가 이를 호출하며, Python 패키지의 대부분의 함수도 마찬가지입니다. R 패키지가 내보내는 모든 함수를 담고 있되, R에만 있는 일곱 개, 즉 `frmdl()`, `lrmdl()`, `gaopt()`, `rfimp()`와 운영 프리셋의 세션 등록부(`opsreg()`, `opsdel()`, `opswr()`)는 제외합니다. 결과에 대한 `plot()`도 R에만 있으며, 다른 그래프 함수는 어느 언어에서나 그리는 데이터를 돌려줍니다. `plotsvg`는 이를 SVG로, `plotpng`는 PNG로(`scale`, `dpi`, `file`) 패키지 고유의 래스터라이저와 스트로크 글꼴로 그리며, `svgpng`는 이 그래프들의 SVG 텍스트를 PNG로 변환합니다. `crimlab -l`은 담고 있는 함수와 그 인수를 나열하고, `cli/test.tsv`에는 R 패키지가 이들에 대해 내는 값(`dev/clref.R`)이 들어 있어 모든 프런트엔드가 이를 기준으로 테스트됩니다. R이라면 냈을 경고는 결과 안에 메시지의 배열인 `warnings`로 반환됩니다. R 밖에서 행렬은 행 이름이나 열 이름 없이 행들의 배열이므로, 결과는 R이 이름 없는 행렬에 붙이는 방식대로 열 이름을 붙입니다. 그리고 R이 함수로 받는 인수(`bandx()`의 `stat`)에는 대응하는 것이 없습니다.

    crimlab orrisk --or 2 --rate 0.1 --share 0.3
    echo '{"from": ["a", "a", "b"], "to": ["b", "c", "c"]}' | crimlab ntdeg -j

결과가 무작위인 함수는 R 밖에서 `seed`를 받습니다. 그곳에는 시드를 뽑아 올 R의 난수 생성기가 없기 때문입니다.

<!-- source: README.md SHA256 4bd7302bcbdd3f507002e010dbe43d7d60b5bb97c26eb599228d1018b0031e0b -->
