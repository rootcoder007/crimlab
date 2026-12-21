# crimlab <img src="https://raw.githubusercontent.com/rootcoder007/crimlab/main/man/figures/logo.png" align="right" height="139" alt="logo lục giác của crimlab" />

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

[English](https://github.com/rootcoder007/crimlab/blob/main/README.md) · [简体中文](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_zh.md) · [繁體中文](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_zh-TW.md) · [日本語](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ja.md) · [한국어](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ko.md) · [Türkçe](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_tr.md) · [Русский](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ru.md) · **Tiếng Việt** · [ไทย](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_th.md) · [Deutsch](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_de.md) · [Español](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_es.md) · [Français](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_fr.md) · [Українська](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_uk.md) · [Polski](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_pl.md) · [Português (Brasil)](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_pt-BR.md) · [العربية](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ar.md) · [فارسی](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_fa.md) · [Bahasa Indonesia](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_id.md) · [Italiano](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_it.md)
· [Ελληνικά](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_el.md) · [മലയാളം](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ml.md) · [Roman Urdu](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ur-Latn.md) · [Română](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ro.md) · [Български](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_bg.md)

*Bản dịch này có thể chậm hơn README tiếng Anh; bản tiếng Anh là bản có giá trị chính thức.*

</div>

</div>

Các ước lượng, kiểm định và phép kiểm tra cho dữ liệu từ cơ quan cảnh sát, tòa án, nhà tù, khảo sát nạn nhân tội phạm và phòng thí nghiệm pháp y. Các phép tính chạy trong một lõi C++17 đã biên dịch với giao diện C đơn giản (`src/crimlab.h`); các hàm R kiểm tra đối số rồi gọi lõi này. Khi một đồng nhất thức hay một cận có chứng minh được máy kiểm chứng trong Lean, `proof()` cho biết tên định lý.

![crimlab trong một phút: một bảng "màn đêm" (veil of darkness), một tỷ số odds đã công bố được kiểm tra với mọi cách gán nhãn của bảng, một nghịch lý về tỷ lệ phá án, một đợt kiểm tra biến phân loại, một bảng chéo kèm khoảng cho mức độ liên hệ, độ biến động chuyển trại giam, xác suất hậu nghiệm từ một tỷ số hợp lý, điểm nóng, tự tương quan không gian, chương trình dòng lệnh và các định lý đứng sau một hàm](https://raw.githubusercontent.com/rootcoder007/crimlab/main/man/figures/demo.svg)

Có thể dùng gói này để kiểm định sự chênh lệch (disparity) trong hồ sơ dừng xe, cân nhắc chứng cứ DNA và chứng cứ dựa trên điểm số, đánh giá một chính sách hay một thử nghiệm, kiểm tra một thang điểm rủi ro, ước lượng tình trạng làm nạn nhân tội phạm từ NCVS, và mô tả bản án, sự nghiệp phạm tội, việc giam giữ và địa điểm phạm tội. `vignette("crimlab")` giới thiệu một vài họ hàm (chênh lệch, pháp y, hoạt động cảnh sát, thi hành án, mạng lưới, địa điểm, công cụ rủi ro, thiết lập sẵn (presets), sức khỏe người bản địa, đồ thị và chứng minh); các hướng dẫn khác trên trang web lần lượt trình bày từng họ.

## Dữ liệu đầu vào

Phần lớn các hàm làm việc với dữ liệu tổng hợp; số khác nhận bản ghi (mỗi dòng một người, vụ án, sự việc, giao dịch hoặc cuộc phỏng vấn):

* số đếm theo nhóm: lượt dừng, lượt khám xét, lượt sử dụng vũ lực, tội phạm được ghi nhận và được phá, cư dân, người phạm tội và nạn nhân;
* kết quả cá nhân mã hóa 0 hoặc 1, kèm nhóm hoặc quyết định cho từng người: trả tự do, tuyên án, bị kết án lại;
* tần số alen và kiểu gen tại một hoặc nhiều locus;
* tỷ số hợp lý từ các phép so sánh kiểm định có nguồn gốc đã biết;
* mạng lưới dưới dạng danh sách cạnh giữa các nhãn (ai cùng phạm tội với ai, ai chuyển gì cho ai), hoặc bảng sự việc liệt kê người phạm tội của từng sự việc;
* vị trí điểm của các sự việc, theo tọa độ phẳng hoặc kinh độ và vĩ độ (vectơ, bảng hoặc điểm sf), kèm thời gian, trọng số hoặc số đếm theo khu vực;
* điểm rủi ro kèm kết quả và nhóm, số đo dấu vết, khung thời gian của sự kiện, số liệu đã công bố, hiệu số của các cặp ghép và số đếm theo thời gian.

## Phạm vi

Mỗi hướng dẫn trình bày một họ hàm, kèm ví dụ và đồ thị; `vignette("crimlab")` là phần giới thiệu tổng quát. Dưới đây là từng hướng dẫn cùng những hàm đầu tiên mà nó trình bày.
* Chênh lệch, mốc so sánh và kiểm tra một con số đã công bố: kiểm định chênh lệch trong việc dừng xe và kết quả, và kiểm tra xem một tỷ số hay một bảng đã công bố có thực sự nói điều người ta cho là nó nói hay không (`vodtst()`, `orrisk()`, `outtst()`, `thrtst()`, `ibench()` và 6 hàm khác).
* Chứng cứ pháp y và kế toán pháp y: tỷ số hợp lý cho các phép so sánh pháp y, mức độ hiệu chuẩn của một hệ thống báo cáo chúng, các đồ thị thể hiện điều đó, và các kiểm định báo cáo tài chính và sổ cái (`gtmp()`, `lrpost()`, `cllr()`, `cllrmin()`, `lrcal()` và 55 hàm khác).
* Thống kê pháp y: các phương pháp của *Handbook of Forensic Statistics* (Banks, Kafadar, Kaye và Tackett, chủ biên, 2020, CRC), theo thứ tự các chương, như crimlab tính toán (`smlci()`, `bbxerr()`, `rndtst()`, `lrdec()`, `scrlr()` và 6 hàm khác).
* Nhận dạng của nhân chứng, độc chất học và taphonomy: hiệu quả của việc nhận dạng qua hàng người, hiệu chuẩn một phương pháp độc chất, tái phân bố sau tử vong và thời gian kể từ khi chết, và việc sử dụng rượu bia và ma túy (`lnroc()`, `lnsize()`, `txcal()`, `lodimp()`, `pmrrat()` và 10 hàm khác).
* Hoạt động cảnh sát, tội phạm do cảnh sát ghi nhận và răn đe: tỷ lệ phá án, cận phơi nhiễm, mức độ nghiêm trọng của tội phạm và việc trình báo, và cách rủi ro bị kiểm tra hay bị bắt tạo ra sự răn đe (`clrsmp()`, `expbnd()`, `misrd()`, `rtmhs()`, `crsev()` và 8 hàm khác).
* Hàng đợi, bố trí nhân lực và phân bổ tuần tra: một đường cầu cần bao nhiêu người nhận cuộc gọi, điều phối viên và cảnh sát tuần tra (`erlq()`, `erlstf()`, `erlpri()`, `ptstaf()`, `shmin()` và 2 hàm khác).
* An toàn đường bộ: phơi nhiễm, sàng lọc và trước-sau: thực thi luật giao thông và phân tích an toàn đường bộ theo *Highway Safety Manual* của AASHTO (xuất bản lần 1, 2010) (`trfx()`, `trfgr()`, `crtrt()`, `crsev()`, `nbreg()` và 3 hàm khác).
* Thi hành án, giam giữ và luồng vụ việc tại tòa: vô hiệu hóa (incapacitation), cận của tác động bản án, tồn lượng và lưu lượng trong giam giữ và trong tồn đọng của tòa án, và biệt giam đối chiếu với Quy tắc Mandela (Mandela Rules) (`incap()`, `incapr()`, `sellab()`, `losbnd()`, `sntbnd()` và 12 hàm khác).
* Độ biến động chuyển trại và độ phức tạp của cảnh báo: một người bị giam bị chuyển chỗ thường xuyên đến mức nào trong một năm, hồ sơ mang bao nhiêu cảnh báo (alerts), và hệ quả của cả hai (`plcvol()`, `alrtcx()`, `otpyr()`, `cntmix()`, `cxvol()` và 3 hàm khác).
* Mô hình hỗn hợp: hệ số chặn ngẫu nhiên cho kết quả liên tục, bên cạnh các mô hình cho số đếm và kết quả nhị phân (`hlmfit()`, `cntmix()`, `mlvlgt()`).
* Tòa án, lượng hình và tiến trình cuộc đời: thiết kế dựa trên mức khoan hồng của thẩm phán, mô hình lượng hình, đường cong tuổi-tội phạm, rủi ro tích lũy và quy trình tư pháp (`jdgiv()`, `jmono()`, `mmshr()`, `pscred()`, `gologt()` và 21 hàm khác).
* Mạng lưới đồng phạm: xây dựng mạng lưới đồng phạm và đo xem ai ở vị trí trung tâm (`coofg()`, `ntdeg()`, `ntbtw()`, `ntcls()`, `ntevc()` và 6 hàm khác).
* Hình học không gian và thống kê tâm (centrography): khoảng cách, phép chiếu, tâm, elip và phần hình học còn lại mà phân tích không gian về tội phạm bắt đầu từ đó (`hvdist()`, `cgstat()`, `cgmedn()`, `webpt()`, `sdell()` và 29 hàm khác).
* Hình học điểm và bản đồ: tọa độ viết dưới dạng WKT, và đặc tả bản đồ được vẽ thành một tệp HTML độc lập duy nhất, mở được mà hoàn toàn không cần mạng (`ptwkt()`, `svgmap()`, `lfspec()`).
* Phân tích không gian về tội phạm: điểm nóng, cụm và lặp lại gần (near repeats): điểm nóng, phân cụm, thống kê quét, kiểm định lặp lại gần và bề mặt mật độ tội phạm (`knxnr()`, `kdsurf()`, `dbscn()`, `hsper()`, `ebshr()` và 33 hàm khác).
* Phân tích không gian kiểu CrimeStat: các thủ tục trong sổ tay *CrimeStat IV* của Levine (phiên bản 4.02, National Institute of Justice), từng chương một, trên một mẫu hình sự việc mô phỏng (`cgstat()`, `gmoran()`, `nnidx()`, `fzmode()`, `nnhclu()` và 5 hàm khác).
* Địa thống kê và dịch tễ học không gian: variogram và kriging, và các mô hình tỷ lệ cấp khu vực có phụ thuộc không gian (`vgemp()`, `vgfit()`, `okrge()`, `bkrig()`, `krigcv()` và 19 hàm khác).
* Công cụ rủi ro và cảnh sát dự báo: tính công bằng của một thang điểm rủi ro giữa các nhóm, độ hiệu chuẩn của nó, và kiểm tra một quy tắc cảnh sát dự báo (`fairdf()`, `tmpaud()`, `calaud()`, `scrdsp()`, `lipaud()` và 32 hàm khác).
* Dự báo rủi ro bằng học thống kê: dự báo một kết quả nhị phân (thất bại sau khi được trả tự do) từ các biến dự báo về tiền án tiền sự bằng các thủ tục của Berk (2016) (`cartr()`, `rfcls()`, `cnftab()`, `sgbst()`, `xpimp()` và 1 hàm khác).
* Số đếm, tỷ lệ, mức tập trung và bảng đã công bố: hồi quy số đếm, tỷ lệ chuẩn hóa, bảng chéo, mức tập trung của tội phạm, tội phạm ẩn, và các bảng công bố theo khoảng (`cntreg()`, `grprr()`, `dastd()`, `sirex()`, `ctabx()` và 11 hàm khác).
* Bảng biến động, độ trôi giữa các lần công bố và bản đồ vùng: bảng so sánh năm với năm ở nhiều định dạng, kiểm định xem một lần công bố dữ liệu mới có còn giống lần trước, và kiểm tra một bản đồ vùng (`yoysmry()`, `yoywr()`, `drftks()`, `drftpsi()`, `drftchisq()` và 4 hàm khác).
* Mô tả một bảng và giữ nguyên các hạng mục của nó: hồ sơ của một data frame, bảng tần số và bảng tương quan, và các biện pháp bảo vệ trước những hạng mục âm thầm thay đổi (`profcols()`, `inlhist()`, `freqtbl()`, `cortbl()`, `topcors()` và 20 hàm khác).
* Bộ học, thiết lập sẵn và dữ liệu lớn hơn bộ nhớ: hồi quy có phạt và rừng ngẫu nhiên được viết trong gói, kiểm tra trước khi khớp mô hình, và tóm tắt dữ liệu đọc trong một lượt (`enpath()`, `lgtreg()`, `rfor()`, `suplrn()`, `cartr()` và 31 hàm khác).
* Ước lượng nhân quả và hồi quy gián đoạn: double machine learning, cân bằng, độ nhạy của một ước lượng trước những gì không được đo, và hồi quy gián đoạn (`dmlx()`, `ulcate()`, `cbatt()`, `smdbal()`, `evlx()` và 22 hàm khác).
* Thực nghiệm và đánh giá chính sách: ngẫu nhiên hóa, lực kiểm định, kiểm định bác bỏ, sai biệt kép, nghiên cứu sự kiện và đối chứng tổng hợp (`rndalc()`, `blkprm()`, `pwranv()`, `pwrsim()`, `falsctl()` và 16 hàm khác).
* Sự kiện theo thời gian: lây lan, xu hướng và hoạt động nghiệp vụ: quá trình tự kích thích, xu hướng, điểm thay đổi, phân tích sống còn, dự báo và các phương pháp khác cho sự kiện theo thời gian (`hwkfit()`, `hwkres()`, `hwksim()`, `trndrr()`, `stpcp()` và 29 hàm khác).
* Bảng từ bên ngoài: mười một cột của một bảng crimedata được đọc vào dạng riêng của gói, cột nào thiếu sẽ được nêu tên trong thông báo lỗi (`crimesch()`, `clncolnms()`).
* Khảo sát và thống kê tóm tắt: ước lượng khảo sát theo thiết kế của nó, và các thống kê tóm tắt mà phần còn lại của gói dựa vào (`svymx()`, `svypci()`, `svyqual()`, `rscchi()`, `strsmp()` và 21 hàm khác).
* Sức khỏe và phúc lợi của người bản địa: các bảng về sức khỏe và phúc lợi của First Nations, Inuit và Métis (`sctidy()`, `scests()`, `qltyrcd()`, `limfrom()`, `indgap()` và 21 hàm khác).
* Ô nhiễm không khí và dấu chân của một phép tính: sự phát tán của một chất ô nhiễm, gánh nặng sức khỏe quy cho nó, và chi phí năng lượng và carbon của việc chạy một phân tích (`plmfld()`, `attrfrac()`, `mortdisp()`, `polbrdn()`, `polbrdarea()` và 6 hàm khác).
* Phơi nhiễm môi trường và tội phạm: các thiết kế ước lượng tác động của một phơi nhiễm môi trường lên tội phạm (`ppmlfe()`, `ivfe()`, `ppmlcf()`, `expgmm()`, `windiv()` và 19 hàm khác).
* Tội phạm môi trường, dữ liệu bảng và tìm kiếm cứu nạn: các mô hình dữ liệu bảng và kiểm định dùng cho tội phạm môi trường, và lý thuyết tìm kiếm đằng sau một kế hoạch tìm kiếm cứu nạn (`lmdix()`, `fepnl()`, `pcdtst()`, `gmmpnl()`, `wsctst()` và 3 hàm khác).
* Lập thang đo và điểm lý tưởng: điểm đồng thuận và các phương pháp lập thang đo đặt cử tri, thẩm phán hay câu hỏi lên một đường thẳng hoặc một mặt phẳng (`votagr()`, `amscal()`, `bbscal()`, `optcls()`, `ordocl()` và 58 hàm khác).
* Lập thang đa chiều và độ bất định của nó: lập thang cổ điển, metric và thứ bậc, so sánh Procrustes, khác biệt cá nhân và độ bất định bằng bootstrap (`procrs()`, `indscl()`, `scboot()`).
* Báo cáo giám sát cảnh sát và dữ liệu mở: đọc văn bản của các báo cáo giám sát cảnh sát thành các trường, và tải bảng từ dịch vụ dữ liệu mở của dự án (`ovrtxt()`, `ovrdte()`, `ovrsch()`, `ovrpar()`, `ovrsoc()` và 8 hàm khác).
* Dấu giày, hình ảnh và so sánh giọng nói: so sánh dấu giày và hình ảnh, và tỷ số hợp lý của so sánh giọng nói pháp y (`pngrd()`, `svgpng()`, `pnmrd()`, `shprep()`, `thrbin()` và 11 hàm khác).
* Hoạt động cảnh sát, giao thông và mô hình tai nạn: dữ liệu hoạt động và giao thông của một cơ quan cảnh sát, sàng lọc an toàn đường bộ và các mô hình về số vụ và mức độ nghiêm trọng của tai nạn (`erlq()`, `erlcmp()`, `erlcyc()`, `erlinf()`, `erlrel()` và 46 hàm khác).
* Hàm hỗ trợ vẽ đồ thị, chứng minh và phần còn lại: các hàm hỗ trợ vẽ đồ thị dùng chung trong gói, các định lý đứng sau một hàm, và những hàm không thuộc hướng dẫn nào khác (`plotevgrid()`, `plotcoh()`, `proof()`, `updchk()`, `hwpwr()`).

## Thuật toán

Mọi phương pháp ở đây đều đã được công bố và được trích dẫn trên trang trợ giúp của nó. Điều gói bổ sung là một bản cài đặt cẩn thận cho từng phương pháp: đối số được kiểm tra trong R và kiểm tra lại trong các nhân đã biên dịch, những đại lượng bị tràn số hoặc triệt tiêu trong công thức hiển nhiên được tính ở dạng ổn định, và phần lớn các hàm dựa trên các đồng nhất thức hoặc cận đã được chứng minh trong Lean, mà `proof()` cho biết tên.

## Tốc độ

`dev/bench.R` đo thời gian của mỗi hàm so với mọi gói khác tìm được có tính cùng một đại lượng, trên các đầu vào cố định sinh bằng seed và ở các kích thước gặp trong thực tế, sau khi kiểm tra rằng hai bên cho cùng giá trị; `dev/bench-net.R` làm tương tự cho các hàm mạng lưới. Kết quả tìm kiếm các gói đó, cùng lý do mỗi ứng viên có hay không tính cùng đại lượng, nằm trong [inst/bench/counterparts.csv](https://github.com/rootcoder007/crimlab/blob/main/inst/bench/counterparts.csv) (do `dev/cpart.R` ghi). Khi không gói nào tính một đại lượng, hàm được đo thời gian so với rmorie hoặc một bản cài đặt base R của công thức. Các bảng, kèm thông tin máy, tải của máy trong mỗi lần chạy và độ phân tán qua ba lần chạy, là [inst/bench/bench.md](https://github.com/rootcoder007/crimlab/blob/main/inst/bench/bench.md) (và `bench.csv`) và `inst/bench/net.csv`. Các danh sách dưới đây do cùng những script đó ghi ra từ các bảng này. Các hàm không gian và các bộ học có bảng tốc độ riêng, `inst/bench/sp.csv` (`dev/bench-sp.R`) và `inst/bench/dml.csv`; cả ba đặt tên cột giống nhau.

Nhanh hơn ít nhất một phần mười so với mọi gói khác tìm được có tính cùng đại lượng, ở mọi kích thước được đo: `gtmp()`, `mixlr()`, `cllr()`, `cllrmin()`, `eceplt()`, `clrsmp()`.

Không nhanh hơn một gói khác ở một kích thước được đo nào đó: `kinidx()`, `patidx()`, `lrcal()`.

Không tìm được gói nào khác tính cùng đại lượng, nên không có khẳng định tốc độ so với các gói khác: `vodtst()`, `orrisk()`, `outtst()`, `dspbm()`, `dyadrt()`, `expbnd()`, `misrd()`, `rtmhs()`, `incap()`, `incapr()`, `sellab()`, `losbnd()`, `sntbnd()`, `hzdsel()`, `lrpost()`, `dbsrch()`, `tipplt()`, `proof()`. Trong số này, so với rmorie: nhanh hơn ở mọi kích thước được đo: `vodtst()`, `orrisk()`, `outtst()`, `dspbm()`, `dyadrt()`, `expbnd()`, `misrd()`, `rtmhs()`, `incapr()`, `sellab()`, `losbnd()`, `sntbnd()`, `hzdsel()`; không nhanh hơn ở một kích thước nào đó: `incap()`. So với một bản cài đặt base R của công thức: nhanh hơn ở mọi kích thước được đo: `dbsrch()`, `proof()`; không nhanh hơn ở một kích thước nào đó: `lrpost()`, `tipplt()`.

Mạng lưới, so với igraph, sna, tnet và netmem: nhanh hơn ít nhất một phần mười so với mọi gói tính cùng độ đo, ở mọi kích thước được đo, khi chỉ tính thời gian tính độ đo trên một đồ thị mà gói kia đã dựng sẵn: `ntcls()`, `ntevc()`, `ntcmp()`, `ntlvn()`, `ntmod()`, `ntbrk()`, `coofg()`. Không nhanh hơn ở một kích thước nào đó theo cách tính này: `ntdeg()`, `ntbtw()`, `ntcore()`; trong số này, nếu tính cả việc dựng đồ thị của gói kia từ cùng các nhãn (thời gian của crimlab có bao gồm bước này), nhanh hơn ở mọi kích thước: `ntcore()`. Không tìm được gói nào khác: `ntchg()`.

## Vòng đời

Thử nghiệm (Experimental): tên hàm, đối số và kết quả có thể thay đổi trước phiên bản 1.0. `NEWS.md` ghi lại mọi thay đổi.

## Cài đặt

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

Để cập nhật lệnh về sau, hãy chạy `crimlab update`: lệnh này nâng cấp bản cài bằng Homebrew qua brew, cho biết trình quản lý gói sở hữu bất kỳ bản cài đóng gói nào khác, và thay bản do các script cài đặt tạo ra bằng bản phát hành mới nhất, được kiểm tra với tệp `SHA256SUMS` đã ký. Khi không truy cập được GitHub, các tệp phát hành cũng được cung cấp tại `https://crimlab.dev/rel` (bản sao hằng ngày của bản phát hành mới nhất); `CRIMLAB_BASE=https://crimlab.dev/rel` trỏ các script cài đặt tới đó.

Java (Maven Central): `io.github.rootcoder007:crimlab`. Debian, Ubuntu và openSUSE: [các kho của openSUSE Build Service](https://build.opensuse.org/package/show/home:rootcoder007/crimlab) (lệnh có trên `crimlab.dev`).

Gói R cần một trình biên dịch C++17 và không cần gói R nào ngoài những gói đi kèm R.

Chương trình C và C++ liên kết trực tiếp với cùng các nhân — xem [Dùng từ C và C++](#using-it-from-c-and-c) bên dưới.

<a id="using-it-from-c-and-c"></a>

## Dùng từ C và C++

R là một giao diện phía trước của các nhân, không phải điều kiện để dùng chúng. Mọi thống kê đều là một hàm C đơn giản trong `src/crimlab.h` — không có ngoại lệ nào vượt qua ranh giới, không có bộ nhớ nào được cấp phát thay bạn, và không thành phần nào trong đó biết đến R. Chương trình dòng lệnh và gói R đều gọi cùng các hàm.

Hai cách sử dụng:

```bash
# CMake
find_package(crimlab REQUIRED)
target_link_libraries(app PRIVATE crimlab::crimlab)
```

```sh
# pkg-config
cc $(pkg-config --cflags crimlab) app.c $(pkg-config --libs crimlab) -o app
```

Cả hai đều cần thư viện được biên dịch và cài đặt một lần:

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
sudo cmake --install build            # lib, header, .pc and CMake config
```

`make -C cli install` làm cùng việc đó mà không cần CMake và là cách các gói của bản phân phối sử dụng. Cả hai đều cài `crimlab.h` vào `include/crimlab/`, nên dòng include là `#include <crimlab.h>`.

Một chương trình hoàn chỉnh, đã kiểm tra với thư viện được cài:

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

Ba đặc tính của giao diện, tất cả đều được nêu trong tệp header và được kiểm tra bởi bài kiểm thử trong `tests/`:

- **Mã trả về, không phải ngoại lệ.** `CLAB_OK` và `CLAB_EARG`, `CLAB_EDOM`, `CLAB_EINTR`, `CLAB_ENOMEM`; `clab_strerror(code)` cho ra mô tả bằng chữ. Một đối số sai là một giá trị bạn kiểm tra, không bao giờ là longjmp hay throw.
- **Bên gọi sở hữu mọi mảng.** Đầu vào là các con trỏ bạn truyền vào, đầu ra là các con trỏ bạn cấp phát. Thư viện không cấp phát thứ gì mà bạn phải giải phóng.
- **Ngắt là việc của bạn.** `clab_onintr(f, ev)` nhận một vị từ mà các vòng lặp dài thăm dò; đó là cách Ctrl-C của R tới được một nhân lấy mẫu lại (resampling). Chương trình chủ viết bằng C hoặc C++ truyền vị từ của riêng mình, hoặc NULL để không bao giờ dừng.

`clab_jrun(name, json)` là điểm vào còn lại: toàn bộ giao diện dòng lệnh trong một lời gọi, được khai báo trong `jrun.h` ngay bên cạnh, trả về câu trả lời dạng JSON. Hãy dùng nó khi bạn muốn cách xử lý đối số và các thiết lập sẵn của `crimlab`; dùng các hàm `clab_*` khi bạn muốn các con số.

## Ví dụ

### Chênh lệch trong hoạt động cảnh sát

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

### Tỷ lệ phá án

```r
# both offence types clear better in B, yet B's aggregate rate is lower
clrsmp(clra = c(minor = 90, serious = 20), reca = c(minor = 100, serious = 50),
       clrb = c(minor = 19, serious = 60), recb = c(minor = 20, serious = 140))
```

### Thi hành án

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

### Thống kê trùng khớp DNA

```r
# match probability with the Balding-Nichols correction
gtmp(p = c(D3 = 0.1, vWA = 0.2), q = c(0.3, NA), hom = c(FALSE, TRUE),
     theta = 0.03)

# a likelihood ratio needs a prior before it is a probability
lrpost(lr = 1e6, prior = 1 / 5e6)

# a match found by searching a database
dbsrch(mp = 1e-9, n = 5e6, pop = 3e7)
```

### Quan hệ huyết thống, quan hệ cha con và mẫu hỗn hợp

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

### Hiệu quả của tỷ số hợp lý

```r
same <- c(50, 200, 8, 0.5)
diff <- c(0.01, 0.2, 1.5, 0.001)
cllr(same, diff)
cllrmin(same, diff)
lrcal(same, diff)
tipplt(same, diff)
eceplt(same, diff)
```

### Mạng lưới đồng phạm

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

### Đầu vào không gian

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

Các hàm phẳng giả định tọa độ Descartes theo một đơn vị độ dài và trả về độ dài theo đơn vị đó; các hàm có đối số `lonlat` tự chiếu kinh độ và vĩ độ sang mét (phép chiếu đồng diện tích quanh tâm của các điểm) và trả về tâm theo độ; các hàm nhận hình chữ nhật nghiên cứu (`win`) chỉ nhận tọa độ phẳng. Tất cả đều là hai chiều.

### Điểm nóng, không-thời gian và hành trình phạm tội (journey to crime)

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

### Trọng số không gian và tự tương quan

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

### Lặp lại gần, điểm nóng, quét và hồi quy không gian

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

### Công cụ rủi ro, dấu vết, thời gian và sàng lọc dữ liệu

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

### Kiểm tra công cụ rủi ro và cảnh sát dự báo

```r
d <- fairsim(4000, nareas = 24, bias = 0.5, seed = 1)  # a known disparity
fairdf(d$det, d$group, base = "A")$tab[, c("group", "dp", "di", "dilo", "dihi")]
calaud(d$area, d$risk, d$det, d$group, nperm = 499, seed = 1)$groups
scrdsp(d$risk, d$group)$anova
nsbnd(c(a = 0.35, b = 0.55), a = 0.1, b = 0.2)$pairs   # ordered under noise?
impfpr(p = c(a = 0.3, b = 0.5), ppv = 0.6, fnr = 0.25)  # Chouldechova
oaxbd(d$risk, d$truth, d$group, ref = "A")$dec
```

### Kiểm tra báo cáo và đầu vào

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

### Chứng minh

```r
proof("vodtst")
```

## Kiểm tra các chứng minh

Các tệp Lean 4 nằm trong `inst/lean` (được cài vào `system.file("lean", package = "crimlab")`). Khi đã cài [elan](https://github.com/leanprover/elan):

```sh
cd inst/lean
lake exe cache get   # prebuilt Mathlib, about 5 GB
lake build
```

Một lần build không có lỗi và không có `sorry` chính là phép kiểm tra.

## Lời cảm ơn

crimlab đứng trên vai những nhà nghiên cứu đã khai phá lĩnh vực này từ rất lâu trước đó. Các phương pháp là của họ, mỗi trang trợ giúp đều nêu nguồn, và ở những nơi công trình ấy định hình gói vượt quá những gì một trích dẫn có thể chuyển tải, chúng được nêu tên dưới đây.

* Các ước lượng về sức khỏe tinh thần của người bản địa theo các khung lý thuyết của Giáo sư Suzanne Stewart (Yellowknives Dene First Nation) và Giáo sư Angela Mashford-Pringle (Timiskaming First Nation), thuộc Waakebiness-Bryce Institute for Indigenous Health của Dalla Lana School of Public Health, Đại học Toronto. Mọi sai sót khi chuyển các khung lý thuyết của họ thành ước lượng là của gói, không phải của họ.
* Các hàm đánh giá chính sách và đồ thị của chúng (nghiên cứu sự kiện, áp dụng so le, bảng Goodman-Bacon, kết quả theo nhóm thuần tập, kiểm tra loại-bỏ-từng-cái (leave-one-out) và hoán vị) theo các thiết kế trong nghiên cứu của Giáo sư Ángela Zorro Medina về cải cách tố tụng hình sự (Zorro Medina 2020; Acosta, Mejia và Zorro Medina 2023).
* `gologt()` khớp các mô hình logit thứ bậc có hệ số góc có thể khác nhau theo ngưỡng, dạng tích lũy hoặc dạng hạng mục liền kề. `acatlg()` và `bayord()` (và `gologt(fam = "acat")`) khớp dạng hạng mục liền kề, bằng hợp lý cực đại và bằng các lần rút từ phân phối hậu nghiệm; đây là dạng mà xác suất dự báo tái tạo đúng những xác suất O'Connell và Laniyonu (2025) công bố cho các mức đánh giá rủi ro trong các nhà tù liên bang của Canada. Các kiểm định phụ thuộc không gian trong phần dư theo khu vực (`gmoran()`, `lmspd()`) theo cách Giáo sư Ayobami Laniyonu (2018) đã sử dụng chỉ số I của Moran và kiểm định nhân tử Lagrange.
* Các thước đo tồn lượng và lưu lượng của một quần thể bị giam giữ (`stkflw()`: số người bị giam trung bình mỗi ngày, thời gian lưu trú trung bình và đồng nhất thức liên kết chúng) là của cuốn *A Manual of Statistical Sampling Methods for Corrections Planners* của Lakner (1976).
* `mndla()` đọc các trường hợp biệt giam đối chiếu với Quy tắc Mandela (Mandela Rules). Khi số giờ ở ngoài buồng giam được ghi lại, hàm cung cấp định nghĩa tác nghiệp mà Giáo sư Jane B. Sprott và Giáo sư danh dự Anthony N. Doob đã áp dụng cho thời gian lưu trú trong các Structured Intervention Units của Canada ([Sprott và Doob 2021](https://www.crimsl.utoronto.ca/sites/www.crimsl.utoronto.ca/files/TortureSolitarySIUsSprottDoob23Feb2021_0.pdf)); cách đọc các bảng biệt giam của Ontario, vốn công bố thời lượng và cảnh báo, là của riêng gói. Các báo cáo của họ, và công việc của Structured Intervention Unit Implementation Advisory Panel do Giáo sư Doob làm chủ tịch, đã định hướng các phân tích bảng của Ontario ở đây. Các thiết lập sẵn dựa trên các bảng trong bản khai có tuyên thệ (affidavit) của Giáo sư Doob trong vụ *Canadian Civil Liberties Association et al. v. The Attorney General of Canada* (Tòa án Liên bang, hồ sơ T-539-20, 2020) tái hiện các phân tích của ông về việc trả tự do, dòng chảy tù nhân và độ tuổi (`grprr()`, `stkflw()`); câu hỏi của ông, liệu việc giam giữ có đi theo tội phạm hay không, được `xcser()` và `stpcp()` đặt ra cho hai chuỗi số liệu. `rvwtim()`, `entcmp()` và `dmvar()` biến các phân tích trong Sprott và Doob (2021) và trong Sprott, Doob và Iftene (2021) về việc xem xét lại, số giờ ngoài buồng giam và quyết định của Independent External Decision Makers thành các hàm tổng quát.
* Các thiết lập sẵn đọc các bảng do cơ quan công quyền công bố: Ministry of the Solicitor General của Ontario (biệt giam và tử vong khi bị giam giữ, từ Offender Tracking Information System), Special Investigations Unit, Toronto Police Service, Correctional Service of Canada và Statistics Canada. Phép kiểm tra một tương phản đã công bố với mọi cách gán nhãn của bảng (`relchk()`) lấy trường hợp từ bản đính chính mà Ontario Human Rights Commission công bố năm 2023.
* Kết quả đã được kiểm tra với các gói R sau, và tốc độ được so sánh với chúng: bacondecomp, cobalt, DasGuptR, data.table, ddml, DemoDecomp, did, DRDID, EValue, Familias, fixest, forensim, forrel, geosphere, glmnet, grf, igraph, MatchIt, mlr3, netmem, paramlink, pedtools, ranger, relSim, sna, spatstat, spdep, SuperLearner, survey, tmle, tnet và WeightIt.

Xin cảm ơn cả những người đã dành thời gian: Uwe Ligges và các đồng nghiệp tại CRAN; Jeroen Ooms, vì R-universe; Mark Padgham và Mauro Lepore, trong quá trình bình duyệt của rOpenSci, những người mà các bài bình duyệt và công cụ đã định hình các phép kiểm tra ở đây; cộng đồng Fedora, đặc biệt là các quản trị viên hệ thống, vì sự giúp đỡ với COPR; những người duy trì CRAN Task Views và các bộ sưu tập gói của các bản phân phối đã trả lời và xem xét các yêu cầu; và tất cả những ai đã xem xét công trình này trước khi nó trở thành một gói.

Cảm ơn Thư viện Đại học Toronto đã cho phép truy cập tài liệu mà gói này dựa vào.

Và xin cảm ơn Thomas (Tom) Buckley-Houston, người có Tattoy đẩy giao diện văn bản xa hơn mức hầu hết chúng ta dám thử; René Rebe, người có T2 SDE giữ một bản phân phối độc lập còn sống; và Frank Lemanschik, người có Awesome-OS đã quan tâm đến việc đóng gói công trình này: vì đã giữ cho phần cuối độc lập và khó nhằn của hệ sinh thái này tiếp tục chạy, và vì những cuộc trò chuyện nảy ra khi thư viện xuất hiện ở đó.


## Trích dẫn

> Ruhela, V. S. *crimlab: Statistical Toolkit for Criminology and Sociolegal Research.*
> R package. <https://github.com/rootcoder007/crimlab>

`citation("crimlab")` trả về mục này kèm năm và phiên bản của gói đã cài.

## Giấy phép

Copyright 2026 Vansh Singh Ruhela (`rootcoder007`). GNU General Public License, phiên bản 3 hoặc mới hơn; xem `COPYING`. Định danh SPDX là `GPL-3.0-or-later`.

## Python và các ngôn ngữ khác

`py/` chứa một gói Python, cũng tên là crimlab, biên dịch cùng các nhân từ `src/` và cung cấp cùng các hàm, tên đối số và kết quả, trừ bốn hàm chỉ có trong R: `frmdl()`, `lrmdl()`, `gaopt()` và `rfimp()`. Các bài kiểm thử của nó đối chiếu mọi con số với gói R. Gói không có phụ thuộc lúc chạy. Cài bằng `pip install crimlab`, hoặc từ một bản clone bằng `pip install ./py`; xem `py/README.md` về cách đầu vào được ghép theo tên và một vài khác biệt so với R.

Tài liệu của mỗi hàm trong mọi ngôn ngữ chính là trang trợ giúp R của nó: `help(crimlab.vodtst)` trong Python (công thức bằng LaTeX, `.. math::`), `go doc crimlab.Vodtst`, Javadoc của `Fns.vodtst(json)`, bản xuất mặc định có kiểu của gói npm và tài liệu Rust (công thức được KaTeX trình bày trên docs.rs) đều mang ký hiệu, công thức, phương sai, thuật toán, giả định và tài liệu tham khảo của nó; `crimlab help FN` in chúng ra cho dòng lệnh, và `man crimlab-fn` chứa tất cả.

`cli/` biên dịch chương trình dòng lệnh `crimlab` và thư viện libcrimlab, mà điểm vào duy nhất `clab_jrun()` (`cli/jrun.h`) chạy một hàm của gói theo tên R của nó với các đối số dưới dạng một đối tượng JSON và trả về kết quả dưới dạng JSON, kèm các phép kiểm tra và thông báo của R. Các gói Go, Rust, Java và JavaScript trong `bindings/` gọi nó, và phần lớn các hàm của gói Python cũng vậy. Nó chứa mọi hàm được xuất của gói R trừ bảy hàm chỉ có trong R: `frmdl()`, `lrmdl()`, `gaopt()`, `rfimp()` và sổ đăng ký phiên của các thiết lập sẵn nghiệp vụ (`opsreg()`, `opsdel()`, `opswr()`). `plot()` của một kết quả cũng chỉ có trong R; các hàm vẽ đồ thị khác trả về dữ liệu mà chúng vẽ trong mọi ngôn ngữ. `plotsvg` vẽ chúng thành SVG và `plotpng` thành PNG (`scale`, `dpi`, `file`), bằng bộ raster hóa và phông nét riêng của gói; `svgpng` chuyển văn bản SVG của các đồ thị này thành PNG. `crimlab -l` liệt kê các hàm mà nó chứa và đối số của chúng, và `cli/test.tsv` chứa các giá trị mà gói R cho ra với chúng (`dev/clref.R`), là chuẩn để kiểm thử mọi giao diện phía trước. Một cảnh báo mà R sẽ đưa ra được trả về trong kết quả dưới dạng `warnings`, một mảng các thông báo. Ngoài R, ma trận là một mảng các hàng của nó, không có tên hàng hay tên cột, nên kết quả đặt tên cột như R làm với một ma trận không tên; và một đối số mà R nhận dưới dạng hàm (`stat` của `bandx()`) không có tương đương.

    crimlab orrisk --or 2 --rate 0.1 --share 0.3
    echo '{"from": ["a", "a", "b"], "to": ["b", "c", "c"]}' | crimlab ntdeg -j

Một hàm có kết quả ngẫu nhiên nhận `seed` bên ngoài R, nơi không có bộ sinh số của R để lấy giá trị đó.

<!-- source: README.md SHA256 4bd7302bcbdd3f507002e010dbe43d7d60b5bb97c26eb599228d1018b0031e0b -->
