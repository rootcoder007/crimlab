# crimlab <img src="https://raw.githubusercontent.com/rootcoder007/crimlab/main/man/figures/logo.png" align="right" height="139" alt="โลโก้หกเหลี่ยมของ crimlab" />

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

[English](https://github.com/rootcoder007/crimlab/blob/main/README.md) · [简体中文](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_zh.md) · [繁體中文](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_zh-TW.md) · [日本語](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ja.md) · [한국어](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ko.md) · [Türkçe](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_tr.md) · [Русский](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ru.md) · [Tiếng Việt](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_vi.md) · **ไทย** · [Deutsch](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_de.md) · [Español](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_es.md) · [Français](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_fr.md) · [Українська](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_uk.md) · [Polski](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_pl.md) · [Português (Brasil)](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_pt-BR.md) · [العربية](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ar.md) · [فارسی](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_fa.md) · [Bahasa Indonesia](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_id.md) · [Italiano](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_it.md)
· [Ελληνικά](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_el.md) · [മലയാളം](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ml.md) · [Roman Urdu](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ur-Latn.md) · [Română](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ro.md) · [Български](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_bg.md)

*คำแปลนี้อาจล้าหลัง README ภาษาอังกฤษ ฉบับภาษาอังกฤษเป็นฉบับที่ถือเป็นหลัก*

</div>

</div>

ตัวประมาณค่า การทดสอบ และการตรวจสอบสำหรับข้อมูลจากหน่วยงานตำรวจ ศาล เรือนจำ การสำรวจการตกเป็นเหยื่ออาชญากรรม และห้องปฏิบัติการนิติวิทยาศาสตร์ การคำนวณทำงานในแกนหลัก C++17 ที่คอมไพล์แล้วซึ่งมีอินเทอร์เฟซ C แบบเรียบง่าย (`src/crimlab.h`) ฟังก์ชัน R ตรวจสอบอาร์กิวเมนต์ของตนแล้วจึงเรียกแกนหลักนี้ เมื่อเอกลักษณ์หรือขอบเขตใดมีบทพิสูจน์ที่ตรวจสอบด้วยเครื่องใน Lean แล้ว `proof()` จะระบุชื่อทฤษฎีบทนั้น

![crimlab ในหนึ่งนาที: ตาราง "ม่านแห่งความมืด" (veil of darkness) อัตราส่วนออดส์ที่เผยแพร่แล้วซึ่งตรวจสอบกับการกำหนดป้ายทุกแบบของตาราง ปฏิทรรศน์ของอัตราการคลี่คลายคดี การตรวจสอบตัวแปรเชิงกลุ่ม ตารางไขว้พร้อมช่วงของความสัมพันธ์ ความผันผวนของการย้ายที่คุมขัง ความน่าจะเป็นภายหลังจากอัตราส่วนภาวะน่าจะเป็น จุดร้อน สหสัมพันธ์เชิงพื้นที่ โปรแกรมบรรทัดคำสั่ง และทฤษฎีบทที่อยู่เบื้องหลังฟังก์ชัน](https://raw.githubusercontent.com/rootcoder007/crimlab/main/man/figures/demo.svg)

ใช้ทดสอบบันทึกการเรียกตรวจว่ามีความเหลื่อมล้ำ (disparity) หรือไม่ ชั่งน้ำหนักพยานหลักฐาน DNA และพยานหลักฐานที่อิงคะแนน ประเมินนโยบายหรือการทดลอง ตรวจสอบคะแนนความเสี่ยง ประมาณการตกเป็นเหยื่ออาชญากรรมจาก NCVS และพรรณนาโทษที่ลงโทษ เส้นทางอาชญากรรม การคุมขัง และสถานที่เกิดอาชญากรรม `vignette("crimlab")` พาไล่ดูกลุ่มฟังก์ชันบางกลุ่ม (ความเหลื่อมล้ำ นิติวิทยาศาสตร์ งานตำรวจ ราชทัณฑ์ เครือข่าย สถานที่ เครื่องมือประเมินความเสี่ยง ค่าตั้งล่วงหน้า (presets) สุขภาพของชนพื้นเมือง กราฟ และบทพิสูจน์) ส่วนคู่มืออื่น ๆ บนเว็บไซต์จะกล่าวถึงแต่ละกลุ่มตามลำดับ

## ข้อมูลนำเข้า

ฟังก์ชันส่วนใหญ่ทำงานกับข้อมูลสรุป ส่วนฟังก์ชันอื่นรับข้อมูลรายระเบียน (หนึ่งแถวต่อหนึ่งบุคคล คดี เหตุการณ์ ธุรกรรม หรือการสัมภาษณ์):

* จำนวนนับแยกตามกลุ่ม: การเรียกตรวจ การค้น การใช้กำลัง ความผิดที่บันทึกและที่คลี่คลายได้ ผู้อยู่อาศัย ผู้กระทำผิด และผู้เสียหาย
* ผลลัพธ์รายบุคคลที่เข้ารหัสเป็น 0 หรือ 1 พร้อมกลุ่มหรือคำตัดสินของแต่ละคน: การปล่อยตัว การลงโทษ การถูกพิพากษาว่ากระทำผิดซ้ำ
* ความถี่อัลลีลและจีโนไทป์ที่หนึ่งตำแหน่งยีนหรือมากกว่า
* อัตราส่วนภาวะน่าจะเป็นจากการเปรียบเทียบเพื่อตรวจสอบความถูกต้องที่ทราบแหล่งที่มา
* เครือข่ายในรูปรายการเส้นเชื่อมระหว่างป้ายชื่อ (ใครกระทำผิดร่วมกับใคร ใครส่งอะไรให้ใคร) หรือตารางเหตุการณ์ที่ระบุผู้กระทำผิดของแต่ละเหตุการณ์
* ตำแหน่งจุดของเหตุการณ์ แบบพิกัดระนาบหรือลองจิจูดและละติจูด (เวกเตอร์ ตาราง หรือจุด sf) พร้อมเวลา น้ำหนัก หรือจำนวนนับแยกตามพื้นที่
* คะแนนความเสี่ยงพร้อมผลลัพธ์และกลุ่ม ค่าวัดของวัตถุพยานร่องรอย ช่วงเวลาของเหตุการณ์ ตัวเลขที่เผยแพร่ ผลต่างของคู่ที่จับคู่กัน และจำนวนนับตามเวลา

## ขอบเขต

คู่มือแต่ละฉบับกล่าวถึงกลุ่มฟังก์ชันหนึ่งกลุ่ม พร้อมตัวอย่างและกราฟ `vignette("crimlab")` คือการพาชมภาพรวม ด้านล่างนี้คือคู่มือแต่ละฉบับพร้อมฟังก์ชันแรก ๆ ที่แสดงไว้
* ความเหลื่อมล้ำ เกณฑ์เปรียบเทียบ และการตรวจสอบตัวเลขที่เผยแพร่: การทดสอบความเหลื่อมล้ำในการเรียกตรวจและผลลัพธ์ และการตรวจสอบว่าอัตราส่วนหรือตารางที่เผยแพร่บอกสิ่งที่ผู้คนเข้าใจว่ามันบอกจริงหรือไม่ (`vodtst()`, `orrisk()`, `outtst()`, `thrtst()`, `ibench()` และอีก 6 ฟังก์ชัน)
* พยานหลักฐานทางนิติวิทยาศาสตร์และนิติบัญชี: อัตราส่วนภาวะน่าจะเป็นสำหรับการเปรียบเทียบทางนิติวิทยาศาสตร์ ระบบที่รายงานค่าเหล่านี้ได้รับการปรับเทียบดีเพียงใด กราฟที่แสดงเรื่องนี้ และการทดสอบงบการเงินและบัญชีแยกประเภท (`gtmp()`, `lrpost()`, `cllr()`, `cllrmin()`, `lrcal()` และอีก 55 ฟังก์ชัน)
* สถิตินิติวิทยาศาสตร์: วิธีการใน *Handbook of Forensic Statistics* (Banks, Kafadar, Kaye และ Tackett บรรณาธิการ, 2020, CRC) ตามลำดับบท ในแบบที่ crimlab คำนวณ (`smlci()`, `bbxerr()`, `rndtst()`, `lrdec()`, `scrlr()` และอีก 6 ฟังก์ชัน)
* การชี้ตัวโดยประจักษ์พยาน พิษวิทยา และ taphonomy: สมรรถนะของการชี้ตัวผู้ต้องสงสัย การปรับเทียบวิธีทางพิษวิทยา การกระจายตัวใหม่หลังการตายและระยะเวลานับจากการตาย และการใช้แอลกอฮอล์และยาเสพติด (`lnroc()`, `lnsize()`, `txcal()`, `lodimp()`, `pmrrat()` และอีก 10 ฟังก์ชัน)
* งานตำรวจ อาชญากรรมที่ตำรวจบันทึก และการยับยั้ง: อัตราการคลี่คลายคดี ขอบเขตของการสัมผัส ความรุนแรงของอาชญากรรมและการแจ้งความ และความเสี่ยงต่อการถูกตรวจหรือถูกจับก่อให้เกิดการยับยั้งอย่างไร (`clrsmp()`, `expbnd()`, `misrd()`, `rtmhs()`, `crsev()` และอีก 8 ฟังก์ชัน)
* แถวคอย การจัดกำลังคน และการจัดสรรสายตรวจ: เส้นอุปสงค์หนึ่งเส้นต้องการเจ้าหน้าที่รับแจ้งเหตุ เจ้าหน้าที่สั่งการ และตำรวจสายตรวจกี่คน (`erlq()`, `erlstf()`, `erlpri()`, `ptstaf()`, `shmin()` และอีก 2 ฟังก์ชัน)
* ความปลอดภัยทางถนน: การสัมผัส การคัดกรอง และก่อน-หลัง: การบังคับใช้กฎจราจรและการวิเคราะห์ความปลอดภัยทางถนนตาม *Highway Safety Manual* ของ AASHTO (พิมพ์ครั้งที่ 1, 2010) (`trfx()`, `trfgr()`, `crtrt()`, `crsev()`, `nbreg()` และอีก 3 ฟังก์ชัน)
* ราชทัณฑ์ การคุมขัง และการไหลของคดีในศาล: การตัดโอกาสกระทำผิด (incapacitation) ขอบเขตของผลของโทษ ปริมาณคงค้างและการไหลในการคุมขังและคดีค้างในศาล และการขังเดี่ยวเทียบกับข้อกำหนดแมนเดลา (Mandela Rules) (`incap()`, `incapr()`, `sellab()`, `losbnd()`, `sntbnd()` และอีก 12 ฟังก์ชัน)
* ความผันผวนของการย้ายที่คุมขังและความซับซ้อนของการแจ้งเตือน: ผู้ถูกคุมขังถูกย้ายบ่อยเพียงใดในหนึ่งปี ระเบียนหนึ่งมีการแจ้งเตือน (alerts) กี่รายการ และสิ่งที่ตามมาจากทั้งสองอย่าง (`plcvol()`, `alrtcx()`, `otpyr()`, `cntmix()`, `cxvol()` และอีก 3 ฟังก์ชัน)
* แบบจำลองผสม: ค่าตัดแกนสุ่มสำหรับผลลัพธ์ต่อเนื่อง ควบคู่กับแบบจำลองสำหรับจำนวนนับและผลลัพธ์ทวิภาค (`hlmfit()`, `cntmix()`, `mlvlgt()`)
* ศาล การกำหนดโทษ และวิถีชีวิต: แบบแผนการวิจัยที่อาศัยความเข้มงวดของผู้พิพากษา แบบจำลองการกำหนดโทษ เส้นโค้งอายุ-อาชญากรรม ความเสี่ยงสะสม และกระบวนการยุติธรรม (`jdgiv()`, `jmono()`, `mmshr()`, `pscred()`, `gologt()` และอีก 21 ฟังก์ชัน)
* เครือข่ายการกระทำผิดร่วมกัน: การสร้างเครือข่ายการกระทำผิดร่วมกันและการวัดว่าใครอยู่ศูนย์กลางของเครือข่าย (`coofg()`, `ntdeg()`, `ntbtw()`, `ntcls()`, `ntevc()` และอีก 6 ฟังก์ชัน)
* เรขาคณิตเชิงพื้นที่และการวิเคราะห์ศูนย์กลาง (centrography): ระยะทาง การฉายแผนที่ จุดศูนย์กลาง วงรี และเรขาคณิตอื่น ๆ ที่การวิเคราะห์อาชญากรรมเชิงพื้นที่ใช้เป็นจุดเริ่มต้น (`hvdist()`, `cgstat()`, `cgmedn()`, `webpt()`, `sdell()` และอีก 29 ฟังก์ชัน)
* เรขาคณิตของจุดและแผนที่: พิกัดที่เขียนเป็น WKT และข้อกำหนดแผนที่ที่วาดเป็นไฟล์ HTML ไฟล์เดียวที่สมบูรณ์ในตัว ซึ่งเปิดได้โดยไม่ต้องใช้เครือข่ายเลย (`ptwkt()`, `svgmap()`, `lfspec()`)
* การวิเคราะห์อาชญากรรมเชิงพื้นที่: จุดร้อน กลุ่มก้อน และการเกิดซ้ำใกล้เคียง (near repeats): จุดร้อน การจัดกลุ่ม สถิติการกวาด (scan) การทดสอบการเกิดซ้ำใกล้เคียง และพื้นผิวความหนาแน่นของอาชญากรรม (`knxnr()`, `kdsurf()`, `dbscn()`, `hsper()`, `ebshr()` และอีก 33 ฟังก์ชัน)
* การวิเคราะห์เชิงพื้นที่แบบ CrimeStat: รูทีนในคู่มือ *CrimeStat IV* ของ Levine (เวอร์ชัน 4.02, National Institute of Justice) ทีละบท บนรูปแบบเหตุการณ์จำลองชุดเดียว (`cgstat()`, `gmoran()`, `nnidx()`, `fzmode()`, `nnhclu()` และอีก 5 ฟังก์ชัน)
* ภูมิสถิติและระบาดวิทยาเชิงพื้นที่: วาริโอแกรมและคริกกิง และแบบจำลองอัตราระดับพื้นที่ที่มีการพึ่งพาเชิงพื้นที่ (`vgemp()`, `vgfit()`, `okrge()`, `bkrig()`, `krigcv()` และอีก 19 ฟังก์ชัน)
* เครื่องมือประเมินความเสี่ยงและการตำรวจเชิงพยากรณ์: ความเป็นธรรมของคะแนนความเสี่ยงระหว่างกลุ่ม การปรับเทียบ และการตรวจสอบกฎการตำรวจเชิงพยากรณ์ (`fairdf()`, `tmpaud()`, `calaud()`, `scrdsp()`, `lipaud()` และอีก 32 ฟังก์ชัน)
* การพยากรณ์ความเสี่ยงด้วยการเรียนรู้เชิงสถิติ: การพยากรณ์ผลลัพธ์ทวิภาค (ความล้มเหลวหลังการปล่อยตัว) จากตัวทำนายด้านประวัติอาชญากรรมด้วยกระบวนการของ Berk (2016) (`cartr()`, `rfcls()`, `cnftab()`, `sgbst()`, `xpimp()` และอีก 1 ฟังก์ชัน)
* จำนวนนับ อัตรา การกระจุกตัว และตารางที่เผยแพร่: การถดถอยจำนวนนับ อัตรามาตรฐาน ตารางไขว้ การกระจุกตัวของอาชญากรรม ตัวเลขมืด และตารางที่เผยแพร่เป็นช่วง (`cntreg()`, `grprr()`, `dastd()`, `sirex()`, `ctabx()` และอีก 11 ฟังก์ชัน)
* ตารางการเปลี่ยนแปลง การเลื่อนไหลระหว่างฉบับเผยแพร่ และแผนที่ภูมิภาค: ตารางเทียบปีต่อปีในหลายรูปแบบ การทดสอบว่าข้อมูลฉบับเผยแพร่ใหม่ยังคล้ายฉบับก่อน และการตรวจสอบแผนที่ภูมิภาค (`yoysmry()`, `yoywr()`, `drftks()`, `drftpsi()`, `drftchisq()` และอีก 4 ฟังก์ชัน)
* การพรรณนาตารางและการรักษาหมวดหมู่ให้ครบถ้วน: โปรไฟล์ของ data frame ตารางความถี่และตารางสหสัมพันธ์ และการป้องกันหมวดหมู่ที่เปลี่ยนไปโดยไม่มีใครสังเกต (`profcols()`, `inlhist()`, `freqtbl()`, `cortbl()`, `topcors()` และอีก 20 ฟังก์ชัน)
* ตัวเรียนรู้ ค่าตั้งล่วงหน้า และข้อมูลที่ใหญ่กว่าหน่วยความจำ: การถดถอยแบบมีบทลงโทษและป่าสุ่มที่เขียนไว้ในแพ็กเกจเอง การตรวจสอบก่อนปรับแบบจำลอง และสรุปข้อมูลที่อ่านในรอบเดียว (`enpath()`, `lgtreg()`, `rfor()`, `suplrn()`, `cartr()` และอีก 31 ฟังก์ชัน)
* การประมาณเชิงสาเหตุและการถดถอยไม่ต่อเนื่อง: double machine learning ความสมดุล ความอ่อนไหวของค่าประมาณต่อสิ่งที่ไม่ได้วัด และการถดถอยไม่ต่อเนื่อง (`dmlx()`, `ulcate()`, `cbatt()`, `smdbal()`, `evlx()` และอีก 22 ฟังก์ชัน)
* การทดลองและการประเมินนโยบาย: การสุ่ม อำนาจการทดสอบ การทดสอบเพื่อหักล้าง ผลต่างของผลต่าง การศึกษาเหตุการณ์ และกลุ่มควบคุมสังเคราะห์ (`rndalc()`, `blkprm()`, `pwranv()`, `pwrsim()`, `falsctl()` และอีก 16 ฟังก์ชัน)
* เหตุการณ์ตามเวลา: การแพร่ต่อ แนวโน้ม และการปฏิบัติงาน: กระบวนการกระตุ้นตนเอง แนวโน้ม จุดเปลี่ยน การวิเคราะห์การรอดชีพ การพยากรณ์ และวิธีอื่น ๆ สำหรับเหตุการณ์ตามเวลา (`hwkfit()`, `hwkres()`, `hwksim()`, `trndrr()`, `stpcp()` และอีก 29 ฟังก์ชัน)
* ตารางจากภายนอก: อ่านสิบเอ็ดคอลัมน์ของตาราง crimedata เข้าสู่รูปแบบของแพ็กเกจเอง โดยระบุชื่อคอลัมน์ที่ขาดไปในข้อความแสดงข้อผิดพลาด (`crimesch()`, `clncolnms()`)
* การสำรวจและสถิติสรุป: ค่าประมาณจากการสำรวจตามแบบแผนการสุ่มตัวอย่าง และสถิติสรุปที่ส่วนอื่นของแพ็กเกจสร้างขึ้นบนนั้น (`svymx()`, `svypci()`, `svyqual()`, `rscchi()`, `strsmp()` และอีก 21 ฟังก์ชัน)
* สุขภาพและความเป็นอยู่ที่ดีของชนพื้นเมือง: ตารางสุขภาพและความเป็นอยู่ที่ดีของ First Nations, Inuit และ Métis (`sctidy()`, `scests()`, `qltyrcd()`, `limfrom()`, `indgap()` และอีก 21 ฟังก์ชัน)
* มลพิษทางอากาศและรอยเท้าของการคำนวณ: การแพร่กระจายของสารมลพิษ ภาระด้านสุขภาพที่เกิดจากสารนั้น และต้นทุนพลังงานและคาร์บอนของการรันการวิเคราะห์ (`plmfld()`, `attrfrac()`, `mortdisp()`, `polbrdn()`, `polbrdarea()` และอีก 6 ฟังก์ชัน)
* การสัมผัสสิ่งแวดล้อมและอาชญากรรม: แบบแผนการวิจัยที่ประมาณผลของการสัมผัสสิ่งแวดล้อมต่ออาชญากรรม (`ppmlfe()`, `ivfe()`, `ppmlcf()`, `expgmm()`, `windiv()` และอีก 19 ฟังก์ชัน)
* อาชญากรรมสิ่งแวดล้อม ข้อมูลพาเนล และการค้นหาและกู้ภัย: แบบจำลองและการทดสอบข้อมูลพาเนลที่ใช้กับอาชญากรรมสิ่งแวดล้อม และทฤษฎีการค้นหาเบื้องหลังแผนการค้นหาและกู้ภัย (`lmdix()`, `fepnl()`, `pcdtst()`, `gmmpnl()`, `wsctst()` และอีก 3 ฟังก์ชัน)
* การสร้างมาตรวัดและจุดในอุดมคติ: คะแนนความสอดคล้องและวิธีสร้างมาตรวัดที่วางผู้ลงคะแนน ผู้พิพากษา หรือข้อคำถามไว้บนเส้นตรงหรือบนระนาบ (`votagr()`, `amscal()`, `bbscal()`, `optcls()`, `ordocl()` และอีก 58 ฟังก์ชัน)
* การสร้างมาตรวัดหลายมิติและความไม่แน่นอน: การสร้างมาตรวัดแบบคลาสสิก แบบเมตริก และแบบอันดับ การเปรียบเทียบแบบ Procrustes ความแตกต่างระหว่างบุคคล และความไม่แน่นอนแบบบูตสแตรป (`procrs()`, `indscl()`, `scboot()`)
* รายงานการกำกับดูแลตำรวจและข้อมูลเปิด: อ่านข้อความในรายงานการกำกับดูแลตำรวจเป็นฟิลด์ และโหลดตารางจากบริการข้อมูลเปิดของโครงการ (`ovrtxt()`, `ovrdte()`, `ovrsch()`, `ovrpar()`, `ovrsoc()` และอีก 8 ฟังก์ชัน)
* รอยรองเท้า ภาพ และการเปรียบเทียบเสียง: การเปรียบเทียบรอยรองเท้าและภาพ และอัตราส่วนภาวะน่าจะเป็นของการเปรียบเทียบเสียงทางนิติวิทยาศาสตร์ (`pngrd()`, `svgpng()`, `pnmrd()`, `shprep()`, `thrbin()` และอีก 11 ฟังก์ชัน)
* การปฏิบัติงานของตำรวจ การจราจร และแบบจำลองอุบัติเหตุ: ข้อมูลการปฏิบัติงานและการจราจรของหน่วยงานตำรวจ การคัดกรองความปลอดภัยทางถนน และแบบจำลองจำนวนและความรุนแรงของอุบัติเหตุ (`erlq()`, `erlcmp()`, `erlcyc()`, `erlinf()`, `erlrel()` และอีก 46 ฟังก์ชัน)
* ตัวช่วยวาดกราฟ บทพิสูจน์ และส่วนที่เหลือ: ตัวช่วยวาดกราฟที่ใช้ร่วมกันในแพ็กเกจ ทฤษฎีบทเบื้องหลังฟังก์ชัน และฟังก์ชันที่ไม่อยู่ในคู่มืออื่นใด (`plotevgrid()`, `plotcoh()`, `proof()`, `updchk()`, `hwpwr()`)

## อัลกอริทึม

ทุกวิธีในที่นี้เป็นวิธีที่ได้รับการตีพิมพ์แล้ว และอ้างอิงไว้ในหน้าวิธีใช้ของแต่ละวิธี สิ่งที่แพ็กเกจเพิ่มเข้ามาคือการเขียนโปรแกรมแต่ละวิธีอย่างพิถีพิถัน: อาร์กิวเมนต์ได้รับการตรวจใน R และตรวจอีกครั้งในเคอร์เนลที่คอมไพล์แล้ว ปริมาณที่ล้นหรือหักล้างกันในสูตรตรงไปตรงมาจะคำนวณในรูปแบบที่เสถียร และฟังก์ชันส่วนใหญ่ตั้งอยู่บนเอกลักษณ์หรือขอบเขตที่พิสูจน์แล้วใน Lean ซึ่ง `proof()` ระบุชื่อไว้

## ความเร็ว

`dev/bench.R` จับเวลาแต่ละฟังก์ชันเทียบกับแพ็กเกจอื่นทุกตัวที่พบว่าคำนวณปริมาณเดียวกัน บนข้อมูลนำเข้าคงที่ที่สร้างด้วย seed และที่ขนาดที่พบในทางปฏิบัติ หลังจากตรวจแล้วว่าทั้งสองให้ค่าเดียวกัน `dev/bench-net.R` ทำเช่นเดียวกันสำหรับฟังก์ชันเครือข่าย ผลการค้นหาแพ็กเกจเหล่านั้น พร้อมเหตุผลว่าแต่ละตัวเลือกคำนวณหรือไม่คำนวณปริมาณเดียวกัน อยู่ใน [inst/bench/counterparts.csv](https://github.com/rootcoder007/crimlab/blob/main/inst/bench/counterparts.csv) (เขียนโดย `dev/cpart.R`) เมื่อไม่มีแพ็กเกจใดคำนวณปริมาณหนึ่ง ฟังก์ชันจะถูกจับเวลาเทียบกับ rmorie หรือการเขียนสูตรด้วย base R ตารางซึ่งมีข้อมูลเครื่อง ภาระงานของเครื่องระหว่างการรันแต่ละครั้ง และการกระจายตัวในสามรอบการรัน ได้แก่ [inst/bench/bench.md](https://github.com/rootcoder007/crimlab/blob/main/inst/bench/bench.md) (และ `bench.csv`) และ `inst/bench/net.csv` รายการด้านล่างเขียนโดยสคริปต์เดียวกันจากตารางเหล่านั้น ฟังก์ชันเชิงพื้นที่และตัวเรียนรู้มีตารางความเร็วของตนเอง คือ `inst/bench/sp.csv` (`dev/bench-sp.R`) และ `inst/bench/dml.csv` ทั้งสามตารางตั้งชื่อคอลัมน์เหมือนกัน

เร็วกว่าอย่างน้อยหนึ่งในสิบ เมื่อเทียบกับแพ็กเกจอื่นทุกตัวที่พบว่าคำนวณปริมาณเดียวกัน ที่ทุกขนาดที่จับเวลา: `gtmp()`, `mixlr()`, `cllr()`, `cllrmin()`, `eceplt()`, `clrsmp()`

ไม่เร็วกว่าแพ็กเกจอื่นที่ขนาดใดขนาดหนึ่งที่จับเวลา: `kinidx()`, `patidx()`, `lrcal()`

ไม่พบแพ็กเกจอื่นที่คำนวณปริมาณเดียวกัน จึงไม่มีการอ้างความเร็วเทียบกับแพ็กเกจอื่น: `vodtst()`, `orrisk()`, `outtst()`, `dspbm()`, `dyadrt()`, `expbnd()`, `misrd()`, `rtmhs()`, `incap()`, `incapr()`, `sellab()`, `losbnd()`, `sntbnd()`, `hzdsel()`, `lrpost()`, `dbsrch()`, `tipplt()`, `proof()` ในจำนวนนี้ เมื่อเทียบกับ rmorie: เร็วกว่าที่ทุกขนาดที่จับเวลา: `vodtst()`, `orrisk()`, `outtst()`, `dspbm()`, `dyadrt()`, `expbnd()`, `misrd()`, `rtmhs()`, `incapr()`, `sellab()`, `losbnd()`, `sntbnd()`, `hzdsel()`; ไม่เร็วกว่าที่ขนาดใดขนาดหนึ่ง: `incap()` เมื่อเทียบกับการเขียนสูตรด้วย base R: เร็วกว่าที่ทุกขนาดที่จับเวลา: `dbsrch()`, `proof()`; ไม่เร็วกว่าที่ขนาดใดขนาดหนึ่ง: `lrpost()`, `tipplt()`

เครือข่าย เทียบกับ igraph, sna, tnet และ netmem: เร็วกว่าอย่างน้อยหนึ่งในสิบ เมื่อเทียบกับทุกแพ็กเกจที่คำนวณค่าวัดเดียวกัน ที่ทุกขนาดที่จับเวลา โดยนับเฉพาะการคำนวณค่าวัดบนกราฟที่แพ็กเกจอื่นสร้างไว้แล้ว: `ntcls()`, `ntevc()`, `ntcmp()`, `ntlvn()`, `ntmod()`, `ntbrk()`, `coofg()` ไม่เร็วกว่าที่ขนาดใดขนาดหนึ่งตามการนับแบบนี้: `ntdeg()`, `ntbtw()`, `ntcore()`; ในจำนวนนี้ หากนับรวมการสร้างกราฟของแพ็กเกจอื่นจากป้ายชื่อชุดเดียวกัน ซึ่งเวลาของ crimlab รวมไว้แล้ว จะเร็วกว่าที่ทุกขนาด: `ntcore()` ไม่พบแพ็กเกจอื่น: `ntchg()`

## วงจรชีวิต

อยู่ระหว่างทดลอง (Experimental): ชื่อฟังก์ชัน อาร์กิวเมนต์ และผลลัพธ์อาจเปลี่ยนแปลงก่อนเวอร์ชัน 1.0 `NEWS.md` บันทึกการเปลี่ยนแปลงทุกรายการ

## การติดตั้ง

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

หากต้องการอัปเดตคำสั่งในภายหลัง ให้รัน `crimlab update`: คำสั่งนี้อัปเกรดสำเนาที่ติดตั้งผ่าน Homebrew ด้วย brew ระบุชื่อตัวจัดการแพ็กเกจที่เป็นเจ้าของสำเนาที่ติดตั้งแบบแพ็กเกจอื่น ๆ และแทนที่สำเนาที่สคริปต์ติดตั้งสร้างไว้ด้วยรุ่นล่าสุด โดยตรวจสอบกับ `SHA256SUMS` ที่ลงลายมือชื่อแล้ว เมื่อเข้าถึง GitHub ไม่ได้ ไฟล์รุ่นเผยแพร่ยังให้บริการที่ `https://crimlab.dev/rel` (สำเนารายวันของรุ่นล่าสุด) ด้วย และ `CRIMLAB_BASE=https://crimlab.dev/rel` จะชี้สคริปต์ติดตั้งไปที่นั่น

Java (Maven Central): `io.github.rootcoder007:crimlab` Debian, Ubuntu และ openSUSE: [คลังแพ็กเกจของ openSUSE Build Service](https://build.opensuse.org/package/show/home:rootcoder007/crimlab) (คำสั่งอยู่บน `crimlab.dev`)

แพ็กเกจ R ต้องใช้คอมไพเลอร์ C++17 และไม่ต้องใช้แพ็กเกจ R ใดนอกเหนือจากที่มาพร้อมกับ R

โปรแกรม C และ C++ ลิงก์กับเคอร์เนลชุดเดียวกันได้โดยตรง ดู [การใช้งานจาก C และ C++](#using-it-from-c-and-c) ด้านล่าง

<a id="using-it-from-c-and-c"></a>

## การใช้งานจาก C และ C++

R เป็นเพียงส่วนหน้าหนึ่งของเคอร์เนล ไม่ใช่สิ่งจำเป็นสำหรับการใช้เคอร์เนล สถิติทุกตัวเป็นฟังก์ชัน C ธรรมดาใน `src/crimlab.h` ไม่มีข้อยกเว้น (exception) ใดข้ามขอบเขต ไม่มีการจองหน่วยความจำแทนคุณ และไม่มีส่วนใดในนั้นรู้จัก R โปรแกรมบรรทัดคำสั่งและแพ็กเกจ R ต่างเรียกฟังก์ชันชุดเดียวกัน

สองวิธีในการใช้งาน:

```bash
# CMake
find_package(crimlab REQUIRED)
target_link_libraries(app PRIVATE crimlab::crimlab)
```

```sh
# pkg-config
cc $(pkg-config --cflags crimlab) app.c $(pkg-config --libs crimlab) -o app
```

ทั้งสองวิธีต้องสร้างและติดตั้งไลบรารีหนึ่งครั้ง:

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
sudo cmake --install build            # lib, header, .pc and CMake config
```

`make -C cli install` ทำงานเดียวกันโดยไม่ใช้ CMake และเป็นวิธีที่แพ็กเกจของดิสทริบิวชันใช้ ทั้งสองวิธีติดตั้ง `crimlab.h` ไว้ใต้ `include/crimlab/` บรรทัด include จึงเป็น `#include <crimlab.h>`

โปรแกรมที่สมบูรณ์ ซึ่งตรวจสอบกับไลบรารีที่ติดตั้งแล้ว:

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

คุณสมบัติสามประการของอินเทอร์เฟซ ซึ่งระบุไว้ในไฟล์ส่วนหัวทั้งหมดและทดสอบโดยการทดสอบใน `tests/`:

- **รหัสส่งคืน ไม่ใช่ข้อยกเว้น** `CLAB_OK` และ `CLAB_EARG`, `CLAB_EDOM`, `CLAB_EINTR`, `CLAB_ENOMEM` ส่วน `clab_strerror(code)` ให้คำอธิบาย อาร์กิวเมนต์ที่ไม่ถูกต้องคือค่าที่คุณตรวจสอบ ไม่ใช่ longjmp หรือ throw
- **ผู้เรียกเป็นเจ้าของอาร์เรย์ทุกตัว** ข้อมูลนำเข้าคือพอยน์เตอร์ที่คุณส่งเข้าไป ผลลัพธ์คือพอยน์เตอร์ที่คุณจองหน่วยความจำไว้ ไลบรารีไม่จองสิ่งใดที่คุณต้องคืนหน่วยความจำเอง
- **การขัดจังหวะเป็นของคุณ** `clab_onintr(f, ev)` รับเพรดิเคตที่ลูปยาว ๆ คอยตรวจถาม นี่คือวิธีที่ Ctrl-C ของ R ไปถึงเคอร์เนลการสุ่มซ้ำ (resampling) โฮสต์ที่เป็น C หรือ C++ ส่งเพรดิเคตของตนเอง หรือส่ง NULL เพื่อไม่หยุดเลย

`clab_jrun(name, json)` เป็นจุดเข้าอีกจุดหนึ่ง: ส่วนต่อประสานบรรทัดคำสั่งทั้งหมดในการเรียกครั้งเดียว ประกาศไว้ใน `jrun.h` ข้าง ๆ กัน และส่งคืนคำตอบเป็น JSON ใช้จุดเข้านี้เมื่อต้องการการจัดการอาร์กิวเมนต์และค่าตั้งล่วงหน้าของ `crimlab` และใช้ฟังก์ชัน `clab_*` เมื่อต้องการตัวเลข

## ตัวอย่าง

### ความเหลื่อมล้ำในงานตำรวจ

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

### อัตราการคลี่คลายคดี

```r
# both offence types clear better in B, yet B's aggregate rate is lower
clrsmp(clra = c(minor = 90, serious = 20), reca = c(minor = 100, serious = 50),
       clrb = c(minor = 19, serious = 60), recb = c(minor = 20, serious = 140))
```

### ราชทัณฑ์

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

### สถิติการตรงกันของ DNA

```r
# match probability with the Balding-Nichols correction
gtmp(p = c(D3 = 0.1, vWA = 0.2), q = c(0.3, NA), hom = c(FALSE, TRUE),
     theta = 0.03)

# a likelihood ratio needs a prior before it is a probability
lrpost(lr = 1e6, prior = 1 / 5e6)

# a match found by searching a database
dbsrch(mp = 1e-9, n = 5e6, pop = 3e7)
```

### ความเป็นญาติ การพิสูจน์ความเป็นบิดา และสารผสม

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

### สมรรถนะของอัตราส่วนภาวะน่าจะเป็น

```r
same <- c(50, 200, 8, 0.5)
diff <- c(0.01, 0.2, 1.5, 0.001)
cllr(same, diff)
cllrmin(same, diff)
lrcal(same, diff)
tipplt(same, diff)
eceplt(same, diff)
```

### เครือข่ายการกระทำผิดร่วมกัน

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

### ข้อมูลนำเข้าเชิงพื้นที่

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

ฟังก์ชันระนาบสมมติพิกัดคาร์ทีเซียนในหน่วยความยาวหน่วยเดียวและส่งคืนความยาวในหน่วยนั้น ฟังก์ชันที่มีอาร์กิวเมนต์ `lonlat` จะฉายลองจิจูดและละติจูดเป็นเมตรเอง (การฉายแบบพื้นที่เท่ากันรอบจุดศูนย์กลางของจุดทั้งหมด) และส่งคืนจุดศูนย์กลางเป็นองศา ฟังก์ชันที่รับสี่เหลี่ยมพื้นที่ศึกษา (`win`) รับเฉพาะพิกัดระนาบ ทั้งหมดเป็นสองมิติ

### จุดร้อน ปริภูมิ-เวลา และการเดินทางไปก่ออาชญากรรม (journey to crime)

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

### น้ำหนักเชิงพื้นที่และสหสัมพันธ์ในตัว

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

### การเกิดซ้ำใกล้เคียง จุดร้อน การกวาด และการถดถอยเชิงพื้นที่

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

### เครื่องมือประเมินความเสี่ยง วัตถุพยานร่องรอย เวลา และการคัดกรองข้อมูล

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

### การตรวจสอบเครื่องมือประเมินความเสี่ยงและการตำรวจเชิงพยากรณ์

```r
d <- fairsim(4000, nareas = 24, bias = 0.5, seed = 1)  # a known disparity
fairdf(d$det, d$group, base = "A")$tab[, c("group", "dp", "di", "dilo", "dihi")]
calaud(d$area, d$risk, d$det, d$group, nperm = 499, seed = 1)$groups
scrdsp(d$risk, d$group)$anova
nsbnd(c(a = 0.35, b = 0.55), a = 0.1, b = 0.2)$pairs   # ordered under noise?
impfpr(p = c(a = 0.3, b = 0.5), ppv = 0.6, fnr = 0.25)  # Chouldechova
oaxbd(d$risk, d$truth, d$group, ref = "A")$dec
```

### การตรวจสอบรายงานและข้อมูลนำเข้า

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

### บทพิสูจน์

```r
proof("vodtst")
```

## การตรวจบทพิสูจน์

ไฟล์ Lean 4 อยู่ใน `inst/lean` (ติดตั้งไว้ใต้ `system.file("lean", package = "crimlab")`) เมื่อติดตั้ง [elan](https://github.com/leanprover/elan) แล้ว:

```sh
cd inst/lean
lake exe cache get   # prebuilt Mathlib, about 5 GB
lake build
```

การสร้างที่ไม่มีข้อผิดพลาดและไม่มี `sorry` คือการตรวจสอบ

## กิตติกรรมประกาศ

crimlab ยืนอยู่บนบ่าของนักวิจัยที่สำรวจและวางรากฐานในสาขานี้มาก่อนนานแล้ว วิธีการเป็นของพวกเขา หน้าวิธีใช้ทุกหน้าระบุแหล่งที่มา และในกรณีที่งานเหล่านั้นหล่อหลอมแพ็กเกจนี้เกินกว่าที่การอ้างอิงจะสื่อได้ ก็จะระบุชื่อไว้ด้านล่าง

* ตัวประมาณค่าสุขภาวะทางจิตของชนพื้นเมืองเป็นไปตามกรอบแนวคิดของศาสตราจารย์ Suzanne Stewart (Yellowknives Dene First Nation) และศาสตราจารย์ Angela Mashford-Pringle (Timiskaming First Nation) แห่ง Waakebiness-Bryce Institute for Indigenous Health, Dalla Lana School of Public Health มหาวิทยาลัยโทรอนโต ข้อผิดพลาดใด ๆ ในการแปลงกรอบแนวคิดของทั้งสองท่านเป็นตัวประมาณค่าเป็นความรับผิดชอบของแพ็กเกจ ไม่ใช่ของทั้งสองท่าน
* ฟังก์ชันประเมินนโยบายและกราฟของฟังก์ชันเหล่านั้น (การศึกษาเหตุการณ์ การนำไปใช้แบบเหลื่อมเวลา แผงของ Goodman-Bacon ผลลัพธ์ตามรุ่น การตรวจแบบตัดออกทีละหนึ่ง (leave-one-out) และการเรียงสับเปลี่ยน) เป็นไปตามแบบแผนการวิจัยในงานศึกษาของศาสตราจารย์ Ángela Zorro Medina ว่าด้วยการปฏิรูปวิธีพิจารณาความอาญา (Zorro Medina 2020; Acosta, Mejia และ Zorro Medina 2023)
* `gologt()` ปรับแบบจำลองโลจิตเชิงอันดับที่ความชันอาจต่างกันตามจุดตัด ทั้งแบบสะสมและแบบหมวดหมู่ประชิด `acatlg()` และ `bayord()` (และ `gologt(fam = "acat")`) ปรับรูปแบบหมวดหมู่ประชิด ด้วยภาวะน่าจะเป็นสูงสุดและด้วยการสุ่มจากการแจกแจงภายหลัง ซึ่งเป็นรูปแบบที่ความน่าจะเป็นที่พยากรณ์ได้ตรงกับที่ O'Connell และ Laniyonu (2025) เผยแพร่สำหรับระดับการประเมินความเสี่ยงในเรือนจำกลางของแคนาดา การทดสอบการพึ่งพาเชิงพื้นที่ในส่วนเหลือของข้อมูลระดับพื้นที่ (`gmoran()`, `lmspd()`) เป็นไปตามวิธีที่ศาสตราจารย์ Ayobami Laniyonu (2018) ใช้ค่า I ของ Moran และการทดสอบตัวคูณลากรองจ์
* ค่าวัดปริมาณคงค้างและการไหลของประชากรผู้ถูกคุมขัง (`stkflw()`: ประชากรเฉลี่ยต่อวัน ระยะเวลาการคุมขังเฉลี่ย และเอกลักษณ์ที่เชื่อมทั้งสอง) มาจาก *A Manual of Statistical Sampling Methods for Corrections Planners* ของ Lakner (1976)
* `mndla()` อ่านการจัดให้อยู่ในการขังเดี่ยวเทียบกับข้อกำหนดแมนเดลา (Mandela Rules) เมื่อมีการบันทึกจำนวนชั่วโมงนอกห้องขัง ฟังก์ชันนี้มีนิยามเชิงปฏิบัติการที่ศาสตราจารย์ Jane B. Sprott และศาสตราจารย์กิตติคุณ Anthony N. Doob ใช้กับการอยู่ใน Structured Intervention Units ของแคนาดา ([Sprott และ Doob 2021](https://www.crimsl.utoronto.ca/sites/www.crimsl.utoronto.ca/files/TortureSolitarySIUsSprottDoob23Feb2021_0.pdf)) ส่วนการอ่านตารางการขังเดี่ยวของรัฐออนแทรีโอ ซึ่งเผยแพร่ระยะเวลาและการแจ้งเตือน เป็นของแพ็กเกจเอง รายงานของทั้งสองท่าน และงานของ Structured Intervention Unit Implementation Advisory Panel ที่ศาสตราจารย์ Doob เป็นประธาน เป็นข้อมูลประกอบการวิเคราะห์ตารางของออนแทรีโอในที่นี้ ค่าตั้งล่วงหน้าสำหรับตารางในคำให้การสาบาน (affidavit) ของศาสตราจารย์ Doob ในคดี *Canadian Civil Liberties Association et al. v. The Attorney General of Canada* (ศาลกลาง แฟ้มคดี T-539-20, 2020) ทำซ้ำการวิเคราะห์เรื่องการปล่อยตัว การไหลของผู้ต้องขัง และอายุ (`grprr()`, `stkflw()`) คำถามของคำให้การนั้น คือการจำคุกเปลี่ยนแปลงตามอาชญากรรมหรือไม่ ถูกตั้งกับอนุกรมสองชุดโดย `xcser()` และ `stpcp()` ส่วน `rvwtim()`, `entcmp()` และ `dmvar()` ทำให้การวิเคราะห์ใน Sprott และ Doob (2021) และใน Sprott, Doob และ Iftene (2021) ว่าด้วยการทบทวน ชั่วโมงนอกห้องขัง และคำวินิจฉัยของ Independent External Decision Makers กลายเป็นฟังก์ชันทั่วไป
* ค่าตั้งล่วงหน้าอ่านตารางที่หน่วยงานรัฐเผยแพร่: Ministry of the Solicitor General ของรัฐออนแทรีโอ (การขังเดี่ยวและการเสียชีวิตระหว่างถูกคุมขัง จาก Offender Tracking Information System), Special Investigations Unit, Toronto Police Service, Correctional Service of Canada และ Statistics Canada การตรวจสอบความแตกต่างที่รายงานไว้กับการกำหนดป้ายทุกแบบของตาราง (`relchk()`) ใช้กรณีจากการแก้ไขที่ Ontario Human Rights Commission เผยแพร่ในปี 2023
* ผลลัพธ์ได้รับการตรวจสอบกับแพ็กเกจ R ต่อไปนี้ และเปรียบเทียบความเร็วกับแพ็กเกจเหล่านี้: bacondecomp, cobalt, DasGuptR, data.table, ddml, DemoDecomp, did, DRDID, EValue, Familias, fixest, forensim, forrel, geosphere, glmnet, grf, igraph, MatchIt, mlr3, netmem, paramlink, pedtools, ranger, relSim, sna, spatstat, spdep, SuperLearner, survey, tmle, tnet และ WeightIt

ขอขอบคุณผู้ที่สละเวลาเช่นกัน: Uwe Ligges และเพื่อนร่วมงานที่ CRAN; Jeroen Ooms สำหรับ R-universe; Mark Padgham และ Mauro Lepore ในการทบทวนของ rOpenSci ซึ่งการทบทวนและเครื่องมือของทั้งสองหล่อหลอมการตรวจสอบในที่นี้; ชุมชน Fedora โดยเฉพาะผู้ดูแลระบบ สำหรับความช่วยเหลือเรื่อง COPR; ผู้ดูแล CRAN Task Views และคอลเลกชันแพ็กเกจของดิสทริบิวชันต่าง ๆ ที่ตอบและพิจารณาคำขอ; และทุกคนที่ทบทวนงานนี้ก่อนที่จะเป็นแพ็กเกจ

ขอขอบคุณห้องสมุดมหาวิทยาลัยโทรอนโตที่ให้เข้าถึงวรรณกรรมที่แพ็กเกจนี้อาศัย

และขอขอบคุณ Thomas (Tom) Buckley-Houston ผู้ซึ่ง Tattoy ของเขาผลักดันอินเทอร์เฟซแบบข้อความไปไกลกว่าที่พวกเราส่วนใหญ่กล้าลอง, René Rebe ผู้ซึ่ง T2 SDE ของเขาทำให้ดิสทริบิวชันอิสระยังมีชีวิตอยู่, และ Frank Lemanschik ผู้ซึ่ง Awesome-OS ของเขาให้ความสนใจที่จะแพ็กเกจงานชิ้นนี้: สำหรับการทำให้ปลายด้านที่เป็นอิสระและไม่ลงรอยของระบบนิเวศนี้ยังคงเดินต่อไป และสำหรับบทสนทนาที่ตามมาเมื่อไลบรารีนี้ไปปรากฏที่นั่น


## การอ้างอิง

> Ruhela, V. S. *crimlab: Statistical Toolkit for Criminology and Sociolegal Research.*
> R package. <https://github.com/rootcoder007/crimlab>

`citation("crimlab")` ให้รายการนี้พร้อมปีและเวอร์ชันของแพ็กเกจที่ติดตั้ง

## สัญญาอนุญาต

Copyright 2026 Vansh Singh Ruhela (`rootcoder007`) GNU General Public License เวอร์ชัน 3 หรือใหม่กว่า ดู `COPYING` ตัวระบุ SPDX คือ `GPL-3.0-or-later`

## Python และภาษาอื่น ๆ

`py/` มีแพ็กเกจ Python ที่ชื่อ crimlab เช่นกัน ซึ่งคอมไพล์เคอร์เนลชุดเดียวกันจาก `src/` และให้ฟังก์ชัน ชื่ออาร์กิวเมนต์ และผลลัพธ์เดียวกัน ยกเว้นสี่ฟังก์ชันที่มีเฉพาะใน R: `frmdl()`, `lrmdl()`, `gaopt()` และ `rfimp()` การทดสอบของแพ็กเกจนี้ตรวจตัวเลขทุกตัวเทียบกับแพ็กเกจ R แพ็กเกจนี้ไม่มีการพึ่งพาขณะรันไทม์ ติดตั้งด้วย `pip install crimlab` หรือจากโคลนด้วย `pip install ./py` ดู `py/README.md` สำหรับวิธีจับคู่ข้อมูลนำเข้าตามชื่อและความแตกต่างเล็กน้อยจาก R

เอกสารของแต่ละฟังก์ชันในทุกภาษาคือหน้าวิธีใช้ R ของฟังก์ชันนั้น: `help(crimlab.vodtst)` ใน Python (สูตรเป็น LaTeX, `.. math::`), `go doc crimlab.Vodtst`, Javadoc ของ `Fns.vodtst(json)`, การส่งออกเริ่มต้นแบบมีชนิดของแพ็กเกจ npm และเอกสาร Rust (สูตรเรียงพิมพ์ด้วย KaTeX บน docs.rs) มีสัญกรณ์ สูตร ความแปรปรวน อัลกอริทึม ข้อสมมติ และเอกสารอ้างอิงของฟังก์ชันนั้น `crimlab help FN` พิมพ์สิ่งเหล่านี้สำหรับบรรทัดคำสั่ง และ `man crimlab-fn` รวบรวมไว้ทั้งหมด

`cli/` สร้างโปรแกรมบรรทัดคำสั่ง `crimlab` และไลบรารี libcrimlab ซึ่งมีจุดเข้าเพียงจุดเดียวคือ `clab_jrun()` (`cli/jrun.h`) ที่รันฟังก์ชันของแพ็กเกจตามชื่อใน R โดยรับอาร์กิวเมนต์เป็นอ็อบเจกต์ JSON และส่งคืนผลลัพธ์เป็น JSON พร้อมการตรวจสอบและข้อความของ R แพ็กเกจ Go, Rust, Java และ JavaScript ใต้ `bindings/` เรียกใช้จุดเข้านี้ ฟังก์ชันส่วนใหญ่ของแพ็กเกจ Python ก็เช่นกัน ไลบรารีนี้มีฟังก์ชันที่ส่งออกของแพ็กเกจ R ครบทุกตัว ยกเว้นเจ็ดตัวที่มีเฉพาะใน R: `frmdl()`, `lrmdl()`, `gaopt()`, `rfimp()` และทะเบียนประจำเซสชันของค่าตั้งล่วงหน้าด้านปฏิบัติการ (`opsreg()`, `opsdel()`, `opswr()`) `plot()` ของผลลัพธ์ก็มีเฉพาะใน R เช่นกัน ฟังก์ชันวาดกราฟอื่น ๆ ส่งคืนข้อมูลที่ใช้วาดในทุกภาษา `plotsvg` วาดเป็น SVG และ `plotpng` วาดเป็น PNG (`scale`, `dpi`, `file`) ด้วยตัวแปลงภาพแรสเตอร์และฟอนต์เส้นของแพ็กเกจเอง `svgpng` แปลงข้อความ SVG ของกราฟเหล่านี้เป็น PNG `crimlab -l` แสดงรายการฟังก์ชันที่มีและอาร์กิวเมนต์ และ `cli/test.tsv` เก็บค่าที่แพ็กเกจ R ให้สำหรับฟังก์ชันเหล่านั้น (`dev/clref.R`) ซึ่งส่วนหน้าทุกตัวทดสอบเทียบกับค่าเหล่านี้ คำเตือนที่ R จะแสดงจะถูกส่งคืนในผลลัพธ์เป็น `warnings` ซึ่งเป็นอาร์เรย์ของข้อความ นอก R เมทริกซ์คืออาร์เรย์ของแถว ไม่มีชื่อแถวหรือชื่อคอลัมน์ ผลลัพธ์จึงตั้งชื่อคอลัมน์แบบเดียวกับที่ R ทำกับเมทริกซ์ที่ไม่มีชื่อ และอาร์กิวเมนต์ที่ R รับเป็นฟังก์ชัน (`stat` ของ `bandx()`) ไม่มีสิ่งที่เทียบเท่า

    crimlab orrisk --or 2 --rate 0.1 --share 0.3
    echo '{"from": ["a", "a", "b"], "to": ["b", "c", "c"]}' | crimlab ntdeg -j

ฟังก์ชันที่ให้ผลลัพธ์แบบสุ่มจะรับ `seed` เมื่อใช้นอก R เพราะที่นั่นไม่มีตัวสร้างเลขสุ่มของ R ให้ดึงค่ามาได้

<!-- source: README.md SHA256 4bd7302bcbdd3f507002e010dbe43d7d60b5bb97c26eb599228d1018b0031e0b -->
