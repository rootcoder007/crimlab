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

[English](https://github.com/rootcoder007/crimlab/blob/main/README.md) · [简体中文](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_zh.md) · [繁體中文](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_zh-TW.md) · [日本語](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ja.md) · [한국어](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ko.md) · [Türkçe](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_tr.md) · [Русский](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ru.md) · [Tiếng Việt](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_vi.md) · [ไทย](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_th.md) · [Deutsch](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_de.md) · [Español](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_es.md) · [Français](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_fr.md) · [Українська](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_uk.md) · [Polski](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_pl.md) · [Português (Brasil)](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_pt-BR.md) · [العربية](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ar.md) · [فارسی](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_fa.md) · [Bahasa Indonesia](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_id.md) · [Italiano](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_it.md)
· **Ελληνικά** · [മലയാളം](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ml.md) · [Roman Urdu](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ur-Latn.md) · [Română](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_ro.md) · [Български](https://github.com/rootcoder007/crimlab/blob/main/docs/readme/README_bg.md)

*Αυτή η μετάφραση μπορεί να υστερεί σε σχέση με το αγγλικό README· η αγγλική έκδοση είναι η έγκυρη.*

</div>

</div>

Εκτιμητές, έλεγχοι υποθέσεων και έλεγχοι δεδομένων για δεδομένα από
αστυνομικές υπηρεσίες, δικαστήρια, φυλακές, έρευνες θυματοποίησης και
εργαστήρια εγκληματολογίας. Οι υπολογισμοί εκτελούνται σε έναν
μεταγλωττισμένο πυρήνα C++17 με απλή διεπαφή C (`src/crimlab.h`)· οι
συναρτήσεις της R ελέγχουν τα ορίσματά τους και τον καλούν. Όπου μια
ταυτότητα ή ένα φράγμα έχει απόδειξη ελεγμένη από μηχανή σε Lean, η
`proof()` δίνει το όνομα του θεωρήματος.

![Το crimlab σε ένα λεπτό: ένας πίνακας veil of darkness, ένας αναφερόμενος λόγος σχετικών πιθανοτήτων ελεγμένος έναντι κάθε επισήμανσης του πίνακά του, ένα παράδοξο εξιχνίασης, ένας έλεγχος κατηγοριών, ένας πίνακας συνάφειας με διάστημα για τη συσχέτισή του, η αστάθεια τοποθετήσεων, μια εκ των υστέρων κατανομή από λόγο πιθανοφάνειας, θερμά σημεία, χωρική αυτοσυσχέτιση, το πρόγραμμα γραμμής εντολών και τα θεωρήματα πίσω από μια συνάρτηση](https://raw.githubusercontent.com/rootcoder007/crimlab/main/man/figures/demo.svg)

Χρησιμοποιήστε το για να ελέγξετε ένα αρχείο ελέγχων (stops) για
ανισότητες, να σταθμίσετε αποδείξεις DNA και αποδείξεις βασισμένες σε
βαθμολογίες (score-based), να αξιολογήσετε μια πολιτική ή μια δοκιμή, να
ελέγξετε μια βαθμολογία κινδύνου, να εκτιμήσετε τη θυματοποίηση από το
NCVS και να περιγράψετε ποινές, εγκληματικές πορείες, κράτηση και τόπους
εγκλημάτων. Το `vignette("crimlab")` διατρέχει μερικές από τις οικογένειες
(ανισότητες, εγκληματολογία, αστυνόμευση, σωφρονιστικό σύστημα, δίκτυα,
τόποι, εργαλεία εκτίμησης κινδύνου, προρυθμίσεις (presets), υγεία των
αυτοχθόνων, γραφήματα και αποδείξεις)· οι υπόλοιποι οδηγοί, στον ιστότοπο,
εξετάζουν κάθε οικογένεια με τη σειρά.

## Δεδομένα εισόδου

Οι περισσότερες συναρτήσεις λειτουργούν σε συνοπτικά δεδομένα· άλλες
δέχονται εγγραφές (μία γραμμή ανά πρόσωπο, υπόθεση, περιστατικό, συναλλαγή
ή συνέντευξη):

* μετρήσεις ανά ομάδα: έλεγχοι, έρευνες, χρήσεις βίας, αδικήματα που
  καταγράφηκαν και εξιχνιάστηκαν, κάτοικοι, δράστες και θύματα·
* ατομικές εκβάσεις κωδικοποιημένες ως 0 ή 1, με μια ομάδα ή μια απόφαση
  για κάθε πρόσωπο: αποφυλάκιση, ποινή, νέα καταδίκη·
* συχνότητες αλληλομόρφων και γονότυποι σε έναν ή περισσότερους τόπους
  (loci)·
* λόγοι πιθανοφάνειας από συγκρίσεις επικύρωσης γνωστής προέλευσης·
* δίκτυα ως λίστες ακμών με ετικέτες (ποιος διέπραξε αδίκημα με ποιον,
  ποιος έδωσε τι σε ποιον), ή πίνακες περιστατικών που απαριθμούν τους
  δράστες κάθε περιστατικού·
* σημειακές θέσεις περιστατικών, επίπεδες ή σε γεωγραφικό μήκος και πλάτος
  (διανύσματα, πίνακες ή σημεία sf), με χρόνους, βάρη ή μετρήσεις ανά
  περιοχή·
* βαθμολογίες κινδύνου με εκβάσεις και ομάδες, μετρήσεις ιχνών, χρονικά
  παράθυρα γεγονότων, αναφερόμενα μεγέθη, διαφορές αντιστοιχισμένων ζευγών
  και μετρήσεις στον χρόνο.

## Εύρος

Κάθε οδηγός εξετάζει μία οικογένεια συναρτήσεων, με τα παραδείγματα και τα
γραφήματά τους· το `vignette("crimlab")` είναι η γενική περιήγηση. Παρακάτω,
κάθε οδηγός με τις πρώτες συναρτήσεις που παρουσιάζει.
* Ανισότητες, σημεία αναφοράς και έλεγχοι ενός αναφερόμενου αριθμού:
  έλεγχοι ανισότητας στους ελέγχους και στις εκβάσεις, και έλεγχοι ότι
  ένας δημοσιευμένος λόγος ή πίνακας λέει αυτό που θεωρείται ότι λέει
  (`vodtst()`, `orrisk()`, `outtst()`, `thrtst()`, `ibench()` και 6 ακόμη).
* Εγκληματολογικά τεκμήρια και δικαστική λογιστική: λόγοι πιθανοφάνειας
  για εγκληματολογικές συγκρίσεις, πόσο καλά βαθμονομημένο είναι ένα
  σύστημα που τους αναφέρει, τα γραφήματα που το δείχνουν, και οι έλεγχοι
  οικονομικών καταστάσεων και λογιστικών βιβλίων (`gtmp()`, `lrpost()`,
  `cllr()`, `cllrmin()`, `lrcal()` και 55 ακόμη).
* Εγκληματολογική στατιστική: οι μέθοδοι του *Handbook of Forensic
  Statistics* (Banks, Kafadar, Kaye και Tackett, επιμ., 2020, CRC), με τη
  σειρά των κεφαλαίων του, όπως τις υπολογίζει το crimlab (`smlci()`,
  `bbxerr()`, `rndtst()`, `lrdec()`, `scrlr()` και 6 ακόμη).
* Αναγνώριση από αυτόπτες μάρτυρες, τοξικολογία και ταφονομία: απόδοση
  αναγνωριστικών παρατάξεων (lineups), βαθμονόμηση μιας τοξικολογικής
  μεθόδου, μεταθανάτια ανακατανομή και χρόνος από τον θάνατο, και χρήση
  αλκοόλ και ουσιών (`lnroc()`, `lnsize()`, `txcal()`, `lodimp()`,
  `pmrrat()` και 10 ακόμη).
* Αστυνόμευση, εγκληματικότητα καταγεγραμμένη από την αστυνομία και
  αποτροπή: ποσοστά εξιχνίασης, φράγματα έκθεσης, σοβαρότητα και
  καταγγελία εγκλημάτων, και πώς αποτρέπει ο κίνδυνος ελέγχου ή σύλληψης
  (`clrsmp()`, `expbnd()`, `misrd()`, `rtmhs()`, `crsev()` και 8 ακόμη).
* Ουρές, στελέχωση και κατανομή περιπολιών: πόσους τηλεφωνητές,
  συντονιστές και αστυνομικούς περιπολίας απαιτεί μια καμπύλη ζήτησης
  (`erlq()`, `erlstf()`, `erlpri()`, `ptstaf()`, `shmin()` και 2 ακόμη).
* Οδική ασφάλεια: έκθεση, διαλογή και πριν-μετά: αστυνόμευση της
  κυκλοφορίας και ανάλυση οδικής ασφάλειας όπως στο *Highway Safety Manual*
  της AASHTO (1η έκδ., 2010) (`trfx()`, `trfgr()`, `crtrt()`, `crsev()`,
  `nbreg()` και 3 ακόμη).
* Σωφρονιστικό σύστημα, κράτηση και ροή υποθέσεων στα δικαστήρια:
  αδρανοποίηση (incapacitation), φράγματα για τα αποτελέσματα των ποινών,
  απόθεμα και ροή στην κράτηση και στις εκκρεμότητες των δικαστηρίων, και
  απομόνωση (segregation) υπό το πρίσμα των Κανόνων Μαντέλα (`incap()`,
  `incapr()`, `sellab()`, `losbnd()`, `sntbnd()` και 12 ακόμη).
* Αστάθεια τοποθετήσεων και πολυπλοκότητα ειδοποιήσεων: πόσο συχνά ένα
  κρατούμενο πρόσωπο μετακινείται μέσα σε έναν χρόνο, πόσες ειδοποιήσεις
  (alerts) φέρει ένα αρχείο, και τι προκύπτει από αυτά (`plcvol()`,
  `alrtcx()`, `otpyr()`, `cntmix()`, `cxvol()` και 3 ακόμη).
* Μικτά μοντέλα: ένας τυχαίος σταθερός όρος για συνεχή έκβαση, δίπλα στα
  μοντέλα μετρήσεων και τα δυαδικά (`hlmfit()`, `cntmix()`, `mlvlgt()`).
* Δικαστήρια, επιμέτρηση ποινής και πορεία ζωής: σχέδια βασισμένα στην
  επιείκεια των δικαστών, μοντέλα επιμέτρησης ποινής, η καμπύλη
  ηλικίας-εγκληματικότητας, ο αθροιστικός κίνδυνος και η διαδρομή του
  συστήματος απονομής δικαιοσύνης (`jdgiv()`, `jmono()`, `mmshr()`,
  `pscred()`, `gologt()` και 21 ακόμη).
* Δίκτυα συνεργατικής παραβατικότητας: κατασκευή ενός δικτύου συνδραστών
  και μέτρηση του ποιος είναι κεντρικός σε αυτό (`coofg()`, `ntdeg()`,
  `ntbtw()`, `ntcls()`, `ntevc()` και 6 ακόμη).
* Χωρική γεωμετρία και κεντρογραφία: αποστάσεις, προβολές, κέντρα, ελλείψεις
  και η υπόλοιπη γεωμετρία από την οποία ξεκινά η χωρική ανάλυση του
  εγκλήματος (`hvdist()`, `cgstat()`, `cgmedn()`, `webpt()`, `sdell()` και
  29 ακόμη).
* Γεωμετρία σημείων και χάρτες: συντεταγμένες γραμμένες ως WKT, και η
  προδιαγραφή του χάρτη σχεδιασμένη ως ένα αυτόνομο αρχείο HTML που
  ανοίγει χωρίς κανένα δίκτυο (`ptwkt()`, `svgmap()`, `lfspec()`).
* Χωρική ανάλυση του εγκλήματος: θερμά σημεία, συστάδες και near repeats:
  θερμά σημεία, ομαδοποίηση, στατιστικές σάρωσης, έλεγχοι near-repeat και
  επιφάνειες πυκνότητας εγκληματικότητας (`knxnr()`, `kdsurf()`,
  `dbscn()`, `hsper()`, `ebshr()` και 33 ακόμη).
* Χωρική ανάλυση στο ύφος του CrimeStat: οι ρουτίνες του εγχειριδίου
  *CrimeStat IV* του Levine (έκδοση 4.02, National Institute of Justice),
  κεφάλαιο προς κεφάλαιο, σε ένα προσομοιωμένο μοτίβο περιστατικών
  (`cgstat()`, `gmoran()`, `nnidx()`, `fzmode()`, `nnhclu()` και 5 ακόμη).
* Γεωστατιστική και χωρική επιδημιολογία: βαριογράμματα και kriging, και
  μοντέλα ρυθμών σε επίπεδο περιοχής με χωρική εξάρτηση (`vgemp()`,
  `vgfit()`, `okrge()`, `bkrig()`, `krigcv()` και 19 ακόμη).
* Εργαλεία εκτίμησης κινδύνου και προγνωστική αστυνόμευση: δικαιοσύνη
  (fairness) μιας βαθμολογίας κινδύνου μεταξύ ομάδων, η βαθμονόμησή της,
  και έλεγχοι ενός κανόνα προγνωστικής αστυνόμευσης (`fairdf()`,
  `tmpaud()`, `calaud()`, `scrdsp()`, `lipaud()` και 32 ακόμη).
* Προβλέψεις κινδύνου με στατιστική μάθηση: πρόβλεψη μιας δυαδικής
  έκβασης (αποτυχία μετά την αποφυλάκιση) από προβλεπτικές μεταβλητές
  ποινικού ιστορικού με τις διαδικασίες του Berk (2016) (`cartr()`,
  `rfcls()`, `cnftab()`, `sgbst()`, `xpimp()` και 1 ακόμη).
* Μετρήσεις, ρυθμοί, συγκέντρωση και δημοσιευμένοι πίνακες: παλινδρόμηση
  μετρήσεων, τυποποιημένοι ρυθμοί, πίνακες συνάφειας, συγκέντρωση της
  εγκληματικότητας, ο σκοτεινός αριθμός και πίνακες δημοσιευμένοι σε
  κλάσεις (`cntreg()`, `grprr()`, `dastd()`, `sirex()`, `ctabx()` και 11
  ακόμη).
* Πίνακες μεταβολών, απόκλιση μεταξύ εκδόσεων και χάρτες περιοχών: πίνακες
  έτος προς έτος σε διάφορες μορφές, έλεγχοι ότι μια νέα έκδοση δεδομένων
  εξακολουθεί να μοιάζει με την προηγούμενη, και έλεγχοι ενός χάρτη
  περιοχών (`yoysmry()`, `yoywr()`, `drftks()`, `drftpsi()`, `drftchisq()`
  και 4 ακόμη).
* Περιγραφή ενός πίνακα και διατήρηση των κατηγοριών του ακέραιων: προφίλ
  ενός data frame, πίνακες συχνοτήτων και συσχετίσεων, και προστασίες
  έναντι κατηγοριών που αλλάζουν σιωπηλά (`profcols()`, `inlhist()`,
  `freqtbl()`, `cortbl()`, `topcors()` και 20 ακόμη).
* Μαθητές (learners), προρυθμίσεις και δεδομένα μεγαλύτερα από τη μνήμη:
  ποινικοποιημένη παλινδρόμηση και δάση γραμμένα μέσα στο πακέτο, έλεγχοι
  πριν από την προσαρμογή ενός μοντέλου, και περιλήψεις δεδομένων που
  διαβάζονται σε ένα πέρασμα (`enpath()`, `lgtreg()`, `rfor()`, `suplrn()`,
  `cartr()` και 31 ακόμη).
* Αιτιακές εκτιμήσεις και παλινδρόμηση ασυνέχειας: double machine learning,
  εξισορρόπηση, ευαισθησία μιας εκτίμησης σε ό,τι δεν μετρήθηκε, και
  παλινδρόμηση ασυνέχειας (regression discontinuity) (`dmlx()`,
  `ulcate()`, `cbatt()`, `smdbal()`, `evlx()` και 22 ακόμη).
* Πειράματα και αξιολόγηση πολιτικών: τυχαιοποίηση, ισχύς, έλεγχοι
  διάψευσης, διαφορά στις διαφορές, μελέτες γεγονότων και συνθετικοί
  έλεγχοι (`rndalc()`, `blkprm()`, `pwranv()`, `pwrsim()`, `falsctl()` και
  16 ακόμη).
* Γεγονότα στον χρόνο: μετάδοση, τάσεις και επιχειρήσεις: αυτοδιεγειρόμενες
  διαδικασίες, τάσεις, σημεία αλλαγής, ανάλυση επιβίωσης, προβλέψεις και οι
  υπόλοιπες μέθοδοι για γεγονότα στον χρόνο (`hwkfit()`, `hwkres()`,
  `hwksim()`, `trndrr()`, `stpcp()` και 29 ακόμη).
* Πίνακες από έξω: οι έντεκα στήλες ενός πίνακα crimedata διαβασμένες στη
  μορφή του ίδιου του πακέτου, με κάθε στήλη που λείπει να κατονομάζεται
  στο σφάλμα (`crimesch()`, `clncolnms()`).
* Δειγματοληπτικές έρευνες και περιγραφικά στατιστικά: εκτιμήσεις ερευνών
  με τον σχεδιασμό τους, και τα περιγραφικά στατιστικά πάνω στα οποία
  χτίζεται το υπόλοιπο πακέτο (`svymx()`, `svypci()`, `svyqual()`,
  `rscchi()`, `strsmp()` και 21 ακόμη).
* Υγεία και ευημερία των αυτοχθόνων: πίνακες υγείας και ευημερίας των
  First Nations, των Inuit και των Métis (`sctidy()`, `scests()`,
  `qltyrcd()`, `limfrom()`, `indgap()` και 21 ακόμη).
* Ατμοσφαιρική ρύπανση και το αποτύπωμα ενός υπολογισμού: διασπορά ενός
  ρύπου, η επιβάρυνση της υγείας που αποδίδεται σε αυτόν, και το ενεργειακό
  κόστος και το κόστος σε άνθρακα της εκτέλεσης μιας ανάλυσης
  (`plmfld()`, `attrfrac()`, `mortdisp()`, `polbrdn()`, `polbrdarea()` και
  6 ακόμη).
* Περιβαλλοντική έκθεση και εγκληματικότητα: σχέδια που εκτιμούν την
  επίδραση μιας περιβαλλοντικής έκθεσης στην εγκληματικότητα (`ppmlfe()`,
  `ivfe()`, `ppmlcf()`, `expgmm()`, `windiv()` και 19 ακόμη).
* Περιβαλλοντικό έγκλημα, δεδομένα πάνελ και έρευνα και διάσωση: μοντέλα
  και έλεγχοι πάνελ που χρησιμοποιούνται για το περιβαλλοντικό έγκλημα, και
  η θεωρία αναζήτησης πίσω από ένα σχέδιο έρευνας και διάσωσης (`lmdix()`,
  `fepnl()`, `pcdtst()`, `gmmpnl()`, `wsctst()` και 3 ακόμη).
* Κλιμάκωση και ιδανικά σημεία (ideal points): δείκτες συμφωνίας και οι
  μέθοδοι κλιμάκωσης που τοποθετούν ψηφοφόρους, δικαστές ή στοιχεία πάνω σε
  μια ευθεία ή σε ένα επίπεδο (`votagr()`, `amscal()`, `bbscal()`,
  `optcls()`, `ordocl()` και 58 ακόμη).
* Πολυδιάστατη κλιμάκωση και η αβεβαιότητά της: κλασική, μετρική και
  διατακτική κλιμάκωση, σύγκριση Procrustes, ατομικές διαφορές και
  αβεβαιότητα bootstrap (`procrs()`, `indscl()`, `scboot()`).
* Εκθέσεις εποπτείας της αστυνομίας και ανοιχτά δεδομένα: ανάγνωση του
  κειμένου εκθέσεων εποπτείας της αστυνομίας σε πεδία, και φόρτωση πινάκων
  από την υπηρεσία ανοιχτών δεδομένων του έργου (`ovrtxt()`, `ovrdte()`,
  `ovrsch()`, `ovrpar()`, `ovrsoc()` και 8 ακόμη).
* Αποτυπώματα υποδημάτων, εικόνες και σύγκριση φωνής: σύγκριση
  αποτυπωμάτων υποδημάτων και εικόνων, και οι λόγοι πιθανοφάνειας της
  εγκληματολογικής σύγκρισης φωνής (`pngrd()`, `svgpng()`, `pnmrd()`,
  `shprep()`, `thrbin()` και 11 ακόμη).
* Αστυνομικές επιχειρήσεις, κυκλοφορία και μοντέλα τροχαίων: επιχειρησιακά
  και κυκλοφοριακά δεδομένα μιας αστυνομικής υπηρεσίας, διαλογή οδικής
  ασφάλειας και τα μοντέλα του αριθμού και της σοβαρότητας των τροχαίων
  (`erlq()`, `erlcmp()`, `erlcyc()`, `erlinf()`, `erlrel()` και 46 ακόμη).
* Βοηθητικά γραφημάτων, αποδείξεις και τα υπόλοιπα: τα κοινά βοηθητικά
  γραφημάτων του πακέτου, τα θεωρήματα πίσω από μια συνάρτηση, και οι
  συναρτήσεις που δεν περιέχει κανένας άλλος οδηγός (`plotevgrid()`,
  `plotcoh()`, `proof()`, `updchk()`, `hwpwr()`).

## Αλγόριθμοι

Κάθε μέθοδος εδώ είναι δημοσιευμένη και παρατίθεται στη σελίδα βοήθειάς
της. Αυτό που προσθέτει το πακέτο είναι μια προσεκτική υλοποίηση της
καθεμιάς: τα ορίσματα ελέγχονται στην R και ξανά στους μεταγλωττισμένους
πυρήνες, οι ποσότητες που στον προφανή τύπο υπερχειλίζουν ή υφίστανται
απαλοιφή υπολογίζονται σε ευσταθή μορφή, και οι περισσότερες συναρτήσεις
στηρίζονται σε ταυτότητες ή φράγματα αποδεδειγμένα σε Lean, τα οποία
κατονομάζει η `proof()`.

## Ταχύτητα

Το `dev/bench.R` χρονομετρά κάθε συνάρτηση έναντι κάθε άλλου πακέτου που
βρέθηκε να υπολογίζει την ίδια ποσότητα, σε σταθερές εισόδους με ορισμένο
seed και σε μεγέθη που συναντώνται στην πράξη, αφού ελέγξει ότι τα δύο
δίνουν τις ίδιες τιμές· το `dev/bench-net.R` κάνει το ίδιο για τις
συναρτήσεις δικτύων. Η αναζήτηση αυτών των πακέτων, με τον λόγο για τον
οποίο κάθε υποψήφιο υπολογίζει ή δεν υπολογίζει την ίδια ποσότητα, είναι
το [inst/bench/counterparts.csv](https://github.com/rootcoder007/crimlab/blob/main/inst/bench/counterparts.csv)
(γραμμένο από το `dev/cpart.R`). Όπου κανένα πακέτο δεν υπολογίζει μια
ποσότητα, η συνάρτηση χρονομετρείται έναντι του rmorie ή μιας υλοποίησης
του τύπου σε base R. Οι πίνακες, με το μηχάνημα, το φορτίο του σε κάθε
εκτέλεση και τη διασπορά σε τρεις εκτελέσεις, είναι το
[inst/bench/bench.md](https://github.com/rootcoder007/crimlab/blob/main/inst/bench/bench.md) (και το `bench.csv`) και το
`inst/bench/net.csv`. Οι παρακάτω λίστες γράφονται από τα ίδια σενάρια με
βάση αυτούς τους πίνακες. Οι χωρικές συναρτήσεις και οι μαθητές έχουν δικούς
τους πίνακες ταχύτητας, `inst/bench/sp.csv` (`dev/bench-sp.R`) και
`inst/bench/dml.csv`· και οι τρεις ονομάζουν τις στήλες τους με τον ίδιο
τρόπο.

<!-- bench start: written by dev/bench.R -->
Ταχύτερες, κατά τουλάχιστον ένα δέκατο, από κάθε άλλο πακέτο που βρέθηκε να υπολογίζει την ίδια ποσότητα, σε κάθε χρονομετρημένο μέγεθος: `gtmp()`, `mixlr()`, `cllr()`, `cllrmin()`, `eceplt()`, `clrsmp()`.

Όχι ταχύτερες από άλλο πακέτο σε κάποιο χρονομετρημένο μέγεθος: `kinidx()`, `patidx()`, `lrcal()`.

Δεν βρέθηκε άλλο πακέτο που να υπολογίζει την ίδια ποσότητα, άρα καμία δήλωση ταχύτητας έναντι των άλλων: `vodtst()`, `orrisk()`, `outtst()`, `dspbm()`, `dyadrt()`, `expbnd()`, `misrd()`, `rtmhs()`, `incap()`, `incapr()`, `sellab()`, `losbnd()`, `sntbnd()`, `hzdsel()`, `lrpost()`, `dbsrch()`, `tipplt()`, `proof()`. Από αυτές, σε σύγκριση με το rmorie: ταχύτερες σε κάθε χρονομετρημένο μέγεθος: `vodtst()`, `orrisk()`, `outtst()`, `dspbm()`, `dyadrt()`, `expbnd()`, `misrd()`, `rtmhs()`, `incapr()`, `sellab()`, `losbnd()`, `sntbnd()`, `hzdsel()`· όχι ταχύτερη σε κάποιο μέγεθος: `incap()`. Σε σύγκριση με μια υλοποίηση του τύπου σε base R: ταχύτερες σε κάθε χρονομετρημένο μέγεθος: `dbsrch()`, `proof()`· όχι ταχύτερες σε κάποιο μέγεθος: `lrpost()`, `tipplt()`.
<!-- bench end -->

<!-- netbench start: written by dev/bench-net.R -->
Δίκτυα, έναντι των igraph, sna, tnet και netmem: ταχύτερες, κατά τουλάχιστον ένα δέκατο, από κάθε πακέτο που υπολογίζει το ίδιο μέτρο, σε κάθε χρονομετρημένο μέγεθος, μετρώντας μόνο το μέτρο σε έναν γράφο που το άλλο πακέτο έχει ήδη κατασκευάσει: `ntcls()`, `ntevc()`, `ntcmp()`, `ntlvn()`, `ntmod()`, `ntbrk()`, `coofg()`. Όχι ταχύτερες σε κάποιο μέγεθος με αυτή τη μέτρηση: `ntdeg()`, `ntbtw()`, `ntcore()`· από αυτές, μετρώντας και την κατασκευή του γράφου του άλλου πακέτου από τις ίδιες ετικέτες, την οποία περιλαμβάνει ο χρόνος του crimlab, ταχύτερη σε κάθε μέγεθος: `ntcore()`. Δεν βρέθηκε άλλο πακέτο: `ntchg()`.
<!-- netbench end -->

## Κύκλος ζωής

Πειραματικό: τα ονόματα των συναρτήσεων, τα ορίσματα και τα αποτελέσματα
μπορεί να αλλάξουν πριν από την έκδοση 1.0. Το `NEWS.md` καταγράφει κάθε
αλλαγή.

## Εγκατάσταση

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

Για να ενημερώσετε την εντολή αργότερα, εκτελέστε `crimlab update`:
αναβαθμίζει ένα αντίγραφο Homebrew με το brew, κατονομάζει τον διαχειριστή
πακέτων στον οποίο ανήκει οποιοδήποτε άλλο πακεταρισμένο αντίγραφο, και
αντικαθιστά ένα αντίγραφο που δημιούργησαν τα σενάρια εγκατάστασης με τη
νεότερη έκδοση, ελεγμένη έναντι του υπογεγραμμένου `SHA256SUMS` της. Όταν το
GitHub δεν είναι προσβάσιμο, τα αρχεία της έκδοσης διατίθενται επίσης στο
`https://crimlab.dev/rel` (ένα ημερήσιο αντίγραφο της τελευταίας
έκδοσης)· το `CRIMLAB_BASE=https://crimlab.dev/rel` στρέφει εκεί τα
σενάρια εγκατάστασης.

Java (Maven Central): `io.github.rootcoder007:crimlab`. Debian, Ubuntu και openSUSE: τα [αποθετήρια του openSUSE Build Service](https://build.opensuse.org/package/show/home:rootcoder007/crimlab) (εντολές στο `crimlab.dev`).

Το πακέτο R χρειάζεται έναν μεταγλωττιστή C++17 και κανένα πακέτο R πέρα
από όσα συνοδεύουν την R.

Τα προγράμματα C και C++ συνδέονται απευθείας με τους ίδιους πυρήνες — δείτε
το [Χρήση από C και C++](#using-it-from-c-and-c) παρακάτω.

<a id="using-it-from-c-and-c"></a>

## Χρήση από C και C++

Η R είναι μία διεπαφή προς τους πυρήνες, όχι προϋπόθεση για αυτούς. Κάθε
στατιστικό είναι μια απλή συνάρτηση C στο `src/crimlab.h` — καμία εξαίρεση
δεν διασχίζει το όριο, καμία μνήμη δεν δεσμεύεται εκ μέρους σας, και τίποτα
σε αυτό δεν γνωρίζει για την R. Το πρόγραμμα γραμμής εντολών και το πακέτο
R καλούν τις ίδιες συναρτήσεις.

Δύο τρόποι χρήσης:

```bash
# CMake
find_package(crimlab REQUIRED)
target_link_libraries(app PRIVATE crimlab::crimlab)
```

```sh
# pkg-config
cc $(pkg-config --cflags crimlab) app.c $(pkg-config --libs crimlab) -o app
```

Και οι δύο χρειάζονται τη βιβλιοθήκη μεταγλωττισμένη και εγκατεστημένη μία
φορά:

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
sudo cmake --install build            # lib, header, .pc and CMake config
```

Το `make -C cli install` κάνει την ίδια δουλειά χωρίς CMake και είναι αυτό
που χρησιμοποιούν τα πακέτα των διανομών. Και τα δύο εγκαθιστούν το
`crimlab.h` κάτω από το `include/crimlab/`, οπότε η γραμμή συμπερίληψης
είναι `#include <crimlab.h>`.

Ένα πλήρες πρόγραμμα, ελεγμένο με την εγκατεστημένη βιβλιοθήκη:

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

Τρεις ιδιότητες της διεπαφής, τις οποίες δηλώνει όλες η κεφαλίδα και
δοκιμάζει ο έλεγχος στο `tests/`:

- **Κωδικοί επιστροφής, όχι εξαιρέσεις.** `CLAB_OK` και `CLAB_EARG`,
  `CLAB_EDOM`, `CLAB_EINTR`, `CLAB_ENOMEM`· η `clab_strerror(code)` δίνει
  την περιγραφή με λέξεις. Ένα λανθασμένο όρισμα είναι μια τιμή που
  ελέγχετε, ποτέ longjmp ή throw.
- **Ο καλών κατέχει κάθε πίνακα.** Οι είσοδοι είναι δείκτες που περνάτε,
  οι έξοδοι είναι δείκτες που δεσμεύετε εσείς. Η βιβλιοθήκη δεν δεσμεύει
  τίποτα που πρέπει να αποδεσμεύσετε.
- **Οι διακοπές είναι δικές σας.** Η `clab_onintr(f, ev)` δέχεται ένα
  κατηγόρημα που ελέγχουν οι μακροσκελείς βρόχοι· έτσι φτάνει το Ctrl-C της
  R σε έναν πυρήνα επαναδειγματοληψίας. Ένας ξενιστής C ή C++ περνά το δικό
  του, ή NULL για να μη σταματά ποτέ.

Η `clab_jrun(name, json)` είναι το άλλο σημείο εισόδου: ολόκληρη η
επιφάνεια της γραμμής εντολών ως μία κλήση, δηλωμένη στο `jrun.h` δίπλα
της, που επιστρέφει απάντηση σε JSON. Χρησιμοποιήστε τη όταν θέλετε τον
χειρισμό ορισμάτων και τις προρυθμίσεις του `crimlab`· χρησιμοποιήστε τις
συναρτήσεις `clab_*` όταν θέλετε τους αριθμούς.

## Παραδείγματα

### Ανισότητες στην αστυνόμευση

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

### Ποσοστά εξιχνίασης

```r
# both offence types clear better in B, yet B's aggregate rate is lower
clrsmp(clra = c(minor = 90, serious = 20), reca = c(minor = 100, serious = 50),
       clrb = c(minor = 19, serious = 60), recb = c(minor = 20, serious = 140))
```

### Σωφρονιστικό σύστημα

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

### Στατιστικά ταύτισης DNA

```r
# match probability with the Balding-Nichols correction
gtmp(p = c(D3 = 0.1, vWA = 0.2), q = c(0.3, NA), hom = c(FALSE, TRUE),
     theta = 0.03)

# a likelihood ratio needs a prior before it is a probability
lrpost(lr = 1e6, prior = 1 / 5e6)

# a match found by searching a database
dbsrch(mp = 1e-9, n = 5e6, pop = 3e7)
```

### Συγγένεια, πατρότητα και μείγματα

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

### Απόδοση λόγων πιθανοφάνειας

```r
same <- c(50, 200, 8, 0.5)
diff <- c(0.01, 0.2, 1.5, 0.001)
cllr(same, diff)
cllrmin(same, diff)
lrcal(same, diff)
tipplt(same, diff)
eceplt(same, diff)
```

### Δίκτυα συνεργατικής παραβατικότητας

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

### Χωρική είσοδος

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

Οι επίπεδες συναρτήσεις υποθέτουν καρτεσιανές συντεταγμένες σε μία μονάδα
μήκους και επιστρέφουν μήκη σε αυτή τη μονάδα· οι συναρτήσεις με όρισμα
`lonlat` προβάλλουν μόνες τους το γεωγραφικό μήκος και πλάτος σε μέτρα (με
ισεμβαδική προβολή γύρω από το κέντρο των σημείων) και επιστρέφουν κέντρα
σε μοίρες· οι συναρτήσεις που δέχονται ένα ορθογώνιο μελέτης (`win`)
δέχονται μόνο επίπεδες συντεταγμένες. Όλες είναι δισδιάστατες.

### Θερμά σημεία, χωροχρόνος και διαδρομή προς το έγκλημα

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


### Χωρικά βάρη και αυτοσυσχέτιση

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
### Near repeats, θερμά σημεία, σαρώσεις και χωρική παλινδρόμηση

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

### Εργαλεία εκτίμησης κινδύνου, ίχνη, χρόνος και διαλογή δεδομένων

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

### Έλεγχοι εργαλείων εκτίμησης κινδύνου και προγνωστικής αστυνόμευσης

```r
d <- fairsim(4000, nareas = 24, bias = 0.5, seed = 1)  # a known disparity
fairdf(d$det, d$group, base = "A")$tab[, c("group", "dp", "di", "dilo", "dihi")]
calaud(d$area, d$risk, d$det, d$group, nperm = 499, seed = 1)$groups
scrdsp(d$risk, d$group)$anova
nsbnd(c(a = 0.35, b = 0.55), a = 0.1, b = 0.2)$pairs   # ordered under noise?
impfpr(p = c(a = 0.3, b = 0.5), ppv = 0.6, fnr = 0.25)  # Chouldechova
oaxbd(d$risk, d$truth, d$group, ref = "A")$dec
```

### Έλεγχος εκθέσεων και εισόδων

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

### Αποδείξεις

```r
proof("vodtst")
```

## Έλεγχος των αποδείξεων

Τα αρχεία Lean 4 βρίσκονται στο `inst/lean` (εγκαθίστανται κάτω από το
`system.file("lean", package = "crimlab")`). Με εγκατεστημένο το
[elan](https://github.com/leanprover/elan):

```sh
cd inst/lean
lake exe cache get   # prebuilt Mathlib, about 5 GB
lake build
```

Μια μεταγλώττιση χωρίς σφάλμα και χωρίς `sorry` αποτελεί τον έλεγχο.

## Ευχαριστίες

Το crimlab πατά στους ώμους των ερευνητών που χαρτογράφησαν αυτό το πεδίο
πολύ πριν από αυτό. Οι μέθοδοι είναι δικές τους, κάθε σελίδα βοήθειας
κατονομάζει την πηγή, και όπου το έργο τους διαμόρφωσε το πακέτο πέρα από
όσα μπορεί να αποδώσει μια παραπομπή, κατονομάζεται παρακάτω.

* Οι εκτιμητές της ψυχικής ευεξίας των αυτοχθόνων ακολουθούν τα πλαίσια
  της καθηγήτριας Suzanne Stewart (Yellowknives Dene First Nation) και της
  καθηγήτριας Angela Mashford-Pringle (Timiskaming First Nation), του
  Waakebiness-Bryce Institute for Indigenous Health στη Dalla Lana School
  of Public Health του Πανεπιστημίου του Τορόντο. Κάθε σφάλμα στη μετατροπή
  των πλαισίων τους σε εκτιμητές βαραίνει το πακέτο, όχι τις ίδιες.
* Οι συναρτήσεις αξιολόγησης πολιτικών και τα γραφήματά τους (μελέτες
  γεγονότων, κλιμακωτή υιοθέτηση, το πάνελ Goodman-Bacon, εκβάσεις κοορτών,
  έλεγχοι leave-one-out και μεταθέσεων) ακολουθούν τα σχέδια των μελετών
  της καθηγήτριας Ángela Zorro Medina για τη μεταρρύθμιση της ποινικής
  δικονομίας (Zorro Medina 2020· Acosta, Mejia και Zorro Medina 2023).
* Η `gologt()` προσαρμόζει διατακτικά logit των οποίων οι κλίσεις μπορεί
  να διαφέρουν ανά κατώφλι, αθροιστικά ή γειτονικών κατηγοριών. Οι
  `acatlg()` και `bayord()` (και η `gologt(fam = "acat")`) προσαρμόζουν τη
  μορφή γειτονικών κατηγοριών, με μέγιστη πιθανοφάνεια και με δείγματα από
  την εκ των υστέρων κατανομή· είναι η μορφή της οποίας οι προβλεπόμενες
  πιθανότητες αναπαράγουν εκείνες που δημοσιεύουν οι O'Connell και Laniyonu
  (2025) για τα επίπεδα εκτίμησης κινδύνου στις ομοσπονδιακές φυλακές του
  Καναδά. Οι έλεγχοι χωρικής εξάρτησης στα κατάλοιπα περιοχών (`gmoran()`,
  `lmspd()`) ακολουθούν τη χρήση που έκανε ο καθηγητής Ayobami Laniyonu
  (2018) του δείκτη I του Moran και των ελέγχων πολλαπλασιαστή Lagrange.
* Τα μέτρα αποθέματος και ροής ενός πληθυσμού κρατουμένων (`stkflw()`:
  μέσος ημερήσιος πληθυσμός, μέση διάρκεια παραμονής και η ταυτότητα που
  τα συνδέει) είναι εκείνα του *A Manual of Statistical Sampling Methods for
  Corrections Planners* του Lakner (1976).
* Η `mndla()` διαβάζει τις τοποθετήσεις σε απομόνωση υπό το πρίσμα των
  Κανόνων Μαντέλα. Όπου καταγράφονται οι ώρες εκτός κελιού, προσφέρει τον
  επιχειρησιακό ορισμό που εφάρμοσαν η καθηγήτρια Jane B. Sprott και ο
  ομότιμος καθηγητής Anthony N. Doob στις παραμονές στις Structured
  Intervention Units του Καναδά ([Sprott και
  Doob 2021](https://www.crimsl.utoronto.ca/sites/www.crimsl.utoronto.ca/files/TortureSolitarySIUsSprottDoob23Feb2021_0.pdf))·
  η ανάγνωση των πινάκων απομόνωσης του Οντάριο, που δημοσιεύουν διάρκειες
  και ειδοποιήσεις, είναι του ίδιου του πακέτου. Οι εκθέσεις τους, και το
  έργο του Structured Intervention Unit Implementation Advisory Panel του
  οποίου προήδρευσε ο καθηγητής Doob, τροφοδότησαν τις αναλύσεις των
  πινάκων του Οντάριο εδώ. Οι προρυθμίσεις στους πίνακες της ένορκης
  βεβαίωσης (affidavit) του καθηγητή Doob στην υπόθεση *Canadian Civil
  Liberties Association et al. v. The Attorney General of Canada* (Federal
  Court file T-539-20, 2020) αναπαράγουν τις αναλύσεις του για τις
  αποφυλακίσεις, τη ροή των κρατουμένων και την ηλικία (`grprr()`,
  `stkflw()`)· το ερώτημά του, αν η φυλάκιση ακολουθεί την
  εγκληματικότητα, τίθεται σε δύο χρονοσειρές από τις `xcser()` και
  `stpcp()`. Οι `rvwtim()`, `entcmp()` και `dmvar()` κάνουν γενικές
  συναρτήσεις τις αναλύσεις των Sprott και Doob (2021) και των Sprott, Doob
  και Iftene (2021) για τις αναθεωρήσεις, τις ώρες εκτός κελιού και τις
  αποφάσεις των Independent External Decision Makers.
* Οι προρυθμίσεις διαβάζουν πίνακες που δημοσιεύουν δημόσιοι φορείς: το
  Ministry of the Solicitor General του Οντάριο (απομόνωση και θάνατοι υπό
  κράτηση, από το Offender Tracking Information System), η Special
  Investigations Unit, η Toronto Police Service, η Correctional Service of
  Canada και η Statistics Canada. Ο έλεγχος μιας αναφερόμενης αντίθεσης
  έναντι κάθε επισήμανσης του πίνακά της (`relchk()`) αντλεί την περίπτωσή
  του από τη διόρθωση που δημοσίευσε η Ontario Human Rights Commission το
  2023.
* Τα αποτελέσματα ελέγχθηκαν έναντι αυτών των πακέτων R, και η ταχύτητα
  συγκρίθηκε με αυτά: bacondecomp, cobalt, DasGuptR, data.table, ddml,
  DemoDecomp, did, DRDID, EValue, Familias, fixest, forensim, forrel,
  geosphere, glmnet, grf, igraph, MatchIt, mlr3, netmem, paramlink,
  pedtools, ranger, relSim, sna, spatstat, spdep, SuperLearner, survey,
  tmle, tnet και WeightIt.

Ευχαριστίες επίσης στους ανθρώπους που αφιέρωσαν τον χρόνο τους: στον Uwe
Ligges και τους συναδέλφους του στο CRAN· στον Jeroen Ooms, για το
R-universe· στους Mark Padgham και Mauro Lepore, στην αξιολόγηση του
rOpenSci, των οποίων οι αξιολογήσεις και τα εργαλεία διαμόρφωσαν τους
ελέγχους εδώ· στην κοινότητα του Fedora, και ιδιαίτερα στους διαχειριστές
συστημάτων της, για τη βοήθειά τους με το COPR· στους συντηρητές των CRAN
Task Views και των συλλογών πακέτων των διανομών που απάντησαν στα αιτήματα
και τα εξέτασαν· και σε όλους όσοι αξιολόγησαν αυτή τη δουλειά πριν γίνει
πακέτο.

Ευχαριστίες στις University of Toronto Libraries για την πρόσβαση στη
βιβλιογραφία στην οποία στηρίζεται αυτό το πακέτο.

Και στον Thomas (Tom) Buckley-Houston, του οποίου το Tattoy σπρώχνει τις διεπαφές κειμένου πιο πέρα απ' όσο επιχειρούν οι περισσότεροι από εμάς· στον René Rebe, του οποίου το T2 SDE κρατά ζωντανή μια ανεξάρτητη διανομή· και στον Frank Lemanschik, του οποίου το Awesome-OS έδειξε ενδιαφέρον να πακετάρει αυτή τη δουλειά: επειδή κρατούν όρθια την άβολη, ανεξάρτητη άκρη αυτού του οικοσυστήματος, και για τις συζητήσεις που ακολουθούν όταν η βιβλιοθήκη εμφανιστεί εκεί.


## Παραπομπή

> Ruhela, V. S. *crimlab: Statistical Toolkit for Criminology and Sociolegal Research.*
> R package. <https://github.com/rootcoder007/crimlab>

Το `citation("crimlab")` δίνει αυτή την εγγραφή με το έτος και την έκδοση
του εγκατεστημένου πακέτου.

## Άδεια

Copyright 2026 Vansh Singh Ruhela (`rootcoder007`). GNU General Public
License, version 3 or later· δείτε το `COPYING`. Το αναγνωριστικό SPDX
είναι `GPL-3.0-or-later`.

## Python και άλλες γλώσσες

Το `py/` περιέχει ένα πακέτο Python, επίσης με το όνομα crimlab, που
μεταγλωττίζει τους ίδιους πυρήνες από το `src/` και δίνει τις ίδιες
συναρτήσεις, τα ίδια ονόματα ορισμάτων και τα ίδια αποτελέσματα, εκτός από
τέσσερις συναρτήσεις που υπάρχουν μόνο στην R: `frmdl()`, `lrmdl()`,
`gaopt()` και `rfimp()`. Οι έλεγχοί του επαληθεύουν κάθε αριθμό έναντι του
πακέτου R. Δεν έχει εξαρτήσεις χρόνου εκτέλεσης. Εγκαταστήστε το με `pip
install crimlab`, ή από κλώνο με `pip install ./py`· δείτε το `py/README.md`
για το πώς αντιστοιχίζονται οι είσοδοι κατ' όνομα και για τις λίγες
διαφορές από την R.

Η τεκμηρίωση κάθε συνάρτησης σε κάθε γλώσσα είναι η σελίδα βοήθειάς της
στην R: το `help(crimlab.vodtst)` στην Python (τύποι σε LaTeX,
`.. math::`), το `go doc crimlab.Vodtst`, το Javadoc του
`Fns.vodtst(json)`, η τυποποιημένη προεπιλεγμένη εξαγωγή του πακέτου npm
και η τεκμηρίωση της Rust (τύποι στοιχειοθετημένοι από το KaTeX στο
docs.rs) περιέχουν τον συμβολισμό, τους τύπους, τη διακύμανση, τον
αλγόριθμο, τις υποθέσεις και τις αναφορές της· το `crimlab help FN` τα
τυπώνει για τη γραμμή εντολών, και το `man crimlab-fn` τα περιέχει όλα.

Το `cli/` κατασκευάζει το πρόγραμμα γραμμής εντολών `crimlab` και τη
βιβλιοθήκη libcrimlab, της οποίας το μοναδικό σημείο εισόδου `clab_jrun()`
(`cli/jrun.h`) εκτελεί μια συνάρτηση του πακέτου με το όνομά της στην R,
με τα ορίσματά της ως αντικείμενο JSON, και επιστρέφει το αποτέλεσμά της ως
JSON, με τους ελέγχους και τα μηνύματα της R. Τα πακέτα Go, Rust, Java και
JavaScript κάτω από το `bindings/` την καλούν, όπως και οι περισσότερες
συναρτήσεις του πακέτου Python. Περιέχει κάθε εξαγόμενη συνάρτηση του
πακέτου R εκτός από επτά που υπάρχουν μόνο στην R: `frmdl()`, `lrmdl()`,
`gaopt()`, `rfimp()` και το μητρώο συνεδρίας των επιχειρησιακών
προρυθμίσεων (`opsreg()`, `opsdel()`, `opswr()`). Και η `plot()` ενός
αποτελέσματος είναι μόνο της R· οι άλλες συναρτήσεις γραφημάτων
επιστρέφουν σε κάθε γλώσσα τα δεδομένα που σχεδιάζουν. Η `plotsvg` τα
σχεδιάζει ως SVG και η `plotpng` ως PNG (`scale`, `dpi`, `file`), με τον
ψηφιοποιητή (rasteriser) και τη γραμματοσειρά πινελιών (stroke font) του
ίδιου του πακέτου· η `svgpng` μετατρέπει το κείμενο SVG αυτών των
γραφημάτων σε PNG. Το `crimlab -l` απαριθμεί τις συναρτήσεις που περιέχει
και τα ορίσματά τους, και το `cli/test.tsv` περιέχει τις τιμές που δίνει
γι' αυτές το πακέτο R (`dev/clref.R`), έναντι των οποίων ελέγχεται κάθε
διεπαφή. Μια προειδοποίηση που θα έδινε η R επιστρέφεται στο αποτέλεσμα ως
`warnings`, ένας πίνακας με τα μηνύματά της. Εκτός R, ένας πίνακας (matrix)
είναι ένας πίνακας (array) των γραμμών του, χωρίς ονόματα γραμμών ή
στηλών, οπότε ένα αποτέλεσμα ονομάζει τις στήλες του όπως η R για έναν
πίνακα χωρίς ονόματα· και ένα όρισμα που η R δέχεται ως συνάρτηση (το
`stat` της `bandx()`) δεν έχει αντίστοιχο.

    crimlab orrisk --or 2 --rate 0.1 --share 0.3
    echo '{"from": ["a", "a", "b"], "to": ["b", "c", "c"]}' | crimlab ntdeg -j

Μια συνάρτηση της οποίας το αποτέλεσμα είναι τυχαίο δέχεται `seed` εκτός R,
όπου δεν υπάρχει γεννήτρια της R από την οποία να αντληθεί.

<!-- source: README.md SHA256 4bd7302bcbdd3f507002e010dbe43d7d60b5bb97c26eb599228d1018b0031e0b -->
