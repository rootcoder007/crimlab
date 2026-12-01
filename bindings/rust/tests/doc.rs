// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//! The doc comments build.rs writes carry the formulas (LaTeX for KaTeX)
//! and the references of the R help pages (fdoc.md, made by dev/rdoc.R).

const FNS: &str = include_str!(concat!(env!("OUT_DIR"), "/fns.rs"));

fn doc(name: &str) -> String {
    let end = FNS.find(&format!("pub fn {name}(")).expect("no such function");
    let start = FNS[..end].rfind("pub fn ").map_or(0, |i| i + FNS[i..].find('\n').unwrap());
    FNS[start..end].replace("/// ", "").replace("///", "")
}

#[test]
fn formulas_and_references() {
    for (n, f, doi) in [
        ("vodtst", r"\\frac\{D\_g \/ D\_r\}\{N\_g \/ N\_r\}", "10.1198/016214506000000168"),
        ("tfrp", r"\\prod\_\{h\=1\}\^\{H\}", "10.1016/S1355-0306(98)72068-4"),
        ("bnet", r"P\(x\_v \\mid x\_\{\\mathrm\{pa\}\(v\)\}\)", "10.1111/j.2517-6161.1988.tb01721.x"),
        ("abcbf", r"\\frac\{A\_0\(t\)\}\{A\_1\(t\)\}", "10.1145/42372.42381"),
    ] {
        let d = doc(n).split_whitespace().collect::<Vec<_>>().join(" ");
        assert!(d.contains(r"\$\$"), "{n}: no displayed formula");
        assert!(d.contains(f), "{n}: lacks {f}");
        assert!(d.contains(&format!("https://doi.org/{doi}")), "{n}: lacks its DOI");
    }
}
