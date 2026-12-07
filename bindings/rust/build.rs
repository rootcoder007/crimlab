// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//! Compiles the crimlab kernels into the crate: every .cpp of src/ that
//! does not include R's headers (the rule py/setup.py follows) and
//! cli/jrun.cpp, from the repository when the crate sits in it, else from
//! vendor/ (tools/vendor.sh). Writes one Rust function per entry of the
//! table in jrun.cpp, so the functions here are those of clab_jrun(),
//! each documented by its entry of fdoc.md (dev/rdoc.R writes it from
//! the R help pages).

use std::fs;
use std::path::{Path, PathBuf};

fn dirs() -> (PathBuf, PathBuf) {
    let me = PathBuf::from(std::env::var("CARGO_MANIFEST_DIR").unwrap());
    let top = me.join("..").join("..");
    if top.join("src").join("crimlab.h").is_file() && top.join("cli").join("jrun.cpp").is_file() {
        return (top.join("src"), top.join("cli"));
    }
    let v = me.join("vendor");
    if !v.join("src").join("crimlab.h").is_file() {
        panic!("crimlab: vendor/ is missing and ../../src is not here (run tools/vendor.sh)");
    }
    (v.join("src"), v.join("cli"))
}

fn rbound(f: &Path) -> bool {
    let s = fs::read_to_string(f).unwrap();
    s.lines().any(|l| {
        let t: String = l.chars().filter(|c| !c.is_whitespace()).collect();
        ["R.h", "Rinternals.h", "Rmath.h", "R_ext/", "rchk.h"]
            .iter()
            .any(|h| t.starts_with(&format!("#include<{h}")) || t.starts_with(&format!("#include\"{h}")))
    })
}

fn main() {
    let (src, cli) = dirs();
    let mut files: Vec<PathBuf> = fs::read_dir(&src)
        .unwrap()
        .map(|e| e.unwrap().path())
        .filter(|p| p.extension().is_some_and(|x| x == "cpp") && !rbound(p))
        .collect();
    files.sort();
    files.push(cli.join("jrun.cpp"));
    // the transport of the network clients (cli/web.cpp): https through a
    // system libnoqtis built with NQTLS (feature `noqtis`: pkg-config, or
    // NOQTIS_DIR=its prefix), through the system's libcurl loaded at run
    // time (feature `curl`), else none: saved answers and jweb()'s fetch
    files.push(cli.join("web.cpp"));
    let mut b = cc::Build::new();
    b.cpp(true).include(&src).include(&cli).warnings(false).files(&files);
    if std::env::var_os("CARGO_FEATURE_CURL").is_none() {
        b.define("CLAB_NODL", None);
    }
    if std::env::var_os("CARGO_FEATURE_NOQTIS").is_some() {
        b.define("CLAB_NOQTIS", None);
        let pc = std::process::Command::new("pkg-config").args(["--cflags", "--libs", "--static", "noqtis"]).output();
        let flags = match (std::env::var("NOQTIS_DIR"), pc) {
            (Ok(d), _) => format!("-I{d}/include -L{d}/lib -lnoqtis"),
            (_, Ok(o)) if o.status.success() => String::from_utf8_lossy(&o.stdout).into_owned(),
            _ => panic!("crimlab: the feature `noqtis` needs libnoqtis (pkg-config noqtis, or NOQTIS_DIR)"),
        };
        for f in flags.split_whitespace() {
            if let Some(i) = f.strip_prefix("-I") {
                b.include(i);
            } else if let Some(l) = f.strip_prefix("-L") {
                println!("cargo:rustc-link-search=native={l}");
            } else if let Some(l) = f.strip_prefix("-l") {
                println!("cargo:rustc-link-lib={}{l}", if l == "noqtis" { "static=" } else { "" });
            }
        }
        if std::env::var("CARGO_CFG_TARGET_OS").as_deref() == Ok("windows") {
            println!("cargo:rustc-link-lib=ws2_32");
        }
    }
    if b.get_compiler().is_like_msvc() {
        b.flag("/std:c++17").flag("/EHsc").flag("/bigobj");
    } else {
        // no fused multiply-add where the source has a product and a sum, as
        // the command line and the R package build: the results then match
        // the R reference on arm64 and macOS as on x86-64
        b.flag("-std=c++17").flag("-ffp-contract=off");
    }
    b.compile("crimlab");
    // dlopen() and the threads: outside libc in glibc before 2.34
    if std::env::var("CARGO_CFG_TARGET_OS").as_deref() == Ok("linux") {
        println!("cargo:rustc-link-lib=dl");
        println!("cargo:rustc-link-lib=pthread");
    }

    // the table of jrun.cpp: {"name", "args", f},
    let t = fs::read_to_string(cli.join("jrun.cpp")).unwrap();
    let a = t.find("const Ent ents[] = {").expect("crimlab: no table in jrun.cpp");
    // fdoc.md: "@@ name", then the documentation of that function
    let me = PathBuf::from(std::env::var("CARGO_MANIFEST_DIR").unwrap());
    let fd = fs::read_to_string(me.join("fdoc.md")).unwrap_or_default();
    let mut docs = std::collections::HashMap::new();
    let mut cur: Option<&str> = None;
    for l in fd.lines() {
        if let Some(n) = l.strip_prefix("@@ ") {
            cur = Some(n);
        } else if let Some(n) = cur {
            let d: &mut String = docs.entry(n).or_default();
            *d += if l.is_empty() { "///\n".to_string() } else { format!("/// {l}\n") }.as_str();
        }
    }
    let mut out = String::from("// Made by build.rs from the table of cli/jrun.cpp and fdoc.md.\n");
    for l in t[a..].lines().skip(1).take_while(|l| !l.starts_with("};")) {
        let q: Vec<&str> = l.split('"').collect();
        if q.len() < 5 {
            continue;
        }
        let (name, args) = (q[1], q[3]);
        let doc = if args.is_empty() { "no arguments".to_string() } else { format!("arguments: {args}") };
        match docs.get(name) {
            Some(d) => out += &format!("{d}///\n/// `{name}()` of the R package ({doc}; `?` marks an optional one).\n"),
            None => out += &format!("/// `{name}()` of the R package ({doc}; `?` marks an optional one).\n"),
        }
        out += &format!("pub fn {name}(args: &str) -> Result<String> {{ jrun(\"{name}\", args) }}\n");
    }
    let o = PathBuf::from(std::env::var("OUT_DIR").unwrap()).join("fns.rs");
    fs::write(o, out).unwrap();
    println!("cargo:rerun-if-changed={}", src.display());
    println!("cargo:rerun-if-changed={}", cli.display());
    println!("cargo:rerun-if-changed={}", me.join("fdoc.md").display());
}
