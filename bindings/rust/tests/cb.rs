// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
use std::collections::HashMap;

use crimlab::{jrunf, Fail, Func};

const ABC: &str = r#"{"obs": 0.8, "sim0": {"call": "s0"}, "sim1": {"call": "s1"}, "n": 400, "tol": 0.15, "seed": 3}"#;

fn fixed<'a>(v: f64) -> Func<'a> {
    Box::new(move |a: &str| {
        let n: usize = a.trim_matches(|c| c == '[' || c == ']').parse().unwrap();
        Ok(format!("[{}]", vec![v.to_string(); n].join(",")))
    })
}

#[test]
fn closures_are_called_back() {
    let mut f: HashMap<String, Func> = HashMap::new();
    f.insert("s0".into(), fixed(0.9));
    f.insert("s1".into(), fixed(0.5));
    let r = jrunf("abcbf", ABC, &mut f).unwrap();
    // every H0 draw is accepted, no H1 draw
    let h0 = r.split(r#""n":{"h0":"#).nth(1).unwrap().split(',').next().unwrap().to_string();
    assert!(r.contains(&format!(r#""acc":{{"h0":{h0},"h1":0}}"#)), "{r}");
    // the same propositions as the built-in simulators, for the seed
    let b = crimlab::jrun("abcbf", r#"{"obs": 0.8, "sim0": {"norm": {"mean": 1}}, "sim1": {"norm": {}}, "n": 400, "tol": 0.15, "seed": 3}"#).unwrap();
    assert!(b.contains(&format!(r#""n":{{"h0":{h0},"#)), "{b}");
}

#[test]
fn failures_stops_and_panics() {
    let mut f: HashMap<String, Func> = HashMap::new();
    f.insert("s0".into(), Box::new(|_| Err(Fail::Fail("the simulator broke".into()))));
    f.insert("s1".into(), fixed(0.0));
    let e = jrunf("abcbf", ABC, &mut f).unwrap_err();
    assert!(e.0.contains("abcbf: `sim0(n)` failed: the simulator broke"), "{e}");
    f.insert("s0".into(), Box::new(|_| Err(Fail::Stop("enough".into()))));
    assert_eq!(jrunf("abcbf", ABC, &mut f).unwrap_err().0, "enough");
    f.insert("s0".into(), Box::new(|_| panic!("oops")));
    assert!(jrunf("abcbf", ABC, &mut f).unwrap_err().0.contains("panicked"));
    // optbs drops a resample whose fit fails
    let mut k = 0;
    let mut g: HashMap<String, Func> = HashMap::new();
    g.insert(
        "f".into(),
        Box::new(move |_| {
            k += 1;
            if k % 3 == 0 {
                Err(Fail::Fail("no fit".into()))
            } else {
                Ok("0".into())
            }
        }),
    );
    g.insert("p".into(), Box::new(|_| Ok("1".into())));
    let r = jrunf("optbs", r#"{"fit": {"call": "f"}, "perf": {"call": "p"}, "data": {"i": [1, 2, 3]}, "nboot": 9, "seed": 1}"#, &mut g).unwrap();
    assert!(r.contains(r#""nok":6"#), "{r}");
}

#[test]
fn threads() {
    let run = || {
        let mut f: HashMap<String, Func> = HashMap::new();
        f.insert("s0".into(), fixed(0.9));
        f.insert("s1".into(), fixed(0.7));
        jrunf("abcbf", ABC, &mut f).unwrap()
    };
    let want = run();
    let hs: Vec<_> = (0..8).map(|_| std::thread::spawn(run)).collect();
    for h in hs {
        assert_eq!(h.join().unwrap(), want);
    }
}
