// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
// The network clients: saved answers and a fetch function of the test's;
// the public services only with CRIMLAB_NET=1 and a transport built in.

const WDS: &str = r#"{"status":"SUCCESS","object":"https://www150.statcan.gc.ca/n1/tbl/csv/35100177-eng.zip"}"#;

fn body(s: &str) -> String {
    let mut o = String::from("\"");
    for c in s.chars() {
        match c {
            '"' => o.push_str("\\\""),
            '\\' => o.push_str("\\\\"),
            _ => o.push(c),
        }
    }
    o + "\""
}

#[test]
fn saved_answers_and_a_fetch_function() {
    let want = r#""https://www150.statcan.gc.ca/n1/tbl/csv/35100177-eng.zip""#;
    let q = format!(r#"{{"pid":"35-10-0177-01","resp":[{{"code":200,"body":{}}}]}}"#, body(WDS));
    assert_eq!(crimlab::scres(&q).unwrap(), want);
    let mut asked = Vec::new();
    let mut f = |q: &str| {
        asked.push(q.to_string());
        format!(r#"{{"code":200,"body":{}}}"#, body(WDS))
    };
    assert_eq!(crimlab::jweb("scres", r#"{"pid":35100177}"#, &mut f).unwrap(), want);
    assert!(asked[0].contains("/getFullTableDownloadCSV/35100177/en\""), "{}", asked[0]);
    let mut no = |_: &str| r#"{"code":404}"#.to_string();
    let e = crimlab::jweb("ckanres", r#"{"portal":"https://data.ontario.ca","id":"a"}"#, &mut no).unwrap_err();
    assert!(e.0.contains("does not serve the dataset `a` (404)"), "{e}");
}

#[test]
fn without_a_transport_the_refusal_says_so() {
    if !crimlab::transports().is_empty() {
        return;
    }
    let e = crimlab::scres(r#"{"pid":"35100177"}"#).unwrap_err();
    assert!(e.0.contains("built without HTTPS support: install noqtis and rebuild, or pass a saved response"), "{e}");
}

#[test]
fn the_public_services() {
    if std::env::var("CRIMLAB_NET").as_deref() != Ok("1") || crimlab::transports().is_empty() {
        return;
    }
    assert!(crimlab::scres(r#"{"pid":"35-10-0177-01"}"#).unwrap().starts_with("\"https://www150.statcan.gc.ca/"));
}
