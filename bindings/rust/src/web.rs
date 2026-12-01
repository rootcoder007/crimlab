// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//! The network clients of the R package (`ckanres`, `odtab`, `fbiget`,
//! ...). The request each makes and the reading of each answer are the
//! kernels' (cli/jweb.inc); cli/web.cpp, compiled into the crate, runs a
//! client to its result: answers saved before (the argument `resp`) first,
//! then the fetch function given to [`jweb`], else the transport of the
//! build: noqtis (feature `noqtis`), the system's libcurl (feature
//! `curl`), or none, when the client is refused with "built without
//! HTTPS support: install noqtis and rebuild, or pass a saved response".
//! No HTTP or TLS crate is used.

use std::ffi::{CStr, CString};
use std::os::raw::{c_char, c_int, c_void};

use crate::{Error, Result};

type Get = unsafe extern "C" fn(*mut c_void, *const c_char) -> *mut c_char;

extern "C" {
    fn clab_wrun(
        f: *const c_char,
        a: *const c_char,
        from: *const *const c_char,
        n: c_int,
        get: Option<Get>,
        user: *mut c_void,
        out: *mut *mut c_char,
    ) -> c_int;
    fn clab_wtrans() -> *const c_char;
    fn malloc(n: usize) -> *mut c_void;
    fn free(p: *mut c_void);
}

/// The transports this build has: `"noqtis"`, `"curl"`, `"noqtis curl"`,
/// or `""` (saved answers and [`jweb`]'s fetch function only).
pub fn transports() -> &'static str {
    // SAFETY: a NUL-terminated string in static storage
    unsafe { CStr::from_ptr(clab_wtrans()) }.to_str().unwrap_or("")
}

type Fetch<'a> = &'a mut dyn FnMut(&str) -> String;

unsafe extern "C" fn tramp(user: *mut c_void, req: *const c_char) -> *mut c_char {
    // SAFETY: user is the &mut Fetch run() passed; req a NUL-terminated string
    let f = unsafe { &mut *(user as *mut Fetch<'_>) };
    let q = unsafe { CStr::from_ptr(req) }.to_string_lossy();
    let a = f(&q).replace('\0', "");
    // SAFETY: room for the answer and its NUL, freed by clab_wrun()
    unsafe {
        let p = malloc(a.len() + 1) as *mut u8;
        if !p.is_null() {
            std::ptr::copy_nonoverlapping(a.as_ptr(), p, a.len());
            *p.add(a.len()) = 0;
        }
        p as *mut c_char
    }
}

pub(crate) fn run(name: &str, args: &str, fetch: Option<Fetch<'_>>) -> Result<String> {
    let f = CString::new(name).map_err(|_| Error("crimlab: a NUL in the function name.".into()))?;
    let a = CString::new(if args.is_empty() { "{}" } else { args })
        .map_err(|_| Error("crimlab: a NUL in the arguments.".into()))?;
    let mut out: *mut c_char = std::ptr::null_mut();
    let rc = match fetch {
        Some(mut g) => {
            let user = &mut g as *mut Fetch<'_> as *mut c_void;
            // SAFETY: f, a NUL-terminated; user outlives the call
            unsafe { clab_wrun(f.as_ptr(), a.as_ptr(), std::ptr::null(), 0, Some(tramp), user, &mut out) }
        }
        // SAFETY: f, a NUL-terminated
        None => unsafe {
            clab_wrun(f.as_ptr(), a.as_ptr(), std::ptr::null(), 0, None, std::ptr::null_mut(), &mut out)
        },
    };
    if out.is_null() {
        return Err(Error(format!("{name}: not enough memory.")));
    }
    // SAFETY: out is a NUL-terminated string clab_wrun() malloc'd
    let s = unsafe { CStr::from_ptr(out) }.to_string_lossy().into_owned();
    unsafe { free(out as *mut c_void) };
    if rc == 0 {
        Ok(s)
    } else {
        Err(Error(s))
    }
}

/// Runs the network client `name` on `args`, each request it makes (a JSON
/// object: `url`, `hdr`, `wait`, `max`, `redir`, `head`, `dest`) answered
/// by `fetch` (a JSON object: `code`, `body`, `loc`, `after`, `err`,
/// `tmo`); answers saved before go in `args` as `resp`.
///
/// ```
/// let mut ask = |_q: &str| r#"{"code":200,"body":"{\"status\":\"SUCCESS\",\"object\":\"https://www150.statcan.gc.ca/n1/tbl/csv/35100177-eng.zip\"}"}"#.to_string();
/// let r = crimlab::jweb("scres", r#"{"pid": "35-10-0177-01"}"#, &mut ask)?;
/// assert_eq!(r, r#""https://www150.statcan.gc.ca/n1/tbl/csv/35100177-eng.zip""#);
/// # Ok::<(), crimlab::Error>(())
/// ```
pub fn jweb(name: &str, args: &str, fetch: &mut dyn FnMut(&str) -> String) -> Result<String> {
    run(name, args, Some(fetch))
}
