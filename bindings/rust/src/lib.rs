// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//! crimlab: Statistical Toolkit for Criminology and Sociolegal Research.
//!
//! Documentation, guides and every function: <https://crimlab.dev/>.
//!
//! The C++ kernels of the R and Python packages crimlab, compiled into
//! the crate by its build script. Every function takes its named
//! arguments as a JSON object and returns its result as JSON, with the
//! names, checks and results of the R and Python packages: a data frame
//! is an object of columns, a named vector an object of numbers, a
//! missing value `null`, and a number JSON cannot hold `"NaN"`, `"Inf"`
//! or `"-Inf"`.
//!
//! ```
//! let r = crimlab::losbnd(r#"{"done": [30, 45, 60, 90, 120], "open": [100, 150, 200]}"#)?;
//! assert_eq!(r, r#"{"mean":69,"age":150,"lower":99.375,"bias":30.375}"#);
//! # Ok::<(), crimlab::Error>(())
//! ```
#![deny(missing_docs)]

use std::collections::HashMap;
use std::ffi::{c_void, CStr, CString};
use std::fmt;
use std::os::raw::{c_char, c_int};
use std::panic::{catch_unwind, AssertUnwindSafe};

type Jcb = extern "C" fn(*mut c_void, *const c_char, *const c_char, *mut c_void) -> c_int;

extern "C" {
    fn clab_jrun(f: *const c_char, a: *const c_char, out: *mut c_char, cap: c_int, need: *mut c_int) -> c_int;
    fn clab_jfns() -> *const c_char;
    fn clab_jrunf(f: *const c_char, a: *const c_char, cb: Jcb, ud: *mut c_void, out: *mut *mut c_char) -> c_int;
    fn clab_jfree(p: *mut c_char);
    fn clab_jset(res: *mut c_void, json: *const c_char);
}

mod web;
pub use web::{jweb, transports};

/// A refused call: the message names the function and what is wrong.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Error(pub String);

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.0)
    }
}

impl std::error::Error for Error {}

/// A JSON result, or the message of a refused call.
pub type Result<T> = std::result::Result<T, Error>;

/// Runs the function named `name` (an R function name) on `args`, a JSON
/// object of named arguments. A network client (`ckanres`, `odtab`,
/// `fbiget`, ...) fetches its requests through the transport this build
/// has ([`transports`]); see [`jweb`] for a fetch function of your own.
pub fn jrun(name: &str, args: &str) -> Result<String> {
    let s = jrun1(name, args)?;
    if s.starts_with("{\"_req\":") {
        return web::run(name, args, None);
    }
    Ok(s)
}

fn jrun1(name: &str, args: &str) -> Result<String> {
    let f = CString::new(name).map_err(|_| Error("crimlab: a NUL in the function name.".into()))?;
    let a = CString::new(args).map_err(|_| Error("crimlab: a NUL in the arguments.".into()))?;
    let mut buf = vec![0u8; 1 << 16];
    loop {
        let mut need: c_int = 0;
        let cap = c_int::try_from(buf.len()).unwrap_or(c_int::MAX);
        // SAFETY: f and a are NUL-terminated; buf holds cap bytes
        let rc = unsafe { clab_jrun(f.as_ptr(), a.as_ptr(), buf.as_mut_ptr().cast(), cap, &mut need) };
        if rc == 3 && need as usize > buf.len() {
            buf.resize(need as usize, 0);
            continue;
        }
        let s = CStr::from_bytes_until_nul(&buf).unwrap_or_default().to_string_lossy().into_owned();
        return if rc == 0 { Ok(s) } else { Err(Error(s)) };
    }
}

/// What a function of the caller gives [`jrunf`]: its JSON result, or
/// its failure. `Fail` is the failure of the caller's function (what
/// follows is the function's own rule: abcbf stops with the message,
/// optbs drops that resample, valrules reports the rule as one that could
/// not be evaluated); `Stop` stops the whole call, and [`jrunf`] returns
/// its message as the error.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Fail {
    /// The caller's function failed, with this message.
    Fail(String),
    /// Stop the whole call.
    Stop(String),
}

/// A function of the caller: the JSON array of its arguments in, its JSON
/// result out.
pub type Func<'a> = Box<dyn FnMut(&str) -> std::result::Result<String, Fail> + 'a>;

struct Call<'a, 'b> {
    fns: &'a mut HashMap<String, Func<'b>>,
    stop: Option<String>,
}

extern "C" fn trampoline(ud: *mut c_void, tag: *const c_char, input: *const c_char, res: *mut c_void) -> c_int {
    // SAFETY: ud is the Call of jrunf(), alive for the whole call; tag and
    // input are NUL-terminated strings of the library
    let call = unsafe { &mut *(ud as *mut Call) };
    let tag = unsafe { CStr::from_ptr(tag) }.to_string_lossy().into_owned();
    let input = unsafe { CStr::from_ptr(input) }.to_string_lossy().into_owned();
    let set = |s: &str| {
        let c = CString::new(s.replace('\0', " ")).unwrap_or_default();
        // SAFETY: res is the result slot the library gave, c NUL-terminated
        unsafe { clab_jset(res, c.as_ptr()) };
    };
    let r = match call.fns.get_mut(&tag) {
        // a panic must not unwind into the library: caught, and a stop
        Some(f) => catch_unwind(AssertUnwindSafe(|| f(&input)))
            .unwrap_or_else(|_| Err(Fail::Stop(format!("crimlab: the function {tag:?} panicked")))),
        None => Err(Fail::Fail(format!("no function {tag:?}"))),
    };
    match r {
        Ok(s) => {
            set(&s);
            0
        }
        Err(Fail::Fail(m)) => {
            set(&m);
            1
        }
        Err(Fail::Stop(m)) => {
            set(&m);
            call.stop = Some(m);
            6
        }
    }
}

/// [`jrun`] for the functions that take functions of the caller (abcbf,
/// optbs, rul, valrules): an argument `{"call": "<tag>"}` in `args` is run
/// by `fns[tag]`, on this thread, before `jrunf` returns.
pub fn jrunf(name: &str, args: &str, fns: &mut HashMap<String, Func<'_>>) -> Result<String> {
    let f = CString::new(name).map_err(|_| Error("crimlab: a NUL in the function name.".into()))?;
    let a = CString::new(args).map_err(|_| Error("crimlab: a NUL in the arguments.".into()))?;
    let mut call = Call { fns, stop: None };
    let mut out: *mut c_char = std::ptr::null_mut();
    // SAFETY: f and a are NUL-terminated; call outlives the call; out is
    // written by the library and freed below
    let rc = unsafe { clab_jrunf(f.as_ptr(), a.as_ptr(), trampoline, (&mut call as *mut Call).cast(), &mut out) };
    if out.is_null() {
        return Err(Error("crimlab: not enough memory for the result.".into()));
    }
    // SAFETY: out is the library's NUL-terminated string, freed once
    let s = unsafe { CStr::from_ptr(out) }.to_string_lossy().into_owned();
    unsafe { clab_jfree(out) };
    if let Some(m) = call.stop {
        return Err(Error(m));
    }
    if rc == 0 {
        Ok(s)
    } else {
        Err(Error(s))
    }
}

/// The functions and their arguments, as a JSON object from name to
/// argument names (`?` marks an optional one).
pub fn jfns() -> &'static str {
    // SAFETY: a NUL-terminated string in static storage
    unsafe { CStr::from_ptr(clab_jfns()) }.to_str().unwrap_or("{}")
}

include!(concat!(env!("OUT_DIR"), "/fns.rs"));
