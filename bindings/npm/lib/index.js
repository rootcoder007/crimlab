// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// crimlab: Statistical Toolkit for Criminology and Sociolegal Research. Every function of the R
// and Python packages crimlab, by its R name, from the C++ kernels built
// to WebAssembly. A function takes its named arguments as an object and
// returns its result as JSON.parse gives it: a data frame is an object of
// columns, a named vector an object of numbers, a missing value null, and
// a number JSON cannot hold the string "NaN", "Inf" or "-Inf".
import { load } from './wasm.js';
import { jweb as jweb0, webfetch } from './web.js';

const m = await load();

/** Thrown by a function given to a call: stops the whole call, which throws it again. */
export class Stop extends Error {}

// args with each function replaced by {call: tag}, the function appended to fs
function jarg(v, fs) {
  if (typeof v === 'function') {
    fs.push(v);
    return { call: String(fs.length - 1) };
  }
  if (Array.isArray(v) || ArrayBuffer.isView(v)) return Array.from(v, (e) => jarg(e, fs));
  if (v !== null && typeof v === 'object' && typeof v.toJSON !== 'function') {
    return Object.fromEntries(Object.entries(v).map(([k, e]) => [k, jarg(e, fs)]));
  }
  return v;
}

// the result with each {call: tag} given back as the caller's function
// (the rule of rul() holds its expr, as in Python)
function jback(v, fs) {
  if (Array.isArray(v)) return v.map((e) => jback(e, fs));
  if (v !== null && typeof v === 'object') {
    const k = Object.keys(v);
    if (k.length === 1 && k[0] === 'call' && typeof fs[Number(v.call)] === 'function') return fs[Number(v.call)];
    return Object.fromEntries(k.map((n) => [n, jback(v[n], fs)]));
  }
  return v;
}

/**
 * Runs the function `name` on `args` (an object, or JSON text). A JavaScript
 * function in `args` (abcbf's sim0, sim1 and dist, optbs's fit and perf,
 * rul's expr) is called back by the library with its arguments as
 * JSON.parse gives them; what it returns goes back as JSON. An error it
 * throws is its failure (abcbf stops with the message, the error the cause
 * of the one thrown; optbs drops that resample; valrules reports the rule
 * as one that could not be evaluated); a Stop stops the call.
 */
export function jrun(name, args = {}) {
  const fs = [];
  const a = typeof args === 'string' ? args : JSON.stringify(jarg(args, fs));
  if (!fs.length) {
    const [rc, s] = m.jrun(String(name), a);
    if (rc !== 0) throw new Error(s);
    return JSON.parse(s);
  }
  let failed, stopped;
  const h = (tag, input) => {
    try {
      const v = fs[Number(tag)](...JSON.parse(input));
      return [0, JSON.stringify(v === undefined ? null : v)];
    } catch (e) {
      if (e instanceof Stop) {
        stopped = e;
        return [6, String(e.message)];
      }
      failed = e;
      return [1, `${(e && e.name) || 'Error'}: ${e && e.message}`];
    }
  };
  const [rc, s] = m.jrunf(String(name), a, h);
  if (stopped) throw stopped;
  if (rc !== 0) throw new Error(s, failed === undefined ? undefined : { cause: failed });
  return jback(JSON.parse(s), fs);
}

/** The functions and their argument names ("?" marks an optional one). */
export function jfns() {
  return JSON.parse(m.jfns());
}

/** The network clients (web.js): they fetch, so they return a Promise. */
export const WEB = Object.freeze(['ckanres', 'ckanls', 'socres', 'arcres', 'scres', 'srcurl', 'srcget', 'ovrget',
  'odls', 'odtab', 'indtabs', 'indiex', 'fbiget', 'fbiblk', 'updchk']);

/** Runs the network client `name` on `args`, fetching each request it
 * makes with `opt.fetch` (webfetch(), the platform's fetch(), when left
 * out); answers saved before go in `args.resp`. */
export function jweb(name, args = {}, opt = {}) {
  return jweb0(jrun, name, args, opt);
}
export { webfetch };

/** Every function as a method: crimlab.orrisk({ or: 2, rate: 0.1, share: 0.3 });
 * a network client returns a Promise: await crimlab.ckanres({ ... }). */
const crimlab = Object.freeze(
  Object.fromEntries(Object.keys(jfns()).map((n) => [n, WEB.includes(n) ? (args, opt) => jweb(n, args, opt) : (args) => jrun(n, args)])),
);
export default crimlab;
