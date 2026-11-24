// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception
//
// crimlab: Statistical Toolkit for Criminology and Sociolegal Research. Every function of the R
// and Python packages crimlab, by its R name, from the C++ kernels built
// to WebAssembly. A function takes its named arguments as an object and
// returns its result as JSON.parse gives it: a data frame is an object of
// columns, a named vector an object of numbers, a missing value null, and
// a number JSON cannot hold the string "NaN", "Inf" or "-Inf".
import { load } from './wasm.js';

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
  return JSON.parse(s);
}

/** The functions and their argument names ("?" marks an optional one). */
export function jfns() {
  return JSON.parse(m.jfns());
}

/** Every function as a method: crimlab.orrisk({ or: 2, rate: 0.1, share: 0.3 }). */
const crimlab = Object.freeze(
  Object.fromEntries(Object.keys(jfns()).map((n) => [n, (args) => jrun(n, args)])),
);
export default crimlab;
