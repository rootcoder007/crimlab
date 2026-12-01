// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
import { test } from 'node:test';
import assert from 'node:assert/strict';
import crimlab, { jrun, Stop } from '../lib/index.js';

const fixed = (v) => (n) => Array.from({ length: n }, () => v);
const abc = (s0, s1) => ({ obs: 0.8, sim0: s0, sim1: s1, n: 400, tol: 0.15, seed: 3 });

test('JavaScript functions are called back', () => {
  const r = jrun('abcbf', abc(fixed(0.9), fixed(0.5)));
  assert.equal(r.acc.h0, r.n.h0);
  assert.equal(r.acc.h1, 0);
  // the same propositions as the built-in simulators, for the seed
  const b = crimlab.abcbf(abc({ norm: { mean: 1 } }, { norm: {} }));
  assert.equal(b.n.h0, r.n.h0);
  // rul() and valrules() with a function
  const v = jrun('valrules', {
    data: { age: [34, -1, null] },
    rules: [jrun('rul', { name: 'age_ok', col: 'age', expr: (a) => a.map((x) => x === null || x >= 0) })],
  });
  assert.equal(v.age_ok.nfail, 1);
});

test('errors, stops and dropped resamples', () => {
  const boom = () => {
    throw new RangeError('the simulator broke');
  };
  assert.throws(() => jrun('abcbf', abc(boom, fixed(0))), (e) =>
    e.message.includes('`sim0(n)` failed: RangeError: the simulator broke') && e.cause instanceof RangeError);
  assert.throws(() => jrun('abcbf', abc(() => {
    throw new Stop('enough');
  }, fixed(0))), Stop);
  let k = 0;
  const r = jrun('optbs', {
    fit: () => {
      k += 1;
      if (k % 3 === 0) throw new Error('no fit');
      return 0;
    },
    perf: () => 1,
    data: { i: [1, 2, 3] },
    nboot: 9,
    seed: 1,
  });
  assert.equal(r.nok, 6);
  // a rule whose function throws could not be evaluated
  const v = jrun('valrules', { data: { a: [1] }, rules: { rule: 'fn', name: 'r', col: 'a', expr: boom } });
  assert.match(v.r.message, /could not be evaluated: RangeError: the simulator broke/);
  // a function that calls the library again
  const w = jrun('abcbf', abc((n) => fixed(jrun('orrisk', { or: 2, rate: 0.1, share: 0.3 }).or - 1.1)(n), fixed(0)));
  assert.equal(w.acc.h1, 0);
});
