// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { execFileSync, spawnSync } from 'node:child_process';
import crimlab, { jrun, jfns } from '../lib/index.js';

const bin = new URL('../bin/crimlab.js', import.meta.url).pathname;

// the tolerance of cli/test.sh: 1e-12 of the larger value, 1e-12 absolute
// against an exact 0; cli/tol.tsv names the functions with other bounds
// (relative, absolute: a number within either passes)
// The WebAssembly build is compiled without exceptions and so without the
// regular expressions of the C++ library: the rule that matches a pattern
// refuses there, and says so.
const norx = (e) => /this build has no regular expressions/.test(e.message);

test('every case of cli/test.tsv, as the R package gives it', () => {
  const rows = readFileSync(new URL('../../../cli/test.tsv', import.meta.url), 'utf8').trim().split(/\r?\n/);
  const tol = {};
  // rows function:key: the numbers under that key, those with a fifth
  // field only in the cases whose arguments hold its text (and first)
  const ktol = {};
  for (const r of readFileSync(new URL('../../../cli/tol.tsv', import.meta.url), 'utf8').trim().split(/\r?\n/)) {
    if (r.startsWith('#')) continue;
    const [f, rel, abs, , args] = r.split('\t');
    if (f.includes(':')) (ktol[f] ??= []).push([Number(rel), Number(abs), args]);
    else tol[f] = [Number(rel), Number(abs), args];
  }
  for (const r of rows) {
    if (r.startsWith('#')) continue;
    const [f, a, want] = r.split('\t');
    const [rel, abs] = tol[f] ?? [1e-12, 0];
    if (want.startsWith('!')) {
      // a refusal of several lines has its line breaks as \\n in the case
      const msg = want.slice(1).replaceAll('\\n', '\n');
      let err;
      try {
        jrun(f, a);
      } catch (e) {
        err = e;
      }
      assert.ok(err, `${f} ${a}`);
      if (norx(err)) continue;
      assert.equal(err.message, msg, `${f} ${a}`);
      continue;
    }
    let got;
    try {
      got = jrun(f, a);
    } catch (e) {
      if (norx(e)) continue;
      throw e;
    }
    const w = JSON.parse(want);
    // a row of tol.tsv named function.component (bayord.coef.rhat,
    // dstfit.boot.estimate[6]) bounds that component only, here only
    // (wasi-libc's last digits); with the case's arguments in its fifth
    // field, in that case only, and a text component there is compared
    // as cli/test.sh compares texts: its numbers within the bound
    const tl = (q, t) => (tol[q] && (tol[q][2] === undefined || tol[q][2] === a) ? tol[q] : t);
    const kt = (k, t) => {
      const rs = ktol[`${f}:${k}`] ?? [];
      const r = rs.find((x) => x[2] && a.includes(x[2])) ?? rs.find((x) => !x[2]);
      return r ? [r[0], r[1]] : t;
    };
    const num = /(-?[0-9.]+(?:e[-+]?[0-9]+)?)/;
    const close = (x, y, [rel, abs]) =>
      Math.abs(x - y) <= rel * (y === 0 ? 1 : Math.max(Math.abs(x), Math.abs(y))) || Math.abs(x - y) <= abs;
    const near = (x, y, t, p) =>
      typeof x === 'number' && typeof y === 'number'
        ? close(x, y, t)
        : Array.isArray(x)
          ? x.length === y.length && x.every((v, k) => near(v, y[k], tl(`${p}[${k}]`, t), `${p}[${k}]`))
          : x && typeof x === 'object'
            ? Object.keys(x).join() === Object.keys(y).join() &&
              Object.keys(x).every((k) => near(x[k], y[k], tl(`${p}.${k}`, kt(k, t)), `${p}.${k}`))
            : typeof x === 'string' && typeof y === 'string' && t[2] !== undefined && x !== y
              ? ((u, v) => u.length === v.length && u.every((s, k) => (k % 2 ? close(Number(s), Number(v[k]), t) : s === v[k])))(x.split(num), y.split(num))
              : x === y;
    assert.ok(near(got, w, [rel, abs], f), `${f} ${a}`);
  }
});

test('methods, errors and the list', () => {
  assert.deepEqual(crimlab.losbnd({ done: [30, 45, 60, 90, 120], open: [100, 150, 200] }),
    { mean: 69, age: 150, lower: 99.375, bias: 30.375 });
  assert.equal(jrun('selftest').nfail, 0);
  assert.deepEqual(jfns().kinidx, ['g1', 'g2', 'freq', 'rel?', 'theta?']);
  assert.throws(() => crimlab.orrisk({ or: 2, rate: 1, share: 0.3 }),
    { message: 'orrisk: `rate` must be one number strictly between 0 and 1.' });
  assert.throws(() => jrun('nope'), /no function nope/);
});

test('mtord: the text or bytes of a file in place of its path', () => {
  const f = new URL('../../../inst/extdata/mtosamp.csv', import.meta.url);
  const b = readFileSync(f);
  const m = crimlab.mtord({ text: b.toString('utf8') });
  assert.equal(m.nread, 12);
  assert.deepEqual(crimlab.mtord({ text: new Uint8Array(b) }), m);
  assert.throws(() => crimlab.mtord({}), /exactly one of `file` and `text`/);
});

test('npx crimlab', () => {
  const o = execFileSync(process.execPath, [bin, 'losbnd', '-j'], { input: '{"done": [30, 45], "open": [100]}' });
  assert.equal(String(o), '{"mean":37.5,"age":100,"lower":58.333333333333336,"bias":20.833333333333332}\n');
  const t = execFileSync(process.execPath, [bin, 'orrisk', '--or', '2', '--rate', '0.1', '--share', '0.3']);
  assert.match(String(t), /^exposed {5}0\.1475205\n/);
  const e = spawnSync(process.execPath, [bin, 'losbnd', '--done', '1'], { input: '' });
  assert.equal(e.status, 1);
  assert.equal(String(e.stderr), 'losbnd: `open` is missing.\n');
  assert.equal(String(execFileSync(process.execPath, [bin, '-V'])).trim().split(' ')[0], 'crimlab');
});

test('fns.d.ts: the formulas and references of the R help pages (dev/rdoc.R)', () => {
  const t = readFileSync(new URL('../lib/fns.d.ts', import.meta.url), 'utf8').replace(/\n\s*\* ?/g, ' ').replace(/\s+/g, ' ');
  const want = {
    vodtst: ['ratio_g = (D_g / D_r) / (N_g / N_r)', '\\frac{D_g / D_r}{N_g / N_r}', '10.1198/016214506000000168'],
    tfrp: ['prod_h (1 - L_h)', '\\prod_{h=1}^{H} (1 - L_h)', '10.1016/S1355-0306(98)72068-4'],
    bnet: ['P(x_1, ..., x_V) = prod over v', '\\mathrm{pa}(v)', '10.1111/j.2517-6161.1988.tb01721.x'],
    abcbf: ['(A_0(t) / A_1(t))', '\\frac{A_0(t)}{A_1(t)}', '10.1145/42372.42381'],
  };
  for (const [n, w] of Object.entries(want)) {
    const e = t.indexOf(` ${n}(args?:`);
    const d = t.slice(t.lastIndexOf('/**', e), e);
    for (const s of w) assert.ok(d.includes(s), `${n}: ${s}`);
  }
  assert.equal(crimlab.vodtst({ day: [40, 60], night: [50, 50] }).ratio.length, 2);
});
