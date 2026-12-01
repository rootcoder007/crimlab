// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
// The network clients: saved answers, a fetch of the test's, a server on
// this machine; the public services only with CRIMLAB_NET=1.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { createServer } from 'node:http';
import crimlab, { jrun, jweb, webfetch } from '../lib/index.js';

const WDS = '{"status":"SUCCESS","object":"https://www150.statcan.gc.ca/n1/tbl/csv/35100177-eng.zip"}';
const URL0 = 'https://www150.statcan.gc.ca/n1/tbl/csv/35100177-eng.zip';

test('a client on saved answers and on a fetch of its own', async () => {
  assert.equal(jrun('scres', { pid: '35-10-0177-01', resp: [{ code: 200, body: WDS }] }), URL0);
  const asked = [];
  const r = await crimlab.scres({ pid: 35100177 }, { fetch: async (q) => (asked.push(q), { code: 200, body: WDS }) });
  assert.equal(r, URL0);
  assert.equal(asked[0].url, 'https://www150.statcan.gc.ca/t1/wds/rest/getFullTableDownloadCSV/35100177/en');
  await assert.rejects(jweb('ckanres', { portal: 'https://data.ontario.ca', id: 'a' }, { fetch: async () => ({ code: 404 }) }),
    /does not serve the dataset `a` \(404\)/);
  assert.equal(crimlab.srcls().key.length, 41);
});

test('webfetch: the same host only, the cap, the time', async () => {
  const s = createServer((q, w) => {
    if (q.url === '/redir') { w.writeHead(302, { location: '/wds' }); w.end(); }
    else if (q.url === '/away') { w.writeHead(302, { location: 'http://example.invalid/wds' }); w.end(); }
    else if (q.url === '/big') { w.end('x'.repeat(5000)); }
    else if (q.url === '/slow') { setTimeout(() => w.end(''), 2000); }
    else if (q.url === '/ua') { w.end(q.headers['user-agent']); }
    else { w.end(WDS); }
  });
  await new Promise((ok) => s.listen(0, '127.0.0.1', ok));
  const u = `http://127.0.0.1:${s.address().port}`;
  const q = { hdr: { 'User-Agent': 'crimlab/test' }, wait: 5, max: 1e6 };
  try {
    let a = await webfetch({ ...q, url: `${u}/redir` });
    assert.equal(a.code, 200);
    assert.equal(a.body, WDS);
    a = await webfetch({ ...q, url: `${u}/away` });
    assert.match(a.err, /another server refused/);
    a = await webfetch({ ...q, url: `${u}/redir`, redir: 0 });
    assert.equal(a.code, 302);
    a = await webfetch({ ...q, url: `${u}/big`, max: 1000 });
    assert.match(a.err, /larger than the 1000 bytes/);
    a = await webfetch({ ...q, url: `${u}/slow`, wait: 0.5 });
    assert.equal(a.tmo, true);
    a = await webfetch({ ...q, url: `${u}/ua` });
    assert.equal(a.body, 'crimlab/test');
  } finally {
    s.closeAllConnections?.();
    s.close();
  }
});

test('the public services', { skip: process.env.CRIMLAB_NET !== '1' && 'CRIMLAB_NET=1' }, async () => {
  assert.match(await crimlab.scres({ pid: '35-10-0177-01' }), /^https:\/\/www150\.statcan\.gc\.ca\//);
});
