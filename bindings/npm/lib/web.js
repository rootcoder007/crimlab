// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// The network clients of the R package (ckanres, odtab, fbiget, ...): the
// request each makes and the reading of each answer are the kernels'
// (cli/jweb.inc). jweb() fetches each request the client gives back with
// fetch() and calls it again with the answers so far, until its result:
// https:// unless the address is http://, certificates and host names
// verified (the platform's), redirects followed here only to the same
// host and never from https to http, the whole request within its wait,
// the body cut at its max, the client's User-Agent and no other header of
// ours, no cookies, no cache.

const same = (a, b) => a === b || `www.${a}` === b || a === `www.${b}`;

/** One request of a client (an object: url, hdr, wait, max, redir, head,
 * dest) fetched with the platform's fetch(); its answer (code, body, loc,
 * after, err, tmo). */
export async function webfetch(q) {
  const hops = q.redir ?? 5;
  const max = q.max ?? 67108864;
  const signal = AbortSignal.timeout(Math.max(1, (q.wait ?? 60) * 1000));
  let url = q.url;
  const a = { url };
  for (let hop = 0; ; hop++) {
    const p = new URL(url);
    if (p.protocol !== 'https:' && p.protocol !== 'http:') return { ...a, err: `not an address the transport can ask: ${url}` };
    let r;
    try {
      r = await fetch(url, { method: q.head ? 'HEAD' : 'GET', headers: q.hdr ?? {}, redirect: 'manual', signal, cache: 'no-store', credentials: 'omit' });
    } catch (e) {
      const tmo = e?.name === 'TimeoutError' || e?.name === 'AbortError';
      return { ...a, err: String(e?.cause?.message ?? e?.message ?? e), ...(tmo ? { tmo: true } : {}) };
    }
    const loc = r.headers.get('location');
    if (r.status >= 300 && r.status < 400 && r.status !== 304 && loc && hops > 0) {
      const n = new URL(loc, url);
      if (hop >= hops) return { ...a, err: `more than ${hops} redirects` };
      if (p.protocol === 'https:' && n.protocol !== 'https:') return { ...a, err: `a redirect from https:// to ${n} refused` };
      if (!same(p.hostname.toLowerCase(), n.hostname.toLowerCase())) return { ...a, err: `a redirect to another server refused: ${n}` };
      url = n.toString();
      continue;
    }
    const parts = [];
    let got = 0;
    try {
      if (r.body) {
        for await (const c of r.body) {
          got += c.length;
          if (got > max) return { ...a, err: `the answer is larger than the ${max} bytes allowed` };
          parts.push(c);
        }
      }
    } catch (e) {
      const tmo = e?.name === 'TimeoutError' || e?.name === 'AbortError';
      return { ...a, err: String(e?.message ?? e), ...(tmo ? { tmo: true } : {}) };
    }
    const bytes = new Uint8Array(got);
    let at = 0;
    for (const c of parts) {
      bytes.set(c, at);
      at += c.length;
    }
    const out = { ...a, code: r.status };
    if (q.dest) {
      const { writeFileSync } = await import('node:fs');
      try {
        writeFileSync(q.dest, bytes);
      } catch {
        return { ...a, err: `cannot open destfile '${q.dest}'` };
      }
    } else {
      out.body = new TextDecoder().decode(bytes);
    }
    if (loc) out.loc = loc;
    const after = r.headers.get('retry-after');
    if (after) out.after = after;
    return out;
  }
}

/** Runs the network client `name` (with `jrun`, the kernels' entry) on
 * `args`, its requests answered by `opt.fetch` (webfetch() when left out);
 * answers saved before go in `args.resp`. */
export async function jweb(jrun, name, args = {}, opt = {}) {
  const a = typeof args === 'string' ? JSON.parse(args) : { ...args };
  a.resp = [...(a.resp ?? [])];
  const get = opt.fetch ?? webfetch;
  for (let step = 0; step <= 10000; step++) {
    const r = jrun(name, a);
    if (!(r && typeof r === 'object' && !Array.isArray(r) && Object.keys(r).length === 1 && r._req)) return r;
    if (r._req.pause > 0) await new Promise((ok) => setTimeout(ok, r._req.pause * 1000));
    a.resp.push(await get(r._req));
  }
  throw new Error(`${name}: more than 10000 requests.`);
}
