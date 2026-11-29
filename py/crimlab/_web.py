# SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception
"""The network clients of the R package, through the same kernels.

The request each client makes and the reading of each answer are those of
clab_jrun() (cli/jweb.inc), shared with the command line and every binding;
this module only moves bytes, with the standard library (``urllib``):
https:// unless the address given is http://, certificates and host names
verified (the default SSL context), redirects followed here and only to the
same host (``www.`` added or dropped), never from https to http, the whole
request within its ``wait`` seconds, the body cut at its ``max`` bytes, the
User-Agent ``crimlab/<version> (+https://crimlab.dev)`` and no other header
of ours; nothing is cached, nothing else is sent.

Every client takes ``fetch``: a function of one request (a dict: ``url``,
``hdr``, ``wait``, ``max``, ``redir``, ``head``, ``dest``) returning its
answer (a dict: ``code``, ``body`` text, ``loc``, ``after``, ``err``,
``tmo``), in place of this module's; and ``resp``: answers saved before,
used first, in order. With both, nothing goes to the network.
"""

from __future__ import annotations

import json
import time
import urllib.error
import urllib.parse
import urllib.request
from typing import Any, Callable, Optional

from . import _clab
from ._util import jarg, jnum

Fetch = Callable[[dict], dict]


class _Stay(urllib.request.HTTPRedirectHandler):
    """Redirects are not followed by urllib: run() follows them."""

    def redirect_request(self, req, fp, code, msg, headers, newurl):  # noqa: ANN001
        return None


def _same(a: str, b: str) -> bool:
    return a == b or "www." + a == b or a == "www." + b


def fetch(q: dict) -> dict:
    """One request of a client, by the standard library."""
    url = q["url"]
    end = time.monotonic() + float(q.get("wait", 60))
    cap = float(q.get("max", 67108864))
    hops = int(q.get("redir", 5))
    opener = urllib.request.build_opener(_Stay)
    a: dict = {"url": url}
    for hop in range(hops + 1):
        p = urllib.parse.urlsplit(url)
        if p.scheme not in ("https", "http"):
            return {**a, "err": "not an address the transport can ask: " + url}
        r = urllib.request.Request(url, method="HEAD" if q.get("head") else "GET", headers=q.get("hdr", {}))
        left = end - time.monotonic()
        if left <= 0:
            return {**a, "err": "timed out", "tmo": True}
        try:
            resp = opener.open(r, timeout=left)
        except urllib.error.HTTPError as e:
            resp = e
        except (urllib.error.URLError, OSError) as e:
            why = str(getattr(e, "reason", e))
            return {**a, "err": why, "tmo": "timed out" in why.lower()}
        code = resp.getcode() or 0
        loc = resp.headers.get("Location") if resp.headers else None
        after = resp.headers.get("Retry-After") if resp.headers else None
        if 300 <= code < 400 and code != 304 and loc and hops > 0:
            resp.close()
            nx = urllib.parse.urljoin(url, loc)
            n = urllib.parse.urlsplit(nx)
            if hop >= hops:
                return {**a, "err": f"more than {hops} redirects"}
            if p.scheme == "https" and n.scheme != "https":
                return {**a, "err": "a redirect from https:// to " + nx + " refused"}
            if not _same((p.hostname or "").lower(), (n.hostname or "").lower()):
                return {**a, "err": "a redirect to another server refused: " + nx}
            url = nx
            continue
        got, out = 0, []
        dest = open(q["dest"], "wb") if q.get("dest") else None
        try:
            while True:
                if time.monotonic() > end:
                    return {**a, "err": "timed out", "tmo": True}
                b = resp.read(65536)
                if not b:
                    break
                got += len(b)
                if got > cap:
                    return {**a, "err": f"the answer is larger than the {int(cap)} bytes allowed"}
                if dest is not None:
                    dest.write(b)
                else:
                    out.append(b)
        except OSError as e:
            return {**a, "err": str(e), "tmo": "timed out" in str(e).lower()}
        finally:
            resp.close()
            if dest is not None:
                dest.close()
        a["code"] = code
        if dest is None:
            a["body"] = b"".join(out).decode("utf-8", "replace")
        if loc:
            a["loc"] = loc
        if after:
            a["after"] = after
        return a
    return {**a, "err": f"more than {hops} redirects"}


def run(fn: str, kw: dict, fetch_: Optional[Fetch] = None, resp: Optional[list] = None) -> Any:
    """fn of clab_jrun() with the arguments kw, its requests answered from
    resp, then by fetch_ (this module's fetch() when None)."""
    from ._out import wrap

    a = {k: jarg(v) for k, v in kw.items() if v is not None}
    saved = list(resp or [])
    if fn != "srcls":  # srcls() asks nothing and takes no resp
        a["resp"] = []
    get = fetch_ or fetch
    for _ in range(10001):
        r = json.loads(_clab.jrun(fn, json.dumps(a, allow_nan=False)))
        if not (isinstance(r, dict) and list(r) == ["_req"]):
            return wrap(jnum(json.loads(json.dumps(r), parse_int=float)))
        q = r["_req"]
        if saved:
            ans = saved.pop(0)
            if q.get("dest") and "body" in ans:
                with open(q["dest"], "wb") as f:
                    f.write(ans["body"].encode("utf-8"))
                ans = {k: v for k, v in ans.items() if k != "body"}
        else:
            if q.get("pause"):
                time.sleep(float(q["pause"]))
            ans = get(q)
        a["resp"].append(ans)
    raise ValueError(f"{fn}: more than 10000 requests.")


def ckanres(portal: Any, id: Any, fetch: Optional[Fetch] = None, resp: Optional[list] = None) -> Any:  # noqa: A002
    """The files of a CKAN dataset: R's ``ckanres()``; see its help page."""
    return run("ckanres", {"portal": portal, "id": id}, fetch, resp)


def ckanls(portal: Any, q: Any, rows: Any = None, fetch: Optional[Fetch] = None,
           resp: Optional[list] = None) -> Any:
    """A search of a CKAN portal: R's ``ckanls()``."""
    return run("ckanls", {"portal": portal, "q": q, "rows": rows}, fetch, resp)


def socres(domain: Any, id: Any, fetch: Optional[Fetch] = None, resp: Optional[list] = None) -> Any:  # noqa: A002
    """A Socrata dataset and the address of its CSV export: R's ``socres()``."""
    return run("socres", {"domain": domain, "id": id}, fetch, resp)


def arcres(layer: Any, fetch: Optional[Fetch] = None, resp: Optional[list] = None) -> Any:
    """An ArcGIS feature layer: R's ``arcres()``."""
    return run("arcres", {"layer": layer}, fetch, resp)


def scres(pid: Any, lang: Any = None, fetch: Optional[Fetch] = None, resp: Optional[list] = None) -> Any:
    """The address of a Statistics Canada table: R's ``scres()``."""
    return run("scres", {"pid": pid, "lang": lang}, fetch, resp)


def srcls() -> Any:
    """The sources the package knows by key: R's ``srcls()``."""
    return run("srcls", {})


def srcurl(key: Any, fetch: Optional[Fetch] = None, resp: Optional[list] = None) -> Any:
    """The address of a source of ``srcls()``: R's ``srcurl()``."""
    return run("srcurl", {"key": key}, fetch, resp)


def srcget(url: Any, dest: Any, over: Any = None, wait: Any = None, fetch: Optional[Fetch] = None,
           resp: Optional[list] = None) -> Any:
    """An address downloaded to a file, with its size and SHA-256: R's ``srcget()``."""
    return run("srcget", {"url": url, "dest": dest, "over": over, "wait": wait}, fetch, resp)


def ovrget(drid: Any, dest: Any, lang: Any = None, over: Any = None, wait: Any = None,
           fetch: Optional[Fetch] = None, resp: Optional[list] = None) -> Any:
    """A director's report of Ontario's Special Investigations Unit: R's ``ovrget()``."""
    return run("ovrget", {"drid": drid, "dest": dest, "lang": lang, "over": over, "wait": wait}, fetch, resp)


def odls(base: Any = None, fetch: Optional[Fetch] = None, resp: Optional[list] = None) -> Any:
    """The tables of the project's data service: R's ``odls()``."""
    return run("odls", {"base": base}, fetch, resp)


def odtab(key: Any, cols: Any = None, refresh: Any = None, base: Any = None, fetch: Optional[Fetch] = None,
          resp: Optional[list] = None) -> Any:
    """One table of the data service, checked against its SHA-256 and kept
    in R's cache folder: R's ``odtab()``."""
    return run("odtab", {"key": key, "cols": cols, "refresh": refresh, "base": base}, fetch, resp)


def indtabs(pat: Any = None, base: Any = None, fetch: Optional[Fetch] = None,
            resp: Optional[list] = None) -> Any:
    """The service's tables of Indigenous statistics: R's ``indtabs()``."""
    return run("indtabs", {"pat": pat, "base": base}, fetch, resp)


def indiex(name: Any = None, load: Any = None, base: Any = None, fetch: Optional[Fetch] = None,
           resp: Optional[list] = None) -> Any:
    """The tables on one subject, or the first of them: R's ``indiex()``."""
    return run("indiex", {"name": name, "load": load, "base": base}, fetch, resp)


def fbiget(what: Any = None, place: Any = None, offense: Any = None, from_: Any = None, to: Any = None,
           type: Any = None, key: Any = None, wait: Any = None, fetch: Optional[Fetch] = None,  # noqa: A002
           resp: Optional[list] = None) -> Any:
    """A table of the FBI's Crime Data Explorer interface: R's ``fbiget()``.
    The key is ``key`` or the environment variable FBI_API_KEY; it is sent
    to api.usa.gov only and never kept or shown."""
    return run("fbiget", {"what": what, "place": place, "offense": offense, "from": from_, "to": to,
                          "type": type, "key": key, "wait": wait}, fetch, resp)


def fbiblk(set: Any = None, state: Any = None, year: Any = None, dir: Any = None,  # noqa: A002
           over: Any = None, wait: Any = None, fetch: Optional[Fetch] = None, resp: Optional[list] = None) -> Any:
    """The FBI's bulk files, listed or downloaded to ``dir``: R's ``fbiblk()``."""
    return run("fbiblk", {"set": set, "state": state, "year": year, "dir": dir, "over": over, "wait": wait},
               fetch, resp)

