# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)
"""The network clients: their requests and answers through the kernels,
offline (saved answers, a fetch function, a server on this machine); the
public services only with CRIMLAB_NET=1."""

from __future__ import annotations

import hashlib
import http.server
import json
import os
import threading
import time

import pytest

from crimlab import _web

WDS = '{"status":"SUCCESS","object":"https://www150.statcan.gc.ca/n1/tbl/csv/35100177-eng.zip"}'


def test_saved_answers_and_the_address_asked():
    r = _web.scres("35-10-0177-01", resp=[{"code": 200, "body": WDS}])
    assert r == "https://www150.statcan.gc.ca/n1/tbl/csv/35100177-eng.zip"
    asked = []

    def f(q):
        asked.append(q)
        return {"code": 200, "body": WDS}

    assert _web.scres(35100177, fetch=f) == r
    assert asked[0]["url"] == "https://www150.statcan.gc.ca/t1/wds/rest/getFullTableDownloadCSV/35100177/en"
    assert asked[0]["hdr"]["User-Agent"].startswith("crimlab/")
    with pytest.raises(ValueError, match="answer 1 of `resp` is to https://x, not to"):
        _web.scres("35100177", resp=[{"url": "https://x", "code": 200, "body": WDS}])


def test_refusals_in_the_words_of_r(monkeypatch):
    monkeypatch.setattr(_web.time, "sleep", lambda s: None)
    with pytest.raises(ValueError, match=r"^scres: Statistics Canada did not find the table `99999999`\.$"):
        _web.scres("99999999", resp=[{"code": 200, "body": '{"status":"FAILED"}'}])
    with pytest.raises(ValueError, match=r"does not serve the dataset `a` \(404\) at "):
        _web.ckanres("https://data.ontario.ca", "a", resp=[{"code": 404}])
    n = []

    def busy(q):
        n.append(q.get("pause", 0))
        return {"code": 503}

    with pytest.raises(ValueError, match=r"unavailable \(503\).*stopped after 6 attempts"):
        _web.ckanres("https://data.ontario.ca", "a", fetch=busy)
    assert len(n) == 6 and n[0] == 0 and all(0.5 * 2 ** (i - 1) <= p <= 2 ** (i - 1) for i, p in enumerate(n[1:], 1))


@pytest.mark.parametrize(
    "db, table",
    [("..", "t1"), (".", "t1"), ("db1", ".."), ("../../x", "t1"), ("/tmp", "t1"), ("db1", "../t1"), ("a/b", "t1"),
     ("a\\b", "t1"), ("C:", "t1"), ("", "t1"), ("db\u0000x", "t1"), ("db1", "t\u00e9"), (["db1"], "t1"), (None, "t1")],
)
def test_odtab_keeps_tables_under_the_cache_folder_only(db, table):
    # a manifest naming a place outside the cache folder is refused before
    # anything is fetched or written
    e = {"key": "k", "db": db, "table": table, "sha256": "ab" * 32}
    m = {"url": "https://data.crimlab.dev/manifest.json", "code": 200, "body": json.dumps({"datasets": [e]})}
    with pytest.raises(ValueError, match=r"^odtab: https://data\.crimlab\.dev lists `k` without a usable db and table\.$"):
        _web.odtab("k", resp=[m])


def test_srcls_and_a_key():
    t = _web.srcls()
    assert "tps-mci" in list(t["key"]) and len(t["key"]) == 41
    assert _web.srcurl("siu-reports") == "https://www.siu.on.ca/en/directors_reports.php"


class _H(http.server.BaseHTTPRequestHandler):
    def log_message(self, *a):
        pass

    def do_GET(self):  # noqa: N802
        p = self.path
        if p == "/redir":
            self.send_response(302)
            self.send_header("Location", "/wds")
            self.end_headers()
        elif p == "/away":
            self.send_response(302)
            self.send_header("Location", "http://example.invalid/wds")
            self.end_headers()
        elif p == "/big":
            self.send_response(200)
            self.end_headers()
            self.wfile.write(b"x" * 5000)
        elif p == "/slow":
            threading.Event().wait(3)
            self.send_response(200)
            self.end_headers()
        elif p == "/trickle":
            self.send_response(200)
            self.send_header("Content-Length", "100000")
            self.end_headers()
            try:
                for _ in range(400):
                    self.wfile.write(b"x")
                    self.wfile.flush()
                    threading.Event().wait(0.05)
            except OSError:
                pass
        else:
            b = WDS.encode()
            self.send_response(200)
            self.send_header("Content-Length", str(len(b)))
            self.end_headers()
            self.wfile.write(b)


@pytest.fixture()
def srv():
    s = http.server.ThreadingHTTPServer(("127.0.0.1", 0), _H)
    t = threading.Thread(target=s.serve_forever, daemon=True)
    t.start()
    yield f"http://127.0.0.1:{s.server_address[1]}"
    s.shutdown()


def test_fetch_follows_the_same_host_only(srv):
    q = {"url": srv + "/redir", "hdr": {"User-Agent": "crimlab/test"}, "wait": 5, "max": 1e6, "redir": 5}
    a = _web.fetch(q)
    assert a["code"] == 200 and json.loads(a["body"])["status"] == "SUCCESS"
    assert "another server refused" in _web.fetch({**q, "url": srv + "/away"})["err"]
    assert _web.fetch({**q, "redir": 0})["code"] == 302
    assert "larger than the 1000 bytes" in _web.fetch({**q, "url": srv + "/big", "max": 1000})["err"]
    t = _web.fetch({**q, "url": srv + "/slow", "wait": 0.5})
    assert t.get("tmo") is True
    # a server that sends a byte every 50 ms: stopped at the deadline, not
    # when 64 KiB have come (stress round 4, M02's sibling)
    t0 = time.monotonic()
    t = _web.fetch({**q, "url": srv + "/trickle", "wait": 1})
    assert t.get("tmo") is True and time.monotonic() - t0 < 5


def test_srcget_writes_the_file_and_its_hash(srv, tmp_path):
    d = tmp_path / "t.json"
    r = _web.srcget(srv + "/wds", str(d))
    assert r["bytes"] == len(WDS) and r["sha256"] == hashlib.sha256(WDS.encode()).hexdigest()
    assert d.read_text() == WDS and not (tmp_path / "t.json.part").exists()
    with pytest.raises(ValueError, match="exists; `over = TRUE` replaces it"):
        _web.srcget(srv + "/wds", str(d))


@pytest.mark.skipif(os.environ.get("CRIMLAB_NET") != "1", reason="the public services: CRIMLAB_NET=1")
def test_public_services():
    assert _web.scres("35-10-0177-01").startswith("https://www150.statcan.gc.ca/")
    assert len(_web.ckanls("https://data.ontario.ca", "police", rows=2)["id"]) <= 2
