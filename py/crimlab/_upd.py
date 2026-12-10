# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)
"""The notice of a newer release.

``import crimlab`` in an interactive session (the Python prompt, IPython, a
notebook) says in one line on standard error when a newer release exists.
The page of the latest release is asked for at most once a day, in a
thread, with a limit of two seconds, and the answer is kept in the cache
directory of the user; the notice itself reads only that file. Nothing is
sent but the request, and nothing about the user is collected. A script
never asks. ``CRIMLAB_NO_UPDATE_CHECK`` set to anything, or
``CRIMLAB_UPDATE_CHECK`` set to ``0``, turns the notice off.
"""

from __future__ import annotations

import os
import re
import logging
import sys
import threading
import time
from typing import Callable, Optional

HOST = "github.com"
PATH = "/rootcoder007/crimlab/releases/latest"
DAY = 86400.0
_TAG = re.compile(r"/releases/tag/v([0-9]+(?:\.[0-9]+)*)\s*$")
_VER = re.compile(r"[0-9]+(?:\.[0-9]+)*$")


def parse(location: Optional[str]) -> Optional[str]:
    """The version in the Location header of the answer, or None."""
    m = _TAG.search(location or "")
    return m.group(1) if m else None


def latest(timeout: float = 2.0) -> Optional[str]:
    """The version of the latest release, or None when it cannot be had."""
    import http.client
    import ssl

    try:
        c = http.client.HTTPSConnection(
            HOST, timeout=timeout, context=ssl.create_default_context()
        )
        try:
            c.request("HEAD", PATH, headers={"User-Agent": "crimlab"})
            return parse(c.getresponse().getheader("Location"))
        finally:
            c.close()
    except Exception:  # no network, no TLS, another answer: no notice
        return None


def key(v: str) -> tuple[int, ...]:
    """A version as numbers, for comparison."""
    return tuple(int(x) for x in re.findall(r"[0-9]+", v))


def cache() -> str:
    """The file that keeps the last answer and its time."""
    if sys.platform == "win32":
        base = os.environ.get("LOCALAPPDATA") or os.path.expanduser("~")
    else:
        base = os.environ.get("XDG_CACHE_HOME") or os.path.join(os.path.expanduser("~"), ".cache")
    return os.path.join(base, "crimlab", "update-py")


def read(path: str) -> tuple[float, Optional[str]]:
    """The time and the version kept in the file; (0, None) without one."""
    try:
        with open(path, encoding="ascii") as f:
            t, _, v = f.read(64).strip().partition(" ")
        return float(t), v if _VER.match(v) else None
    except (OSError, ValueError):
        return 0.0, None


def write(path: str, now: float, v: Optional[str]) -> None:
    """Keep the answer; a place that cannot be written is left alone."""
    try:
        os.makedirs(os.path.dirname(path), exist_ok=True)
        with open(path, "w", encoding="ascii") as f:
            f.write(f"{now:.0f} {v or '-'}\n")
    except OSError as e:
        logging.getLogger("crimlab").debug("cannot keep the update answer: %r", e)


def off(live: bool) -> bool:
    """Is the notice turned off: in a script, by CRIMLAB_NO_UPDATE_CHECK, or
    by CRIMLAB_UPDATE_CHECK set to 0, false, no or off."""
    no = os.environ.get("CRIMLAB_UPDATE_CHECK", "").lower() in ("0", "false", "no", "off")
    return not live or no or bool(os.environ.get("CRIMLAB_NO_UPDATE_CHECK"))


def updchk(ask: Callable[[], Optional[str]] = latest) -> dict[str, object]:
    """Ask whether a newer release exists.

    Asks the project's release page once, now, and says in one line whether
    the latest release is newer than the installed package. Nothing is sent
    but that request (a limit of two seconds), and nothing is kept. The
    package asks on its own only at the prompt, at most once a day.

    Returns a mapping: ``current`` (the installed version), ``latest`` (the
    latest release, None when the page could not be reached) and ``newer``.

    .. rdoc begin

    Returns
    -------
    Invisibly, a list: ``current`` (character, the installed version), ``latest``
    (character, the latest release, ``NA`` when the page could not be reached) and
    ``newer`` (logical, ``TRUE`` when ``latest`` is above ``current``; ``FALSE`` when
    ``latest`` is ``NA``). One line is printed.

    .. rdoc end


    .. rdoc begin

    Notes
    -----

    Attaching the package in an interactive session asks too, at most once a day,
    unless the notice has been turned off (see the section "Notice of a newer release"
    of crimlab-package).

    The request is one HTTP HEAD of
    `https://github.com/rootcoder007/crimlab/releases/latest
    <https://github.com/rootcoder007/crimlab/releases/latest>`__ (``curlGetHeaders()``,
    redirects not followed, ``timeout`` 2 seconds); the version is read from the
    ``Location`` header (``.../releases/tag/v<x.y.z>``) and compared with
    ``utils::compareVersion()``. Any failure (no network, a timeout, an answer without
    that header) gives ``latest = NA`` and no error or warning.

    **Other languages**

    The function is in the command line (``crimlab updchk ...``) and in the Python, Go,
    Rust, Java and JavaScript bindings, by the same name and arguments. There the
    request it makes and the reading of each answer are the package's C++ code
    (cli/jweb.inc; R keeps its own reading and base R's download functions, and
    reference cases check that both give the same result from the same answers). The
    bytes are moved by each language's standard library (Python ``urllib``, Go
    ``net/http``, Java ``java.net.http``, JavaScript ``fetch()``); the command line and
    the Rust crate fetch over https through noqtis when built with it, else through the
    system's libcurl, loaded when needed, else refuse with "built without HTTPS
    support: install noqtis and rebuild, or pass a saved response" (``crimlab -V`` names
    the transport). Each also runs from saved answers (``crimlab -r FILE``, the argument
    ``resp``) and from a fetch function of the caller's. Each sends the User-Agent
    ``crimlab/<version> (+https://crimlab.dev)`` and no other header of its own,
    verifies certificates and host names, follows redirects only to the same host and
    never from https to http, and keeps nothing but what R keeps. noqtis speaks TLS 1.3
    only: until it speaks TLS 1.2 its transport cannot reach the hosts that offer
    nothing newer (Statistics Canada's www150.statcan.gc.ca and the Socrata portals of
    New York City, Chicago and Los Angeles, as of November 2026); libcurl and the
    standard libraries can. R's fetching of a large file in chunks that a later call
    continues is R's alone: elsewhere a file comes in one request, tried again as R
    tries it.

    .. rdoc end

    """
    from ._version import __version__ as cur

    v = ask()
    new = v is not None and key(v) > key(cur)
    if v is None:
        print("crimlab: the release page could not be reached")
    elif new:
        print(f"crimlab {v} is available (this is {cur}): https://{HOST}{PATH}")
    else:
        print(f"crimlab {cur} is the latest release")
    return {"current": cur, "latest": v, "newer": new}


def message(cur: str, path: str, now: float, ask: Callable[[], None]) -> Optional[str]:
    """The text of the notice from the kept answer, or None; ``ask`` is
    called when that answer is older than a day."""
    t, v = read(path)
    if now < t or now - t >= DAY:
        ask()
    if v is None or key(v) <= key(cur):
        return None
    return (
        f"crimlab {v} is available (this is {cur}): https://{HOST}{PATH}\n"
        "CRIMLAB_NO_UPDATE_CHECK=1 stops this notice."
    )


def notify(cur: str) -> None:
    """Called by ``import crimlab``; never raises."""
    try:
        live = hasattr(sys, "ps1") or bool(sys.flags.interactive)
        if off(live):
            return
        path = cache()

        def ask() -> None:
            # the day is counted from the question; the thread is not a
            # daemon, so the interpreter never ends under an open connection
            write(path, time.time(), read(path)[1])
            threading.Thread(
                target=lambda: write(path, time.time(), latest()), name="crimlab-update"
            ).start()

        m = message(cur, path, time.time(), ask)
        if m:
            print(m, file=sys.stderr)
    # import crimlab never fails on the notice, whatever goes wrong in it
    except Exception as e:  # noqa: BLE001
        # logged, not shown: the notice is optional, a failure is not lost
        logging.getLogger("crimlab").debug("update notice failed: %r", e)
