#!/usr/bin/env python3
"""Serve the page of `just wasm-notebook` on this machine: `just wasm-notebook-serve`.

    python scripts/wasm/serve_notebook.py [DIRECTORY] [--port PORT] [--bind ADDRESS] [--no-isolation]

A static file server (Python's own, nothing to install) that adds the two headers of a
cross-origin isolated page:

    Cross-Origin-Opener-Policy: same-origin
    Cross-Origin-Embedder-Policy: require-corp

The page runs without them. With them the browser gives it shared memory, which marimo's
interrupt button needs (an edit-mode page, the default of `just wasm-notebook`, has one; a
run-mode page has none). On a host that does not send them an edit-mode page isolates itself
with a service worker of its own (scripts/wasm/pp_hj-isolation.js), by loading itself once
more at the first visit; --no-isolation serves the page that way.

It listens on 127.0.0.1 only, unless --bind says otherwise, and stops with Ctrl-C.
"""

from __future__ import annotations

import argparse
import functools
import http.server
import sys
from pathlib import Path

ISOLATION = (
    ("Cross-Origin-Opener-Policy", "same-origin"),
    ("Cross-Origin-Embedder-Policy", "require-corp"),
)


class Handler(http.server.SimpleHTTPRequestHandler):
    """Static files with the content types a browser insists on, never cached, with extra headers."""

    extensions_map = {
        **http.server.SimpleHTTPRequestHandler.extensions_map,
        ".wasm": "application/wasm",
        ".mjs": "text/javascript",
        ".js": "text/javascript",
        ".whl": "application/zip",
        ".zst": "application/octet-stream",
        ".json": "application/json",
        ".md": "text/plain; charset=utf-8",  # the licence files of the page, readable in the browser
    }
    protocol_version = "HTTP/1.1"

    def __init__(self, *args, extra_headers=(), log=None, **kwargs):
        self._extra_headers = extra_headers
        self._log = log
        super().__init__(*args, **kwargs)

    def end_headers(self):
        # a page exported again must not be served from the browser's cache
        self.send_header("Cache-Control", "no-store")
        for name, value in self._extra_headers:
            self.send_header(name, value)
        super().end_headers()

    def log_message(self, format, *args):  # noqa: A002 (the base class's name)
        if self._log is not None:
            self._log.append(format % args)


def server(directory: str | Path, *, port: int = 0, bind: str = "127.0.0.1", isolation: bool = True, log: list | None = None, handler=Handler):
    """A server of `directory` (not yet serving): `serve_forever()` runs it, `shutdown()` ends it.
    `port=0` takes a free port (`server_address[1]`); `log` receives the request lines; `handler`
    is the class that answers (the page test serves one file changed with a class of its own)."""
    handler = functools.partial(handler, directory=str(directory), extra_headers=ISOLATION if isolation else (), log=log)
    made = http.server.ThreadingHTTPServer((bind, port), handler)
    made.daemon_threads = True
    return made


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("directory", nargs="?", default="dist/notebook")
    parser.add_argument("--port", type=int, default=8000, help="0: a free port")
    parser.add_argument("--bind", default="127.0.0.1")
    parser.add_argument("--no-isolation", action="store_true", help="without the two cross-origin isolation headers")
    args = parser.parse_args(argv)

    directory = Path(args.directory).resolve()
    if not (directory / "index.html").is_file():
        print(f"just wasm-notebook-serve: no page in {directory}: export it with `just wasm-notebook`", file=sys.stderr)
        return 1
    try:
        serving = server(directory, port=args.port, bind=args.bind, isolation=not args.no_isolation)
    except OSError as error:
        print(f"just wasm-notebook-serve: cannot listen on {args.bind}:{args.port} ({error}); choose another port", file=sys.stderr)
        return 1
    host = f"[{args.bind}]" if ":" in args.bind else args.bind
    print(f"serving {directory}")
    print(f"open http://{host}:{serving.server_address[1]}/ in a browser (Ctrl-C stops the server)")
    if args.no_isolation:
        print("without the two isolation headers, as a static host: an edit-mode page isolates itself with its service worker")
    else:
        print("with Cross-Origin-Opener-Policy: same-origin and Cross-Origin-Embedder-Policy: require-corp")
    sys.stdout.flush()
    try:
        serving.serve_forever()
    except KeyboardInterrupt:
        print()
    finally:
        serving.server_close()
    return 0


if __name__ == "__main__":
    sys.exit(main())
