#!/usr/bin/env python3
"""Export example/notebook.py as a static page that runs in the browser: `just wasm-notebook`.

    python scripts/wasm/export_notebook.py [OUTDIR] [--mode run|edit] [--offline] [--wheel WHEEL_OR_DIRECTORY]
                                           [--hide-code] [--if-needed] [--install-browser]

    OUTDIR         where the page goes (default dist/notebook); a page of an earlier export there is replaced
    --mode         run (default): the cells' results, the code readable, nothing editable;
                   edit: marimo's editor in the browser (cells are started by the reader)
    --offline      a self-contained page: the Python runtime and every package are copied into
                   OUTDIR and the page asks no other host for anything (needs Playwright with
                   Chromium in this Python). Without it the runtime comes from a CDN at each visit.
    --wheel        the Pyodide wheel of `just wasm-wheel`, or a directory with exactly one (default dist)
    --hide-code    run mode without the code of the cells
    --if-needed    do nothing when OUTDIR already holds the page of this wheel, notebook and options
    --install-browser   with --offline: let Playwright download its Chromium first if it is missing

It needs marimo in this Python (the release whose Pyodide the wheel is tested in; `just
wasm-notebook` installs it) and `uv` on the PATH (marimo finds the notebook's own module with it).

What it does:

1. It writes a copy of the notebook with a PEP 723 header (numpy, altair, and pp_hj as the wheel)
   next to a copy of example/_display.py, in a temporary directory. The committed notebook has no
   header: it would name a file that exists only after a build.
2. `marimo export html-wasm` on the copy: marimo copies the wheel to public/wheels/, packs
   _display.py as a second small wheel, and the page installs both before its first cell.
3. It removes the CLAUDE.md marimo copies into every export, checks that the page names no
   directory of this machine, and writes pp_hj-page.json: what was exported from what.

The page is static: any web server can serve OUTDIR (`just wasm-notebook-serve` does, locally).
"""

from __future__ import annotations

import argparse
import hashlib
import json
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

REPOSITORY = Path(__file__).resolve().parents[2]
EXAMPLE = REPOSITORY / "example"
WHEEL = re.compile(r"^pp_hj-.*-pyemscripten_\d+_\d+_wasm32\.whl$")
MANIFEST = "pp_hj-page.json"
# what marimo writes into an export directory (removed before a new export, so that a page
# never keeps the files of an earlier one)
EXPORTED = ("index.html", "assets", "public", "pyodide", "packages", "lockfile", "CLAUDE.md", MANIFEST)

HEADER = """\
# /// script
# requires-python = ">=3.10"
# dependencies = [
#     "marimo",
#     "numpy",
#     "altair",
#     "pp_hj @ {wheel}",
# ]
# ///

"""


def fail(message: str) -> "NoReturn":  # noqa: F821
    print(f"just wasm-notebook: {message}", file=sys.stderr)
    sys.exit(1)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as file:
        for block in iter(lambda: file.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def find_wheel(where: Path) -> Path:
    if where.is_file():
        return where.resolve()
    wheels = sorted(p for p in where.glob("*.whl") if WHEEL.match(p.name)) if where.is_dir() else []
    if len(wheels) != 1:
        fail(
            f"expected exactly one pp_hj Pyodide wheel in {where}, found {len(wheels)}: "
            "build it with `just wasm-wheel` (or name it with --wheel)"
        )
    return wheels[0].resolve()


def marimo_version() -> str:
    try:
        import marimo
    except ImportError:
        fail(f"marimo is not installed in {sys.executable}: run this through `just wasm-notebook`")
    return marimo.__version__


def identity(wheel: Path, mode: str, offline: bool, show_code: bool) -> dict:
    """What a page is exported from; equal identities give equal pages."""
    return {
        "wheel": {"name": wheel.name, "bytes": wheel.stat().st_size, "sha256": sha256(wheel)},
        "notebook": {"sha256": sha256(EXAMPLE / "notebook.py")},
        "display": {"sha256": sha256(EXAMPLE / "_display.py")},
        "mode": mode,
        "show_code": show_code,
        "offline": offline,
        "marimo": marimo_version(),
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("outdir", nargs="?", default="dist/notebook")
    parser.add_argument("--mode", choices=["run", "edit"], default="run")
    parser.add_argument("--offline", action="store_true")
    parser.add_argument("--wheel", default=str(REPOSITORY / "dist"))
    parser.add_argument("--hide-code", action="store_true")
    parser.add_argument("--if-needed", action="store_true")
    parser.add_argument("--install-browser", action="store_true")
    args = parser.parse_args(argv)

    out = Path(args.outdir).resolve()
    wheel = find_wheel(Path(args.wheel))
    show_code = args.mode == "run" and not args.hide_code
    made_from = identity(wheel, args.mode, args.offline, show_code)
    manifest = out / MANIFEST
    if args.if_needed and manifest.is_file() and (out / "index.html").is_file():
        try:
            if json.loads(manifest.read_text()).get("made_from") == made_from:
                print(f"{out} is the page of {wheel.name} and the notebook as they are: nothing to do")
                return 0
        except json.JSONDecodeError:
            pass
    if shutil.which("uv") is None:
        fail("uv is not on the PATH (marimo's export needs it to find the notebook's own module)")
    if out.exists() and not out.is_dir():
        fail(f"{out} is not a directory")
    if out.is_dir() and any(out.iterdir()) and not (out / "index.html").is_file():
        fail(f"{out} is not empty and holds no exported page: choose another directory")
    for name in EXPORTED:
        old = out / name
        if old.is_dir():
            shutil.rmtree(old)
        elif old.exists():
            old.unlink()

    if args.offline and args.install_browser:
        subprocess.run([sys.executable, "-m", "playwright", "install", "chromium"], check=True)

    with tempfile.TemporaryDirectory(prefix="pp_hj-notebook-") as scratch:
        copy = Path(scratch) / "notebook.py"
        copy.write_text(HEADER.format(wheel=wheel.as_posix()) + (EXAMPLE / "notebook.py").read_text())
        shutil.copyfile(EXAMPLE / "_display.py", Path(scratch) / "_display.py")
        command = [sys.executable, "-m", "marimo", "export", "html-wasm", str(copy), "-o", str(out)]
        command += ["--mode", args.mode, "--no-sandbox", "--force"]
        if args.mode == "run":
            command.append("--show-code" if show_code else "--no-show-code")
        if args.offline:
            command.append("--offline")
        print(f"marimo {made_from['marimo']}: exporting example/notebook.py with {wheel.name} ({args.mode} mode"
              f"{', self-contained' if args.offline else ''}) into {out}", flush=True)
        done = subprocess.run(command, cwd=scratch, capture_output=True, text=True, check=False)
        if done.returncode != 0:
            fail(f"`marimo export html-wasm` failed (exit code {done.returncode}):\n{done.stdout}\n{done.stderr}")
        scratch_names = (str(Path(scratch)), str(Path(scratch).resolve()))

    # marimo copies its notes for coding assistants into every export: not part of the page
    (out / "CLAUDE.md").unlink(missing_ok=True)
    page = out / "index.html"
    shipped = out / "public" / "wheels" / wheel.name
    if not page.is_file() or not shipped.is_file():
        fail(f"the export is incomplete: {page.name} or public/wheels/{wheel.name} is missing in {out}")
    if sha256(shipped) != made_from["wheel"]["sha256"]:
        fail(f"public/wheels/{wheel.name} is not the wheel that was given")
    text = page.read_text()
    private = sorted({name for name in (*scratch_names, wheel.parent.as_posix(), str(Path.home())) if name in text})
    if private:
        fail(f"the page names a directory of this machine ({', '.join(private)}): not published")
    if args.offline:
        # a self-contained page installs from its own lock file, which names a second copy of the wheel
        locks = [json.loads(path.read_text()) for path in sorted((out / "lockfile").glob("*.json"))]
        entries = [lock.get("packages", {}).get("pp-hj") for lock in locks]
        if not entries or any(entry is None or entry.get("sha256") != made_from["wheel"]["sha256"] for entry in entries):
            fail("the lock file of the self-contained page does not name the wheel that was given")
        if any(not (out / "lockfile" / entry["file_name"]).is_file() for entry in entries):
            fail("the wheel named by the lock file of the self-contained page is missing")
        # marimo also leaves the copy a page with its runtime from a CDN installs from; the
        # self-contained page never asks for it (30 MB less to publish)
        shipped.unlink()
    elif f"../public/wheels/{wheel.name}" not in text:
        fail("the page does not install the wheel from public/wheels/")

    files = [p for p in out.rglob("*") if p.is_file()]
    size = sum(p.stat().st_size for p in files)
    manifest.write_text(json.dumps({"made_from": made_from, "files": len(files) + 1, "bytes": size}, indent=1) + "\n")
    print(f"wrote {out}: {len(files) + 1} files, {size / 1e6:.1f} MB (the wheel is {wheel.stat().st_size / 1e6:.1f} MB of them)")
    if not args.offline:
        print("the page loads the Python runtime and its packages from cdn.jsdelivr.net, files.pythonhosted.org and "
              "wasm.marimo.app at every visit; --offline puts them into the page")
    print("serve it with `just wasm-notebook-serve` (a page opened from the disk does not run)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
