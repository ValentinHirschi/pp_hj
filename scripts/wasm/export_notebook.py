#!/usr/bin/env python3
"""Export example/notebook.py as a static page that runs in the browser: `just wasm-notebook`.

    python scripts/wasm/export_notebook.py [OUTDIR] [--mode run|edit] [--offline] [--wheel WHEEL_OR_DIRECTORY]
                                           [--if-needed] [--install-browser] [--keep-ld-library-path]

    OUTDIR         where the page goes (default dist/notebook). The page of an earlier export there is
                   replaced once the new one is complete; if the export fails it stays as it was. Other
                   files in OUTDIR (a host's configuration, say) are left alone; a directory that holds
                   something else and no page is refused.
    --mode         run (default): the cells' results with their code, nothing editable;
                   edit: marimo's editor in the browser (cells are started by the reader)
    --offline      a self-contained page: the Python runtime and every package are copied into
                   OUTDIR and the page asks no other host for anything (needs Playwright with
                   Chromium in this Python). Without it the runtime comes from a CDN at each visit.
    --wheel        the Pyodide wheel of `just wasm-wheel`, or a directory with exactly one (default dist)
    --if-needed    do nothing when OUTDIR already holds the page of this wheel, notebook and options
    --install-browser   with --offline: let Playwright download its Chromium first if it is missing
    --keep-ld-library-path   with --offline: start marimo, hence its Chromium, with this shell's
                   LD_LIBRARY_PATH (by default without it: a library path set for other programs
                   breaks the libraries a downloaded browser brings along)

It needs marimo in this Python (the release whose Pyodide the wheel is tested in; `just
wasm-notebook` installs it) and `uv` on the PATH (marimo finds the notebook's own module with it).

What it does:

1. It writes a copy of the notebook with a PEP 723 header (numpy, altair, and pp_hj as the wheel)
   next to a copy of example/_display.py, in a temporary directory. The committed notebook has no
   header: it would name a file that exists only after a build.
2. `marimo export html-wasm` on the copy, into a new directory beside OUTDIR: marimo copies the
   wheel to public/wheels/, packs _display.py as a second small wheel, and the page installs
   both before its first cell.
3. It removes the CLAUDE.md marimo copies into every export, checks that the page names no
   directory of this machine, copies the licence files the wheel carries into licenses/ (pp_hj's
   own, and Symbolica's: the page runs Symbolica, compiled into the wheel, and must carry its
   licence), and writes pp_hj-page.json: what was exported from what.
4. Only then it puts the page into OUTDIR, in place of the one that was there.

The page is static: any web server can serve OUTDIR (`just wasm-notebook-serve` does, locally).
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import zipfile
from pathlib import Path

REPOSITORY = Path(__file__).resolve().parents[2]
EXAMPLE = REPOSITORY / "example"
WHEEL = re.compile(r"^pp_hj-.*-pyemscripten_\d+_\d+_wasm32\.whl$")
MANIFEST = "pp_hj-page.json"
# Where the licence files of the wheel go in the page, and the one a page must have: the wheel
# holds Symbolica, compiled, and Symbolica's licence asks that every copy carries its text.
LICENCES = "licenses"
SYMBOLICA_LICENCE = "symbolica/License.md"
# What an export writes at the top of its directory: marimo 0.26's files, and ours. A page that
# is replaced loses these and what its own pp_hj-page.json lists; nothing else in OUTDIR is
# touched. A directory that holds only such names is a page, or what an interrupted export of
# an earlier version of this script left of one.
EXPORTED = (
    "index.html", "assets", "public", "pyodide", "packages", "lockfile", "CLAUDE.md", MANIFEST, LICENCES,
    "favicon.ico", "favicon-16x16.png", "favicon-32x32.png", "android-chrome-192x192.png", "android-chrome-512x512.png",
    "apple-touch-icon.png", "logo.png", "manifest.json", "site.webmanifest", ".nojekyll",
)  # fmt: skip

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


def identity(wheel: Path, mode: str, offline: bool, licences: dict[str, bytes]) -> dict:
    """What a page is exported from; equal identities give equal pages."""
    return {
        "wheel": {"name": wheel.name, "bytes": wheel.stat().st_size, "sha256": sha256(wheel)},
        "licences": {name: hashlib.sha256(content).hexdigest() for name, content in sorted(licences.items())},
        "notebook": {"sha256": sha256(EXAMPLE / "notebook.py")},
        "display": {"sha256": sha256(EXAMPLE / "_display.py")},
        "mode": mode,
        "offline": offline,
        "marimo": marimo_version(),
    }


def wheel_licences(wheel: Path) -> dict[str, bytes]:
    """The licence files a wheel carries (`*.dist-info/licenses/`), by their path below that directory."""
    found: dict[str, bytes] = {}
    try:
        with zipfile.ZipFile(wheel) as archive:
            for name in archive.namelist():
                head, marker, tail = name.partition(".dist-info/licenses/")
                if marker and tail and "/" not in head and not tail.endswith("/"):
                    found[tail] = archive.read(name)
    except NotImplementedError:
        fail(f"{wheel.name} is compressed with Zstandard, which this Python ({sys.version.split()[0]}) cannot read: use Python 3.14")
    return found


def remove(path: Path) -> None:
    if path.is_dir() and not path.is_symlink():
        shutil.rmtree(path)
    elif path.exists() or path.is_symlink():
        path.unlink()


def earlier_page(out: Path) -> set[str]:
    """The names at the top of `out` that belong to the page exported there before."""
    names = set(EXPORTED)
    try:
        names.update(str(name) for name in json.loads((out / MANIFEST).read_text()).get("entries", []))
    except (OSError, ValueError, AttributeError):
        pass
    return names


def beside(out: Path, what: str) -> Path:
    """A directory of this script next to `out` (on the same file system, so that moves are renames)."""
    return out.with_name(f".{out.name}.pp_hj-export-{what}")


def put_into_place(staging: Path, out: Path) -> None:
    """Replace the page in `out` by the finished one in `staging`: the entries of the earlier
    page are moved aside, the new ones moved in, the old ones deleted. What else `out` holds
    stays. If a move fails the earlier page is put back."""
    out.mkdir(parents=True, exist_ok=True)
    aside = beside(out, "old")
    remove(aside)
    aside.mkdir()
    new = sorted(entry.name for entry in staging.iterdir())
    moved_aside, moved_in = [], []
    try:
        for name in sorted(earlier_page(out) | set(new)):
            if (out / name).exists() or (out / name).is_symlink():
                shutil.move(out / name, aside / name)
                moved_aside.append(name)
        for name in new:
            shutil.move(staging / name, out / name)
            moved_in.append(name)
    except OSError as error:
        for name in moved_in:
            remove(out / name)
        for name in moved_aside:
            shutil.move(aside / name, out / name)
        remove(aside)
        fail(f"the finished page could not be put into {out} ({error}); the page that was there is unchanged")
    remove(aside)
    remove(staging)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("outdir", nargs="?", default="dist/notebook")
    parser.add_argument("--mode", choices=["run", "edit"], default="run")
    parser.add_argument("--offline", action="store_true")
    parser.add_argument("--wheel", default=str(REPOSITORY / "dist"))
    parser.add_argument("--if-needed", action="store_true")
    parser.add_argument("--install-browser", action="store_true")
    parser.add_argument("--keep-ld-library-path", action="store_true")
    args = parser.parse_args(argv)

    out = Path(args.outdir).resolve()
    wheel = find_wheel(Path(args.wheel))
    licences = wheel_licences(wheel)
    made_from = identity(wheel, args.mode, args.offline, licences)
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
    if out.is_dir() and not (out / "index.html").is_file() and not manifest.is_file():
        # no page: an empty directory, or the files of an interrupted export, are fine
        foreign = sorted(entry.name for entry in out.iterdir() if entry.name not in EXPORTED)
        if foreign:
            listed = ", ".join(foreign[:5]) + (", ..." if len(foreign) > 5 else "")
            fail(f"{out} holds no exported page and files that are not part of one ({listed}): choose another directory")
    if SYMBOLICA_LICENCE not in licences:
        fail(
            f"{wheel.name} does not carry Symbolica's licence ({LICENCES}/{SYMBOLICA_LICENCE} in its dist-info), which a "
            "page that runs Symbolica must ship: build the wheel again with `just wasm-wheel`"
        )

    if args.offline and args.install_browser:
        subprocess.run([sys.executable, "-m", "playwright", "install", "chromium"], check=True)

    # The export goes into a directory of its own beside OUTDIR and takes its place only when it
    # is complete and checked: a failure or an interrupt leaves the page that was there.
    out.parent.mkdir(parents=True, exist_ok=True)
    staging = beside(out, "new")
    remove(staging)  # of an export that was killed
    remove(beside(out, "old"))
    try:
        export(args, wheel, made_from, licences, staging)
        put_into_place(staging, out)
    finally:
        remove(staging)

    page = json.loads(manifest.read_text())
    print(f"wrote {out}: {page['files']} files, {page['bytes'] / 1e6:.1f} MB (the wheel is {wheel.stat().st_size / 1e6:.1f} MB of them)")
    if not args.offline:
        print("the page loads the Python runtime and its packages from cdn.jsdelivr.net, files.pythonhosted.org and "
              "wasm.marimo.app at every visit; --offline puts them into the page")
    print(f"the page runs Symbolica, whose licence is in {LICENCES}/{SYMBOLICA_LICENCE}: its terms apply to whoever "
          "publishes the page and to whoever runs it (https://symbolica.io/license/)")
    print("serve it with `just wasm-notebook-serve` (a page opened from the disk does not run)")
    return 0


def export(args: argparse.Namespace, wheel: Path, made_from: dict, licences: dict[str, bytes], out: Path) -> None:
    """Export the page into the new directory `out` and check it; any failure ends the script."""
    with tempfile.TemporaryDirectory(prefix="pp_hj-notebook-") as scratch:
        copy = Path(scratch) / "notebook.py"
        copy.write_text(HEADER.format(wheel=wheel.as_posix()) + (EXAMPLE / "notebook.py").read_text())
        shutil.copyfile(EXAMPLE / "_display.py", Path(scratch) / "_display.py")
        command = [sys.executable, "-m", "marimo", "export", "html-wasm", str(copy), "-o", str(out)]
        command += ["--mode", args.mode, "--no-sandbox", "--force"]
        if args.mode == "run":
            # the code is part of the page: the notebook shows an API, and a cell that fails
            # shows its error only next to its code
            command.append("--show-code")
        if args.offline:
            command.append("--offline")
        # A library path set for other programs (some shells export one) breaks the libraries a
        # downloaded browser brings along: marimo starts one for a self-contained page.
        env = {k: v for k, v in os.environ.items() if args.keep_ld_library_path or k != "LD_LIBRARY_PATH"}
        print(f"marimo {made_from['marimo']}: exporting example/notebook.py with {wheel.name} ({args.mode} mode"
              f"{', self-contained' if args.offline else ''})", flush=True)
        done = subprocess.run(command, cwd=scratch, env=env, capture_output=True, text=True, check=False)
        if done.returncode != 0:
            fail(f"`marimo export html-wasm` failed (exit code {done.returncode}):\n{done.stdout}\n{done.stderr}")
        scratch_names = (str(Path(scratch)), str(Path(scratch).resolve()))

    # marimo copies its notes for coding assistants into every export: not part of the page
    (out / "CLAUDE.md").unlink(missing_ok=True)
    page = out / "index.html"
    shipped = out / "public" / "wheels" / wheel.name
    if not page.is_file() or not shipped.is_file():
        fail(f"the export is incomplete: {page.name} or public/wheels/{wheel.name} is missing")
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
    # the licence files of the wheel, unchanged: the page distributes what the wheel holds
    for name, content in licences.items():
        target = out / LICENCES / name
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_bytes(content)

    files = [p for p in out.rglob("*") if p.is_file()]
    size = sum(p.stat().st_size for p in files)
    entries = sorted({entry.name for entry in out.iterdir()} | {MANIFEST})
    summary = {"made_from": made_from, "files": len(files) + 1, "bytes": size, "entries": entries}
    (out / MANIFEST).write_text(json.dumps(summary, indent=1) + "\n")


if __name__ == "__main__":
    sys.exit(main())
