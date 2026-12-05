#!/usr/bin/env python3
"""Export example/notebook.py as a static page that runs in the browser: `just wasm-notebook`.

    python scripts/wasm/export_notebook.py [OUTDIR] [--mode run|edit] [--offline] [--wheel WHEEL_OR_DIRECTORY]
                                           [--no-graphs] [--hepkit-wheels DIRECTORY]
                                           [--if-needed] [--install-browser] [--keep-ld-library-path]

    OUTDIR         where the page goes (default dist/notebook). The page of an earlier export there is
                   replaced once the new one is complete; if the export fails or is interrupted it
                   stays as it was (an export that was killed while it put its page into place is
                   undone by the next one). One export into a directory at a time. Other
                   files in OUTDIR (a host's configuration, say) are left alone; a directory that holds
                   something else and no page is refused.
    --mode         edit (default): marimo's editor in the browser. The cells run when the page
                   opens; a visitor changes them, runs them one by one or all, adds cells, stops
                   an evaluation, and switches to the page without code and back (marimo's app
                   view). The page is made cross-origin isolated where its host does not do
                   that, which the interrupt needs (see below);
                   run: the cells' results with their code, nothing editable, no interrupt
    --offline      a self-contained page: the Python runtime and every package are copied into
                   OUTDIR and the page asks no other host for anything (needs Playwright with
                   Chromium in this Python). Without it the runtime comes from a CDN at each visit.
    --wheel        the Pyodide wheel of `just wasm-wheel`, or a directory with exactly one (default dist)
    --no-graphs    a page without Feynman graphs: it loads no HEPKit (see below) and says so
    --hepkit-wheels   with --offline: take HEPKit's wheels from this directory, under the names PyPI
                   gives them, instead of downloading them from PyPI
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
3. It removes the CLAUDE.md marimo copies into every export, sets what the page changes in
   marimo's configuration (below), checks that the page names no directory of this machine,
   copies the licence files the wheel carries into licenses/ (pp_hj's own, and Symbolica's: the
   page runs Symbolica, compiled into the wheel, and must carry its licence), and writes
   pp_hj-page.json: what was exported from what.
4. Only then it puts the page into OUTDIR, in place of the one that was there.

marimo's configuration. marimo copies its default configuration into the page (`config` of the
page's mount configuration) and lays what the page overrides over it (`configOverrides`): a
visitor changes a default in marimo's settings, and cannot change what is overridden. The
export changes two defaults (CONFIGURATION): every page follows the theme of the visitor's
system, light or dark (marimo's export pins its default, the light one, or the theme of
whoever exports), and an edit-mode page runs its cells when it opens, as a run-mode page does. And an edit-mode page overrides what needs a
server it does not have (EDIT_OVERRIDES: marimo's AI features, Copilot, the language servers),
offers no pairing with a coding agent, and none of marimo's ways to share the notebook, which
take its code to marimo's own services, where the page's wheel is not.

Cross-origin isolation. marimo's interrupt button needs a page that may share memory with the
worker its Python runs in: one whose host sends `Cross-Origin-Opener-Policy: same-origin` and
`Cross-Origin-Embedder-Policy: require-corp`. `just wasm-notebook-serve` sends them; a static
host such as GitHub Pages cannot. An edit-mode page therefore carries a service worker of its
own, pp_hj-isolation.js, which adds the two headers to what the page's host delivers and does
nothing else, and a script at the top of index.html that registers it and loads the page once
more when the worker has taken over (scripts/wasm/pp_hj-isolation.js and
pp_hj-isolation-register.js say how, and what they do where a browser has no service workers:
nothing, and the page runs without interrupt). Where the host sends the headers the script
does nothing.

The Feynman graphs. HEPKit draws them, and HEPKit is not in pp_hj's wheel: it is the `symbolica`
package, whose Pyodide wheel holds a Symbolica of its own. The page installs it while it runs,
after its other cells (example/_display.py, `load_graphs`), and shows its table without graphs
if that fails. Which release it installs, and what a browser downloads for it, is written here,
in GRAPHS and GRAPHS_BYTES, and goes into the page's manifest (pp_hj-page.json, `graphs`), which
the page reads. A page with its runtime from a CDN
gets the two wheels from PyPI at each visit. A self-contained page holds them: they are
downloaded from PyPI when the page is exported (checked against the SHA-256 PyPI gives), put
next to the page's other packages (packages/, with an entry in the page's own package index, so
that the page installs them as it installs from PyPI), and their licence files go into
licenses/hepkit/.

The page is static: a web server serves OUTDIR as it is (`just wasm-notebook-serve` does, locally);
a self-contained page needs .wasm served as application/wasm and .mjs as JavaScript.
"""

from __future__ import annotations

import argparse
import contextlib
import hashlib
import html
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import urllib.error
import urllib.parse
import urllib.request
import zipfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPOSITORY = HERE.parents[1]
EXAMPLE = REPOSITORY / "example"
WHEEL = re.compile(r"^pp_hj-.*-pyemscripten_\d+_\d+_wasm32\.whl$")
MANIFEST = "pp_hj-page.json"
# Where the licence files of the wheel go in the page, and the one a page must have: the wheel
# holds Symbolica, compiled, and Symbolica's licence asks that every copy carries its text.
LICENCES = "licenses"
# What `put_into_place` notes in the directory of the page it moves aside: the names it moves
# in and the names that were there, so that a killed export can be undone.
JOURNAL = ".pp_hj-export-journal.json"
SYMBOLICA_LICENCE = "symbolica/License.md"
# What an export writes at the top of its directory: marimo 0.26's files, and ours. A page that
# is replaced loses these and what its own pp_hj-page.json lists; nothing else in OUTDIR is
# touched. A directory that holds only such names is a page, or what an interrupted export of
# an earlier version of this script left of one.
EXPORTED = (
    "index.html", "assets", "public", "pyodide", "packages", "lockfile", "CLAUDE.md", MANIFEST, LICENCES, "pp_hj-isolation.js",
    "favicon.ico", "favicon-16x16.png", "favicon-32x32.png", "android-chrome-192x192.png", "android-chrome-512x512.png",
    "apple-touch-icon.png", "logo.png", "manifest.json", "site.webmanifest", ".nojekyll",
)  # fmt: skip

# What a page changes in the configuration marimo copies into it (`config` of the page's mount
# configuration), as (the setting as marimo's export writes it, a pattern; what the page has
# instead; what it is): the defaults of the page, which a visitor of an edit-mode page changes
# in marimo's settings. marimo writes its own defaults there, and the display settings of
# whoever exports: the theme of the visitor's system, light or dark, whatever theme that was.
CONFIGURATION = (
    (r'"theme": "\w+"', '"theme": "system"', "the theme"),
)
# And in edit mode: the cells run when the page opens, as those of a run-mode page do (the page
# is read first; marimo's page takes this one from the configuration, not from the overrides).
EDIT_CONFIGURATION = (
    (r'"auto_instantiate": (?:true|false)', '"auto_instantiate": true', "whether its cells run when it opens"),
)
# The pairing of an edit-mode page with a coding agent, which needs marimo's server: off.
PAIRING = (r'"hostEnabled": (?:true|false)', '"hostEnabled": false', "the pairing with a coding agent")
# What an edit-mode page overrides (`configOverrides` of its mount configuration, which marimo
# lays over the configuration and a visitor cannot change): what needs a server that a static
# page does not have, and marimo's ways to share a notebook, which take its code to marimo's
# own services, where the page's wheel is not.
EDIT_OVERRIDES = {
    "ai": {"enabled": False, "allow_provider_config": False, "inline_tooltip": False},
    "completion": {"copilot": False},
    "language_servers": {name: {"enabled": False} for name in ("pylsp", "ty", "basedpyright", "pyrefly")},
    "sharing": {"html": False, "wasm": False, "molab": False},
}
# The service worker of an edit-mode page, which makes it cross-origin isolated on a host that
# does not (the file goes into the page under this name), and the script that registers it,
# which goes into the head of index.html. Both live beside this script.
ISOLATION_WORKER = "pp_hj-isolation.js"
ISOLATION_REGISTER = "pp_hj-isolation-register.js"

# HEPKit, which draws the Feynman graphs of the page: the release of the `symbolica` package the
# page was tested with (`just wasm-notebook-test`), and the fonts package that release requires.
# This is the one place that names it. The page installs exactly these two, without their further
# requirements (anywidget and what it brings, for HEPKit's interactive displays: a dozen packages
# that a still picture does not need). To move to another release: change both versions and
# GRAPHS_BYTES here, run `just wasm-notebook-test` and `just wasm-notebook-test --offline`, and
# put the size of the new wheels into the documents.
GRAPHS = ("symbolica==3.0.3", "symbolica-fonts==3.0.3")
# What a browser downloads for them: the bytes of the two wheels of that release for Pyodide as
# PyPI serves them (42,658,783 and 581,638). The page tells its visitor this figure, which it
# reads in its manifest. A self-contained export, which has the wheels, writes what they weigh
# and refuses wheels from PyPI that do not weigh this.
GRAPHS_BYTES = 43_240_421
# Where the licence files of HEPKit's wheels go in a page that holds them.
HEPKIT_LICENCES = "hepkit"
PYPI = "https://pypi.org/pypi/{name}/{version}/json"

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


def configuration(mode: str) -> tuple:
    """The defaults a page of this mode changes in marimo's configuration."""
    return CONFIGURATION + (EDIT_CONFIGURATION if mode == "edit" else ())


def overrides(mode: str) -> dict:
    """What a page of this mode overrides in marimo's configuration."""
    return EDIT_OVERRIDES if mode == "edit" else {}


def configure(out: Path, mode: str) -> None:
    """Make marimo's page the page of this export: its configuration (`configuration`,
    `overrides`), and in edit mode no pairing with a coding agent (it needs marimo's server),
    the script that makes the page cross-origin isolated, before marimo's own, and the service
    worker it registers."""
    page = out / "index.html"
    text = page.read_text()

    def once(pattern: str, ours: str, what: str) -> str:
        found = re.findall(pattern, text)
        if len(found) != 1:
            fail(f"the page of marimo {marimo_version()} does not have {what} where this script looks for it "
                 f"(/{pattern}/ is there {len(found)} times): it was written for the marimo the justfile pins")
        return re.sub(pattern, lambda match: ours, text)

    for pattern, ours, what in configuration(mode):
        text = once(pattern, ours, f"{what} in its configuration")
    text = once(re.escape('"configOverrides": {}'), '"configOverrides": ' + json.dumps(overrides(mode), sort_keys=True), "the overrides of its mount configuration")
    if mode == "edit":
        text = once(*PAIRING)
        first = text.find("<script")
        if first < 0 or text.find("<head>") < 0 or first < text.find("<head>"):
            fail(f"the page of marimo {marimo_version()} has no script in its head, before which the export puts its own")
        register = (HERE / ISOLATION_REGISTER).read_text()
        if "</script" in register:
            fail(f"scripts/wasm/{ISOLATION_REGISTER} cannot stand inside a script element as it is")
        text = text[:first] + f'<script data-pp-hj="isolation">\n{register}</script>\n    ' + text[first:]
        shutil.copyfile(HERE / ISOLATION_WORKER, out / ISOLATION_WORKER)
    page.write_text(text)


def identity(wheel: Path, mode: str, offline: bool, licences: dict[str, bytes], graphs: tuple[str, ...]) -> dict:
    """What a page is exported from; equal identities give equal pages."""
    return {
        # what the export itself puts into the page: marimo's configuration, the isolation scripts
        "page": {
            "configuration": [ours for _, ours, _ in configuration(mode)],
            "overrides": overrides(mode),
            "isolation": {name: sha256(HERE / name) for name in (ISOLATION_WORKER, ISOLATION_REGISTER)} if mode == "edit" else None,
        },
        "wheel": {"name": wheel.name, "bytes": wheel.stat().st_size, "sha256": sha256(wheel)},
        "licences": {name: hashlib.sha256(content).hexdigest() for name, content in sorted(licences.items())},
        "notebook": {"sha256": sha256(EXAMPLE / "notebook.py")},
        "display": {"sha256": sha256(EXAMPLE / "_display.py")},
        "mode": mode,
        "offline": offline,
        "marimo": marimo_version(),
        # the packages the page loads for its Feynman graphs (none: a page without graphs)
        "graphs": list(graphs),
    }


def platform_tag(wheel: Path) -> str:
    """The platform tag of a wheel's name, such as pyemscripten_2026_0_wasm32."""
    return wheel.name[: -len(".whl")].rsplit("-", 1)[-1]


def canonical(name: str) -> str:
    """A distribution's name as a package index writes it: symbolica_fonts is symbolica-fonts."""
    return re.sub(r"[-_.]+", "-", name).lower()


def distribution(wheel_name: str) -> str:
    """The distribution of a wheel, from its file name (which writes the name without hyphens)."""
    return canonical(wheel_name.split("-", 1)[0])


def fits(wheel_name: str, requirement: str, platform: str) -> bool:
    """Whether a wheel of this name is the one the page installs for `requirement` (name==version)."""
    name, _, version = requirement.partition("==")
    parts = wheel_name[: -len(".whl")].split("-")
    return (
        wheel_name.endswith(".whl") and len(parts) >= 5 and distribution(wheel_name) == canonical(name)
        and parts[1] == version and parts[-1] in (platform, "any")
    )  # fmt: skip


def hepkit_wheels(graphs: tuple[str, ...], platform: str, given: Path | None, scratch: Path) -> list[Path]:
    """The wheels the page installs for its graphs, one per requirement: from the directory
    `given`, else from PyPI into `scratch`, each checked against the SHA-256 PyPI gives."""
    wheels = []
    for requirement in graphs:
        name, _, version = requirement.partition("==")
        if given is not None:
            found = sorted(p for p in given.glob("*.whl") if fits(p.name, requirement, platform))
            if len(found) != 1:
                fail(f"expected exactly one wheel of {requirement} for {platform} in {given}, found {len(found)}")
            wheels.append(found[0])
            continue
        try:
            with urllib.request.urlopen(PYPI.format(name=name, version=version), timeout=60) as response:
                release = json.load(response)
            files = [file for file in release["urls"] if fits(file["filename"], requirement, platform)]
            if len(files) != 1:
                fail(f"PyPI has {len(files)} wheels of {requirement} for {platform}, expected one")
            target = scratch / files[0]["filename"]
            print(f"downloading {target.name} from PyPI ({files[0]['size'] / 1e6:.1f} MB)", flush=True)
            with urllib.request.urlopen(files[0]["url"], timeout=600) as response, target.open("wb") as file:
                shutil.copyfileobj(response, file)
        except (urllib.error.URLError, OSError, ValueError, KeyError) as error:
            fail(
                f"{requirement} could not be downloaded from PyPI ({error}): a self-contained page holds the wheels "
                "that draw its Feynman graphs (--hepkit-wheels DIRECTORY takes them from a directory, --no-graphs "
                "exports a page without graphs)"
            )
        if sha256(target) != files[0]["digests"]["sha256"]:
            fail(f"{target.name} as downloaded does not have the SHA-256 PyPI gives for it")
        wheels.append(target)
    return wheels


def bundle_graphs(out: Path, wheels: list[Path]) -> list[dict]:
    """Put HEPKit's wheels into a self-contained page, where and how marimo puts the page's
    other packages: packages/<sha256>/<wheel>, and an entry in the page's own package index,
    which is where the page's installer looks. Their licence files go next to pp_hj's."""
    listed = []
    for wheel in wheels:
        digest = sha256(wheel)
        relative = f"{digest}/{wheel.name}"
        target = out / "packages" / relative
        index = out / "packages" / "index" / distribution(wheel.name) / "index.html"
        if index.exists():
            fail(f"the self-contained page already has a package {distribution(wheel.name)}: not replaced by HEPKit's")
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(wheel, target)
        index.parent.mkdir(parents=True)
        index.write_text(f'<!doctype html><a href="../../{urllib.parse.quote(relative)}">{html.escape(wheel.name)}</a>', encoding="utf-8")
        licences = wheel_licences(wheel)
        if not licences:
            fail(f"{wheel.name} carries no licence file (dist-info/licenses/): not put into a page")
        for name, content in licences.items():
            file = out / LICENCES / HEPKIT_LICENCES / "-".join(wheel.name.split("-")[:2]) / name
            file.parent.mkdir(parents=True, exist_ok=True)
            file.write_bytes(content)
        listed.append({"name": wheel.name, "bytes": wheel.stat().st_size, "sha256": digest, "licences": sorted(licences)})
    return listed


PACKAGE_INDEX = 'data-pypi-index-url="./packages/index/"'


def name_index(out: Path) -> str:
    """Give the package index of a self-contained page (packages/index/, where its installer
    looks) a name of its content, index-<16 hex digits of the SHA-256 of its files>, and point the
    page at it. A browser may keep the files of a page for as long as its host allows (ten minutes
    on GitHub Pages); under one name for every release, the index of the page it kept would lead
    the page that replaced it to wheels that are gone. The wheels and the lock file already have
    names of their content; the links of the index (../../<sha256>/<wheel>) stay as they are."""
    index = out / "packages" / "index"
    page = out / "index.html"
    text = page.read_text()
    if text.count(PACKAGE_INDEX) != 1 or not index.is_dir():
        fail(f"the self-contained page of marimo {marimo_version()} does not name its package index as this script "
             f"expects ({PACKAGE_INDEX}): it was written for the marimo the justfile pins")
    digest = hashlib.sha256()
    for path in sorted(p for p in index.rglob("*") if p.is_file()):
        digest.update(path.relative_to(index).as_posix().encode() + b"\0" + path.read_bytes() + b"\0")
    name = f"index-{digest.hexdigest()[:16]}"
    index.rename(index.parent / name)
    page.write_text(text.replace(PACKAGE_INDEX, f'data-pypi-index-url="./packages/{name}/"'))
    return name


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


def present(path: Path) -> bool:
    return path.exists() or path.is_symlink()


def put_back(out: Path) -> bool:
    """Undo an export that stopped while it put its page into `out`: remove what it had moved
    in, move back what it had moved aside. True if there was something to undo."""
    aside = beside(out, "old")
    if not aside.is_dir():
        return False
    try:
        journal = json.loads((aside / JOURNAL).read_text())
        new, old = list(journal["new"]), set(journal["old"])
    except (OSError, ValueError, KeyError, TypeError):
        # stopped before the journal was complete, which is before anything was moved
        remove(aside)
        return False
    for name in new:
        # a name of the new page in `out` is the new entry unless the old one is still there
        if name not in old or present(aside / name):
            remove(out / name)
    for name in sorted(old):
        if present(aside / name):
            shutil.move(aside / name, out / name)
    remove(aside)
    return True


def put_into_place(staging: Path, out: Path) -> None:
    """Replace the page in `out` by the finished one in `staging`: the entries of the earlier
    page are moved aside, the new ones moved in, the old ones deleted. What else `out` holds
    stays. If a move fails or the export is interrupted the earlier page is put back; if the
    process is killed, the next export puts it back (`put_back`)."""
    out.mkdir(parents=True, exist_ok=True)
    aside = beside(out, "old")
    remove(aside)
    aside.mkdir()
    new = sorted(entry.name for entry in staging.iterdir())
    old = sorted(name for name in earlier_page(out) | set(new) if present(out / name))
    (aside / JOURNAL).write_text(json.dumps({"new": new, "old": old}))
    try:
        for name in old:
            shutil.move(out / name, aside / name)
        for name in new:
            shutil.move(staging / name, out / name)
    except BaseException as error:
        put_back(out)
        if isinstance(error, OSError):
            fail(f"the finished page could not be put into {out} ({error}); the page that was there is unchanged")
        raise
    # the new page is complete: from here on the old one is only deleted, under a name that
    # `put_back` does not look at
    finished = beside(out, "done")
    remove(finished)
    aside.rename(finished)
    remove(finished)
    remove(staging)


@contextlib.contextmanager
def only_export_into(out: Path):
    """One export into `out` at a time: a second one would use the same directories beside it."""
    try:
        import fcntl
    except ImportError:  # no advisory locks on this platform: as before
        yield
        return
    lock = beside(out, "lock")
    with open(lock, "w") as handle:
        try:
            fcntl.flock(handle, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except OSError:
            fail(f"another export into {out} is running: wait for it, or export into another directory")
        try:
            yield
        finally:
            with contextlib.suppress(OSError):
                lock.unlink()


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("outdir", nargs="?", default="dist/notebook")
    parser.add_argument("--mode", choices=["edit", "run"], default="edit")
    parser.add_argument("--offline", action="store_true")
    parser.add_argument("--wheel", default=str(REPOSITORY / "dist"))
    parser.add_argument("--no-graphs", action="store_true")
    parser.add_argument("--hepkit-wheels")
    parser.add_argument("--if-needed", action="store_true")
    parser.add_argument("--install-browser", action="store_true")
    parser.add_argument("--keep-ld-library-path", action="store_true")
    args = parser.parse_args(argv)

    out = Path(args.outdir).resolve()
    if out.exists() and not out.is_dir():
        fail(f"{out} is not a directory")
    out.parent.mkdir(parents=True, exist_ok=True)
    with only_export_into(out):
        # an export that was killed while it put its page into place is undone before anything
        # is decided from what OUTDIR holds
        if put_back(out):
            print(f"{out}: put back the page that an interrupted export had moved aside")
        remove(beside(out, "done"))
        return export_into(args, out)


def export_into(args: argparse.Namespace, out: Path) -> int:
    wheel = find_wheel(Path(args.wheel))
    licences = wheel_licences(wheel)
    graphs = () if args.no_graphs else GRAPHS
    made_from = identity(wheel, args.mode, args.offline, licences, graphs)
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
    staging = beside(out, "new")
    remove(staging)  # of an export that was killed
    try:
        export(args, wheel, made_from, licences, graphs, staging)
        put_into_place(staging, out)
    finally:
        remove(staging)

    page = json.loads(manifest.read_text())
    print(f"wrote {out}: {page['files']} files, {page['bytes'] / 1e6:.1f} MB (the wheel is {wheel.stat().st_size / 1e6:.1f} MB of them)")
    if not args.offline:
        print("the page loads the Python runtime and its packages from cdn.jsdelivr.net, files.pythonhosted.org and "
              "wasm.marimo.app at every visit; --offline puts them into the page")
    if not page["graphs"]:
        print("the page shows no Feynman graphs (--no-graphs)")
    elif page["graphs"]["from"] == "pypi":
        print(f"for its Feynman graphs the page loads HEPKit from PyPI at every visit, after its other cells ({', '.join(graphs)})")
    else:
        held = page["graphs"]["bytes"]
        print(f"for its Feynman graphs the page holds HEPKit ({', '.join(graphs)}: {held / 1e6:.1f} MB of it, their licence "
              f"files in {LICENCES}/{HEPKIT_LICENCES}/)")
    print(f"the page runs Symbolica, whose licence is in {LICENCES}/{SYMBOLICA_LICENCE} (https://symbolica.io/license/)")
    if args.mode == "edit":
        print(f"an editable notebook: its interrupt button needs a cross-origin isolated page, which the page makes of itself "
              f"with a service worker ({ISOLATION_WORKER}) where its host does not send the two headers")
    print("serve it with `just wasm-notebook-serve` (a page opened from the disk does not run)")
    return 0


def export(args: argparse.Namespace, wheel: Path, made_from: dict, licences: dict[str, bytes], graphs: tuple[str, ...], out: Path) -> None:
    """Export the page into the new directory `out` and check it; any failure ends the script."""
    with tempfile.TemporaryDirectory(prefix="pp_hj-notebook-") as scratch:
        hepkit = []
        if args.offline and graphs:
            # first, so that a download that fails costs no export
            given = Path(args.hepkit_wheels).resolve() if args.hepkit_wheels else None
            (Path(scratch) / "hepkit").mkdir()
            hepkit = hepkit_wheels(graphs, platform_tag(wheel), given, Path(scratch) / "hepkit")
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
        # what the page loads for its Feynman graphs, as the page reads it in its manifest
        if not graphs:
            page_graphs = None
        elif args.offline:
            held = sum(wheel.stat().st_size for wheel in hepkit)
            if not args.hepkit_wheels and held != GRAPHS_BYTES:
                fail(
                    f"the wheels of {', '.join(graphs)} from PyPI weigh {held} bytes, and GRAPHS_BYTES in "
                    f"scripts/wasm/export_notebook.py says {GRAPHS_BYTES}: correct it (a page with its runtime from a "
                    "CDN tells its visitor that figure)"
                )
            page_graphs = {"install": list(graphs), "from": "page", "bytes": held, "wheels": bundle_graphs(out, hepkit)}
        else:
            page_graphs = {"install": list(graphs), "from": "pypi", "bytes": GRAPHS_BYTES}

    # marimo copies its notes for coding assistants into every export: not part of the page
    (out / "CLAUDE.md").unlink(missing_ok=True)
    page = out / "index.html"
    shipped = out / "public" / "wheels" / wheel.name
    if not page.is_file() or not shipped.is_file():
        fail(f"the export is incomplete: {page.name} or public/wheels/{wheel.name} is missing")
    configure(out, args.mode)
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
        name_index(out)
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
    summary = {"made_from": made_from, "graphs": page_graphs, "files": len(files) + 1, "bytes": size, "entries": entries}
    (out / MANIFEST).write_text(json.dumps(summary, indent=1) + "\n")


if __name__ == "__main__":
    sys.exit(main())
