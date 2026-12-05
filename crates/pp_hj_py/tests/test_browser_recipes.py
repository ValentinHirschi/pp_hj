"""The export of the browser page, ``scripts/wasm/export_notebook.py`` (``just wasm-notebook``),
as far as it can be tested without marimo, a browser or the network: what happens to the
directory it exports into.

* a failed export leaves the page that was there exactly as it was, and the next export works
  (an earlier version deleted the old page first and then refused its own leftovers);
* what an interrupted export of that earlier version left behind is not refused; a directory
  with other files and no page is, and other files next to a page are kept;
* an export that is interrupted, or killed, while it puts its finished page into place leaves
  or gives back the page that was there, and two exports into one directory do not run at once;
* the page carries the licence files of its wheel, Symbolica's among them, and a wheel
  without Symbolica's licence is not exported;
* the page's manifest names the packages that draw its Feynman graphs (HEPKit: the one release
  the script pins) and what a browser downloads for them, a self-contained page holds their
  wheels, in its own package index and with their licence files, and ``--no-graphs`` gives a
  page that loads none;
* the page is an editable one unless ``--mode run`` asks for the other: it follows the theme of
  the visitor's system in both modes, and an edit-mode page runs its cells when it opens,
  overrides what a static page has no server for, and carries the script and the service worker
  that make it cross-origin isolated; a page of marimo that is not shaped as the script expects
  is refused.

marimo is replaced by a stand-in that writes what marimo writes first (icons, its notes), then
fails on demand or writes a page that installs the wheel, with the mount configuration of a
page of its mode (with ``--offline`` also the lock file and the package directory of a
self-contained page); ``uv`` by a script that does nothing.
The real export and the page in a browser are tested by ``just wasm-notebook-test``.
"""

import hashlib
import importlib.util
import json
import os
import pathlib
import re
import shutil
import subprocess
import sys
import zipfile

import pytest

from conftest import REPOSITORY

pytestmark = pytest.mark.native("child processes, and the scripts of a checkout")

SCRIPT = REPOSITORY / "scripts" / "wasm" / "export_notebook.py"
WHEEL = "pp_hj-0.0.0-cp310-abi3-pyemscripten_2026_0_wasm32.whl"
SYMBOLICA = b"# Symbolica Source-Available License 1.0\n\n(the text of the test)\n"
OWN = b"BSD Zero Clause License (the text of the test)\n"

STAND_IN = '''
import hashlib, json, os, re, shutil, sys
from pathlib import Path

def main():
    arguments = sys.argv[1:]
    assert arguments[:2] == ["export", "html-wasm"], arguments
    notebook, out = Path(arguments[2]), Path(arguments[arguments.index("-o") + 1])
    out.mkdir(parents=True, exist_ok=True)
    # what marimo writes before the page itself
    for name in ("favicon.ico", "logo.png", "manifest.json", "site.webmanifest", ".nojekyll", "CLAUDE.md"):
        (out / name).write_text("marimo's " + name)
    (out / "assets").mkdir(exist_ok=True)
    (out / "assets" / "app.js").write_text("// the application")
    if os.environ.get("PP_HJ_TEST_EXPORT_FAILS"):
        sys.exit("the stand-in for marimo fails half way, as asked")
    wheel = Path(re.search(r'"pp_hj @ (.*)"', notebook.read_text()).group(1))
    (out / "public" / "wheels").mkdir(parents=True)
    shutil.copyfile(wheel, out / "public" / "wheels" / wheel.name)
    # the page: a script in its head, and the mount configuration marimo 0.26 writes for its mode
    mode = arguments[arguments.index("--mode") + 1]
    config = os.environ.get("PP_HJ_TEST_CONFIG") or '"display": {"theme": "light"}, "runtime": {"auto_instantiate": false}'
    mount = (
        f'"mode": "{"edit" if mode == "edit" else "read"}", "config": {{{config}}}, "configOverrides": {{}}, '
        f'"pairConfig": {{"command": "uvx marimo@latest", "hostEnabled": {"true" if mode == "edit" else "false"}}}'
    )
    (out / "index.html").write_text(
        '<html><head><meta charset="utf-8" /><script data-marimo="true">function __resizeIframe(obj) {}</script></head>'
        f"<body>../public/wheels/{wheel.name} {os.environ.get('PP_HJ_TEST_PAGE', '')}"
        '<script data-marimo="true">Object.defineProperty(window, "__MARIMO_MOUNT_CONFIG__", {value: Object.freeze({'
        + mount + "})});</script></body></html>"
    )
    if "--offline" in arguments:
        # a self-contained page: its packages by their SHA-256, its own index, its lock file
        digest = hashlib.sha256(wheel.read_bytes()).hexdigest()
        (out / "packages" / digest).mkdir(parents=True)
        shutil.copyfile(wheel, out / "packages" / digest / wheel.name)
        (out / "packages" / "index" / "pp-hj").mkdir(parents=True)
        (out / "packages" / "index" / "pp-hj" / "index.html").write_text(f'<!doctype html><a href="../../{digest}/{wheel.name}">{wheel.name}</a>')
        (out / "lockfile").mkdir()
        lock = {"packages": {"pp-hj": {"sha256": digest, "file_name": f"../packages/{digest}/{wheel.name}"}}}
        (out / "lockfile" / "0123456789abcdef.json").write_text(json.dumps(lock))
        # where the page's installer looks, as marimo names it in the page
        page = out / "index.html"
        page.write_text(page.read_text().replace("<body>", '<body><marimo-wasm hidden="" data-pypi-index-url="./packages/index/"></marimo-wasm>'))

main()
'''


def package_index(out: pathlib.Path) -> pathlib.Path:
    """The package index of a self-contained page: packages/index-<16 hex digits of its content>,
    the one directory the page names (a cached index of an earlier page has another name)."""
    named = re.findall(r'data-pypi-index-url="\./packages/(index-[0-9a-f]{16})/"', (out / "index.html").read_text())
    assert len(named) == 1 and not (out / "packages" / "index").exists(), named
    return out / "packages" / named[0]


def make_wheel(directory: pathlib.Path, *, symbolica: bool = True) -> pathlib.Path:
    """A wheel by name and by its licence files, which is all the export reads of one."""
    directory.mkdir(parents=True, exist_ok=True)
    path = directory / WHEEL
    with zipfile.ZipFile(path, "w", zipfile.ZIP_DEFLATED) as archive:
        archive.writestr("pp_hj/__init__.py", "")
        archive.writestr("pp_hj-0.0.0.dist-info/licenses/LICENSE", OWN)
        if symbolica:
            archive.writestr("pp_hj-0.0.0.dist-info/licenses/symbolica/License.md", SYMBOLICA)
        archive.writestr("pp_hj-0.0.0.dist-info/METADATA", "Metadata-Version: 2.4\nName: pp_hj\nVersion: 0.0.0\n")
        archive.writestr("pp_hj-0.0.0.dist-info/RECORD", "")
    return path


@pytest.fixture
def export(tmp_path):
    """Run the export with the stand-ins: ``export(out, page="text", fails=False, wheel=None, extra=(),
    config="")`` (``config``: what the stand-in writes as the configuration of marimo's page)."""
    stand_ins = tmp_path / "stand-ins"
    (stand_ins / "marimo").mkdir(parents=True)
    (stand_ins / "marimo" / "__init__.py").write_text('__version__ = "0.0.0+test"\n')
    (stand_ins / "marimo" / "__main__.py").write_text(STAND_IN)
    (stand_ins / "bin").mkdir()
    uv = stand_ins / "bin" / "uv"
    uv.write_text("#!/bin/sh\nexit 0\n")
    uv.chmod(0o755)
    default_wheel = make_wheel(tmp_path / "wheels")

    def run(out, *, page="", fails=False, wheel=None, extra=(), config=""):
        env = dict(os.environ)
        env["PYTHONPATH"] = str(stand_ins)
        env["PATH"] = f"{stand_ins / 'bin'}{os.pathsep}{env['PATH']}"
        env["PP_HJ_TEST_PAGE"] = page
        env["PP_HJ_TEST_CONFIG"] = config
        env.pop("PP_HJ_TEST_EXPORT_FAILS", None)
        if fails:
            env["PP_HJ_TEST_EXPORT_FAILS"] = "1"
        command = [sys.executable, str(SCRIPT), str(out), "--wheel", str(wheel or default_wheel), *extra]
        return subprocess.run(command, env=env, capture_output=True, text=True, timeout=300)

    return run


def files(directory: pathlib.Path) -> dict:
    return {str(p.relative_to(directory)): hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(directory.rglob("*")) if p.is_file()}


def beside(out: pathlib.Path) -> list:
    """What an export left next to its directory."""
    return sorted(p.name for p in out.parent.iterdir() if p.name.startswith(f".{out.name}."))


def test_a_failed_export_leaves_the_page_as_it_was(export, tmp_path):
    out = tmp_path / "site" / "notebook"
    first = export(out, page="the first page")
    assert first.returncode == 0, first.stdout + first.stderr
    assert "the first page" in (out / "index.html").read_text() and not (out / "CLAUDE.md").exists()
    before = files(out)
    # the export fails after marimo wrote its first files
    failed = export(out, page="the second page", fails=True)
    assert failed.returncode == 1 and "marimo export html-wasm` failed" in failed.stderr, failed.stderr
    assert files(out) == before, "the page of the earlier export changed"
    assert beside(out) == [], "the failed export left its own directory behind"
    # and the directory is not refused afterwards
    again = export(out, page="the third page")
    assert again.returncode == 0, again.stdout + again.stderr
    assert "the third page" in (out / "index.html").read_text()
    assert beside(out) == []
    # with --if-needed the page of the same wheel and notebook is left alone
    unchanged = files(out)
    kept = export(out, page="not exported", extra=["--if-needed"])
    assert kept.returncode == 0 and "nothing to do" in kept.stdout, kept.stdout + kept.stderr
    assert files(out) == unchanged


def test_what_an_interrupted_export_left_is_not_refused(export, tmp_path):
    # what the earlier version of the script left of a page when marimo failed: marimo's first
    # files, no index.html, no pp_hj-page.json
    out = tmp_path / "notebook"
    (out / "assets").mkdir(parents=True)
    for name in ("favicon.ico", "favicon-16x16.png", "logo.png", "manifest.json", "site.webmanifest", ".nojekyll", "CLAUDE.md", "assets/old.js"):
        (out / name).write_text("left behind")
    done = export(out, page="a page at last")
    assert done.returncode == 0, done.stdout + done.stderr
    assert "a page at last" in (out / "index.html").read_text()
    assert not (out / "assets" / "old.js").exists() and not (out / "CLAUDE.md").exists()
    # a directory with something else in it and no page is refused, and not touched
    other = tmp_path / "documents"
    other.mkdir()
    (other / "thesis.tex").write_text("not a page")
    (other / "favicon.ico").write_text("nor this")
    refused = export(other)
    assert refused.returncode == 1 and "thesis.tex" in refused.stderr and "choose another directory" in refused.stderr, refused.stderr
    assert sorted(p.name for p in other.iterdir()) == ["favicon.ico", "thesis.tex"]
    # next to a page, files that are not part of it stay; those of the earlier page go
    (out / "_headers").write_text("/*\n  Cross-Origin-Opener-Policy: same-origin\n")
    (out / "packages").mkdir()
    (out / "packages" / "stale.whl").write_text("of an earlier self-contained page")
    again = export(out, page="the next page")
    assert again.returncode == 0, again.stdout + again.stderr
    assert (out / "_headers").read_text().startswith("/*") and not (out / "packages").exists()
    assert "the next page" in (out / "index.html").read_text()


def test_the_page_carries_the_licences_of_its_wheel(export, tmp_path):
    out = tmp_path / "notebook"
    done = export(out)
    assert done.returncode == 0, done.stdout + done.stderr
    assert (out / "licenses" / "symbolica" / "License.md").read_bytes() == SYMBOLICA
    assert (out / "licenses" / "LICENSE").read_bytes() == OWN
    assert "runs Symbolica" in done.stdout and "https://symbolica.io/license/" in done.stdout
    page = json.loads((out / "pp_hj-page.json").read_text())
    assert page["made_from"]["licences"] == {
        "LICENSE": hashlib.sha256(OWN).hexdigest(),
        "symbolica/License.md": hashlib.sha256(SYMBOLICA).hexdigest(),
    }
    assert "licenses" in page["entries"] and "index.html" in page["entries"]
    # a wheel without Symbolica's licence is not made into a page, and the page that is there stays
    before = files(out)
    bare = make_wheel(tmp_path / "bare", symbolica=False)
    refused = export(out, wheel=bare)
    assert refused.returncode == 1, refused.stdout
    assert "does not carry Symbolica's licence" in refused.stderr and "just wasm-wheel" in refused.stderr, refused.stderr
    assert files(out) == before


def test_an_export_killed_while_its_page_went_into_place_is_undone_by_the_next(export, tmp_path):
    out = tmp_path / "site" / "notebook"
    first = export(out, page="the first page")
    assert first.returncode == 0, first.stdout + first.stderr
    (out / "_headers").write_text("not part of the page")
    before = files(out)
    # what a killed export leaves: two entries of the old page moved aside, with its note of
    # what it was doing, and two entries of the new page already in the directory
    old = sorted(p.name for p in out.iterdir() if p.name != "_headers")
    aside = out.parent / f".{out.name}.pp_hj-export-old"
    aside.mkdir()
    (aside / ".pp_hj-export-journal.json").write_text(json.dumps({"new": [*old, "new-only.txt"], "old": old}))
    for name in ("assets", "index.html"):
        shutil.move(out / name, aside / name)
    (out / "index.html").write_text("<html>the page of the killed export</html>")
    (out / "new-only.txt").write_text("of the killed export")
    # the next export fails in marimo: the first page must be back, whole
    failed = export(out, page="the second page", fails=True)
    assert failed.returncode == 1, failed.stdout + failed.stderr
    assert "put back the page" in failed.stdout, failed.stdout
    assert files(out) == before
    assert beside(out) == []
    # and one that succeeds replaces it
    done = export(out, page="the third page")
    assert done.returncode == 0, done.stdout + done.stderr
    assert "the third page" in (out / "index.html").read_text() and (out / "_headers").exists()
    assert beside(out) == []


def test_an_interrupt_while_the_page_goes_into_place_keeps_the_old_page(tmp_path, monkeypatch):
    spec = importlib.util.spec_from_file_location("pp_hj_export_notebook", SCRIPT)
    script = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(script)
    out, staging = tmp_path / "notebook", tmp_path / ".notebook.pp_hj-export-new"
    for directory, text in ((out, "old"), (staging, "new")):
        (directory / "assets").mkdir(parents=True)
        (directory / "assets" / "app.js").write_text(text)
        (directory / "index.html").write_text(text)
        (directory / "pp_hj-page.json").write_text(json.dumps({"entries": ["assets", "index.html", "pp_hj-page.json"]}))
    (staging / "licenses").mkdir()
    (staging / "licenses" / "LICENSE").write_text("new")
    before = files(out)
    move, moves = shutil.move, []
    for interrupted_at in range(1, 8):  # three moves aside, four moves in
        def interrupted(source, destination, at=interrupted_at):
            moves.append(str(source))
            if len(moves) == at:
                raise KeyboardInterrupt
            return move(source, destination)

        moves.clear()
        monkeypatch.setattr(script.shutil, "move", interrupted)
        try:
            script.put_into_place(staging, out)
        except KeyboardInterrupt:
            pass
        else:
            raise AssertionError(f"move {interrupted_at} was not reached")
        monkeypatch.setattr(script.shutil, "move", move)
        assert files(out) == before, f"interrupted at move {interrupted_at}"
        assert not (tmp_path / ".notebook.pp_hj-export-old").exists()
        # what was moved in went back out with the old page, not into the staging directory:
        # the export is run again, and the test restores what the next round needs
        for name, text in (("index.html", "new"), ("pp_hj-page.json", None)):
            if not (staging / name).exists():
                (staging / name).write_text(text or json.dumps({"entries": ["assets", "index.html", "pp_hj-page.json"]}))
        (staging / "assets").mkdir(exist_ok=True)
        (staging / "assets" / "app.js").write_text("new")
        (staging / "licenses").mkdir(exist_ok=True)
        (staging / "licenses" / "LICENSE").write_text("new")
    # and without an interrupt the new page is in place, nothing left beside it
    script.put_into_place(staging, out)
    assert (out / "index.html").read_text() == "new" and (out / "licenses" / "LICENSE").read_text() == "new"
    assert beside(out) == []


def test_two_exports_into_one_directory_do_not_run_at_once(export, tmp_path):
    fcntl = pytest.importorskip("fcntl")
    out = tmp_path / "notebook"
    first = export(out, page="the first page")
    assert first.returncode == 0, first.stdout + first.stderr
    before = files(out)
    with open(out.parent / f".{out.name}.pp_hj-export-lock", "w") as held:
        fcntl.flock(held, fcntl.LOCK_EX)  # as a running export holds it
        refused = export(out, page="the second page")
    assert refused.returncode == 1 and "another export into" in refused.stderr, refused.stdout + refused.stderr
    assert files(out) == before
    (out.parent / f".{out.name}.pp_hj-export-lock").unlink()
    again = export(out, page="the third page")
    assert again.returncode == 0, again.stdout + again.stderr
    assert beside(out) == []


def script_module():
    spec = importlib.util.spec_from_file_location("pp_hj_export_notebook", SCRIPT)
    script = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(script)
    return script


def make_hepkit(directory: pathlib.Path, requirements, platform: str) -> list:
    """Wheels by the names PyPI gives HEPKit's, with licence files, which is all the export reads of them."""
    directory.mkdir(parents=True, exist_ok=True)
    made = []
    for requirement in requirements:
        name, version = requirement.split("==")
        stem = f"{name.replace('-', '_')}-{version}"
        tags = f"cp314-abi3-{platform}" if name == "symbolica" else "py3-none-any"
        path = directory / f"{stem}-{tags}.whl"
        with zipfile.ZipFile(path, "w", zipfile.ZIP_DEFLATED) as archive:
            archive.writestr(f"{name.replace('-', '_')}/__init__.py", f"# {name}\n")
            archive.writestr(f"{stem}.dist-info/licenses/LICENSE", f"the licence of {name}\n")
            archive.writestr(f"{stem}.dist-info/licenses/licenses/typst-NOTICE", f"a notice in {name}\n")
            archive.writestr(f"{stem}.dist-info/METADATA", f"Metadata-Version: 2.4\nName: {name}\nVersion: {version}\n")
        made.append(path)
    # what else PyPI has of that release must not be taken for the page's wheel
    (directory / f"symbolica-{requirements[0].split('==')[1]}-cp39-abi3-manylinux2014_x86_64.manylinux_2_17_x86_64.whl").write_bytes(b"native")
    return made


def test_the_export_names_the_packages_that_draw_the_graphs(export, tmp_path):
    script = script_module()
    # the one place that names HEPKit's release for the browser page, and its shape
    names = [requirement.split("==")[0] for requirement in script.GRAPHS]
    assert names == ["symbolica", "symbolica-fonts"] and all(requirement.count("==") == 1 for requirement in script.GRAPHS)
    assert len({requirement.split("==")[1] for requirement in script.GRAPHS}) == 1  # the fonts of that very release
    platform = "pyemscripten_2026_0_wasm32"
    version = script.GRAPHS[0].split("==")[1]
    assert script.platform_tag(pathlib.Path(WHEEL)) == platform
    assert script.fits(f"symbolica-{version}-cp314-abi3-{platform}.whl", script.GRAPHS[0], platform)
    assert script.fits(f"symbolica_fonts-{version}-py3-none-any.whl", script.GRAPHS[1], platform)
    assert not script.fits(f"symbolica-{version}-cp39-abi3-manylinux2014_x86_64.manylinux_2_17_x86_64.whl", script.GRAPHS[0], platform)
    assert not script.fits(f"symbolica-0.0.1-cp314-abi3-{platform}.whl", script.GRAPHS[0], platform)
    assert not script.fits(f"symbolica_fonts-{version}-py3-none-any.whl", script.GRAPHS[0], platform)
    assert script.distribution(f"symbolica_fonts-{version}-py3-none-any.whl") == "symbolica-fonts"

    # a page with its runtime from a CDN names them for the page to fetch from PyPI, and holds none
    out = tmp_path / "notebook"
    done = export(out)
    assert done.returncode == 0, done.stdout + done.stderr
    page = json.loads((out / "pp_hj-page.json").read_text())
    # ... and says what a browser downloads for them: the page tells its visitor, and nothing but
    # this script names the release or its size (42.7 MB and 0.6 MB for the release pinned now)
    assert page["graphs"] == {"install": list(script.GRAPHS), "from": "pypi", "bytes": script.GRAPHS_BYTES}
    assert page["made_from"]["graphs"] == list(script.GRAPHS) and 1e6 < script.GRAPHS_BYTES < 2e8
    display = (REPOSITORY / "example" / "_display.py").read_text()
    assert script.GRAPHS[0].split("==")[1] not in display and "43 MB" not in display
    assert "loads HEPKit from PyPI at every visit" in done.stdout
    assert not (out / "packages").exists() and not (out / "licenses" / "hepkit").exists()
    # --no-graphs: the page is told to load nothing, and the same options again change nothing
    done = export(out, extra=["--no-graphs"])
    assert done.returncode == 0, done.stdout + done.stderr
    page = json.loads((out / "pp_hj-page.json").read_text())
    assert page["graphs"] is None and page["made_from"]["graphs"] == [] and "shows no Feynman graphs" in done.stdout
    kept = export(out, extra=["--no-graphs", "--if-needed"])
    assert kept.returncode == 0 and "nothing to do" in kept.stdout, kept.stdout + kept.stderr
    # and the page with graphs is another page: it is exported again
    again = export(out, extra=["--if-needed"])
    assert again.returncode == 0 and "nothing to do" not in again.stdout, again.stdout + again.stderr
    assert json.loads((out / "pp_hj-page.json").read_text())["graphs"]["from"] == "pypi"


def test_a_self_contained_page_holds_the_wheels_that_draw_its_graphs(export, tmp_path):
    script = script_module()
    platform = script.platform_tag(pathlib.Path(WHEEL))
    wheels = make_hepkit(tmp_path / "hepkit", script.GRAPHS, platform)
    out = tmp_path / "notebook"
    done = export(out, extra=["--offline", "--hepkit-wheels", str(tmp_path / "hepkit")])
    assert done.returncode == 0, done.stdout + done.stderr
    page = json.loads((out / "pp_hj-page.json").read_text())
    assert page["graphs"]["install"] == list(script.GRAPHS) and page["graphs"]["from"] == "page"
    assert page["graphs"]["bytes"] == sum(wheel.stat().st_size for wheel in wheels)  # of the wheels it holds
    assert [entry["name"] for entry in page["graphs"]["wheels"]] == [wheel.name for wheel in wheels]
    for wheel, entry in zip(wheels, page["graphs"]["wheels"]):
        digest = hashlib.sha256(wheel.read_bytes()).hexdigest()
        assert entry["sha256"] == digest and entry["bytes"] == wheel.stat().st_size
        # where the page's installer looks: the page's own index, as marimo writes its entries
        assert (out / "packages" / digest / wheel.name).read_bytes() == wheel.read_bytes()
        index = (package_index(out) / script.distribution(wheel.name) / "index.html").read_text()
        assert index == f'<!doctype html><a href="../../{digest}/{wheel.name}">{wheel.name}</a>'
        # the licence files of each wheel, unchanged
        name = script.distribution(wheel.name)
        licences = out / "licenses" / "hepkit" / "-".join(wheel.name.split("-")[:2])
        assert (licences / "LICENSE").read_text() == f"the licence of {name}\n"
        assert (licences / "licenses" / "typst-NOTICE").read_text() == f"a notice in {name}\n"
        assert entry["licences"] == ["LICENSE", "licenses/typst-NOTICE"]
    assert sorted(p.name for p in package_index(out).iterdir()) == ["pp-hj", "symbolica", "symbolica-fonts"]
    assert "holds HEPKit" in done.stdout and "licenses/hepkit/" in done.stdout
    # the page's own licences are where they were
    assert (out / "licenses" / "symbolica" / "License.md").read_bytes() == SYMBOLICA

    # a directory without the wheels of the pinned release: no page, and the one that is there stays
    before = files(out)
    (tmp_path / "empty").mkdir()
    refused = export(out, extra=["--offline", "--hepkit-wheels", str(tmp_path / "empty")])
    assert refused.returncode == 1 and "expected exactly one wheel of symbolica==" in refused.stderr, refused.stdout + refused.stderr
    assert files(out) == before and beside(out) == []
    # without graphs a self-contained page holds no HEPKit
    bare = tmp_path / "bare-page"
    done = export(bare, extra=["--offline", "--no-graphs"])
    assert done.returncode == 0, done.stdout + done.stderr
    assert sorted(p.name for p in package_index(bare).iterdir()) == ["pp-hj"] and not (bare / "licenses" / "hepkit").exists()


# --- the page of each mode ------------------------------------------------------------------

WASM = REPOSITORY / "scripts" / "wasm"


def mount_configuration(out: pathlib.Path) -> dict:
    """The mount configuration of an exported page, as marimo's page reads it."""
    text = (out / "index.html").read_text()
    begin = text.index("Object.freeze(") + len("Object.freeze(")
    return json.loads(text[begin : text.index("})});</script></body>") + 1])


def test_the_page_is_an_editable_one_that_follows_the_system_theme_and_isolates_itself(export, tmp_path):
    script = script_module()
    out = tmp_path / "notebook"
    done = export(out, page="the page")
    assert done.returncode == 0, done.stdout + done.stderr
    made = json.loads((out / "pp_hj-page.json").read_text())
    assert made["made_from"]["mode"] == "edit" and "(edit mode)" in done.stdout and "an editable notebook" in done.stdout
    mount = mount_configuration(out)
    # two defaults of marimo's export are changed where a visitor can change them back: the theme
    # of the visitor's system, and cells that run when the page opens
    assert mount["mode"] == "edit" and mount["config"] == {"display": {"theme": "system"}, "runtime": {"auto_instantiate": True}}
    # what a static page has no server for is overridden, which a visitor cannot change
    overrides = mount["configOverrides"]
    assert overrides == script.EDIT_OVERRIDES and overrides["ai"]["enabled"] is False and overrides["completion"] == {"copilot": False}
    assert sorted(overrides["language_servers"]) == ["basedpyright", "pylsp", "pyrefly", "ty"]
    assert all(server == {"enabled": False} for server in overrides["language_servers"].values())
    # nor marimo's ways to share the notebook, which take it where the page's wheel is not
    assert overrides["sharing"] == {"html": False, "wasm": False, "molab": False}
    assert "display" not in overrides and "runtime" not in overrides and mount["pairConfig"]["hostEnabled"] is False
    # the script that isolates the page stands before marimo's own, whole, and its worker is in the page
    text = (out / "index.html").read_text()
    register = (WASM / "pp_hj-isolation-register.js").read_text()
    ours = f'<script data-pp-hj="isolation">\n{register}</script>'
    assert text.count(ours) == 1 and text.index(ours) < text.index('<script data-marimo="true">') and text.index("<head>") < text.index(ours)
    assert (out / "pp_hj-isolation.js").read_bytes() == (WASM / "pp_hj-isolation.js").read_bytes()
    assert "pp_hj-isolation.js" in made["entries"] and '"pp_hj-isolation.js"' in register
    assert made["made_from"]["page"]["overrides"] == overrides and sorted(made["made_from"]["page"]["isolation"]) == ["pp_hj-isolation-register.js", "pp_hj-isolation.js"]
    # the same options again change nothing; the other mode is another page
    kept = export(out, page="the page", extra=["--if-needed"])
    assert kept.returncode == 0 and "nothing to do" in kept.stdout, kept.stdout + kept.stderr

    done = export(out, page="the page", extra=["--mode", "run", "--if-needed"])
    assert done.returncode == 0 and "nothing to do" not in done.stdout and "(run mode)" in done.stdout, done.stdout + done.stderr
    made = json.loads((out / "pp_hj-page.json").read_text())
    mount = mount_configuration(out)
    # a run-mode page: the theme of the system too, and nothing else of the above
    assert made["made_from"]["mode"] == "run" and mount["mode"] == "read" and mount["configOverrides"] == {}
    assert mount["config"] == {"display": {"theme": "system"}, "runtime": {"auto_instantiate": False}}
    text = (out / "index.html").read_text()
    assert "pp-hj" not in text and "serviceWorker" not in text and "an editable notebook" not in done.stdout
    # ... and the worker of the page that was there is gone with that page
    assert not (out / "pp_hj-isolation.js").exists() and made["made_from"]["page"]["isolation"] is None


def test_a_page_of_marimo_that_is_not_shaped_as_expected_is_refused(export, tmp_path):
    out = tmp_path / "notebook"
    assert export(out, page="the page that was there").returncode == 0
    before = files(out)
    # a marimo whose page has no setting for the theme, or two
    for config in ('"display": {}, "runtime": {"auto_instantiate": false}', '"display": {"theme": "light"}, "other": {"theme": "dark"}, "runtime": {"auto_instantiate": false}'):
        done = export(out, page="another", config=config)
        assert done.returncode == 1 and "does not have the theme in its configuration" in done.stderr, done.stdout + done.stderr
        assert "it was written for the marimo the justfile pins" in done.stderr
        assert files(out) == before and beside(out) == []
    # an edit-mode page whose cells would not run when it opens (run mode does not look for that)
    config = '"display": {"theme": "light"}, "runtime": {}'
    done = export(out, page="another", config=config)
    assert done.returncode == 1 and "whether its cells run when it opens" in done.stderr and files(out) == before
    done = export(out, page="another", config=config, extra=["--mode", "run"])
    assert done.returncode == 0, done.stdout + done.stderr
    # marimo copies the display settings of whoever exports into the page: whatever theme that
    # was, the page follows the visitor's system, and its cells run when it opens
    done = export(out, page="another", config='"display": {"theme": "dark"}, "runtime": {"auto_instantiate": true}')
    assert done.returncode == 0, done.stdout + done.stderr
    assert mount_configuration(out)["config"] == {"display": {"theme": "system"}, "runtime": {"auto_instantiate": True}}


def test_the_service_worker_adds_two_headers_and_keeps_nothing():
    worker = (WASM / "pp_hj-isolation.js").read_text()
    code = "\n".join(line for line in worker.splitlines() if not line.lstrip().startswith("//"))
    for header in ('["Cross-Origin-Opener-Policy", "same-origin"]', '["Cross-Origin-Embedder-Policy", "require-corp"]'):
        assert header in code
    # only GET requests below its own directory; no cache, no storage, no message, no other host
    assert 'request.method !== "GET" || !request.url.startsWith(self.registration.scope)' in code
    for absent in ("caches", "indexedDB", "localStorage", "importScripts", "http://", "https://", "postMessage"):
        assert absent not in code, absent
    # a new version takes over at once
    assert "self.skipWaiting()" in code and "self.clients.claim()" in code
    register = (WASM / "pp_hj-isolation-register.js").read_text()
    code = "\n".join(line for line in register.splitlines() if not line.lstrip().startswith("//"))
    # it does nothing on an isolated page, gives up without service workers, and reloads once
    assert code.index("if (window.crossOriginIsolated)") < code.index("navigator.serviceWorker.register(")
    assert "if (!window.isSecureContext || !navigator.serviceWorker)" in code and ".catch(" in code
    assert code.count("window.location.reload()") == 1 and "sessionStorage" in code and "</script" not in register

