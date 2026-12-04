"""The export of the browser page, ``scripts/wasm/export_notebook.py`` (``just wasm-notebook``),
as far as it can be tested without marimo, a browser or the network: what happens to the
directory it exports into.

* a failed export leaves the page that was there exactly as it was, and the next export works
  (an earlier version deleted the old page first and then refused its own leftovers);
* what an interrupted export of that earlier version left behind is not refused; a directory
  with other files and no page is, and other files next to a page are kept;
* the page carries the licence files of its wheel, Symbolica's among them, and a wheel
  without Symbolica's licence is not exported.

marimo is replaced by a stand-in that writes what marimo writes first (icons, its notes), then
fails on demand or writes a page that installs the wheel; ``uv`` by a script that does nothing.
The real export and the page in a browser are tested by ``just wasm-notebook-test``.
"""

import hashlib
import json
import os
import pathlib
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
import os, re, shutil, sys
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
    (out / "index.html").write_text(f"<html>../public/wheels/{wheel.name} {os.environ.get('PP_HJ_TEST_PAGE', '')}</html>")

main()
'''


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
    """Run the export with the stand-ins: ``export(out, page="text", fails=False, wheel=None, extra=())``."""
    stand_ins = tmp_path / "stand-ins"
    (stand_ins / "marimo").mkdir(parents=True)
    (stand_ins / "marimo" / "__init__.py").write_text('__version__ = "0.0.0+test"\n')
    (stand_ins / "marimo" / "__main__.py").write_text(STAND_IN)
    (stand_ins / "bin").mkdir()
    uv = stand_ins / "bin" / "uv"
    uv.write_text("#!/bin/sh\nexit 0\n")
    uv.chmod(0o755)
    default_wheel = make_wheel(tmp_path / "wheels")

    def run(out, *, page="", fails=False, wheel=None, extra=()):
        env = dict(os.environ)
        env["PYTHONPATH"] = str(stand_ins)
        env["PATH"] = f"{stand_ins / 'bin'}{os.pathsep}{env['PATH']}"
        env["PP_HJ_TEST_PAGE"] = page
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
