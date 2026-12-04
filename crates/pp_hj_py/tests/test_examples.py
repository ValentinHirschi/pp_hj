"""The examples run: ``example/steer.py --smoke`` (two nodes of the shipped QCD grid) and the
marimo notebook ``example/notebook.py`` (exported with its outputs; its scans need the full
grid in ``$PP_HJ_CACHE_DIR`` and stop with a note without it)."""

import importlib.util
import os
import subprocess
import sys

import pytest

from conftest import REPOSITORY

EXAMPLE = REPOSITORY / "example"

pytestmark = pytest.mark.native("the examples run in child processes")


def test_the_script_runs_its_smoke_mode():
    done = subprocess.run(
        [sys.executable, str(EXAMPLE / "steer.py"), "--smoke"],
        capture_output=True,
        text=True,
        timeout=1800,
        env=dict(os.environ),
    )
    assert done.returncode == 0, done.stderr[-3000:]
    for needle in (
        "two-loop QCD at two grid nodes",
        "2Re(ybmt bottom*)",
        "laurent:-2",
        "remainder",
        "poles eps^-2, eps^-1 equal Catani's",
        "2Re(Z HEFT*)",
        "ew_heft_virtual",
        "done in",
    ):
        assert needle in done.stdout, needle
    assert "missed" not in done.stdout and "failed" not in done.stdout, done.stdout


@pytest.mark.skipif(
    importlib.util.find_spec("marimo") is None or importlib.util.find_spec("altair") is None,
    reason="the notebook needs marimo and altair",
)
def test_the_notebook_runs(tmp_path):
    out = tmp_path / "notebook.html"
    done = subprocess.run(
        [sys.executable, "-m", "marimo", "export", "html", str(EXAMPLE / "notebook.py"), "-o", str(out)],
        capture_output=True,
        text=True,
        timeout=1800,
        env=dict(os.environ),
    )
    assert done.returncode == 0, done.stderr[-3000:]
    page = out.read_text()
    assert "application/vnd.marimo+error" not in page, "a cell of the notebook failed"
    for needle in ("named amplitudes", "Laurent series", "poles cancel", "calculator inputs"):
        assert needle in page, needle
