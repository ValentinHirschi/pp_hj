"""Shared fixtures of the pp_hj Python tests.

Run from crates/pp_hj_py after installing the wheel:  python -m pytest tests -v -s
"""

import atexit
import os
import pathlib
import shutil
import subprocess
import sys
import tempfile
import time

import pytest

import pp_hj

REPOSITORY = pathlib.Path(__file__).resolve().parents[3]

# The browser build: the Pyodide wheel of `just wasm-wheel`, tested by `just wasm-test` under
# Node with this directory and data/cache/qcd copied to the same places below /repo.
BROWSER = sys.platform == "emscripten"


def pytest_configure(config):
    config.addinivalue_line(
        "markers",
        "native(reason): the test needs what the browser build (WebAssembly, Pyodide) does not have: threads, "
        "child processes, signals, file locks or grid archives. It is skipped there, with the reason.",
    )


def pytest_collection_modifyitems(config, items):
    if not BROWSER:
        return
    for item in items:
        marker = item.get_closest_marker("native")
        if marker is not None:
            reason = marker.args[0] if marker.args else marker.kwargs.get("reason", "native only")
            item.add_marker(pytest.mark.skip(reason=f"not in the browser build: {reason}"))

# The old code's numbers at MadGraph's check point (the old plugin's param_card).
S = 1.0e6
T = -2.95745822106593405e5
TOP2 = 1.1756452683972119e-3
EW2 = 5.8687340870758073e-8
EW_HEFT = 2.1698252286841051e-5
HEFT2 = 2.1754014903880943e-3

# The aEWM1 of the old plugin's param_card and its masses, those of
# Parameters.electroweak_reference() (MH = 125.09, MT = ymt = 173).
OLD_AEWM1 = "132.2319"
OLD_MASSES = {"mh": "125.09", "mt": "173", "ymt": "173"}
OLD_MH = 125.09

# Largest relative change of an electroweak quantity at the check point between the old
# code's evaluation (at its grid's mass ratio, which moves u by 2.3e-3 GeV^2) and the
# card's masses, which pp_hj uses (about 1.7e-7).
GRID_RATIO_SHIFT = 1e-6


@pytest.fixture(scope="session")
def old_card():
    """One calculator with the old param_card at a tight target (the electroweak engine is
    built once)."""
    return pp_hj.Calculator(
        pp_hj.Parameters(aewm1=OLD_AEWM1, **OLD_MASSES), precision_target=1e-12, threads=4
    )


@pytest.fixture(scope="session")
def default():
    return pp_hj.Calculator()


def run_python(code: str, env: dict, attempts: int = 6) -> subprocess.CompletedProcess:
    """Run Python code in a child process.

    An unlicensed Symbolica allows one Symbolica thread per user on the whole host. The
    unlicensed children get a private lock directory (``unlicensed_environment``), so
    they do not compete with this process or with other processes of the user; a child
    that still finds the allowance busy is retried after a pause.
    """
    for attempt in range(attempts):
        result = subprocess.run(
            [sys.executable, "-c", code],
            env=env,
            capture_output=True,
            text=True,
            timeout=1800,
        )
        busy = "Cannot start another restricted Symbolica thread" in result.stdout
        if not busy:
            return result
        time.sleep(10 * (attempt + 1))
    return result


def unlicensed_environment() -> dict:
    """The environment without ``SYMBOLICA_LICENSE`` and with a private, owner-only
    ``SYMBOLICA_LOCK_DIR`` (removed when the tests end)."""
    env = dict(os.environ)
    env.pop("SYMBOLICA_LICENSE", None)
    locks = tempfile.mkdtemp(prefix="pp_hj_locks_")
    os.chmod(locks, 0o700)
    atexit.register(shutil.rmtree, locks, True)
    env["SYMBOLICA_LOCK_DIR"] = locks
    env["SYMBOLICA_HIDE_BANNER"] = "1"
    return env
