"""Shared fixtures of the pp_hj Python tests.

Run from crates/pp_hj_py after installing the wheel:  python -m pytest tests -v -s
"""

import os
import pathlib
import subprocess
import sys
import time

import pytest

import pp_hj

REPOSITORY = pathlib.Path(__file__).resolve().parents[3]

# The old code's numbers at MadGraph's check point (legacy param_card).
S = 1.0e6
T = -2.95745822106593405e5
TOP2 = 1.1756452683972119e-3
EW2 = 5.8687340870758073e-8
EW_HEFT = 2.1698252286841051e-5
HEFT2 = 2.1754014903880943e-3


@pytest.fixture(scope="session")
def legacy():
    """One legacy calculator at a tight target (the electroweak engine is built once)."""
    return pp_hj.Calculator(legacy=True, precision_target=1e-12, threads=4)


@pytest.fixture(scope="session")
def default():
    return pp_hj.Calculator()


def run_python(code: str, env: dict, attempts: int = 6) -> subprocess.CompletedProcess:
    """Run Python code in a child process.

    An unlicensed Symbolica allows one Symbolica thread per user on the whole host; a
    child that starts while another process of the same user holds that allowance
    aborts with a notice. Such a child is retried after a pause.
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
    env = dict(os.environ)
    env.pop("SYMBOLICA_LICENSE", None)
    return env
