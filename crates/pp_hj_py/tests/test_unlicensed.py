"""Without a Symbolica licence the module never crashes the interpreter: work that needs
Symbolica's symbolic kernel (deriving parameters, building a calculator, electroweak
evaluations) runs on the one thread that owns it in the process and raises
``pp_hj.LicenceError`` on any other thread; HEFT and top-loop evaluations work on every
thread. Each case runs in a child process without ``SYMBOLICA_LICENSE`` and with a
private ``SYMBOLICA_LOCK_DIR``; the tests pass with and without a licence in the parent.
"""

import json
import os

import pytest

from conftest import EW2, GRID_RATIO_SHIFT, HEFT2, run_python, unlicensed_environment

pytestmark = pytest.mark.native("child processes without a Symbolica licence, and threads")

PRELUDE = r"""
import json, threading
from concurrent.futures import ThreadPoolExecutor
import pp_hj

S, T = 1.0e6, -2.95745822106593405e5
assert not pp_hj.licence_status()["licensed"]

def ew2(calc):
    return float(calc.evaluate(s=[S], t=[T], terms=["ew2"])["ew2"][0])

def heft2(calc):
    return float(calc.evaluate(s=[S], t=[T], terms=["heft2"])["heft2"][0])

def outcome(function):
    try:
        value = function()
    except pp_hj.LicenceError as error:
        assert "SYMBOLICA_LICENSE" in str(error) and "one thread" in str(error), str(error)
        assert isinstance(error, RuntimeError) and isinstance(error, pp_hj.UnsupportedError)
        return "LicenceError"
    return value if isinstance(value, float) else "ok"
"""

IN_A_THREAD = PRELUDE + r"""
calc = pp_hj.Calculator(pp_hj.Parameters(aewm1="132.2319", mh="125.09", mt="173", ymt="173"), precision_target=1e-9)
result = {"main_ew2": ew2(calc)}

def other():
    result["thread_usable"] = pp_hj.licence_status()["usable_here"]
    result["thread_heft2"] = outcome(lambda: heft2(calc))
    result["thread_ew2"] = outcome(lambda: ew2(calc))
    result["thread_form_factors"] = outcome(lambda: calc.form_factors("w", s=S, t=T))
    result["thread_calculator"] = outcome(lambda: pp_hj.Calculator())
    result["thread_parameters"] = outcome(lambda: pp_hj.Parameters())
    result["thread_old_card"] = outcome(lambda: pp_hj.Parameters(aewm1="132.2319", mh="125.09", mt="173", ymt="173"))
    derived = pp_hj.Calculator(calc.parameters, threads=2)
    result["thread_derived_heft2"] = outcome(lambda: heft2(derived))
    result["thread_derived_ew2"] = outcome(lambda: ew2(derived))

thread = threading.Thread(target=other)
thread.start()
thread.join()
result["main_usable"] = pp_hj.licence_status()["usable_here"]
result["main_ew2_again"] = ew2(calc)
print("RESULT " + json.dumps(result))
"""

THREAD_POOL = PRELUDE + r"""
result = {}

def build():
    calc = pp_hj.Calculator(pp_hj.Parameters(aewm1="132.2319", mh="125.09", mt="173", ymt="173"), precision_target=1e-9)
    return calc, ew2(calc), threading.get_ident()

# One worker: every job runs on the same thread, which becomes the owner.
pool = ThreadPoolExecutor(max_workers=1)
calc, value, worker = pool.submit(build).result()
result["worker_ew2"] = value
result["worker_ew2_again"] = pool.submit(lambda: ew2(calc)).result()
result["same_worker"] = pool.submit(threading.get_ident).result() == worker
result["main_while_worker_lives"] = outcome(lambda: ew2(calc))
result["main_parameters_while_worker_lives"] = outcome(lambda: pp_hj.Parameters())
pool.shutdown(wait=True)
# The worker has exited: the main thread takes over the calculator it built.
result["main_after_shutdown"] = outcome(lambda: ew2(calc))
# Now the main thread owns Symbolica: HEFT works on four workers, EW is refused there.
with ThreadPoolExecutor(max_workers=4) as many:
    result["pool_heft2"] = list(many.map(lambda _: outcome(lambda: heft2(calc)), range(8)))
    result["pool_ew2"] = list(many.map(lambda _: outcome(lambda: ew2(calc)), range(8)))
print("RESULT " + json.dumps(result))
"""

OWNER_EXIT = PRELUDE + r"""
result = {}
built = []

def owner():
    calc = pp_hj.Calculator(pp_hj.Parameters(aewm1="132.2319", mh="125.09", mt="173", ymt="173"), precision_target=1e-9)
    result["owner_ew2"] = ew2(calc)
    built.append(calc)

thread = threading.Thread(target=owner)
thread.start()
thread.join()
result["usable_after_exit"] = pp_hj.licence_status()["usable_here"]
result["main_ew2"] = outcome(lambda: ew2(built[0]))
result["main_new_calculator"] = outcome(lambda: ew2(pp_hj.Calculator(pp_hj.Parameters(aewm1="132.2319", mh="125.09", mt="173", ymt="173"), precision_target=1e-9)))
print("RESULT " + json.dumps(result))
"""


LOCK_DIRECTORY_NOT_PRIVATE = PRELUDE + r"""
import os
result = {"mode": oct(os.stat(os.environ["SYMBOLICA_LOCK_DIR"]).st_mode & 0o777)}
try:
    pp_hj.Calculator()
    result["calculator"] = "ok"
except pp_hj.LicenceError as error:
    result["calculator"] = "LicenceError"
    result["message"] = str(error)
result["usable_here"] = pp_hj.licence_status()["usable_here"]
# HEFT needs no Symbolica: a calculator from derived parameters is impossible here (none
# can be derived), but the module stays usable.
result["terms"] = len(pp_hj.terms()) > 0
print("RESULT " + json.dumps(result))
"""


# Without a licence the work of a call stays on the calling thread, and its progress display
# runs from the work's own checks. A display that evaluates with another calculator at the
# moment the two-loop coefficients are announced needs the very set that is about to be
# compiled (one set per process): it must get its value, not wait for the call it interrupted.
DISPLAY_THAT_EVALUATES = PRELUDE + r"""
NODE = (998001.0, -282783.94857142857)   # a node of the shipped QCD subset
calc = pp_hj.Calculator(qcd=pp_hj.QcdOptions(nf=4))
other = pp_hj.Calculator(qcd=pp_hj.QcdOptions(nf=4))
entered = []

def display(state):
    if state["stage"] == "setup" and "coefficient functions" in state["detail"] and not entered:
        entered.append(state["detail"])
        entered.append(float(other.evaluate(s=NODE[0], t=NODE[1], terms="2Re(ytqcd top*)")["2Re(ytqcd top*)"][0]))

value = float(calc.evaluate(s=NODE[0], t=NODE[1], terms="2Re(ytqcd top*)", progress=display)["2Re(ytqcd top*)"][0])
print("RESULT " + json.dumps({"value": value, "entered": entered}))
"""


def run(code, env=None):
    result = run_python(code, env or unlicensed_environment())
    lines = [l for l in result.stdout.splitlines() if l.startswith("RESULT ")]
    assert result.returncode == 0 and lines, (
        f"child failed with {result.returncode} (no abort expected):\n"
        f"{result.stdout}\n{result.stderr}"
    )
    values = json.loads(lines[-1][len("RESULT "):])
    print(json.dumps(values, indent=1))
    return values


def close(value, reference, tolerance=GRID_RATIO_SHIFT):
    """By default within the old code's shift of the electroweak mass ratio."""
    return isinstance(value, float) and abs(value / reference - 1.0) < tolerance


def test_calculator_used_in_a_thread():
    r = run(IN_A_THREAD)
    assert close(r["main_ew2"], EW2)
    assert r["thread_usable"] is False and r["main_usable"] is True
    assert close(r["thread_heft2"], HEFT2, 1e-12)
    for key in ("thread_ew2", "thread_form_factors", "thread_calculator", "thread_parameters",
                "thread_old_card", "thread_derived_ew2"):
        assert r[key] == "LicenceError", key
    assert close(r["thread_derived_heft2"], HEFT2, 1e-12)
    assert close(r["main_ew2_again"], EW2)


def test_thread_pool_executor():
    r = run(THREAD_POOL)
    assert close(r["worker_ew2"], EW2) and close(r["worker_ew2_again"], EW2)
    assert r["same_worker"]
    assert r["main_while_worker_lives"] == "LicenceError"
    assert r["main_parameters_while_worker_lives"] == "LicenceError"
    assert close(r["main_after_shutdown"], EW2)
    assert all(close(v, HEFT2, 1e-12) for v in r["pool_heft2"])
    assert r["pool_ew2"] == ["LicenceError"] * 8


def test_lock_directory_that_others_can_access():
    """Symbolica refuses (and aborts on) a SYMBOLICA_LOCK_DIR that group or others can
    access; pp_hj raises LicenceError naming it instead."""
    env = unlicensed_environment()
    os.chmod(env["SYMBOLICA_LOCK_DIR"], 0o755)
    r = run(LOCK_DIRECTORY_NOT_PRIVATE, env)
    assert r["mode"] == "0o755"
    assert r["calculator"] == "LicenceError"
    assert "SYMBOLICA_LOCK_DIR" in r["message"] and "700" in r["message"], r["message"]
    assert r["usable_here"] is False and r["terms"] is True


def test_owner_thread_exit_hands_over():
    r = run(OWNER_EXIT)
    assert close(r["owner_ew2"], EW2)
    assert r["usable_after_exit"] is True
    assert close(r["main_ew2"], EW2)
    assert close(r["main_new_calculator"], EW2)


def test_a_display_that_evaluates_with_another_calculator_gets_its_value():
    import subprocess
    import sys

    # a time limit of its own: a call that waits for itself never returns
    try:
        result = subprocess.run([sys.executable, "-c", DISPLAY_THAT_EVALUATES], env=unlicensed_environment(),
                                capture_output=True, text=True, timeout=900)
    except subprocess.TimeoutExpired:
        pytest.fail("no result after 900 s: the call waits for its own display")
    lines = [l for l in result.stdout.splitlines() if l.startswith("RESULT ")]
    assert result.returncode == 0 and lines, f"child failed with {result.returncode}:\n{result.stdout}\n{result.stderr}"
    r = json.loads(lines[-1][len("RESULT "):])
    print(json.dumps(r, indent=1))
    assert len(r["entered"]) == 2 and "two-loop coefficient functions of g g > H g" in r["entered"][0], r
    assert r["value"] == r["entered"][1]
