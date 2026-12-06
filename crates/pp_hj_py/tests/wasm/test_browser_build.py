"""The browser build of pp_hj: the Pyodide wheel (WebAssembly) of ``just wasm-wheel``.

Run by ``just wasm-test`` (``scripts/wasm/test_wheel.mjs``): Node loads Pyodide, installs the
wheel with micropip and runs pytest inside it. Natively these tests are skipped.

* the values of the native build (``reference.json``, written by ``make_reference.py``): bit
  for bit for the terms the reference lists as exact, else within the error estimates;
* one thread: a request for more is taken as one, with one warning; nothing ever tries to
  start a thread (the run aborts if anything does: ``PP_HJ_ABORT_ON_THREAD``);
* the 44 shipped QCD nodes are inside the library: the two-loop QCD pieces need no directory;
* the wall-clock cap of a QCD transport is honoured without a timer thread, and reported as
  natively (``BudgetError``);
* an interrupt through Pyodide's interrupt buffer (what a notebook's interrupt button
  writes) raises ``KeyboardInterrupt`` during an electroweak batch and during a QCD
  transport, and the calculator stays usable;
* progress states arrive while a call runs;
* ``pp_hj.grids.fetch``, ``install`` and ``pack`` and ``Calculator(grow_grid=True)`` raise
  ``UnsupportedError`` with a sentence that makes sense in a browser;
* the displays say what holds in a browser: the grid status is one sentence (no grid is how
  this build runs), the catalogue does not advise installing a package, and a progress display
  shows a set-up stage at once (on one thread no later state arrives while the stage runs);
* the set-up stages: in a fresh Pyodide nothing is built before the first call that needs it
  (making calculators and the one-loop closed forms build nothing), the display of a stage
  names what is built and its subprocess, says that it is built once per visit of the page
  and that the page cannot update meanwhile, then that the set-up is done, and nothing is
  built twice (``first_call_probe.py``); the two-loop coefficient functions of g g > H g, the
  long stage, are compiled once for all calculators;
* a progress display that evaluates with another calculator gets its values at every stage of
  the call it reports on (a call that waits for itself would never return on one thread);
* the transport kernels are built once per visit of the page: in a fresh Pyodide the first
  calculator that evaluates a two-loop point off the nodes builds the two-loop kernel, which
  is not part of the wall-clock cap of its transport, and a calculator made afterwards
  builds none and returns the same bits;
* the wheel carries Symbolica's licence next to pp_hj's own;
* the Feynman graphs: the wheel alone draws none; with HEPKit (the ``symbolica`` package of the
  release the page installs, fetched from PyPI) in the same Pyodide, imported after pp_hj or
  before it, every graph of the catalogue is drawn as a still picture, and pp_hj's own
  Symbolica computes the electroweak reference values next to HEPKit's.

The interrupts need the harness: it gives Pyodide an interrupt buffer and has a second
thread (a Node worker) write into it a given time after Python asks
(``pp_hj_wasm_harness.interrupt_after``). The tests of displays that compute run in a Pyodide
of their own, which the harness starts and ends after a time limit
(``pp_hj_wasm_harness.isolated``): on one thread a call that waits for itself cannot be
interrupted from inside, and must fail its test, not stop the run.
"""

import ast
import io
import json
import math
import os
import pathlib
import re
import struct
import time

import numpy as np
import pytest

import pp_hj
from conftest import BROWSER

pytestmark = pytest.mark.skipif(not BROWSER, reason="the browser build (the Pyodide wheel) is tested by `just wasm-test`")

REFERENCE = json.loads(pathlib.Path(__file__).with_name("reference.json").read_text())
MH2 = 125.0**2
# a node of the shipped QCD subset (sqrt(s) = 999 GeV, z = 403/1400) and points between the nodes
NODE = (998001.0, -282783.94857142857)
OFF_NODE = (640000.0, -211000.0)
OTHER_OFF_NODE = (640000.0, -200000.0)

try:
    import pp_hj_wasm_harness as harness
except ImportError:  # pytest in a browser page, without the harness of `just wasm-test`
    harness = None

needs_harness = pytest.mark.skipif(harness is None, reason="needs the interrupt buffer of scripts/wasm/test_wheel.mjs")
slow = pytest.mark.skipif(
    os.environ.get("PP_HJ_WASM_QUICK", "") not in ("", "0"), reason="PP_HJ_WASM_QUICK is set: the off-node QCD transports are left out"
)


def ulps(a: float, b: float) -> int:
    """The distance of two doubles of one sign in units of the last place."""
    x, y = (struct.unpack("<q", struct.pack("<d", v))[0] for v in (a, b))
    return abs(x - y)


_calculators: dict[str, pp_hj.Calculator] = {}


def calculator(qcd: dict) -> pp_hj.Calculator:
    """One calculator per set of QCD options for the whole run: a calculator keeps the
    results of its points (the transport kernels are the page's: whichever calculator needs
    one first builds it, about a minute for the two-loop one here)."""
    key = json.dumps(qcd, sort_keys=True)
    if key not in _calculators:
        _calculators[key] = pp_hj.Calculator(qcd=pp_hj.QcdOptions(**qcd))
    return _calculators[key]


def compare_case(case: dict) -> None:
    calc = calculator(case["qcd"])
    began = time.perf_counter()
    out = calc.evaluate(s=case["s"], t=case["t"], terms=case["terms"], process=case["process"], detailed=True)
    took = time.perf_counter() - began
    assert all(failure is None for failure in out["failures"]), out["failures"]
    problems = []
    for term in case["terms"]:
        for k, (want, want_error) in enumerate(zip(case["values"][term], case["errors"][term])):
            got, got_error = float(out["values"][term][k]), float(out["errors"][term][k])
            distance = ulps(got, want) if math.copysign(1.0, got) == math.copysign(1.0, want) else -1
            within = abs(got - want) <= got_error + want_error
            line = (
                f"{term} at point {k}: browser {got!r} +- {got_error:.1e}, native {want!r} +- {want_error:.1e}, "
                f"{distance} ulp apart, {'within' if within else 'OUTSIDE'} the error estimates"
            )
            print(("  " if got == want else "  ~ ") + line)
            exact = term in case["exact"]
            if not math.isfinite(got) or not (got == want if exact else within):
                problems.append(("bit for bit: " if exact else "within the error estimates: ") + line)
            # the estimate of the browser build is one of the same size
            if want_error > 0.0 and got_error > 0.0:
                assert 1e-3 < got_error / want_error < 1e3, line
    print(f"  {case['name']}: {took:.1f} s")
    assert not problems, f"{case['name']}:\n" + "\n".join(problems)


def test_this_is_the_browser_build():
    assert pp_hj.build_info() == {
        "platform": "webassembly",
        "arithmetic": "portable",
        "threads": False,
        "grid_archives": False,
        "embedded_bank": True,
        "embedded_qcd_bank": True,
    }
    status = pp_hj.licence_status()
    assert status["licensed"] and status["usable_here"] and status["max_threads"] == 1
    assert "WebAssembly" in status["summary"] and "one thread" in status["summary"]
    # no grid, and none of the environment variables that would name one
    assert not os.environ.get("PP_HJ_CACHE_DIR")
    grid = pp_hj.grids.status()
    assert grid["kind"] == "none" and not grid["exists"] and not grid.get("hint")


@pytest.mark.parametrize("case", [c for c in REFERENCE["cases"] if not c.get("slow")], ids=lambda c: c["name"])
def test_the_values_of_the_native_build(case):
    compare_case(case)


@slow
@pytest.mark.parametrize("case", [c for c in REFERENCE["cases"] if c.get("slow")], ids=lambda c: c["name"])
def test_the_values_of_the_native_build_off_the_nodes(case):
    compare_case(case)


def test_g_g_to_h_and_the_inputs():
    # the electroweak pieces of g g > H exist at the masses of the old electroweak code
    calc = pp_hj.Calculator(pp_hj.Parameters.electroweak_reference())
    for piece, want in REFERENCE["ggh"]["values"].items():
        got = float(calc.ggh(piece))
        print(f"  {piece}: browser {got!r}, native {want!r}, {ulps(got, want)} ulp apart")
        assert got == want if REFERENCE["ggh"]["exact"] else abs(got / want - 1.0) < 1e-12, piece
    inputs = pp_hj.Calculator().inputs()
    for name, want in REFERENCE["inputs"]["values"].items():
        assert inputs[name] == want, (name, inputs[name], want)


def test_more_threads_are_taken_as_one_with_one_warning():
    eight = pp_hj.Calculator(threads=8)
    assert eight.threads == 1 and eight.ew_threads == 1
    assert len(eight.warnings) == 1, eight.warnings
    assert "one thread" in eight.warnings[0] and "threads=8" in eight.warnings[0] and "WebAssembly" in eight.warnings[0]
    one = pp_hj.Calculator(threads=1)
    assert one.threads == 1 and one.warnings == []
    with pytest.raises(ValueError):
        pp_hj.Calculator(threads=0)
    # a batch large enough for the parallel code of a native build: the same numbers
    rng = np.random.default_rng(7)
    s = np.exp(rng.uniform(np.log(150.0**2), np.log(3000.0**2), 2000))
    c = rng.uniform(-0.9, 0.9, 2000)
    t = -(s - MH2) * (1 - c) / 2
    terms = ["|HEFT|^2", "|top|^2", "2Re(top HEFT*)"]
    a, b = eight.evaluate(s=s, t=t, terms=terms), one.evaluate(s=s, t=t, terms=terms)
    for term in terms:
        assert np.array_equal(a[term], b[term]) and np.all(np.isfinite(a[term]))
    form_factors = eight.form_factors("top", s=s[:200], t=t[:200])
    assert form_factors["values"].shape == (200, 4)
    assert len(eight.warnings) == 1


def test_no_thread_is_ever_started(tmp_path):
    from pp_hj import _pp_hj

    # the run is set to abort on any attempt to start a thread; this test makes one attempt
    # itself, with the switch off, to show that attempts are seen and fail cleanly
    assert os.environ.get("PP_HJ_ABORT_ON_THREAD") == "1", "run by scripts/wasm/test_wheel.mjs"
    before = _pp_hj._thread_start_attempts()
    os.environ["PP_HJ_ABORT_ON_THREAD"] = "0"
    try:
        error = _pp_hj._try_thread()
        # The Rust entry points that go to rayon or take a number of threads where threads
        # exist, and that no Python call reaches: a batch of the one-loop top form factors
        # large enough for the pool, and the bank helpers, each asked for four worker threads.
        # Here each runs on the calling thread (with the switch off, so that an attempt fails
        # this test instead of ending the run).
        after_the_attempt = _pp_hj._thread_start_attempts()
        ran = _pp_hj._thread_free_entry_points(str(tmp_path))
        after_the_entry_points = _pp_hj._thread_start_attempts()
    finally:
        os.environ["PP_HJ_ABORT_ON_THREAD"] = "1"
    assert error is not None and "Unsupported" in error, error
    assert after_the_attempt == before + 1
    if harness is not None:
        harness.expect_thread_attempts(1)
    for line in ran:
        print("  " + line)
    assert len(ran) == 5 and ran[0].startswith("TopLoop::evaluate_batch: 96 points"), ran
    assert after_the_entry_points == after_the_attempt, f"{after_the_entry_points - after_the_attempt} attempts to start a thread by {ran}"


def test_the_embedded_qcd_nodes_need_no_directory():
    calc = calculator({"nf": 4})
    out = calc.evaluate(s=[NODE[0]], t=[NODE[1]], terms=["2Re(ytqcd top*)"], detailed=True)
    assert out["failures"] == [None] and np.isfinite(out["values"]["2Re(ytqcd top*)"][0])
    # all four banks: both loop orders, both masses
    bottom = calc.evaluate(s=[NODE[0]], t=[NODE[1]], terms=["2Re(ybqcd bottom*)"], detailed=True)
    assert bottom["failures"] == [None] and np.isfinite(bottom["values"]["2Re(ybqcd bottom*)"][0])
    # off the nodes a calculator restricted to them refuses, naming the reason
    nodes_only = pp_hj.Calculator(qcd=pp_hj.QcdOptions(nf=4), qcd_region="nodes")
    with pytest.raises(pp_hj.UnsupportedError, match="not a stored node"):
        nodes_only.evaluate(s=[OFF_NODE[0]], t=[OFF_NODE[1]], terms=["2Re(ytqcd top*)"])


def test_the_grid_commands_say_what_this_build_runs_on(tmp_path):
    status = pp_hj.grids.status()
    assert "fetch" not in status.to_text() and "fetch" not in status._repr_html_()
    assert "browser build" in status.to_text()
    calls = {
        "fetch": lambda: pp_hj.grids.fetch(progress=False),
        "install": lambda: pp_hj.grids.install(tmp_path / "grid.tar.zst", progress=False),
        "pack": lambda: pp_hj.grids.pack(tmp_path / "grid.tar.zst", progress=False),
    }
    for name, call in calls.items():
        with pytest.raises(pp_hj.UnsupportedError, match=f"pp_hj grids {name} is not part of the WebAssembly build") as raised:
            call()
        assert "44 QCD nodes" in str(raised.value)
    for growth in ({"grow_grid": True}, {"grow_bank": True}):
        with pytest.raises(pp_hj.UnsupportedError, match="cannot grow in the WebAssembly build"):
            pp_hj.Calculator(**growth)
    # a grid directory that is there is still reported
    empty = pp_hj.grids.status(tmp_path)
    assert empty["exists"] and empty["kind"] == "none"


def test_the_displays_say_what_holds_in_a_browser():
    # no grid is how this build runs: one sentence, no list of problems, no directory to look into
    status = pp_hj.grids.status()
    page = status._repr_html_()
    assert "runs without a grid" in page and "44 shipped QCD nodes" in page
    assert "problems" not in page and "does not exist" not in page and "/home" not in page
    assert status.to_text().startswith("the browser build runs without a grid")
    assert status["kind"] == "none" and not status.ok  # the dict is what it is anywhere
    # the wheel alone draws no graphs (HEPKit is a package of its own, which the page loads): the
    # catalogue says so instead of advising an install
    catalogue = pp_hj.amplitudes()._repr_html_()
    assert "install symbolica" not in catalogue and "HEPKit, which draws them, is not loaded" in catalogue
    assert "<svg" not in catalogue and pp_hj.amplitudes().draw_graphs() == 0


def test_a_display_shows_a_set_up_stage_at_once():
    # the default delay of a display (0.4 s) hides fast calls; a set-up stage blocks the one
    # thread, so the state that announces it is the last one for seconds to a minute
    stream = io.StringIO()
    display = pp_hj.progress.TerminalDisplay("test", stream=stream)
    state = dict(title="test", stage="idle", detail="", elapsed=0.0, fraction=None, finished=False, status="running")
    display(state)
    assert stream.getvalue() == ""
    display({**state, "stage": "setup", "detail": "building the engine"})
    assert "building the engine" in stream.getvalue() and "the page cannot update until it is done" in stream.getvalue()
    assert pp_hj.progress.describe({**state, "stage": "setup", "detail": "building"}).startswith("building")
    # and a real call: the first electroweak evaluation of a calculator announces its engine,
    # says how often that is built, and reports what it took when it is over
    seen = []
    calc = pp_hj.Calculator()
    calc.evaluate(s=[250000.0], t=[-90000.0], terms="2Re(W HEFT*)", progress=lambda state: seen.append(dict(state)))
    announced = [state for state in seen if state["stage"] == "setup"]
    assert announced and announced[0]["elapsed"] < 5.0 and "electroweak engine" in announced[0]["detail"]
    assert ", once per " in announced[0]["detail"], announced[0]["detail"]
    after = [state for state in seen if state["setup_done"]]
    assert after and not after[0]["finished"] and after[0]["stage"] != "setup", [(s["stage"], s["detail"]) for s in seen]
    assert [stage["kind"] for stage in seen[-1]["setup_done"]] == ["electroweak engine"]
    assert pp_hj.progress.describe(after[0]).startswith("one-time set-up done in ")


def test_progress_states_arrive_during_an_electroweak_batch():
    calc = pp_hj.Calculator()
    arrivals = []

    def display(state):
        arrivals.append((time.perf_counter(), dict(state)))

    n = 8
    s = np.array([(420.0 + 9.0 * i) ** 2 for i in range(n)])
    t = np.array([-(0.27 + 0.006 * i) * (s[i] - MH2) for i in range(n)])
    began = time.perf_counter()
    out = calc.evaluate(s=s, t=t, terms="2Re(W HEFT*)", progress=display)
    ended = time.perf_counter()
    assert np.all(np.isfinite(out["2Re(W HEFT*)"]))
    states = [state for _, state in arrivals]
    during = [at for at, state in arrivals if not state["finished"]]
    print(f"  {len(states)} states, {len(during)} of them before the call returned ({ended - began:.1f} s)")
    # the display was called from inside the call, several times, spread over it
    assert len(during) >= 3 and during[-1] - during[0] > 0.2 * (ended - began)
    assert states[-1]["finished"] and states[-1]["status"] == "done" and states[-1]["points_done"] == n
    done = [state["points_done"] for state in states]
    assert done == sorted(done) and len(set(done)) >= 3
    assert {state["stage"] for state in states} >= {"electroweak", "finished"}


def test_a_display_that_raises_stops_the_call():
    class Stop(Exception):
        pass

    calc = pp_hj.Calculator()
    seen = []

    def impatient(state):
        seen.append(dict(state))
        if not state["finished"] and state["points_done"] >= 1:
            raise Stop("enough")

    n = 12
    s = np.array([(520.0 + 11.0 * i) ** 2 for i in range(n)])
    t = np.array([-(0.31 + 0.004 * i) * (s[i] - MH2) for i in range(n)])
    with pytest.raises(Stop):
        calc.evaluate(s=s, t=t, terms="2Re(W HEFT*)", progress=impatient)
    assert seen[-1]["finished"] and seen[-1]["status"] == "cancelled" and seen[-1]["points_done"] < n
    again = calc.evaluate(s=s[:1], t=t[:1], terms="2Re(W HEFT*)")
    assert np.isfinite(again["2Re(W HEFT*)"][0])


# A progress display that computes. Each scenario runs in a Pyodide of its own with a time
# limit (the harness ends it): before pp_hj announced its set-up stages outside the slots they
# fill, the first one never returned.
_TWO_CALCULATORS = """
import time
import pp_hj

NODE = (998001.0, -282783.94857142857)
calc = pp_hj.Calculator(qcd=pp_hj.QcdOptions(nf=4))
other = pp_hj.Calculator(qcd=pp_hj.QcdOptions(nf=4))
entered = []

def display(state):
    # the two-loop coefficients are one set for the process: the other calculator needs the
    # very set whose compilation this state announces
    if state["stage"] == "setup" and "coefficient functions" in state["detail"] and not entered:
        entered.append(state["detail"])
        began = time.perf_counter()
        value = other.evaluate(s=NODE[0], t=NODE[1], terms="2Re(ytqcd top*)")["2Re(ytqcd top*)"][0]
        entered.append(float(value))
        print(f"the other calculator, from inside the display of '{state['detail']}': {value!r} in {time.perf_counter() - began:.1f} s", flush=True)

began = time.perf_counter()
value = float(calc.evaluate(s=NODE[0], t=NODE[1], terms="2Re(ytqcd top*)", progress=display)["2Re(ytqcd top*)"][0])
print(f"the calculator that reported: {value!r} in {time.perf_counter() - began:.1f} s", flush=True)
assert len(entered) == 2 and entered[0].startswith("compiling the two-loop coefficient functions of g g > H g for their first use, once per visit of the page ("), entered
assert "in our measurements" in entered[0] and "memory grows by about" in entered[0], entered
assert value == entered[1], (value, entered)
# compiled once, by the calculator whose call got there first (the display's): the log of the
# page has the stage once, and a third calculator, other options included, compiles nothing
stages = [stage for stage in pp_hj.progress.setup_log() if stage["kind"] == "coefficients" and stage["loops"] == 2]
assert [stage["subject"] for stage in stages] == ["g g > H g"], stages
print(f"the log of set-up stages: {stages[0]['text']}", flush=True)
assert stages[0]["once"] == "once per visit of the page" and stages[0]["seconds"] > 1.0, stages
seen = pp_hj.progress.Recorder()
began = time.perf_counter()
third = pp_hj.Calculator(qcd=pp_hj.QcdOptions(nf=5, mu_r=250.0))
again = third.evaluate(s=NODE[0], t=NODE[1], terms=["2Re(ytqcd top*)", "2Re(ybqcd bottom*)"], detailed=True, progress=seen)
print(f"a third calculator with other options: {time.perf_counter() - began:.1f} s", flush=True)
assert again.setup == [] and not [state for state in seen.states if state["stage"] == "setup"], again.setup
assert len([stage for stage in pp_hj.progress.setup_log() if stage["loops"] == 2]) == 1
"""

_EVERY_STAGE = """
import time
import pp_hj

MH2 = 125.0**2
OFF_NODE = (640000.0, -211000.0)   # some forty Taylor charts from the nearest node
one_loop = pp_hj.QcdOptions(output="orders:1,0")

def reentering(make, call, what, when=lambda state: True):
    # the display of one calculator runs the same call on another calculator the first time
    # it sees each stage (of those that `when` admits): set-up stages always (they are shown
    # at once), and whatever else arrives while the call runs (transports, form factors,
    # electroweak points)
    calc, other = make(), make()
    seen, values = [], []
    def display(state):
        key = state["stage"], state["detail"]
        if state["finished"] or key in seen or not when(state):
            return
        seen.append(key)
        values.append(call(other, None))
    began = time.perf_counter()
    value = call(calc, display)
    print(f"{what}: {value!r} in {time.perf_counter() - began:.1f} s; the display evaluated at {seen}", flush=True)
    assert seen and all(v == value for v in values), (value, values, seen)
    return seen

# one-loop QCD off the nodes: a transport kernel, transports, form factors. The kernel is the
# page's: the other calculator, asked from inside the announcement of its construction, builds
# it, and the call that announced it uses that one. (A display that evaluated before the
# announcement would have had it built by then, and nothing would be announced.)
qcd = lambda c, display: float(c.evaluate(s=OFF_NODE[0], t=OFF_NODE[1], terms="|top|^2", progress=display)["|top|^2"][0])
assert pp_hj.progress.setup_log() == []
seen = reentering(lambda: pp_hj.Calculator(qcd=one_loop), qcd, "one-loop QCD off the nodes, from inside the kernel's announcement",
                  when=lambda state: state["stage"] == "setup")
assert len(seen) == 1 and seen[0][1].startswith("building the one-loop transport kernel on 1 thread, once per visit of the page"), seen
kernels = [stage for stage in pp_hj.progress.setup_log() if stage["kind"] == "transport kernel"]
assert len(kernels) == 1 and kernels[0]["loops"] == 1, pp_hj.progress.setup_log()
# and at every stage of a call that finds the kernel built: nothing is announced, nothing built
other_point = lambda c, display: float(c.evaluate(s=OFF_NODE[0], t=OFF_NODE[1] + 1000.0, terms="|top|^2", progress=display)["|top|^2"][0])
seen = reentering(lambda: pp_hj.Calculator(qcd=one_loop), other_point, "one-loop QCD off the nodes, with the kernel built")
assert not any(stage == "setup" and "transport kernel" in detail for stage, detail in seen), seen
assert [stage for stage in pp_hj.progress.setup_log() if stage["kind"] == "transport kernel"] == kernels

# two-loop electroweak: the engine's set-up stage and the points
s = [250000.0, 260000.0, 270000.0]
t = [-0.3 * (x - MH2) for x in s]
ew = lambda c, display: [float(v) for v in c.evaluate(s=s, t=t, terms="2Re(W HEFT*)", progress=display)["2Re(W HEFT*)"]]
seen = reentering(pp_hj.Calculator, ew, "two-loop electroweak")
assert any(stage == "setup" and "electroweak engine" in detail for stage, detail in seen), seen
"""


def run_isolated(code: str, seconds: float) -> None:
    began = time.perf_counter()
    result = harness.isolated(code, seconds)
    result = result.to_py() if hasattr(result, "to_py") else result
    for line in str(result["output"]).splitlines():
        print("  | " + line)
    print(f"  a Pyodide of its own: {time.perf_counter() - began:.1f} s of at most {seconds:.0f} s")
    assert not result["timed_out"], f"no result after {seconds:.0f} s: the call waits for itself"
    assert result["status"] == 0, f"exit code {result['status']}"


# HEPKit next to pp_hj: two WebAssembly modules, each with a Symbolica of its own, in one Pyodide.
# Each order of import runs in a Pyodide of its own. __SETTINGS__ is replaced by a string: the
# packages to install and the electroweak case of the reference, as JSON.
_HEPKIT = """
import json, time
import micropip
import pyodide_js

SETTINGS = json.loads(__SETTINGS__)
CASE = SETTINGS["case"]
DOT = ('digraph g { e1 [style=invis]; e2 [style=invis]; e3 [style=invis]; e4 [style=invis]; e1 -> a [particle="g"]; '
       'e2 -> b [particle="g"]; a -> b [particle="t"]; b -> c [particle="t"]; c -> d [particle="t"]; d -> a [particle="t"]; '
       'c -> e3 [particle="H"]; d -> e4 [particle="g"]; }')
heap = lambda: pyodide_js._module.HEAP8.length / 2**20

async def install():
    began, before = time.perf_counter(), heap()
    try:
        # as the page installs it: without the widgets its metadata asks for
        await micropip.install(SETTINGS["install"], deps=False)
    except Exception as error:
        print("HEPKIT NOT FETCHED: " + " ".join(f"{type(error).__name__}: {error}".split())[:300], flush=True)
        return False
    print(f"HEPKit installed in {time.perf_counter() - began:.1f} s, heap {before:.0f} -> {heap():.0f} MiB", flush=True)
    return True

def box():
    from symbolica.community import hepkit
    model = hepkit.Model.standard_model()
    return hepkit.FeynmanDiagram.from_dot(model, DOT).render(style=hepkit.DiagramStyle(show_particle=True)).snapshot().to_svg()

def electroweak(calc):
    began = time.perf_counter()
    out = calc.evaluate(s=CASE["s"], t=CASE["t"], terms=CASE["terms"], process=CASE["process"])
    got = {term: [float(v) for v in out[term]] for term in CASE["terms"]}
    wrong = {term: (got[term], CASE["values"][term]) for term in CASE["terms"] if got[term] != CASE["values"][term]}
    assert not wrong, f"pp_hj's electroweak values next to HEPKit differ from the native reference: {wrong}"
    print(f"electroweak, {len(CASE['s'])} points, {len(CASE['terms'])} terms bit for bit as natively, next to HEPKit: "
          f"{time.perf_counter() - began:.1f} s, heap {heap():.0f} MiB", flush=True)

def graphs(catalogue):
    began = time.perf_counter()
    drawn = catalogue.draw_graphs()
    took = time.perf_counter() - began
    page = catalogue._repr_html_()
    assert drawn == 15 and page.count("<svg") == 15 and "graphs by HEPKit" in page, (drawn, page.count("<svg"))
    sizes = {}
    for amplitude in catalogue:
        svg = amplitude.graph()
        sizes[amplitude.name] = len(svg)
        assert svg.startswith("<svg") and svg.endswith("</svg>") and len(svg) < 40_000, amplitude.name
        assert "<script" not in svg and "@font-face" not in svg and "data-linnet-kind" not in svg and "<a " not in svg, amplitude.name
        if amplitude.dot is not None:
            # HEPKit's drawing: the loop in the colour of its quark or boson, the labels as MathML (no typst here)
            assert f'stroke="{amplitude.colour}"' in svg and "<mtext>H</mtext>" in svg and "linnet-math-label" in svg, amplitude.name
    print(f"15 graphs, 12 of them drawn by HEPKit in {took:.2f} s; {sum(sizes.values())} bytes in all, the largest "
          f"{max(sizes.values())}; the table {len(page)} bytes", flush=True)

if SETTINGS["order"] == "pp_hj first":
    import pp_hj
    calc = pp_hj.Calculator()
    catalogue = pp_hj.amplitudes()
    ggh = {piece: float(calc.ggh(piece)) for piece in ("heft_born", "heft_virtual")}
    # the wheel alone: no graphs, and a table that was shown without them
    assert pp_hj.licence_status()["licensed"] and catalogue.draw_graphs() == 0 and "<svg" not in catalogue._repr_html_()
    if await install():
        import symbolica
        # the answer of the display is kept until someone asks again
        assert "<svg" not in catalogue._repr_html_()
        graphs(catalogue)
        electroweak(calc)
        assert {piece: float(calc.ggh(piece)) for piece in ggh} == ggh
        print("HEPKIT DREW (" + ", ".join(SETTINGS["install"]) + ", " + str(symbolica.get_version()) + ")", flush=True)
elif await install():
    import symbolica
    from symbolica import E
    assert symbolica.is_licensed() and str(E("(x+1)^2").expand()) == "1+2*x+x^2"
    first = box()
    import pp_hj
    calc = pp_hj.Calculator()
    electroweak(calc)
    graphs(pp_hj.amplitudes())
    # HEPKit draws what it drew before pp_hj's module was loaded, and its Symbolica still computes
    assert box() == first and str(E("(x+1)^2").expand()) == "1+2*x+x^2"
    print("HEPKIT DREW (" + ", ".join(SETTINGS["install"]) + ", " + str(symbolica.get_version()) + ")", flush=True)
"""


def hepkit_requirements() -> list:
    """The packages the browser page installs for its graphs: the one place that names them."""
    script = pathlib.Path(__file__).resolve().parents[4] / "scripts" / "wasm" / "export_notebook.py"
    if not script.is_file():
        pytest.skip(f"{script} is not here: it names the release of HEPKit")
    return list(ast.literal_eval(re.search(r"^GRAPHS = (\(.*\))$", script.read_text(), re.MULTILINE).group(1)))


@needs_harness
@pytest.mark.parametrize("order", ["pp_hj first", "HEPKit first"])
def test_hepkit_draws_the_feynman_graphs_next_to_pp_hj(order):
    case = next(case for case in REFERENCE["cases"] if case["name"] == "electroweak, g g > H g")
    assert set(case["exact"]) == set(case["terms"])
    settings = {"order": order, "install": hepkit_requirements(), "case": {k: case[k] for k in ("s", "t", "terms", "process", "values")}}
    began = time.perf_counter()
    result = harness.isolated(_HEPKIT.replace("__SETTINGS__", repr(json.dumps(settings))), 900.0)
    result = result.to_py() if hasattr(result, "to_py") else result
    output = str(result["output"])
    for line in output.splitlines():
        print("  | " + line)
    print(f"  a Pyodide of its own: {time.perf_counter() - began:.1f} s")
    assert not result["timed_out"] and result["status"] == 0, f"exit code {result['status']}"
    if "HEPKIT NOT FETCHED" in output:
        pytest.skip("HEPKit's wheels could not be fetched from PyPI: " + output.split("HEPKIT NOT FETCHED: ", 1)[1].splitlines()[0])
    assert "HEPKIT DREW" in output


@needs_harness
def test_a_display_that_evaluates_with_another_calculator_gets_its_value():
    # the first two-loop evaluation of the process compiles the coefficients (about 40 s)
    run_isolated(_TWO_CALCULATORS, 600.0)


@needs_harness
def test_set_up_starts_at_the_first_call_that_needs_it_and_once_per_visit():
    # a Pyodide of its own is a page that has just been opened: nothing is built yet
    probe = pathlib.Path(__file__).resolve().parent.parent / "first_call_probe.py"
    run_isolated(probe.read_text(), 600.0)


# A page that keeps the evaluator cache directory in the storage of the browser says so, and
# the sentence of a compilation then says for how long its result lasts there. (pp_hj words the
# sentence only: keeping the directory is the page's work.)
_A_PAGE_THAT_KEEPS_ITS_EVALUATORS = """
import os
import pp_hj

NODE = (998001.0, -282783.94857142857)
calc = pp_hj.Calculator(qcd=pp_hj.QcdOptions(nf=4))
seen = pp_hj.progress.Recorder()
calc.evaluate(s=NODE[0], t=NODE[1], terms="2Re(ytqcd top*)", process="q g > h q", progress=seen)
os.environ["PP_HJ_EVALUATOR_CACHE_KEPT"] = "1"
calc.evaluate(s=NODE[0], t=NODE[1], terms="2Re(ytqcd top*)", process="q q~ > h g", progress=seen)
sentences = [state["detail"] for state in seen.states if state["stage"] == "setup"]
print(sentences, flush=True)
assert any(s.startswith("compiling the two-loop coefficient functions of q g > H q for their first use, once per visit of the page") for s in sentences), sentences
assert any(s.startswith("compiling the two-loop coefficient functions of q q~ > H g for their first use, once in this browser") for s in sentences), sentences
log = [(stage["subject"], stage["kept"], stage["once"]) for stage in pp_hj.progress.setup_log()]
assert log == [("q g > H q", "process", "once per visit of the page"), ("q q~ > H g", "machine", "once in this browser")], log
"""


@needs_harness
def test_a_page_that_keeps_its_evaluators_says_once_in_this_browser():
    run_isolated(_A_PAGE_THAT_KEEPS_ITS_EVALUATORS, 300.0)


@needs_harness
def test_a_display_may_evaluate_with_another_calculator_at_every_stage():
    run_isolated(_EVERY_STAGE, 900.0)


def test_the_wall_clock_cap_holds_when_the_display_is_slow():
    # One Taylor chart from a node at one loop: well below the cap. The display of that chart
    # takes three times the cap: no timer thread stops the chart here, so the transport would
    # come back complete, after its cap, and must not be accepted.
    cap = 0.1
    calc = pp_hj.Calculator(qcd=pp_hj.QcdOptions(output="orders:1,0"), qcd_transport_seconds=cap)
    slept, waited = [], []

    def busy(seconds):
        end = time.perf_counter() + seconds
        while time.perf_counter() < end:
            pass

    def slow(state):
        if (state["stage"] == "setup" and "transport kernel" in state["detail"]) or (not waited and state["charts"] == 0 and not state["finished"]):
            # A display is called at most every 0.1 s: staying longer in the first state of
            # the call, before its transport, makes sure that the display is called again when
            # the first chart is announced. The same in the announcement of the kernel, where
            # this call is the first of the page to need it: its construction is not part of
            # a transport's cap.
            waited.append(state["stage"])
            busy(0.15)
        elif not state["finished"] and state["charts"] >= 1 and state["transports_done"] < state["transports_planned"] and not slept:
            slept.append(state["charts"])
            busy(3 * cap)

    with pytest.raises(pp_hj.BudgetError, match="wall-clock cap of 0.1 s") as raised:
        calc.evaluate(s=[998003.0], t=[-282785.0], terms=["|top|^2"], progress=slow)
    print(f"  the display took {3 * cap:.1f} s when chart {slept} of a transport was announced: {str(raised.value)[:260]}")
    assert slept == [1], slept
    # the same kind of point is served within the cap when the display does not hold it up
    assert calc.evaluate(s=[998005.0], t=[-282787.0], terms=["|top|^2"], detailed=True)["failures"] == [None]


def test_the_wheel_carries_symbolicas_licence():
    # the module holds Symbolica, compiled: its licence asks every copy to come with its text
    from importlib import metadata

    distribution = metadata.distribution("pp_hj")
    files = {str(file): file for file in distribution.files}
    licences = {name.split(".dist-info/licenses/")[1]: file for name, file in files.items() if ".dist-info/licenses/" in name}
    assert set(licences) == {"LICENSE", "symbolica/License.md"}, sorted(licences)
    text = licences["symbolica/License.md"].read_text()
    assert text.startswith("# Symbolica Source-Available License") and "https://symbolica.io/license/" in text
    assert len(text) > 10000, len(text)
    assert "BSD Zero Clause" in licences["LICENSE"].read_text() or "0BSD" in licences["LICENSE"].read_text()
    assert set(distribution.metadata.get_all("License-File")) == {"LICENSE", "symbolica/License.md"}
    # the wheel as a whole is not under pp_hj's licence alone
    assert distribution.metadata.get("License-Expression") == "0BSD AND LicenseRef-Symbolica-Source-Available-1.0"
    # the description that travels with the wheel names Symbolica's licence
    description = distribution.metadata.get_payload() or distribution.metadata.get("Description", "")
    assert "symbolica has its own licence" in " ".join(description.lower().split())
    assert "https://symbolica.io/license/" in description


def test_set_precision_target_from_a_display_is_refused_not_awaited():
    calc = pp_hj.Calculator()
    errors = []

    def display(state):
        if not state["finished"] and not errors:
            try:
                calc.set_precision_target(1e-6)
            except pp_hj.UnsupportedError as error:
                errors.append(str(error))

    calc.evaluate(s=[1.0e6], t=[-3.0e5], terms="|top|^2", progress=display)
    assert len(errors) == 1 and "one thread" in errors[0], errors
    calc.set_precision_target(1e-6)
    assert calc.precision_target == 1e-6


@needs_harness
def test_an_interrupt_stops_an_electroweak_batch():
    calc = pp_hj.Calculator()
    n = 40
    s = np.array([(400.0 + 7.0 * i) ** 2 for i in range(n)])
    t = np.array([-(0.25 + 0.004 * i) * (s[i] - MH2) for i in range(n)])
    first = calc.evaluate(s=s[:1], t=t[:1], terms="2Re(W HEFT*)")["2Re(W HEFT*)"][0]  # the engine is built
    log = pp_hj.progress.Recorder()
    delay = 3.0
    harness.interrupt_after(delay * 1000.0)
    began = time.perf_counter()
    with pytest.raises(KeyboardInterrupt):
        calc.evaluate(s=s, t=t, terms="2Re(W HEFT*)", progress=log)
    latency = time.perf_counter() - began - delay
    harness.record("interrupt latency, electroweak batch [s]", latency)
    print(f"  KeyboardInterrupt {latency:.2f} s after the interrupt was written; {log.last['points_done']} of {n} points done")
    assert -0.2 < latency < 15.0
    assert log.last["status"] == "cancelled" and log.last["cancelled"] and log.last["points_done"] < n
    # usable afterwards, with the same number
    assert calc.evaluate(s=s[:1], t=t[:1], terms="2Re(W HEFT*)")["2Re(W HEFT*)"][0] == first


@slow
@needs_harness
def test_an_interrupt_stops_a_qcd_transport():
    calc = calculator({"nf": 4})
    node = calc.evaluate(s=[NODE[0]], t=[NODE[1]], terms="2Re(ytqcd top*)")["2Re(ytqcd top*)"][0]
    # the transport kernels are built by the first off-node point of the run (or here)
    calc.evaluate(s=[OFF_NODE[0]], t=[OFF_NODE[1]], terms="2Re(ytqcd top*)")
    log = pp_hj.progress.Recorder()
    delay = 4.0
    harness.interrupt_after(delay * 1000.0)
    began = time.perf_counter()
    with pytest.raises(KeyboardInterrupt):
        calc.evaluate(s=[OTHER_OFF_NODE[0]], t=[OTHER_OFF_NODE[1]], terms="2Re(ytqcd top*)", progress=log)
    latency = time.perf_counter() - began - delay
    harness.record("interrupt latency, two-loop QCD transport [s]", latency)
    print(f"  KeyboardInterrupt {latency:.2f} s after the interrupt was written; {log.last['charts']} charts built")
    assert -0.2 < latency < 30.0
    assert log.last["status"] == "cancelled" and log.last["charts"] >= 1
    assert log.last["transports_done"] < log.last["transports_planned"]
    assert calc.evaluate(s=[NODE[0]], t=[NODE[1]], terms="2Re(ytqcd top*)")["2Re(ytqcd top*)"][0] == node


# The owner of a page changes the points of its node cell to points off the nodes and runs the
# cell several times: each run makes a new calculator. In a Pyodide of its own (a page that has
# just been opened): the first calculator builds the two-loop kernel, under a wall-clock cap of
# its transports that is shorter than the construction; the calculators made afterwards build
# none.
_ONE_KERNEL_PER_VISIT = """
import time
import pp_hj

MH2 = 125.0**2
TERM = "2Re(ytqcd top*)"
CAP = 30.0

def point(root):
    # next to the shipped node at 999 GeV (z = 403/1400)
    s = root * root
    return dict(s=[s], t=[-(403 / 1400) * (s - MH2)], terms=TERM, detailed=True)

kernels = lambda stages: [(stage["loops"], stage["once"]) for stage in stages if stage["kind"] == "transport kernel"]
assert pp_hj.progress.setup_log() == []
# the first calculator, with a cap of its transports: the kernel is built first and is not part of the cap
seen = pp_hj.progress.Recorder()
began = time.perf_counter()
first = pp_hj.Calculator(qcd=pp_hj.QcdOptions(nf=4), qcd_transport_seconds=CAP).evaluate(**point(990.0), progress=seen)
took = time.perf_counter() - began
assert first["failures"] == [None], first["failures"]
once = "once per visit of the page"
assert kernels(first.setup) == [(1, once), (2, once)], first.setup
(kernel,) = [stage for stage in first.setup if (stage["kind"], stage["loops"]) == ("transport kernel", 2)]
print(f"the first calculator: {took:.1f} s; {kernel['text']}; a cap of {CAP:.0f} s on each of its transports", flush=True)
assert kernel["what"] == "built the two-loop transport kernel on 1 thread" and kernel["kept"] == "process", kernel
announced = [state["detail"] for state in seen.states if state["stage"] == "setup" and "two-loop transport kernel" in state["detail"]]
assert announced and announced[0].startswith("building the two-loop transport kernel on 1 thread, once per visit of the page ("), announced
assert "in our measurements" in announced[0] and "calculator" not in announced[0], announced
log = pp_hj.progress.setup_log()
# a new calculator at another point, as the next run of the cell: no kernel, no set-up at all
seen = pp_hj.progress.Recorder()
began = time.perf_counter()
second = pp_hj.Calculator(qcd=pp_hj.QcdOptions(nf=4)).evaluate(**point(995.0), progress=seen)
again = time.perf_counter() - began
print(f"a new calculator at another point: {again:.1f} s; set-up: {second.setup}", flush=True)
assert second["failures"] == [None] and second.setup == [], second.setup
assert not [state for state in seen.states if state["stage"] == "setup"], [state["detail"] for state in seen.states if state["stage"] == "setup"]
assert again < kernel["seconds"], (again, kernel["seconds"])
# a third one at the first point: the bits of the calculator that built the kernel
third = pp_hj.Calculator(qcd=pp_hj.QcdOptions(nf=4)).evaluate(**point(990.0))
assert third.setup == [] and third["values"][TERM][0] == first["values"][TERM][0], (third.setup, third["values"], first["values"])
# (an error estimate is a sum of binary64 numbers whose order is not fixed: to its last bits)
assert abs(third["errors"][TERM][0] / first["errors"][TERM][0] - 1.0) < 1e-12, (third["errors"], first["errors"])
assert pp_hj.progress.setup_log() == log
print(f"the log of the page has each kernel once: {[stage['text'] for stage in log if stage['kind'] == 'transport kernel']}", flush=True)
"""


@slow
@needs_harness
def test_the_transport_kernels_are_built_once_per_visit():
    # the two-loop kernel (60 to 90 s), the two-loop coefficient functions of g g > H g (30 to
    # 50 s) and four short transports
    run_isolated(_ONE_KERNEL_PER_VISIT, 1200.0)


@slow
def test_the_wall_clock_cap_of_a_qcd_transport_is_honoured():
    cap = 12.0
    two_loop_kernels = lambda: [stage for stage in pp_hj.progress.setup_log() if (stage["kind"], stage["loops"]) == ("transport kernel", 2)]  # noqa: E731
    # the kernel is the page's: an earlier test has built it, or this call does
    had = bool(two_loop_kernels())
    calc = pp_hj.Calculator(qcd=pp_hj.QcdOptions(nf=4), qcd_transport_seconds=cap)
    log = pp_hj.progress.Recorder()
    began = time.perf_counter()
    with pytest.raises(pp_hj.BudgetError, match="wall-clock cap of 12 s") as raised:
        calc.evaluate(s=[OFF_NODE[0]], t=[OFF_NODE[1]], terms="2Re(ytqcd top*)", progress=log)
    total = time.perf_counter() - began
    message = str(raised.value)
    print(f"  BudgetError after {total:.1f} s ({'the kernels were there' if had else 'the kernels were built first'}): {message}")
    assert "qcd_transport_seconds" in message and isinstance(raised.value, pp_hj.TransportError)
    # The cap counts from the start of the two-loop transport: the construction of the
    # kernel, which comes first where the page has none yet, is not included. The display is
    # told of the construction when it starts (a set-up state), and the next state it gets is
    # the first chart of the transport, a few seconds into it (the transport prepares its
    # path first; 3 to 4 s here). The cap is checked before every chart: from its first chart
    # on the transport runs no longer than the cap and a few charts, and not for a small part
    # of it only.
    states = log.states
    building = [i for i, state in enumerate(states) if state["stage"] == "setup" and "two-loop transport kernel" in state["detail"]]
    assert bool(building) != had, [(state["stage"], state["detail"]) for state in states][:20]
    after = 0
    if building:
        assert "once per visit of the page" in states[building[-1]]["detail"], states[building[-1]]["detail"]
        # the display is called again when the kernel is built (the stage is over), then with the first chart
        after = building[-1] + 1
        built = states[after]
        assert built["stage"] != "setup" and [stage["kind"] for stage in built["setup_done"]][-1:] == ["transport kernel"], built
    first = next(state for state in states[after:] if state["charts"] >= 1)
    assert first["stage"] != "setup", first
    transported = states[-1]["elapsed"] - first["elapsed"]
    (kernel,) = two_loop_kernels()
    construction = kernel["seconds"]
    print(f"  the two-loop kernel was built in {construction:.1f} s, once for the page; the transport ran {transported:.1f} s under a cap of {cap} s")
    if harness is not None:
        harness.record("two-loop transport kernel built in [s]", construction)
        harness.record("QCD transport with a 12 s cap ran for [s]", transported)
    assert 0.25 * cap < transported < cap + 10.0, transported
    assert "Taylor chart" in message and "after 0 Taylor charts" not in message, message
    # per point with detailed=True, and the calculator stays usable
    detailed = calc.evaluate(s=[NODE[0], OTHER_OFF_NODE[0]], t=[NODE[1], OTHER_OFF_NODE[1]], terms="2Re(ytqcd top*)", detailed=True)
    assert detailed["failures"][0] is None and "budget" in detailed["failures"][1]
    # the chart budget is deterministic and the same error class
    charted = pp_hj.Calculator(qcd=pp_hj.QcdOptions(nf=4), qcd_transport_charts=2)
    with pytest.raises(pp_hj.BudgetError, match="2 Taylor charts"):
        charted.evaluate(s=[OFF_NODE[0]], t=[OFF_NODE[1]], terms="2Re(ytqcd top*)")


def test_banks_are_written_and_read_in_the_memory_file_system(tmp_path):
    calc = pp_hj.Calculator()
    calc.evaluate(s=[1.0e6], t=[-3.0e5], terms="2Re(W HEFT*)")
    path = tmp_path / "planar.pphj"
    saved = calc.save_bank("planar", path)
    assert saved["records"] >= 1177 and path.stat().st_size > 1_000_000
    # no file locks here: the read goes on without one and says so
    report = pp_hj.verify_bank(path)
    assert report["live_records"] == saved["records"] and report["unlocked"]
