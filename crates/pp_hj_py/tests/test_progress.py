"""Live progress, clean interruption and the rich displays of the results.

* Ctrl-C (SIGINT) during a long batch, in a child process: ``KeyboardInterrupt`` is raised
  within a bound, the calculator stays usable, the next call returns what an uninterrupted
  calculator returns, and no thread is left behind.
* An exception from the progress callable stops the call the same way.
* The progress states only grow and reach their totals.
* The result objects are the dicts the calls always returned, with an HTML display.

The QCD cases use the shipped subset of the QCD banks of the source tree (or
``$PP_HJ_CACHE_DIR/qcd``); the transports need a Symbolica licence to run in parallel.
"""

import html
import io
import json
import pickle

import numpy as np
import pytest

import pp_hj
from conftest import run_python, unlicensed_environment

MH2 = 125.0**2
licensed = pytest.mark.skipif(
    not pp_hj.licence_status()["licensed"], reason="the worker-thread path needs a Symbolica licence"
)


def invariants(points):
    s = np.array([r * r for r, _ in points])
    t = np.array([-z * (r * r - MH2) for r, z in points])
    return s, t


NEAR = [(1000.6, 0.3012), (1003.4, 0.296)]
FAR = [(1180.0, 0.36), (1240.0, 0.39), (1310.0, 0.33), (1370.0, 0.41), (1430.0, 0.37), (1490.0, 0.34)]


@pytest.fixture(scope="module")
def qcd():
    return pp_hj.Calculator(threads=4)


def monotone(states):
    keys = ["points_done", "points_total", "transports_done", "transports_planned", "charts"]
    for a, b in zip(states, states[1:]):
        for key in keys:
            assert a[key] <= b[key], (key, a, b)
        assert a["elapsed"] <= b["elapsed"]


@licensed
def test_progress_states_grow_and_reach_their_totals(qcd):
    log = pp_hj.progress.Recorder()
    s, t = invariants(NEAR)
    out = qcd.evaluate(s=s, t=t, terms="2Re(ytqcd top*)", detailed=True, progress=log)
    assert out.all_met
    states = log.states
    assert len(states) >= 1
    monotone(states)
    last = states[-1]
    assert last["finished"] and last["status"] == "done" and not last["cancelled"]
    assert last["transports_planned"] > 0 and last["transports_done"] == last["transports_planned"]
    assert last["points_total"] > 0 and last["points_done"] == last["points_total"]
    assert last["fraction"] == 1.0 and last["charts"] > 0
    assert "2Re(ytqcd top*)" in last["title"]
    # a repeat is served from the caches
    again = pp_hj.progress.Recorder()
    qcd.evaluate(s=s, t=t, terms="2Re(ytqcd top*)", progress=again)
    assert again.last["transports_planned"] == 0 and again.last["status"] == "done"


@licensed
def test_an_exception_from_the_progress_callable_stops_the_call(qcd):
    class Stop(Exception):
        pass

    calls = []

    def impatient(state):
        calls.append(dict(state))
        if not state["finished"] and state["charts"] >= 1:
            raise Stop("enough")

    s, t = invariants(FAR[2:4])
    with pytest.raises(Stop):
        qcd.evaluate(s=s, t=t, terms="2Re(ytqcd top*)", progress=impatient)
    assert calls[-1]["finished"] and calls[-1]["status"] == "cancelled"
    # usable afterwards
    near = qcd.evaluate(s=[NEAR[0][0] ** 2], t=[-NEAR[0][1] * (NEAR[0][0] ** 2 - MH2)], terms="|top|^2")
    assert near["|top|^2"][0] > 0


INTERRUPTED = r"""
import json, os, signal, threading, time
import numpy as np
import pp_hj
MH2 = 125.0**2
FAR = %r
NEAR = %r
def inv(points):
    return (np.array([r * r for r, _ in points]), np.array([-z * (r * r - MH2) for r, z in points]))
calc = pp_hj.Calculator(threads=4)
s, t = inv(NEAR[:1])
calc.evaluate(s=s, t=t, terms="2Re(ytqcd top*)")          # the kernels built: transports follow
s, t = inv(FAR)
log = pp_hj.progress.Recorder()
sent = {}
def interrupt():
    while not log.states or log.states[-1]["charts"] < 2 or log.states[-1]["elapsed"] < 1.0:
        time.sleep(0.01)
    sent["at"] = time.monotonic()
    os.kill(os.getpid(), signal.SIGINT)
threading.Thread(target=interrupt, daemon=True).start()
result = {}
try:
    calc.evaluate(s=s, t=t, terms="2Re(ytqcd top*)", progress=log)
    result["interrupted"] = False
except KeyboardInterrupt:
    result["interrupted"] = True
    result["latency"] = time.monotonic() - sent["at"]
result["last"] = log.last
s2, t2 = inv(FAR[:2])
again = calc.evaluate(s=s2, t=t2, terms="2Re(ytqcd top*)", detailed=True)
fresh = pp_hj.Calculator(threads=4).evaluate(s=s2, t=t2, terms="2Re(ytqcd top*)", detailed=True)
result["identical"] = bool(
    np.array_equal(again["values"]["2Re(ytqcd top*)"], fresh["values"]["2Re(ytqcd top*)"])
    and np.array_equal(again["errors"]["2Re(ytqcd top*)"], fresh["errors"]["2Re(ytqcd top*)"])
)
result["threads"] = sorted(th.name for th in threading.enumerate() if th.is_alive() and not th.daemon)
print("RESULT " + json.dumps(result))
"""


def child(code, env=None):
    import os

    environment = dict(os.environ) if env is None else env
    done = run_python(code, environment)
    assert done.returncode == 0, done.stderr[-3000:]
    line = [l for l in done.stdout.splitlines() if l.startswith("RESULT ")][-1]
    return json.loads(line[len("RESULT ") :])


@pytest.mark.native("a child process, a thread and SIGINT (the interrupt of the browser build: tests/wasm)")
@licensed
def test_ctrl_c_stops_a_batch_cleanly_in_a_child_process(tmp_path):
    import os

    # the shipped nodes only: from an installed grid the batch's transports can all finish
    # before the interrupt, which waits for the first second of the batch
    environment = dict(os.environ, PP_HJ_CACHE_DIR="", XDG_DATA_HOME=str(tmp_path))
    result = child(INTERRUPTED % (FAR, NEAR), environment)
    assert result["interrupted"], result
    assert result["latency"] < 5.0, result
    last = result["last"]
    assert last["status"] == "cancelled" and last["cancelled"], last
    assert last["transports_done"] < last["transports_planned"], last
    assert result["identical"], result
    assert result["threads"] == ["MainThread"], result


UNLICENSED = r"""
import json, os, signal, threading, time
import numpy as np
import pp_hj
assert not pp_hj.licence_status()["licensed"]
calc = pp_hj.Calculator()
n = 60
s = np.array([(400.0 + 7.0 * i) ** 2 for i in range(n)])
t = np.array([-(0.25 + 0.004 * i) * (s[i] - 125.0**2) for i in range(n)])
calc.evaluate(s=s[:1], t=t[:1], terms="ew_heft")            # the electroweak engine built
log = pp_hj.progress.Recorder()
sent = {}
def interrupt():
    time.sleep(2.0)
    sent["at"] = time.monotonic()
    os.kill(os.getpid(), signal.SIGINT)
threading.Thread(target=interrupt, daemon=True).start()
result = {}
try:
    calc.evaluate(s=s, t=t, terms="ew_heft", progress=log)
    result["interrupted"] = False
except KeyboardInterrupt:
    result["interrupted"] = True
    result["latency"] = time.monotonic() - sent["at"]
result["states"] = len(log.states)
result["last"] = log.last
result["again"] = float(calc.evaluate(s=s[:1], t=t[:1], terms="ew_heft")["ew_heft"][0])
print("RESULT " + json.dumps(result))
"""


@pytest.mark.native("a child process without a Symbolica licence")
def test_without_a_licence_the_checks_of_the_work_poll_python():
    result = child(UNLICENSED, unlicensed_environment())
    assert result["interrupted"], result
    assert result["latency"] < 5.0, result
    assert result["states"] >= 2, result
    assert result["last"]["status"] == "cancelled", result
    assert result["again"] != 0.0


def test_progress_arguments_are_checked(default):
    with pytest.raises(ValueError):
        default.evaluate(s=[1e6], t=[-3e5], terms="|top|^2", progress="yes")
    with pytest.raises(ValueError):
        pp_hj.Calculator(progress=1)
    quiet = default.evaluate(s=[1e6], t=[-3e5], terms="|top|^2", progress=False)
    assert quiet["|top|^2"][0] > 0
    log = pp_hj.progress.Recorder()
    calc = pp_hj.Calculator(progress=log)
    calc.evaluate(s=[1e6], t=[-3e5], terms="|top|^2")
    assert log.last["status"] == "done"
    seen = len(log.states)
    # a call's own progress= overrides the calculator's
    other = pp_hj.progress.Recorder()
    calc.evaluate(s=[1e6], t=[-3e5], terms="|top|^2", progress=other)
    assert other.last is not None and other.last["status"] == "done" and len(log.states) == seen


def test_terminal_display(monkeypatch):
    monkeypatch.setenv("COLUMNS", "240")  # a wide terminal: the line is not cut
    stream = io.StringIO()
    display = pp_hj.progress.TerminalDisplay("test", stream=stream, delay=0.0)
    base = dict(title="test", stage="transports", detail="", points_done=0, points_total=4, transports_done=1,
                transports_planned=2, charts=3, cancelled=False, elapsed=1.5, fraction=0.2, finished=False,
                status="running")
    display(base)
    display({**base, "status": "done", "finished": True, "stage": "finished", "points_done": 4,
             "transports_done": 2, "fraction": 1.0, "elapsed": 2.0})
    text = stream.getvalue()
    assert "transports 1/2 (3 charts)" in text and "Ctrl-C" in text
    assert text.endswith("\n") and "✓ test" in text
    assert pp_hj.progress.describe({**base, "stage": "setup", "detail": "building"}).startswith("building")


def test_results_are_dicts_with_displays(default):
    s, t = np.array([1.0e6, 4.0e5]), np.array([-2.95745822106593405e5, -1.0e5])
    values = default.evaluate(s=s, t=t, terms=["|HEFT|^2", "|top|^2"])
    assert isinstance(values, dict) and isinstance(values, pp_hj.Values)
    assert set(values) == {"|HEFT|^2", "|top|^2"}
    assert values.process == "g g > H g" and np.allclose(values.s, s) and np.allclose(values.sqrt_s, np.sqrt(s))
    shown = values._repr_html_()
    assert "pp_hj" in shown and "|HEFT|^2" in shown and "<table" in shown
    assert values._mime_()[0] == "text/html"
    assert "|top|^2" in values.to_text()
    detailed = default.evaluate(s=s, t=t, terms=["|HEFT|^2", "2Re(top HEFT*)"], detailed=True)
    assert isinstance(detailed, pp_hj.Evaluation) and detailed.all_met
    assert set(detailed) >= {"values", "errors", "relative_errors", "met", "point_met", "failures", "inputs"}
    assert "met" in detailed._repr_html_() and "±" in detailed._repr_html_()
    copy = pickle.loads(pickle.dumps(detailed))
    assert copy.meta["process"] == detailed.meta["process"] and np.array_equal(
        copy["values"]["|HEFT|^2"], detailed["values"]["|HEFT|^2"]
    )
    ff = default.form_factors("top", s=s, t=t)
    assert isinstance(ff, pp_hj.FormFactors) and ff["values"].shape == (2, 4)
    assert "F<sub>1</sub>" in ff._repr_html_()
    qff = default.qcd_form_factors("bottom", s=s, t=t, process="d g > h d", eps_order=1)
    assert qff["values"].shape == (2, 2) and "ε<sup>1</sup>" in qff._repr_html_()
    inputs = default.inputs()
    assert isinstance(inputs, pp_hj.Inputs) and inputs["MH"] == 125.0 and "QCD options" in inputs._repr_html_()
    names = pp_hj.amplitudes()
    assert names.names()[:3] == ["heft", "top", "bottom"] and "ytqcd" in names.names()
    assert names["w"].processes == ("g g > h g",)
    assert "named amplitudes" in names._repr_html_()
    grouped = pp_hj.Results([values, qff])
    page = grouped._repr_html_()
    assert html.escape(qff.process) in page and html.escape(values.process) in page
    # a point that fails is named in the display: t = u exactly, refused by the two-loop pieces
    s2, t2 = [998001.0, 1.0e6], [-282783.94857142857, -(1.0e6 - MH2) / 2]
    bad = default.evaluate(s=s2, t=t2, terms="2Re(ytqcd top*)", detailed=True)
    assert bad["failures"][0] is None and "t = u" in bad["failures"][1]
    assert "failed" in bad._repr_html_() and not bad.all_met


def test_qcd_pole_check_and_laurent_at_grid_nodes(default):
    # two nodes of the shipped subset
    s, t = [998001.0], [-282783.94857142857]
    check = default.qcd_pole_check("ytqcd", s=s, t=t)
    assert isinstance(check, pp_hj.PoleCheck) and check["relative"].shape == (1, 2)
    assert np.all(check["relative"] < 1e-10) and bool(check.cancel[0])
    series = pp_hj.laurent(default, "ytqcd", s=s, t=t)
    assert isinstance(series, pp_hj.LaurentSeries) and sorted(series["orders"]) == [-2, -1, 0]
    assert "Laurent series" in series._repr_html_() and "poles cancel" in series._repr_html_()
    with pytest.raises(ValueError):
        default.qcd_pole_check("top", s=s, t=t)
