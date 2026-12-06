"""Live progress, clean interruption and the rich displays of the results.

* Ctrl-C (SIGINT) during a long batch, in a child process: ``KeyboardInterrupt`` is raised
  within a bound, the calculator stays usable, the next call returns what an uninterrupted
  calculator returns, and no thread is left behind.
* An exception from the progress callable stops the call the same way.
* The progress states only grow and reach their totals.
* The set-up stages: the displays word them (what is built, that it is built once, what it
  took), and in a fresh process nothing is built before the first call that needs it, and
  nothing twice (``first_call_probe.py``, run in child processes).
* The transport kernels and the general route's differential equations are built once per
  process: a calculator made later builds none, and returns the same bits.
* The result objects are the dicts the calls always returned, with an HTML display.

The QCD cases use the shipped subset of the QCD banks of the source tree (or
``$PP_HJ_CACHE_DIR/qcd``); the transports need a Symbolica licence to run in parallel.
"""

import html
import io
import json
import os
import pathlib
import pickle
import time

import numpy as np
import pytest

import pp_hj
from conftest import BROWSER, run_python, unlicensed_environment

MH2 = 125.0**2
# how often what the process keeps is built, in the words of a set-up stage
ONCE_PER_PROCESS = "once per visit of the page" if BROWSER else "once per process"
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


SETUP_STAGE = dict(
    kind="coefficients", loops=2, subject="g g > H g", what="compiled the two-loop coefficient functions of g g > H g",
    kept="machine", once="once on this machine", seconds=18.25,
    text="compiled the two-loop coefficient functions of g g > H g in 18.2 s (once on this machine)",
)


def test_the_displays_word_a_set_up_stage(monkeypatch):
    monkeypatch.setenv("COLUMNS", "400")  # a wide terminal: the line is not cut
    sentence = "compiling the two-loop coefficient functions of g g > H g for their first use, once on this machine (22 to 32 s in our measurements)"
    base = dict(title="test", stage="setup", detail=sentence, points_done=0, points_total=2, transports_done=0,
                transports_planned=0, charts=0, cancelled=False, elapsed=0.5, fraction=0.0, finished=False,
                status="running", setup_done=[])
    # while the stage runs: its sentence, as pp_hj announced it
    running = pp_hj.progress.describe(base)
    assert running.startswith(sentence), running
    # where a call works on the calling thread (the browser build; natively without a licence)
    # no state arrives while the stage runs, and the display says so in the words of its build
    one_thread = not pp_hj.build_info()["threads"]
    blocks = one_thread or not pp_hj.licence_status()["licensed"]
    assert running.endswith(pp_hj.progress.STANDS_STILL) == blocks, running
    assert pp_hj.progress.STANDS_STILL == ("the page cannot update until it is done" if one_thread else "this display stands still until it is done")
    # when it is over: that it is, and what it took
    later = {**base, "stage": "form factors", "detail": "ytqcd, g g > H g", "points_done": 1, "elapsed": 19.0,
             "fraction": 0.5, "setup_done": [SETUP_STAGE]}
    assert pp_hj.progress.describe(later).startswith("one-time set-up done in 18.2 s · points 1/2 · ytqcd, g g > H g")
    # a call without a set-up stage says nothing of one
    plain = {**later, "setup_done": []}
    assert "set-up" not in pp_hj.progress.describe(plain)
    stream = io.StringIO()
    display = pp_hj.progress.TerminalDisplay("test", stream=stream, delay=0.0)
    display(base)
    time.sleep(0.12)  # a terminal line is redrawn at most ten times a second
    display(later)
    display({**later, "status": "done", "finished": True, "stage": "finished", "points_done": 2, "fraction": 1.0, "elapsed": 20.0})
    # a terminal: the sentence on a line of its own, its usual line below, then that the
    # set-up is done
    lines = stream.getvalue().replace("\x1b[2K", "").split("\r")
    assert lines[1] == sentence + (" · " + pp_hj.progress.STANDS_STILL if blocks else "") + "\n", lines
    assert lines[2].startswith("pp_hj ") and "one-time set-up" in lines[2] and sentence not in lines[2], lines
    assert "one-time set-up done in 18.2 s" in lines[3], lines
    closing = lines[-1]
    assert closing.startswith("✓ test · 20.0 s · 2 point evaluations · of which one-time set-up: ") and closing.endswith(
        "compiled the two-loop coefficient functions of g g > H g in 18.2 s (once on this machine)\n"
    ), closing
    # the result of such a call says what part of its seconds was set-up, and names the stage
    values = pp_hj.Values({"|top|^2": np.array([1.0])}, s=np.array([1.0e6]), t=np.array([-3.0e5]), u=np.array([-6.8e5]),
                          mh=125.0, process="g g > H g", seconds=20.0, setup=[SETUP_STAGE])
    assert values.setup == [SETUP_STAGE]
    assert "20.00 s, of which 18.25 s one-time set-up" in values.to_text().splitlines()[0]
    shown = values._repr_html_()
    assert "of which 18.25 s one-time set-up" in shown and "One-time set-up of this call" in shown
    assert html.escape(SETUP_STAGE["text"]) in shown and "A later call does not repeat it" in shown
    assert pickle.loads(pickle.dumps(values)).setup == [SETUP_STAGE]
    quiet = pp_hj.Values({"|top|^2": np.array([1.0])}, s=np.array([1.0e6]), t=np.array([-3.0e5]), u=np.array([-6.8e5]),
                         mh=125.0, process="g g > H g", seconds=2.0)
    assert quiet.setup == [] and "set-up" not in quiet._repr_html_() + quiet.to_text()


@pytest.mark.parametrize("blocks", [False, True])
def test_a_terminal_writes_the_sentence_of_a_set_up_stage_whole_and_its_own_line_stays_short(monkeypatch, blocks):
    # A terminal of ordinary width: the sentence is longer than its line, which is cut there.
    # `blocks`: whether the call works on the calling thread (no licence, or the browser
    # build), where one state announces the stage and the next one comes when it is over; with
    # a licence the state of the stage arrives ten times a second.
    monkeypatch.setenv("COLUMNS", "80")
    monkeypatch.setattr(pp_hj.progress, "_on_calling_thread", lambda: blocks)
    sentence = "compiling the two-loop coefficient functions of g g > H g for their first use, once on this machine (22 to 32 s in our measurements)"
    kernel = "building the two-loop transport kernel on 8 threads, once per process (11 to 17 s in our measurements)"
    base = dict(title="test", stage="setup", detail=sentence, points_done=0, points_total=2, transports_done=0,
                transports_planned=1, charts=0, cancelled=False, elapsed=0.5, fraction=0.0, finished=False,
                status="running", setup_done=[])
    stream = io.StringIO()
    display = pp_hj.progress.TerminalDisplay("test", stream=stream)  # with its usual delay of 0.4 s
    display({**base, "stage": "idle", "detail": "", "elapsed": 0.0})
    assert stream.getvalue() == ""
    for k in range(4):
        display({**base, "elapsed": 0.5 + 4.0 * k})
        time.sleep(0.12)  # a terminal line is redrawn at most ten times a second
    over = {**base, "stage": "transports", "detail": "", "elapsed": 18.9, "setup_done": [SETUP_STAGE]}
    display(over)
    display({**over, "stage": "setup", "detail": kernel, "elapsed": 19.0})
    time.sleep(0.12)
    display({**over, "elapsed": 31.0, "transports_done": 1, "fraction": 0.5})
    written = stream.getvalue()
    # each sentence once, whole, on a line of its own that stays
    suffix = " · " + pp_hj.progress.STANDS_STILL if blocks else ""
    for text in (sentence, kernel):
        assert written.count(text) == 1 and "\r\x1b[2K" + text + suffix + "\n" in written, written
    # the redrawn lines fit the terminal and say what the sentence above them is about; with
    # states in between the seconds go on, without them none are shown
    drawn = [line for line in written.replace("\x1b[2K", "").split("\r") if line.startswith("pp_hj ")]
    assert len(drawn) == 7 and all(len(line) <= 79 for line in drawn), drawn
    seconds = ["", "", "", ""] if blocks else [" · 0.5 s", " · 4.5 s", " · 8.5 s", " · 12.5 s"]
    assert [line.split("  ")[-2] for line in drawn[:4]] == ["one-time set-up" + s for s in seconds], drawn
    assert all(line.endswith("  Ctrl-C stops") for line in drawn[:4]), drawn
    assert "one-time set-up done in 18.2 s" in drawn[4] and "one-time set-up" + ("" if blocks else " · 19.0 s") + "  Ctrl-C stops" in drawn[5], drawn
    assert "one-time set-up done in 18.2 s" in drawn[6] and kernel not in drawn[6], drawn


def test_the_log_of_set_up_stages_is_a_list_of_dicts():
    log = pp_hj.progress.setup_log()
    assert isinstance(log, list)
    for stage in log:
        assert set(stage) == set(SETUP_STAGE), stage
        assert stage["kind"] in ("coefficients", "electroweak engine", "transport kernel", "general route")
        assert stage["loops"] in (1, 2) and stage["seconds"] >= 0.0 and stage["text"].startswith(stage["what"])
    # each stage of the process is there once: nothing is built twice
    keys = [(stage["kind"], stage["loops"], stage["subject"]) for stage in log if stage["kept"] != "calculator"]
    assert len(keys) == len(set(keys)), log


def built(kind: str, loops: int, subject: str = "") -> list[dict]:
    """The stages of this kind in the log of the process."""
    return [stage for stage in pp_hj.progress.setup_log() if (stage["kind"], stage["loops"], stage["subject"]) == (kind, loops, subject)]


def test_the_general_route_announces_what_it_prepares():
    # the general route (for validation) needs two constructions, each made once per process,
    # by the first call that needs it: the kernel that carries the errors of the source, and
    # its differential equations at the mass of the loop; one loop next to a shipped node
    # takes a second. Another test of this process may have made either before.
    wanted = [key for key in (("transport kernel", 1, ""), ("general route", 1, "top mass")) if not built(*key)]
    calc = pp_hj.Calculator(qcd=pp_hj.QcdOptions(output="orders:1,0"), qcd_transport="general")
    before = len(pp_hj.progress.setup_log())
    out = calc.evaluate(s=[998003.0], t=[-282785.0], terms="|top|^2", detailed=True)
    assert out["failures"] == [None], out["failures"]
    stages = pp_hj.progress.setup_log()[before:]
    assert out.setup == stages, (out.setup, stages)
    assert [(stage["kind"], stage["loops"], stage["subject"]) for stage in stages if stage["kind"] != "coefficients"] == wanted, stages
    (route,) = built("general route", 1, "top mass")
    assert route["what"] == "prepared the one-loop differential equations for the general route at the top mass"
    assert (route["kept"], route["once"]) == ("process", ONCE_PER_PROCESS)
    assert len(built("transport kernel", 1)) == 1
    # the same calculator prepares nothing again for another point
    again = calc.evaluate(s=[998005.0], t=[-282787.0], terms="|top|^2", detailed=True)
    assert again["failures"] == [None] and again.setup == [], again.setup
    # nor does another calculator, which gets the same value
    other = pp_hj.Calculator(qcd=pp_hj.QcdOptions(output="orders:1,0"), qcd_transport="general", threads=2)
    same = other.evaluate(s=[998003.0], t=[-282785.0], terms="|top|^2", detailed=True)
    assert same["failures"] == [None] and same.setup == [], same.setup
    assert same["values"]["|top|^2"][0] == out["values"]["|top|^2"][0]


@pytest.mark.skipif(BROWSER and os.environ.get("PP_HJ_WASM_QUICK", "") not in ("", "0"), reason="PP_HJ_WASM_QUICK is set: the off-node QCD transports are left out")
def test_calculators_share_the_transport_kernels():
    # A two-loop point that is not a node (next to the shipped one at 999 GeV) is transported
    # with the two-loop kernel, which the first calculator of the process that needs it builds
    # (11 to 17 s on 8 threads, 42 to 54 s on one; 60 to 90 s in the browser build), or reads
    # from the evaluator cache where an earlier process built it. A calculator made afterwards
    # makes none: a notebook cell that makes its calculator at every run pays for the kernel
    # once.
    point = dict(s=[998003.0], t=[-282785.0], terms="2Re(ytqcd top*)", detailed=True)
    kernels = lambda stages: [stage for stage in stages if stage["kind"] == "transport kernel"]  # noqa: E731
    wanted = [loops for loops in (1, 2) if not built("transport kernel", loops)]
    threads = 8 if pp_hj.licence_status()["licensed"] else 1
    first = pp_hj.Calculator(qcd=pp_hj.QcdOptions(nf=4), threads=threads).evaluate(**point)
    assert first["failures"] == [None], first["failures"]
    # (another test of this process may have built them: then this calculator builds none either)
    assert [stage["loops"] for stage in kernels(first.setup)] == wanted, first.setup
    for loops in (1, 2):
        (stage,) = built("transport kernel", loops)
        order = "one-loop" if loops == 1 else "two-loop"
        # built (its exact data then kept where the evaluator cache keeps compiled evaluators),
        # or read from there where an earlier process built it: once per process either way
        if stage["what"] == f"read the {order} transport kernel from the evaluator cache":
            assert (stage["kept"], stage["once"]) == ("process", ONCE_PER_PROCESS), stage
        else:
            assert stage["what"].startswith(f"built the {order} transport kernel on ") and stage["kept"] in ("process", "machine"), stage
        assert "calculator" not in stage["text"], stage
    log = pp_hj.progress.setup_log()
    # a new calculator, with other options and other threads: no kernel, and for the same
    # options the same value bit for bit
    second = pp_hj.Calculator(qcd=pp_hj.QcdOptions(nf=4), threads=1).evaluate(**point)
    assert second["failures"] == [None] and second.setup == [], second.setup
    assert second["values"]["2Re(ytqcd top*)"][0] == first["values"]["2Re(ytqcd top*)"][0]
    # (an error estimate is a sum of binary64 numbers whose order is not fixed: to its last bits)
    assert second["errors"]["2Re(ytqcd top*)"][0] == pytest.approx(first["errors"]["2Re(ytqcd top*)"][0], rel=1e-12)
    third = pp_hj.Calculator(qcd=pp_hj.QcdOptions(nf=5, mu_r=250.0), precision_target=1e-8, threads=2)
    other = third.evaluate(s=[998005.0], t=[-282787.0], terms="2Re(ytqcd top*)", detailed=True)
    assert other["failures"] == [None] and other.setup == [], other.setup
    assert pp_hj.progress.setup_log() == log
    # the second call was shorter than the construction of the kernel alone (where the process
    # built it: a kernel read from the evaluator cache takes a fraction of a second)
    (kernel,) = built("transport kernel", 2)
    if kernel["what"].startswith("built "):
        assert second.seconds < kernel["seconds"], (second.seconds, kernel)


PROBE = pathlib.Path(__file__).with_name("first_call_probe.py").read_text()


def probe(environment: dict, expect: str) -> list[dict]:
    done = run_python(PROBE, dict(environment, PP_HJ_PROBE_EXPECT=expect))
    assert done.returncode == 0, (done.stdout[-1500:], done.stderr[-3000:])
    line = [l for l in done.stdout.splitlines() if l.startswith("SETUP ")][-1]
    print("  " + done.stdout.splitlines()[-1][:600])
    return json.loads(line[len("SETUP ") :])


@pytest.mark.native("child processes and an evaluator cache on disk (the browser build: tests/wasm)")
def test_set_up_starts_at_the_first_call_that_needs_it_and_once_on_a_machine(tmp_path):
    # the shipped data only, and an evaluator cache of this test's own: empty at first
    environment = dict(os.environ, PP_HJ_CACHE_DIR="", XDG_DATA_HOME=str(tmp_path / "data"), PP_HJ_EVALUATOR_CACHE=str(tmp_path / "evaluators"))
    first = probe(environment, "compiled")
    assert [stage["kept"] for stage in first] == ["machine", "machine", "machine", "calculator"], first
    files = sorted(file.name for file in (tmp_path / "evaluators").iterdir())
    assert any(name.startswith("projection-") for name in files) and any(name.startswith("qcd-qqhg2-2l-ytqcd-") for name in files), files
    # a second process on the same machine reads what the first one compiled, and says so
    second = probe(environment, "read")
    assert [stage["kept"] for stage in second] == ["process", "process", "process", "calculator"], second
    assert all(stage["what"].startswith(("read the compiled", "built the electroweak engine")) for stage in second), second
    assert sorted(file.name for file in (tmp_path / "evaluators").iterdir()) == files
    # A file of the cache that is damaged is found, so a third process announces a read; it
    # then compiles what the file held, and what it reports of the stage says so.
    for name in files:
        if name.startswith(("qcd-qqhg2-2l-ytqcd-", "projection-")):
            file = tmp_path / "evaluators" / name
            content = bytearray(file.read_bytes())
            content[len(content) // 2] ^= 0xFF
            file.write_bytes(bytes(content))
    done = run_python(DAMAGED, environment)
    assert done.returncode == 0, (done.stdout[-1500:], done.stderr[-3000:])
    third = json.loads([l for l in done.stdout.splitlines() if l.startswith("SETUP ")][-1][len("SETUP ") :])
    said = {(stage["kind"], stage["loops"]): (stage["what"], stage["kept"]) for stage in third}
    assert said[("coefficients", 2)] == ("compiled the two-loop coefficient functions of q g > H q", "machine"), third
    assert said[("electroweak engine", 2)] == ("built the electroweak engine and compiled its projection onto the form factors", "machine"), third
    assert sorted(file.name for file in (tmp_path / "evaluators").iterdir()) == files


# The first two-loop evaluation of a quark channel and the first electroweak evaluation of a
# process: what its log of set-up stages holds afterwards.
DAMAGED = """
import json
import pp_hj

calc = pp_hj.Calculator(qcd=pp_hj.QcdOptions(nf=4))
calc.evaluate(s=[998001.0], t=[-282783.94857142857], terms="2Re(ytqcd top*)", process="q g > h q")
calc.evaluate(s=[250000.0], t=[-90000.0], terms="2Re(W HEFT*)")
print("SETUP " + json.dumps(pp_hj.progress.setup_log()))
"""


@pytest.mark.native("a child process without a Symbolica licence")
def test_set_up_stages_reach_the_display_of_a_call_on_the_calling_thread(tmp_path):
    # Without a licence a call works on the calling thread, as in the browser build: the
    # display is called when a stage starts and when it ends, whatever the stage takes. The
    # probe requires it there: a terminal display with its usual delay must have written the
    # sentence of the stage, whole and with "this display stands still until it is done",
    # before the stage ended (first_call_probe.py, `Watched`).
    environment = dict(unlicensed_environment(), PP_HJ_CACHE_DIR="", XDG_DATA_HOME=str(tmp_path / "data"),
                       PP_HJ_EVALUATOR_CACHE=str(tmp_path / "evaluators"))
    stages = probe(environment, "compiled")
    assert len(stages) == 4, stages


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
