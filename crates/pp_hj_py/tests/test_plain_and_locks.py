"""The plain values API and missed targets, quick calls, the lock of a calculator shared
by threads, and the displays of rough values.

* A plain ``evaluate`` returns values that miss the precision target with one
  ``pp_hj.PrecisionWarning`` per call (also in ``Calculator.warnings``); ``detailed=True``
  flags them. (A value without a significant digit raises ``AccuracyError``: the Rust
  tests force one with a two-loop source of given errors.)
* Quick calls (HEFT, the one-loop pieces, ``ggh``) without a display run inline; with a
  display they are monitored like the others.
* ``set_precision_target`` while another thread evaluates, and a read while it waits:
  no deadlock (the locks are taken with the GIL released).
* An exception of the progress callable on the closing state does not discard the
  result: it is reported through ``sys.unraisablehook``.
* A value with a relative error of 0.1 or more is shown with one digit and ≈.
"""

import os
import subprocess
import sys
import warnings

import numpy as np
import pytest

import pp_hj
from pp_hj import _html as H

licensed = pytest.mark.skipif(
    not pp_hj.licence_status()["licensed"], reason="the threads of this test need a Symbolica licence"
)

# a node of the QCD grid shipped in the source tree (sqrt(s) = 999 GeV, z = 403/1400)
NODE_S, NODE_T = [998001.0], [-282783.94857142857]


def test_a_plain_evaluation_warns_once_when_values_miss_the_target():
    # the grid's values at its nodes carry errors of about 1e-11: a target of 1e-13 misses
    calc = pp_hj.Calculator(qcd=pp_hj.QcdOptions(nf=4), precision_target=1e-13)
    with pytest.warns(pp_hj.PrecisionWarning, match="missed the precision target 1e-13") as caught:
        out = calc.evaluate(s=NODE_S, t=NODE_T, terms=["2Re(ytqcd top*)", "|top|^2"])
    assert len(caught) == 1
    assert "2Re(ytqcd top*) at point 0, sqrt(s) = 999.000000 GeV" in str(caught[0].message)
    assert np.isfinite(out["2Re(ytqcd top*)"][0])
    assert [w for w in calc.warnings if "missed the precision target" in w] == [str(caught[0].message)]
    # the detailed evaluation flags it, without a warning
    with warnings.catch_warnings():
        warnings.simplefilter("error", pp_hj.PrecisionWarning)
        detailed = calc.evaluate(s=NODE_S, t=NODE_T, terms=["2Re(ytqcd top*)", "|top|^2"], detailed=True)
    assert not detailed["met"]["2Re(ytqcd top*)"][0]
    assert detailed["values"]["2Re(ytqcd top*)"][0] == out["2Re(ytqcd top*)"][0]
    # a warnings filter can turn it into an error
    with warnings.catch_warnings():
        warnings.simplefilter("error", pp_hj.PrecisionWarning)
        with pytest.raises(pp_hj.PrecisionWarning):
            calc.evaluate(s=NODE_S, t=NODE_T, terms="2Re(ytqcd top*)")
    assert issubclass(pp_hj.PrecisionWarning, UserWarning)


def test_values_that_meet_the_target_do_not_warn(default):
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        default.evaluate(s=[1.0e6, 4.0e5], t=[-3.0e5, -1.0e5], terms=["|HEFT|^2", "|top|^2"])
        default.evaluate(s=NODE_S, t=NODE_T, terms="|top|^2", process="q g > h q")


def test_quick_calls_are_monitored_when_a_display_is_asked_for(default):
    log = pp_hj.progress.Recorder()
    out = default.evaluate(s=[1.0e6], t=[-3.0e5], terms="|HEFT|^2", progress=log)
    assert out["|HEFT|^2"][0] > 0
    assert log.states and log.states[-1]["status"] == "done"
    assert default.ggh("heft_born", progress=log) > 0
    assert log.states[-1]["status"] == "done"
    # without a display the same values (inline)
    assert default.evaluate(s=[1.0e6], t=[-3.0e5], terms="|HEFT|^2")["|HEFT|^2"][0] == out["|HEFT|^2"][0]


def test_an_exception_on_the_closing_state_keeps_the_result(default, monkeypatch):
    reported = []
    monkeypatch.setattr(sys, "unraisablehook", lambda info: reported.append(info.exc_value))

    def closing_raises(state):
        if state["finished"]:
            raise RuntimeError("closing")

    out = default.evaluate(s=[1.0e6], t=[-3.0e5], terms="|top|^2", progress=closing_raises)
    assert out["|top|^2"][0] > 0
    assert len(reported) == 1 and str(reported[0]) == "closing"


def test_values_without_a_second_digit_show_one(default):
    assert H.digits_for(0.4) == 1 and H.digits_for(12.0) == 1 and H.digits_for(float("inf")) == 1
    assert H.digits_for(0.05) == 3 and H.digits_for(1e-8) == 9 and H.digits_for(0.0) == 7
    assert H.rough(0.1) and not H.rough(0.099) and not H.rough(None) and not H.rough(float("nan"))
    evaluation = default.evaluate(s=[1.0e6, 4.0e5], t=[-3.0e5, -1.0e5], terms=["|HEFT|^2"], detailed=True)
    # as at a point whose kept transport missed by far
    evaluation["relative_errors"]["|HEFT|^2"][1] = 12.1
    evaluation["met"]["|HEFT|^2"][1] = False
    page = evaluation._repr_html_()
    assert page.count("≈") == 1 and "missed" in page
    text = evaluation.to_text()
    assert "≈" in text and "(1e+01) missed" in text


WRITER = r"""
import threading, time
import pp_hj

calc = pp_hj.Calculator(threads=2)
started = threading.Event()

def evaluate():
    started.set()
    # the electroweak engine is built on the first call (seconds); the call is monitored
    # and needs the GIL every 0.1 s
    calc.evaluate(s=[250000.0, 360000.0], t=[-100000.0, -150000.0], terms="2Re(W HEFT*)", progress=lambda state: None)
    print("evaluated", flush=True)

def write():
    calc.set_precision_target(1e-6)
    print("written", flush=True)

reader = threading.Thread(target=evaluate)
reader.start()
started.wait()
time.sleep(1.0)
writer = threading.Thread(target=write)
writer.start()
time.sleep(0.5)
# a read while the writer waits for the evaluation
print("read", calc.precision_target, flush=True)
reader.join()
writer.join()
print("DONE", calc.precision_target, flush=True)
"""


@licensed
@pytest.mark.native("threads in a child process")
def test_set_precision_target_while_another_thread_evaluates():
    done = subprocess.run(
        [sys.executable, "-c", WRITER], capture_output=True, text=True, timeout=600, env=dict(os.environ)
    )
    assert done.returncode == 0, done.stderr[-2000:]
    assert "DONE 1e-06" in done.stdout and "evaluated" in done.stdout and "written" in done.stdout, done.stdout
