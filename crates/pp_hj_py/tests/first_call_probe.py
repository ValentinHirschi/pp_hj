"""What pp_hj builds, and when: a script for a fresh interpreter (not a test module).

The set-up stages of pp_hj (``pp_hj.progress``) are made by the first call that needs each
of them, and once. A process that has already evaluated cannot show that, so this script
runs where nothing has been built yet: natively in a child process
(``test_progress.py``), in the browser build in a Pyodide of its own
(``wasm/test_browser_build.py``). It checks, in this order:

* importing pp_hj, making calculators, the notebook's opening cells and every one-loop
  closed form build nothing: the log of set-up stages stays empty and no state of a
  progress display is a set-up stage;
* the one-loop pieces with their epsilon orders compile one-loop coefficient functions, and
  nothing of two loops;
* the first two-loop evaluation of a subprocess compiles the coefficient functions of that
  subprocess: the display names the subprocess, says "once" and for what, and then that the
  set-up is done; the result of the call carries the stage;
* nothing is paid twice: not by the same call, by a new calculator, another ``nf``, scale
  or output;
* the first electroweak evaluation builds the engine and compiles its projection; a second
  calculator builds its own engine and no second projection.

``PP_HJ_PROBE_EXPECT`` is ``compiled`` (the default: an empty evaluator cache) or ``read``
(the evaluator cache holds what an earlier run of this script compiled; native only, where
the cache is on disk).

Where a call works on the calling thread (the browser build, and a native process without a
Symbolica licence) a display is called at once when a set-up stage starts and when it ends,
so the states of these stages are certain to arrive, and are required here. With a licence a
native call works on another thread while the calling thread looks at it ten times a
second: a stage shorter than that can pass unseen, so its states are checked when they are
there, and what the call reports at its end always.

The displays a user has are checked on the way: a terminal of 80 columns (``Watched``) must
have written the sentence of a stage, whole, before the stage ended, and where the call
works on the calling thread also that nothing moves until then, in the words of the build.
"""

import io
import json
import os

import pp_hj

EXPECT = os.environ.get("PP_HJ_PROBE_EXPECT", "compiled")
BROWSER = pp_hj.build_info()["platform"] == "webassembly"
SYNCHRONOUS = BROWSER or not pp_hj.licence_status()["licensed"]
STANDS_STILL = "the page cannot update until it is done" if BROWSER else "this display stands still until it is done"
assert pp_hj.progress.STANDS_STILL == STANDS_STILL, pp_hj.progress.STANDS_STILL
os.environ["COLUMNS"] = "80"  # the terminal of `Watched`: narrower than any sentence of a stage


class Watched(pp_hj.progress.Recorder):
    """A Recorder that also feeds the display of a script on a terminal (``TerminalDisplay``
    with its usual delay), and keeps what that terminal had written when the first set-up
    stage of the call was over."""

    def __init__(self):
        super().__init__()
        self.stream = io.StringIO()
        self.terminal = pp_hj.progress.TerminalDisplay("probe", stream=self.stream)
        self.written_before_the_end = None

    def __call__(self, state):
        if state["setup_done"] and self.written_before_the_end is None:
            self.written_before_the_end = self.stream.getvalue()
        self.terminal(state)
        super().__call__(state)

    def check(self, state, seconds):
        """The terminal wrote the sentence of the stage that ``state`` announces on a line of
        its own, uncut. Where the call works on the calling thread: before the stage ended,
        and with what holds until then. With a licence the terminal is fed ten times a second
        and appears after its delay, so a stage of ``seconds`` shorter than that may pass it
        by. A brief stage, which states no duration, has no line of its own on any build."""
        sentence = state["detail"]
        if state["setup_brief"]:
            assert f"{sentence}\n" not in self.stream.getvalue(), (sentence, self.stream.getvalue())
        elif SYNCHRONOUS:
            before = self.written_before_the_end
            assert before is not None and f"{sentence} · {STANDS_STILL}\n" in before, (sentence, before)
        elif seconds >= 2.0:
            assert f"{sentence}\n" in self.stream.getvalue(), (sentence, self.stream.getvalue())


log = pp_hj.progress.setup_log
key = lambda stage: (stage["kind"], stage["loops"], stage["subject"])  # noqa: E731
setups = lambda recorder: [state for state in recorder.states if state["stage"] == "setup"]  # noqa: E731

assert log() == [], ("importing pp_hj builds nothing", log())
calc = pp_hj.Calculator(qcd=pp_hj.QcdOptions(nf=4), progress=True)
reference = pp_hj.Calculator(pp_hj.Parameters.electroweak_reference())
calc.inputs()._repr_html_()
pp_hj.amplitudes()._repr_html_()
pp_hj.grids.status()._repr_html_()
[reference.ggh(piece) for piece in ("heft_born", "heft_virtual", "ew_heft_born", "ew_heft_virtual")]
assert log() == [], ("calculators and what a notebook shows on opening build nothing", log())

S, T = [998001.0], [-282783.94857142857]  # a node of the shipped QCD grid
seen = pp_hj.progress.Recorder()
calc.evaluate(s=S, t=T, terms=["|HEFT|^2", "|top|^2", "|bottom|^2", "2Re(top HEFT*)", "2Re(bottom top*)"], progress=seen)
for process in ("q g > h q", "q q~ > h g"):
    calc.evaluate(s=S, t=T, terms=["|top|^2", "|bottom|^2"], process=process, progress=seen)
calc.form_factors("top", s=S, t=T, progress=seen)
assert seen.states and not setups(seen), ("the one-loop closed forms have no set-up stage", setups(seen))
assert log() == [], ("the one-loop closed forms build nothing", log())

# one loop with its epsilon orders: one-loop coefficient functions, nothing of two loops
orders = pp_hj.Calculator(qcd=pp_hj.QcdOptions(nf=4, output="orders:1,0"))
orders.evaluate(s=S, t=T, terms="|top|^2", progress=seen)
assert [key(stage) for stage in log()] == [("coefficients", 1, "g g > H g")], log()
assert all("one-loop coefficient functions of g g > H g" in state["detail"] for state in setups(seen)), setups(seen)
assert setups(seen) or not SYNCHRONOUS

# the first two-loop evaluation of a subprocess, and only then: its coefficient functions
first = Watched()
out = calc.evaluate(s=S, t=T, terms="2Re(ytqcd top*)", process="q g > h q", detailed=True, progress=first)
assert out["failures"] == [None], out["failures"]
announced = setups(first)
assert announced or not SYNCHRONOUS, [(state["stage"], state["detail"]) for state in first.states]
verb = "compiling the" if EXPECT == "compiled" else "reading the compiled"
once = "once per visit of the page" if BROWSER else ("once on this machine" if EXPECT == "compiled" else "once per process")
for state in announced:
    sentence = state["detail"]
    assert sentence.startswith(f"{verb} two-loop coefficient functions of q g > H q"), sentence
    assert f", {once}" in sentence, sentence
    assert state["setup_done"] == [], state
    blocked = pp_hj.progress.describe(state)
    assert blocked.startswith(sentence), blocked
    # a stage that states what it took is one a display must announce at once where no state
    # arrives while it runs; one that states nothing is over in a fraction of a second
    assert state["setup_brief"] == ("in our measurements" not in sentence), state
    assert blocked.endswith(STANDS_STILL) == (SYNCHRONOUS and not state["setup_brief"]), blocked
done = first.last["setup_done"]
assert [key(stage) for stage in done] == [("coefficients", 2, "q g > H q")], done
stage = done[0]
past = "compiled the" if EXPECT == "compiled" else "read the compiled"
assert stage["what"].startswith(f"{past} two-loop coefficient functions of q g > H q"), stage
assert stage["once"] == once and stage["kept"] == ("process" if BROWSER or EXPECT == "read" else "machine"), stage
assert 0.0 < stage["seconds"] <= first.last["elapsed"], (stage, first.last["elapsed"])
assert stage["text"] == f"{stage['what']} in {stage['seconds']:.1f} s ({once})", stage
if announced:
    first.check(announced[0], stage["seconds"])
# The states after the stage say that it is over, and the displays word it, if it took long
# enough to matter to a reader (this small set compiles in about half a second natively and
# a second in the browser build: either side of that line).
worded = stage["seconds"] >= pp_hj.progress.NOTABLE
after = [state for state in first.states if state["setup_done"] and not state["finished"]]
assert after or not SYNCHRONOUS, [(s["stage"], s["detail"]) for s in first.states]
for state in after:
    assert state["stage"] != "setup" and pp_hj.progress.describe(state).startswith("one-time set-up done in ") == worded, state


def closing_line(states):
    stream = io.StringIO()
    terminal = pp_hj.progress.TerminalDisplay("probe", stream=stream, delay=0.0)
    for state in [{**states[-1], "finished": False, "status": "running", "stage": "form factors"}, *states]:
        terminal(state)
    return stream.getvalue().splitlines()[-1]


assert ("of which one-time set-up: " + stage["text"] in closing_line(first.states)) == worded, closing_line(first.states)
# the result of the call carries the stage, and its displays say what part of its seconds it was
assert out.setup == done and out.seconds >= stage["seconds"], (out.setup, out.seconds)
assert ("one-time set-up" in out.to_text().splitlines()[0]) == worded, out.to_text()
page = out._repr_html_()
assert ("One-time set-up of this call" in page and "coefficient functions of q g &gt; H q" in page) == worded, page[-600:]
assert [key(stage) for stage in log()] == [("coefficients", 1, "g g > H g"), ("coefficients", 2, "q g > H q")], log()

# nothing is paid twice: the same call, new calculators, other options of the calculation
again = pp_hj.progress.Recorder()
repeat = calc.evaluate(s=S, t=T, terms="2Re(ytqcd top*)", process="q g > h q", detailed=True, progress=again)
assert repeat.setup == [] and "one-time set-up" not in repeat._repr_html_() + repeat.to_text()
for options in (dict(nf=4), dict(nf=5), dict(nf=4, mu_r=250.0), dict(nf=4, output="remainder"), dict(nf=4, output="laurent:0")):
    other = pp_hj.Calculator(qcd=pp_hj.QcdOptions(**options))
    other.evaluate(s=S, t=T, terms=["2Re(ytqcd top*)", "2Re(ybqcd bottom*)"], process="q g > h q", progress=again)
assert not [state for state in setups(again) if "two-loop" in state["detail"]], setups(again)
keys = [key(stage) for stage in log()]
assert len(keys) == len(set(keys)) and [k for k in keys if k[1] == 2] == [("coefficients", 2, "q g > H q")], log()

# the electroweak amplitudes: the first engine of the process compiles the projection
electroweak = Watched()
values = calc.evaluate(s=[250000.0], t=[-90000.0], terms="2Re(W HEFT*)", progress=electroweak)
announced = setups(electroweak)
assert announced or not SYNCHRONOUS, [(state["stage"], state["detail"]) for state in electroweak.states]
for state in announced:
    assert state["detail"].startswith("building the electroweak engine, whose"), state["detail"]
    assert ("is compiled first" in state["detail"]) == (EXPECT == "compiled"), state["detail"]
    assert f", {once}" in state["detail"], state["detail"]
engine = electroweak.last["setup_done"]
assert [key(stage) for stage in engine] == [("electroweak engine", 2, "")], engine
assert ("compiled its projection" in engine[0]["what"]) == (EXPECT == "compiled"), engine
assert engine[0]["once"] == once, engine
if announced:
    electroweak.check(announced[0], engine[0]["seconds"])
# seconds of work that every display mentions: while the call still runs, in the closing line
# of a terminal, and in the table of the result
assert engine[0]["seconds"] >= pp_hj.progress.NOTABLE, engine
after = [state for state in electroweak.states if state["setup_done"] and not state["finished"]]
assert after or not SYNCHRONOUS, [(s["stage"], s["detail"]) for s in electroweak.states]
assert all(pp_hj.progress.describe(state).startswith("one-time set-up done in ") for state in after), after
assert "of which one-time set-up: " + engine[0]["text"] in closing_line(electroweak.states), closing_line(electroweak.states)
assert values.setup == engine and "of which" in values.to_text().splitlines()[0], values.to_text()
page = values._repr_html_()
assert "One-time set-up of this call: built the electroweak engine" in page and "A later call does not repeat it" in page, page[-600:]
calc.evaluate(s=[250000.0], t=[-90000.0], terms=["2Re(Z HEFT*)", "|EW|^2"], progress=electroweak)
assert len(setups(electroweak)) == len(announced), "the engine of a calculator is built once"
second = pp_hj.progress.Recorder()
pp_hj.Calculator().evaluate(s=[250000.0], t=[-90000.0], terms="2Re(W HEFT*)", progress=second)
own = second.last["setup_done"]
assert [stage["what"] for stage in own] == ["built the electroweak engine of this calculator"], own
assert own[0]["kept"] == "calculator" and own[0]["once"] == "once per calculator", own
assert [key(stage) for stage in log()].count(("electroweak engine", 2, "")) == 2, log()

print("SETUP " + json.dumps(log()))
print(f"first call probe passed ({EXPECT}): " + "; ".join(stage["text"] for stage in log()))
