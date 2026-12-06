"""Set-up stages and the calls around them: a result holds the set-up stages of its own
call, also when a display makes another call; one construction is recorded as the one that
read or compiled the projection of the process; a display that is slow when a kernel is
built does not use up the wall-clock cap of the transport that follows; and a transport
kernel that one process built is read by the next one from the evaluator cache.

Each case runs in a child process with an evaluator cache of its own, so that it builds what
it tests whatever the tests before it built.
"""

import json
import os

import pytest

from conftest import run_python, unlicensed_environment

pytestmark = pytest.mark.native("child processes, each with an evaluator cache of its own")


def result_of(code: str, env: dict) -> dict:
    done = run_python(code, env)
    assert done.returncode == 0, done.stdout + done.stderr
    line = next(line for line in done.stdout.splitlines() if line.startswith("RESULT "))
    return json.loads(line.removeprefix("RESULT "))


def own_cache(tmp_path, env: dict) -> dict:
    env["PP_HJ_EVALUATOR_CACHE"] = str(tmp_path / "evaluators")
    return env


def as_the_tests_run() -> dict:
    """The environment of the tests: with their licence if they have one, else that of an
    unlicensed child (which must not share the one Symbolica thread of this process)."""
    return dict(os.environ) if os.environ.get("SYMBOLICA_LICENSE") else unlicensed_environment()


A_DISPLAY_THAT_COMPUTES_WHEN_ITS_CALL_CLOSES = r"""
import json
import pp_hj

node = dict(s=[998001.0], t=[-282783.94857142857])
outer = pp_hj.Calculator(qcd=pp_hj.QcdOptions(nf=4), threads=1)
inner = pp_hj.Calculator(threads=1)
seen = {}

def display(state):
    if state["finished"]:
        seen["closing"] = [stage["text"] for stage in state["setup_done"]]
        # another call from the display's closing call: it builds nothing, and says so
        seen["nested"] = inner.evaluate(**node, terms=["|top|^2"], detailed=True).setup

result = outer.evaluate(**node, process="q g > h q", terms=["2Re(ytqcd top*)"], detailed=True, progress=display)
print("RESULT " + json.dumps(dict(
    seen, result=[stage["text"] for stage in result.setup],
    log=[stage["text"] for stage in pp_hj.progress.setup_log()],
)))
"""


def test_a_result_keeps_its_set_up_when_the_closing_display_makes_another_call(tmp_path):
    said = result_of(A_DISPLAY_THAT_COMPUTES_WHEN_ITS_CALL_CLOSES, own_cache(tmp_path, as_the_tests_run()))
    assert said["nested"] == []
    # the outer call compiled the coefficient functions of its subprocess: its result says so,
    # as its closing state did, whatever the display did in between
    assert any("compiled the two-loop coefficient functions of q g > H q" in text for text in said["closing"]), said
    assert said["result"] == said["closing"] == said["log"]


TWO_FIRST_ENGINES = r"""
import json
import pp_hj

point = dict(s=[250000.0], t=[-90000.0], terms=["2Re(W HEFT*)"], detailed=True)
outer = pp_hj.Calculator(threads=1)
inner = pp_hj.Calculator(threads=1)
nested = []

def display(state):
    # while the outer calculator announces its engine, another calculator builds its own:
    # that one makes the projection of the process
    if state["stage"] == "setup" and "electroweak engine" in state["detail"] and not nested:
        nested.append(inner.evaluate(**point))

result = outer.evaluate(**point, progress=display)
assert len(nested) == 1 and nested[0]["failures"] == [None] and result["failures"] == [None]
print("RESULT " + json.dumps(dict(
    inner=[stage["what"] for stage in nested[0].setup],
    outer=[stage["what"] for stage in result.setup],
    log=[stage["what"] for stage in pp_hj.progress.setup_log()],
    same=bool(nested[0]["values"]["2Re(W HEFT*)"][0] == result["values"]["2Re(W HEFT*)"][0]),
)))
"""


ENGINE_ONLY = "built the electroweak engine of this calculator"
WITH_PROJECTION = "built the electroweak engine and compiled its projection onto the form factors"


def test_one_engine_is_recorded_as_the_one_that_made_the_projection(tmp_path):
    # without a licence the calls work on the calling thread: the display's call runs to its
    # end inside the announcement of the outer one
    said = result_of(TWO_FIRST_ENGINES, own_cache(tmp_path, unlicensed_environment()))
    assert said["same"]
    # the inner calculator compiled the projection (the cache was empty); the outer one, whose
    # announcement came first, found it made and built its engine only
    assert said["inner"] == [WITH_PROJECTION] and said["outer"] == [ENGINE_ONLY]
    assert said["log"] == said["inner"] + said["outer"]


def test_two_engines_built_at_the_same_time_record_the_projection_once(tmp_path):
    if not os.environ.get("SYMBOLICA_LICENSE"):
        pytest.skip("with a licence the two calls work on two threads at once")
    said = result_of(TWO_FIRST_ENGINES, own_cache(tmp_path, dict(os.environ)))
    assert said["same"]
    # which of the two made it is a matter of timing; one of them says so, the other built
    # its engine
    assert sorted(said["inner"] + said["outer"]) == sorted([WITH_PROJECTION, ENGINE_ONLY]), said
    assert sorted(said["log"]) == sorted([WITH_PROJECTION, ENGINE_ONLY])


A_SLOW_DISPLAY_WHEN_THE_KERNEL_IS_BUILT = r"""
import json, math, time
import pp_hj

assert not pp_hj.licence_status()["licensed"]
CAP = 2.0
seen = dict(kernel=False, slept=False)

def display(state):
    if state["stage"] == "setup" and "transport kernel" in state["detail"]:
        seen["kernel"] = True
    elif seen["kernel"] and not seen["slept"] and not state["finished"]:
        # the first state after the kernel's announcement: the end of its construction,
        # before any chart of the transport. A display that is slow here is not the transport.
        seen["slept"] = True
        seen["charts"] = state["charts"]
        time.sleep(1.5 * CAP)

calc = pp_hj.Calculator(qcd=pp_hj.QcdOptions(output="orders:1,0"), qcd_transport="general", qcd_transport_seconds=CAP)
result = calc.evaluate(s=[998003.0], t=[-282785.0], terms="|top|^2", detailed=True, progress=display)
value = float(result["values"]["|top|^2"][0])
print("RESULT " + json.dumps(dict(seen, failure=result["failures"][0], finite=math.isfinite(value), value=value)))
"""


def test_a_display_that_is_slow_when_the_kernel_is_built_leaves_the_transport_its_cap(tmp_path):
    # without a licence the call works on the calling thread, so that the display's seconds
    # are seconds of the call
    said = result_of(A_SLOW_DISPLAY_WHEN_THE_KERNEL_IS_BUILT, own_cache(tmp_path, unlicensed_environment()))
    assert said["kernel"] and said["slept"] and said["charts"] == 0
    assert said["failure"] is None and said["finite"], said
    assert said["value"] == pytest.approx(9.9429e-4, rel=1e-3)


A_POINT_OFF_THE_NODES = r"""
import json
import pp_hj

# next to the node at 999 GeV, a node of every grid: a two-loop transport whatever grid is installed
threads = 8 if pp_hj.licence_status()["licensed"] else 1
calc = pp_hj.Calculator(qcd=pp_hj.QcdOptions(nf=4), threads=threads)
term = "2Re(ytqcd top*)"
result = calc.evaluate(s=[998003.0], t=[-282785.0], process="q g > h q", terms=[term], detailed=True)
two_loop = lambda stages: [stage for stage in stages if (stage["kind"], stage["loops"]) == ("transport kernel", 2)]
print("RESULT " + json.dumps(dict(
    failure=result["failures"][0],
    value=float(result["values"][term][0]).hex(),
    kernels=[dict(what=stage["what"], kept=stage["kept"], seconds=stage["seconds"]) for stage in two_loop(result.setup)],
    log=[stage["what"] for stage in two_loop(pp_hj.progress.setup_log())],
)))
"""


def test_a_kernel_that_one_process_built_is_read_by_the_next(tmp_path):
    # Two fresh interpreters with the same evaluator cache evaluate a two-loop point that is
    # not a node. The first builds the two-loop transport kernel and keeps its exact data in
    # the cache (once on this machine); the second reads it from there instead of building it
    # (once per process, a fraction of a second) and gives the same value, bit for bit.
    env = own_cache(tmp_path, as_the_tests_run())
    first = result_of(A_POINT_OFF_THE_NODES, env)
    assert first["failure"] is None, first
    (built,) = first["kernels"]
    assert built["what"].startswith("built the two-loop transport kernel on ") and built["kept"] == "machine", built
    assert first["log"] == [built["what"]]
    files = sorted(path.name for path in (tmp_path / "evaluators").glob("transport-kernel-qcd-2l-*.bin"))
    assert len(files) == 1, files
    second = result_of(A_POINT_OFF_THE_NODES, env)
    assert second["failure"] is None, second
    (read,) = second["kernels"]
    assert read["what"] == "read the two-loop transport kernel from the evaluator cache" and read["kept"] == "process", read
    assert second["log"] == [read["what"]]
    assert read["seconds"] < 0.25 * built["seconds"], (read, built)
    assert second["value"] == first["value"], (first, second)
    assert sorted(path.name for path in (tmp_path / "evaluators").glob("transport-kernel-*.bin")) == sorted(
        files + [path.name for path in (tmp_path / "evaluators").glob("transport-kernel-qcd-1l-*.bin")]
    )

