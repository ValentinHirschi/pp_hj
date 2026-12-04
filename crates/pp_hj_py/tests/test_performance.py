"""Time and memory of a 10,000-point HEFT + top batch and a 200-point electroweak batch,
each measured in a fresh child process (wall time, process CPU time, peak resident
memory). The numbers are printed (run pytest with -s); the assertions are loose bounds
that catch regressions by orders of magnitude, not benchmarks."""

import json
import os

import pytest

from conftest import run_python

pytestmark = pytest.mark.native("timings of the native build, measured in child processes")

CHILD = r"""
import json, os, resource, time
import numpy as np
import pp_hj

def cpu():
    usage = resource.getrusage(resource.RUSAGE_SELF)
    return usage.ru_utime + usage.ru_stime

n, threads, terms, sqrt_s, warm = {n}, {threads}, {terms}, {sqrt_s}, {warm}
rng = np.random.default_rng(11)
mh2 = 125.0**2  # the default Higgs mass
s = np.exp(rng.uniform(np.log(sqrt_s[0] ** 2), np.log(sqrt_s[1] ** 2), n))
c = rng.uniform(-0.98, 0.98, n)
t = -(s - mh2) * (1 - c) / 2
u = -(s - mh2) * (1 + c) / 2
start_wall, start_cpu = time.perf_counter(), cpu()
calc = pp_hj.Calculator(threads=threads)
if warm:
    # Build the electroweak engine (projection, bank) outside the measured batch.
    calc.evaluate(s=[1.0e6], t=[-2.95745822106593405e5], terms=terms)
setup_wall, setup_cpu = time.perf_counter() - start_wall, cpu() - start_cpu
start_wall, start_cpu = time.perf_counter(), cpu()
out = calc.evaluate(s=s, t=t, u=u, terms=terms, detailed=True)
wall, used = time.perf_counter() - start_wall, cpu() - start_cpu
print("RESULT " + json.dumps({{
    "points": n, "threads": threads, "terms": terms,
    "setup_wall_s": setup_wall, "setup_cpu_s": setup_cpu,
    "wall_s": wall, "cpu_s": used,
    "wall_us_per_point": 1e6 * wall / n, "core_us_per_point": 1e6 * used / n,
    "peak_rss_mb": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0,
    "all_met": bool(out["point_met"].all()),
    "rerequested_points": out["rerequested_points"],
}}))
"""


def measure(n, threads, terms, sqrt_s, warm):
    code = CHILD.format(n=n, threads=threads, terms=terms, sqrt_s=sqrt_s, warm=warm)
    result = run_python(code, dict(os.environ))
    lines = [l for l in result.stdout.splitlines() if l.startswith("RESULT ")]
    assert result.returncode == 0 and lines, f"{result.stdout}\n{result.stderr}"
    report = json.loads(lines[-1][len("RESULT "):])
    print(json.dumps(report, indent=1))
    return report


@pytest.mark.parametrize("threads", [1, 8])
def test_heft_and_top_batch_of_10000_points(threads):
    report = measure(10000, threads, ["heft2", "top2", "top_heft"], (150.0, 3000.0), False)
    assert report["all_met"]
    assert report["core_us_per_point"] < 1000.0
    assert report["peak_rss_mb"] < 2000.0


def test_electroweak_batch_of_200_points():
    if "SYMBOLICA_LICENSE" not in os.environ:
        pytest.skip("SYMBOLICA_LICENSE is not set (the batch would run on one thread)")
    report = measure(200, 8, ["ew2", "ew_heft"], (200.0, 2000.0), True)
    assert report["all_met"]
    assert report["cpu_s"] / report["points"] < 10.0
    assert report["peak_rss_mb"] < 8000.0
