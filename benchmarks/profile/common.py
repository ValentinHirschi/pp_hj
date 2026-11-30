"""Shared helpers of the pp_hj profiling scripts (standard library and numpy).

Every measurement runs in a fresh child process, pinned to idle cores with taskset, so that peak resident memory
(ru_maxrss) and CPU time belong to that measurement alone. The children print one JSON line starting with
"RESULT "; everything else they print is ignored.
"""

import json
import os
import platform
import resource
import statistics
import subprocess
import sys
import time
from pathlib import Path

REPOSITORY = Path(__file__).resolve().parents[2]
POINTS = REPOSITORY / "benchmarks" / "points"
REFERENCE = REPOSITORY / "benchmarks" / "reference"
RESULTS = Path(__file__).resolve().parent / "results"


# ------------------------------------------------------------------ host
def read_stat():
    """Per-CPU busy and total jiffies from /proc/stat."""
    cpus = {}
    with open("/proc/stat") as f:
        for line in f:
            if line.startswith("cpu") and line[3].isdigit():
                fields = [int(x) for x in line.split()[1:9]]
                total = sum(fields)
                idle = fields[3] + fields[4]
                cpus[int(line.split()[0][3:])] = (total - idle, total)
    return cpus


def idle_cores(count, seconds=0.5):
    """`count` CPUs (physical cores first) with the least load over `seconds`."""
    before = read_stat()
    time.sleep(seconds)
    after = read_stat()
    load = {}
    for cpu, (busy, total) in after.items():
        dt = total - before[cpu][1]
        load[cpu] = (busy - before[cpu][0]) / dt if dt else 1.0
    siblings = {}
    for cpu in load:
        path = Path(f"/sys/devices/system/cpu/cpu{cpu}/topology/thread_siblings_list")
        try:
            group = path.read_text().strip()
        except OSError:
            group = str(cpu)
        siblings.setdefault(group, []).append(cpu)
    cores = []
    for group, members in siblings.items():
        cores.append((sum(load[c] for c in members), min(members)))
    cores.sort()
    return [cpu for _, cpu in cores[:count]]


def cpu_model():
    try:
        for line in open("/proc/cpuinfo"):
            if line.startswith("model name"):
                return line.split(":", 1)[1].strip()
    except OSError:
        pass
    return platform.processor()


def host():
    info = {
        "cpu": cpu_model(),
        "logical_cpus": os.cpu_count(),
        "kernel": platform.release(),
        "python": platform.python_version(),
        "loadavg": list(os.getloadavg()),
        "started_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
    }
    try:
        info["governor"] = (
            Path("/sys/devices/system/cpu/cpu0/cpufreq/scaling_governor").read_text().strip()
        )
    except OSError:
        info["governor"] = None
    return info


# ------------------------------------------------------------------ statistics
def quantiles(values, qs=(0.0, 0.05, 0.25, 0.5, 0.75, 0.95, 1.0)):
    """Linear-interpolation quantiles of a list (empty -> None)."""
    data = sorted(v for v in values if v is not None)
    if not data:
        return None
    out = []
    for q in qs:
        x = (len(data) - 1) * q
        lo = int(x)
        hi = min(lo + 1, len(data) - 1)
        out.append(data[lo] + (data[hi] - data[lo]) * (x - lo))
    return out


def median(values):
    data = [v for v in values if v is not None]
    return statistics.median(data) if data else None


# ------------------------------------------------------------------ children
def run_child(spec, cores=None, timeout=3600, env=None):
    """Run worker.py with `spec` (JSON on stdin) and return its RESULT object; stderr is kept on failure."""
    command = [sys.executable, str(Path(__file__).resolve().parent / "worker.py")]
    if cores:
        command = ["taskset", "-c", ",".join(str(c) for c in cores)] + command
    environment = dict(os.environ)
    environment.setdefault("OMP_NUM_THREADS", "1")
    if env:
        environment.update(env)
    try:
        done = subprocess.run(
            command,
            input=json.dumps(spec),
            capture_output=True,
            text=True,
            timeout=timeout,
            env=environment,
        )
    except subprocess.TimeoutExpired:
        return {"error": f"timeout after {timeout} s"}
    for line in done.stdout.splitlines():
        if line.startswith("RESULT "):
            return json.loads(line[len("RESULT ") :])
    return {"error": (done.stderr or done.stdout)[-2000:] or f"exit {done.returncode}"}


def write_json(path, document):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w") as f:
        json.dump(document, f, indent=1)
        f.write("\n")


def peak_rss_bytes():
    """Peak resident memory of this process (Linux: ru_maxrss in KiB)."""
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * 1024


def public_settings(settings):
    """Settings for the results file: paths are replaced by their last component."""
    def clean(value):
        if isinstance(value, str) and "/" in value:
            return Path(value).name
        if isinstance(value, (list, tuple)):
            return [clean(v) for v in value]
        return value
    return {k: clean(v) for k, v in settings.items()}
