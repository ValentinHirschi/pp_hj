#!/usr/bin/env python3
"""Run the old Mathematica code on a set of phase-space points and record results and measurements.

Two modes (see README.md):

  syscall     one kernel start per channel and point, running the ORIGINAL expew.wls / exphj1l.wls through
              run_syscall.wl; wall time, user and system CPU time and peak resident memory of the whole
              process are taken from wait4() (the numbers /usr/bin/time -v prints);
  persistent  one kernel per worker evaluates its share of the points with the scripts derived from the old
              fifo mode; time and memory per point are measured inside the kernel.

Channels: W and Z (two-loop electroweak form factors, expew.wls) and top (one-loop, exphj1l.wls).

Every kernel is pinned to its own logical CPU with taskset. The CPUs are chosen at start among the idlest
ones (preferring cores without an active hyper-thread sibling); their idle fraction and the host load
average are recorded. The output is a JSON-lines file: a header record ("type": "run"), one record per
evaluation ("type": "eval") and, in persistent mode, one per kernel ("type": "kernel").

Only the Python standard library is used. Source SCRATCHPAD/ops/env.sh first (WOLFRAM_KERNEL, WOLFRAMINIT).
The Wolfram drivers run_syscall.wl, run_persistent.wl and persist_common.wl are kept outside this
Mathematica-free repository: PP_HJ_OLD_CODE_DRIVERS names their directory (see DRIVERS below and README.md).
"""

import argparse
import datetime
import json
import os
import pathlib
import queue
import shutil
import signal
import subprocess
import sys
import threading
import time

HERE = pathlib.Path(__file__).resolve().parent
# Workspace that holds this checkout and the SCRATCHPAD work area (old plugin, grids, run trees).
# Set PP_HJ_WORKSPACE to override; the default is the parent directory of the repository checkout.
WS = pathlib.Path(os.environ.get("PP_HJ_WORKSPACE", pathlib.Path(__file__).resolve().parents[3]))
RUNTREE_DEFAULT = WS / "SCRATCHPAD/work/baseline/runtree"
WORK_DEFAULT = WS / "SCRATCHPAD/work/baseline/runs"
# The Wolfram-language drivers that run the old code (run_syscall.wl, run_persistent.wl, persist_common.wl,
# profile_stages.wl) are kept outside this Mathematica-free repository. Set PP_HJ_OLD_CODE_DRIVERS to their
# directory; the default is SCRATCHPAD/oracle_tools/old_code in the workspace.
DRIVERS = pathlib.Path(os.environ.get("PP_HJ_OLD_CODE_DRIVERS", WS / "SCRATCHPAD/oracle_tools/old_code"))


def driver(name):
    """The path of the Wolfram driver `name` (kept outside the repository, see DRIVERS)."""
    path = DRIVERS / name
    if not path.is_file():
        raise SystemExit(f"the Wolfram driver {name} is not in {DRIVERS}: the drivers that run the old code are kept "
                         "outside this repository; set PP_HJ_OLD_CODE_DRIVERS to their directory")
    return path

# Masses passed to the old code, printed as the old C++ bridge did (%.17e). MW is the value that follows
# from the old param_card (aEWM1 = 132.2319, Gf, MZ); the old code snaps mH^2/mV^2 to a fixed rational.
MASSES = {"W": 80.38499404477372, "Z": 91.1876, "top": 173.0}
LICENCE_MARKERS = ("license", "licence", "password", "mathlm", "activation")
print_lock = threading.Lock()


def log(message):
    with print_lock:
        print(time.strftime("%H:%M:%S"), message, flush=True)


def utc_now():
    return datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


# ---------------------------------------------------------------------------------------------- host state
def cpu_snapshot():
    snap = {}
    with open("/proc/stat") as handle:
        for line in handle:
            if line.startswith("cpu") and line[3].isdigit():
                fields = line.split()
                values = [int(x) for x in fields[1:]]
                snap[int(fields[0][3:])] = (sum(values), values[3] + values[4])
    return snap


def idle_fractions(seconds=2.0):
    first = cpu_snapshot()
    time.sleep(seconds)
    second = cpu_snapshot()
    return {cpu: (second[cpu][1] - first[cpu][1]) / max(1, second[cpu][0] - first[cpu][0]) for cpu in first}


def siblings(cpu):
    try:
        text = pathlib.Path(f"/sys/devices/system/cpu/cpu{cpu}/topology/thread_siblings_list").read_text().strip()
    except OSError:
        return [cpu]
    result = []
    for part in text.split(","):
        if "-" in part:
            low, high = part.split("-")
            result.extend(range(int(low), int(high) + 1))
        else:
            result.append(int(part))
    return result


def acquire_lock(lock_dir, name):
    """Create the lock file <name>.lock for this process; None if a live process holds it.

    Used to reserve a logical CPU, so that concurrent runs never pin two kernels to one CPU.
    """
    path = lock_dir / f"{name}.lock"
    for _ in range(2):
        try:
            handle = os.open(path, os.O_CREAT | os.O_EXCL | os.O_WRONLY)
        except FileExistsError:
            try:
                owner = int(path.read_text().strip() or 0)
                os.kill(owner, 0)
                return None
            except (ValueError, ProcessLookupError):
                path.unlink(missing_ok=True)  # stale lock of a dead run
                continue
            except PermissionError:
                return None
        else:
            os.write(handle, str(os.getpid()).encode())
            os.close(handle)
            return path
    return None


def pick_cpus(count, lock_dir, wanted=None):
    """The `count` idlest logical CPUs on distinct physical cores, judged with their hyper-thread siblings.

    Returns (descriptions, lock files). With `wanted` (a list of CPU numbers) those CPUs are taken instead.
    """
    idle = idle_fractions()
    allowed = sorted(os.sched_getaffinity(0))
    candidates = []
    for cpu in allowed:
        group = siblings(cpu)
        if wanted is None and cpu != min(group):
            continue
        if wanted is not None and cpu not in wanted:
            continue
        score = min(idle.get(member, 0.0) for member in group)
        candidates.append((score, -len(group), cpu))
    candidates.sort(reverse=True)
    lock_dir.mkdir(parents=True, exist_ok=True)
    chosen, locks = [], []
    for score, _, cpu in candidates:
        lock = acquire_lock(lock_dir, f"cpu{cpu}")
        if lock is None:
            continue
        locks.append(lock)
        chosen.append({"cpu": cpu, "idle_fraction_at_start": round(score, 3), "hyperthread_siblings": siblings(cpu)})
        if len(chosen) == count:
            break
    if len(chosen) < count:
        for lock in locks:
            lock.unlink(missing_ok=True)
        raise SystemExit("not enough free CPUs")
    return chosen, locks


def host_info():
    info = {"hostname": os.uname().nodename, "kernel_release": os.uname().release, "logical_cpus": os.cpu_count()}
    try:
        with open("/proc/cpuinfo") as handle:
            for line in handle:
                if line.startswith("model name"):
                    info["cpu_model"] = line.split(":", 1)[1].strip()
                    break
    except OSError:
        pass
    info["loadavg"] = list(os.getloadavg())
    return info


# ------------------------------------------------------------------------------------------------ parsing
def parse_stream(text):
    """Tokens between START_OUTPUT_STREAM and END_OUTPUT_STREAM, as the old C++ bridge extracted them."""
    tokens, inside, seen = [], False, False
    for token in text.split():
        token = token.strip('"')
        if token == "END_OUTPUT_STREAM":
            inside = False
        if inside:
            tokens.append(token)
        if token == "START_OUTPUT_STREAM":
            inside, seen = True, True
            tokens = []
    return tokens if seen else None


def classify(tokens):
    """(status, values) from the tokens of an output stream."""
    if tokens is None:
        return "no_output", None
    if any(token.lower() == "nan" for token in tokens):
        return "nan", None
    if len(tokens) != 8:
        return "malformed", None
    try:
        numbers = [float(token) for token in tokens]
    except ValueError:
        return "malformed", None
    if any(number != number or abs(number) == float("inf") for number in numbers):
        return "malformed", None
    return "ok", tokens


def read_text(path, limit=None):
    try:
        text = pathlib.Path(path).read_text(errors="replace")
    except OSError:
        return ""
    return text if limit is None else text[-limit:]


def looks_like_licence_problem(text):
    lowered = text.lower()
    return any(marker in lowered for marker in LICENCE_MARKERS) and "START_OUTPUT_STREAM" not in text


def parse_meta(path):
    meta = {}
    for line in read_text(path).split("\n"):
        key, _, value = line.partition(" ")
        if not key:
            continue
        if key in ("version", "error"):
            meta[key] = value
        else:
            try:
                meta[key] = float(value) if "." in value or "e" in value.lower() else int(value)
            except ValueError:
                meta[key] = value
    return meta


# --------------------------------------------------------------------------------------------------- jobs
class Job:
    def __init__(self, point, channel):
        self.point_id = point["id"]
        self.channel = channel
        self.mass = MASSES[channel]
        base = point["old_code_args"]
        self.args = [base["s"], base["t"], base["mH"], "%.17e" % self.mass]

    @property
    def tag(self):
        return f"{self.point_id}.{self.channel}"


def kernel_env(extra):
    env = dict(os.environ)
    # Runtime configuration only: no OpenMP worker pool (it would be sized to the 384 logical CPUs and
    # spin-wait at kernel start-up) and no spinning.
    env.update({"OMP_NUM_THREADS": "1", "MKL_NUM_THREADS": "1", "OMP_THREAD_LIMIT": "1", "KMP_BLOCKTIME": "0"})
    env.update(extra)
    return env


def run_process(command, env, log_path, timeout):
    """Run to completion; return wall time, rusage of the child and all its waited-for descendants."""
    with open(log_path, "wb") as sink:
        started = time.monotonic()
        process = subprocess.Popen(command, stdout=sink, stderr=subprocess.STDOUT, env=env, start_new_session=True)
        timed_out = threading.Event()

        def kill():
            timed_out.set()
            try:
                os.killpg(process.pid, signal.SIGKILL)
            except ProcessLookupError:
                pass

        timer = threading.Timer(timeout, kill)
        timer.start()
        _, status, usage = os.wait4(process.pid, 0)
        wall = time.monotonic() - started
        timer.cancel()
        process.returncode = os.waitstatus_to_exitcode(status)
    return {
        "wall_s": wall,
        "user_s": usage.ru_utime,
        "sys_s": usage.ru_stime,
        "max_rss_kb": usage.ru_maxrss,
        "voluntary_context_switches": usage.ru_nvcsw,
        "involuntary_context_switches": usage.ru_nivcsw,
        "exit_code": process.returncode,
        "timed_out": timed_out.is_set(),
    }


class HJ1LTree:
    """A worker's private copy of the one-loop grid, which the old code grows on every call."""

    def __init__(self, template, path):
        self.path = path
        if path.exists():
            shutil.rmtree(path)
        shutil.copytree(template, path)
        self.exists_file = path / "HJ1L" / "Exists" / "Exists_BClist_HJ1L_plist.txt"
        self.pristine_text = self.exists_file.read_text()
        self.pristine_files = set(os.listdir(path / "HJ1L" / "BClist"))

    def reset(self):
        self.exists_file.write_text(self.pristine_text)
        directory = self.path / "HJ1L" / "BClist"
        for name in set(os.listdir(directory)) - self.pristine_files:
            os.unlink(directory / name)


class Runner:
    def __init__(self, args, points):
        self.args = args
        self.runtree = args.runtree.resolve()
        self.manifest = json.loads((self.runtree / "manifest.json").read_text())
        self.kernel = args.kernel
        self.workdir = (args.work / args.name).resolve()
        self.workdir.mkdir(parents=True, exist_ok=True)
        self.out_path = self.workdir / "results.jsonl"
        self.out_lock = threading.Lock()
        self.channels = args.channels.split(",")
        self.jobs = [Job(point, channel) for point in points for channel in self.channels]
        wanted = None if args.cpus == "auto" else [int(cpu) for cpu in args.cpus.split(",")]
        self.cpus, self.cpu_locks = pick_cpus(args.workers, args.work.resolve() / "cpu_locks", wanted)
        self.licence_retries = 0
        self.busy, self.busy_lock = set(), threading.Lock()

    def emit(self, record):
        with self.out_lock:
            with open(self.out_path, "a") as handle:
                handle.write(json.dumps(record) + "\n")

    def header(self):
        return {
            "type": "run",
            "name": self.args.name,
            "mode": self.args.mode,
            "channels": self.channels,
            "points_file": str(self.args.points),
            "n_points": len(self.jobs) // len(self.channels),
            "timeout_s": self.args.timeout,
            "preload": self.args.preload if self.args.mode == "persistent" else None,
            "hj1l_reset": not self.args.hj1l_grow,
            "clear_cache": bool(self.args.clear_cache) if self.args.mode == "persistent" else None,
            "workers": len(self.cpus),
            "cpus": self.cpus,
            "host": host_info(),
            "mathematica_version": self.manifest.get("hash_version"),
            "kernel": self.kernel,
            "runtree": str(self.runtree),
            "environment": {"OMP_NUM_THREADS": "1", "MKL_NUM_THREADS": "1", "OMP_THREAD_LIMIT": "1", "KMP_BLOCKTIME": "0"},
            "started_utc": utc_now(),
        }

    def base_env(self):
        return {"PPHJ_OLD_HASH_VERSION": self.manifest["hash_version"]}

    # ------------------------------------------------------------------------------------ system-call mode
    def syscall_worker(self, index, jobs):
        cpu = self.cpus[index]["cpu"]
        tree = None
        if "top" in self.channels:
            tree = HJ1LTree(self.runtree / "hj1l", self.workdir / f"hj1l_worker{index}")
        while True:
            try:
                job = jobs.get_nowait()
            except queue.Empty:
                return
            # The same point and channel must never run in two kernels at once: the old code names its
            # temporary boundary files after the point, so the two calls would share them (--repeat).
            with self.busy_lock:
                clash = job.tag in self.busy
                if not clash:
                    self.busy.add(job.tag)
            if clash:
                jobs.put(job)
                time.sleep(1.0)
                continue
            try:
                for attempt in range(1, self.args.licence_attempts + 1):
                    record = self.syscall_once(index, cpu, job, tree)
                    if record["status"] != "licence":
                        break
                    self.licence_retries += 1
                    log(f"worker {index}: licence problem for {job.tag}, attempt {attempt}; waiting")
                    time.sleep(30 * attempt)
            finally:
                with self.busy_lock:
                    self.busy.discard(job.tag)
            record["licence_attempts"] = attempt
            self.emit(record)
            log(f"worker {index} cpu {cpu}: {job.tag} {record['status']} wall {record['wall_s']:.1f} s "
                f"cpu {record['user_s'] + record['sys_s']:.1f} s rss {record['max_rss_kb'] // 1024} MB")

    def syscall_once(self, index, cpu, job, tree):
        stem = self.workdir / "calls" / job.tag
        stem.parent.mkdir(exist_ok=True)
        out_file, meta_file, log_file = f"{stem}.tmp", f"{stem}.meta", f"{stem}.log"
        for path in (out_file, meta_file):
            if os.path.exists(path):
                os.unlink(path)
        if job.channel == "top":
            if not self.args.hj1l_grow:
                tree.reset()
            script = tree.path / "exphj1l.wls"
            script_args = job.args
        else:
            script = self.runtree / "ew" / "expew.wls"
            script_args = job.args + [out_file]
        env = kernel_env(dict(self.base_env(), PPHJ_OLD_SCRIPT=str(script), PPHJ_OLD_ARGS=json.dumps(script_args),
                              PPHJ_OLD_META=meta_file))
        command = ["taskset", "-c", str(cpu), self.kernel, "-noinit", "-noprompt", "-script", str(driver("run_syscall.wl"))]
        load_start, started = list(os.getloadavg()), utc_now()
        measured = run_process(command, env, log_file, self.args.timeout)
        stdout = read_text(log_file)
        meta = parse_meta(meta_file)
        # The old bridge reads the two-loop result from the output file and the one-loop result from stdout.
        tokens = parse_stream(read_text(out_file)) if job.channel != "top" else parse_stream(stdout)
        status, values = classify(tokens)
        reason = None
        if measured["timed_out"]:
            status, values, reason = "timeout", None, f"killed after {self.args.timeout} s"
        elif status != "ok":
            stdout_status, _ = classify(parse_stream(stdout))
            if looks_like_licence_problem(stdout) and not meta:
                status, reason = "licence", stdout[-300:]
            elif stdout_status == "nan" or meta.get("error") or "Error" in stdout:
                status, reason = "error", meta.get("error") or stdout[-300:]
            else:
                reason = stdout[-300:]
        record = {
            "type": "eval", "point_id": job.point_id, "channel": job.channel, "mode": "syscall", "mass": job.mass,
            "args": job.args, "status": status, "failure_reason": reason, "values": values,
            "wall_s": measured["wall_s"], "user_s": measured["user_s"], "sys_s": measured["sys_s"],
            "max_rss_kb": measured["max_rss_kb"], "exit_code": measured["exit_code"],
            "voluntary_context_switches": measured["voluntary_context_switches"],
            "involuntary_context_switches": measured["involuntary_context_switches"],
            "kernel_boot_s": meta.get("boot_s"), "script_wall_s": meta.get("script_wall_s"),
            "script_cpu_s": meta.get("script_cpu_s"), "kernel_max_memory_bytes": meta.get("max_memory_bytes"),
            "worker": index, "cpu": cpu, "loadavg_start": load_start, "loadavg_end": list(os.getloadavg()),
            "started_utc": started,
        }
        if status == "ok" and not self.args.keep_logs:
            for path in (out_file, meta_file, log_file):
                if os.path.exists(path):
                    os.unlink(path)
        return record

    # -------------------------------------------------------------------------------------- persistent mode
    def persistent_worker(self, index, jobs):
        cpu = self.cpus[index]["cpu"]
        pending = list(jobs)
        tree = None
        if "top" in self.channels:
            tree = HJ1LTree(self.runtree / "hj1l", self.workdir / f"hj1l_worker{index}")
        generation = 0
        while pending:
            generation += 1
            done = self.persistent_kernel(index, cpu, pending, tree, generation)
            pending = pending[done:]
            if pending and done == 0 and generation > self.args.licence_attempts + len(jobs):
                log(f"worker {index}: giving up with {len(pending)} requests left")
                for job in pending:
                    self.emit(self.failed_record(job, index, cpu, "not_run", "kernel could not be started"))
                return

    def failed_record(self, job, index, cpu, status, reason):
        return {"type": "eval", "point_id": job.point_id, "channel": job.channel, "mode": "persistent",
                "mass": job.mass, "args": job.args, "status": status, "failure_reason": reason, "values": None,
                "wall_s": None, "user_s": None, "sys_s": None, "max_rss_kb": None, "worker": index, "cpu": cpu}

    def persistent_kernel(self, index, cpu, pending, tree, generation):
        """Start one kernel on the pending jobs; return how many of them are settled (ok or failed)."""
        stem = self.workdir / "kernels" / f"worker{index}_gen{generation}"
        stem.parent.mkdir(exist_ok=True)
        request_file, record_file, log_file = f"{stem}.requests", f"{stem}.records.jsonl", f"{stem}.log"
        out_dir = self.workdir / "calls"
        out_dir.mkdir(exist_ok=True)
        if os.path.exists(record_file):
            os.unlink(record_file)
        top = pending[0].channel == "top"
        with open(request_file, "w") as handle:
            for job in pending:
                fields = [job.tag] + job.args + ([] if top else [str(out_dir / f"{job.tag}.tmp")])
                handle.write(" ".join(fields) + "\n")
        extra = dict(self.base_env(), PPHJ_OLD_REQUESTS=request_file, PPHJ_OLD_RECORDS=record_file,
                     PPHJ_OLD_TIMEOUT=str(self.args.timeout),
                     PPHJ_OLD_CLEAR_CACHE="1" if self.args.clear_cache else "0")
        if top:
            tree.reset()
            extra.update(PPHJ_OLD_SCRIPT=str(tree.path / "exphj1l_persistent.wls"), PPHJ_OLD_HJ1L_DIR=str(tree.path),
                         PPHJ_OLD_HJ1L_RESET="0" if self.args.hj1l_grow else "1",
                         PPHJ_OLD_PRELOAD="none" if self.args.preload == "none" else "top")
        else:
            bosons = "".join(channel for channel in ("W", "Z") if channel in self.channels)
            extra.update(PPHJ_OLD_SCRIPT=str(self.runtree / "ew" / "expew_persistent.wls"),
                         PPHJ_OLD_PRELOAD="none" if self.args.preload == "none" else bosons)
        command = ["taskset", "-c", str(cpu), self.kernel, "-noinit", "-noprompt", "-script", str(driver("run_persistent.wl"))]
        load_start, started_utc = list(os.getloadavg()), utc_now()
        sink = open(log_file, "wb")
        started = time.monotonic()
        process = subprocess.Popen(command, stdout=sink, stderr=subprocess.STDOUT, env=kernel_env(extra), start_new_session=True)
        settled, offset, startup, finish = 0, 0, None, None
        last_progress = time.monotonic()
        watchdog = self.args.timeout + 300
        killed = None
        usage = None
        while True:
            pid, status, rusage = os.wait4(process.pid, os.WNOHANG)
            # Read complete new lines of the record file.
            try:
                with open(record_file) as handle:
                    handle.seek(offset)
                    chunk = handle.read()
            except OSError:
                chunk = ""
            lines = chunk.split("\n")
            complete, offset = lines[:-1], offset + len(chunk) - len(lines[-1])
            for line in complete:
                if not line.strip():
                    continue
                record = json.loads(line)
                last_progress = time.monotonic()
                if record["type"] == "startup":
                    startup = record
                elif record["type"] == "finish":
                    finish = record
                elif record["type"] == "request":
                    job = pending[settled]
                    assert record["id"] == job.tag, (record["id"], job.tag)
                    self.emit(self.persistent_record(job, record, index, cpu, out_dir, load_start, generation))
                    settled += 1
                    log(f"worker {index} cpu {cpu}: {job.tag} {record['status']} wall {record['wall_s']:.1f} s "
                        f"cpu {record['cpu_s']:.1f} s hwm {(record['vm_hwm_kb'] or 0) // 1024} MB")
            if pid:
                usage = rusage
                process.returncode = os.waitstatus_to_exitcode(status)
                break
            if time.monotonic() - last_progress > watchdog:
                killed = f"no record for {watchdog} s"
                os.killpg(process.pid, signal.SIGKILL)
                last_progress = time.monotonic()
            time.sleep(0.2)
        wall = time.monotonic() - started
        sink.close()
        stdout_tail = read_text(log_file, 600)
        problem = None
        if settled < len(pending):
            if startup is None and looks_like_licence_problem(stdout_tail):
                problem = "licence"
                self.licence_retries += 1
                log(f"worker {index}: licence problem at kernel start; waiting")
                time.sleep(30 * min(generation, 6))
            elif startup is None:
                problem = "kernel did not start: " + stdout_tail[-200:]
                time.sleep(10)
            else:
                # The kernel died or hung inside a request: that request has failed, the rest is retried.
                job = pending[settled]
                reason = killed or f"kernel exited with code {process.returncode}: {stdout_tail[-200:]}"
                self.emit(self.failed_record(job, index, cpu, "timeout" if killed else "crash", reason))
                log(f"worker {index}: {job.tag} {'hung' if killed else 'crashed the kernel'}")
                settled += 1
                problem = reason
        self.emit({
            "type": "kernel", "worker": index, "cpu": cpu, "generation": generation, "requests_settled": settled,
            "problem": problem, "wall_s": wall, "user_s": usage.ru_utime, "sys_s": usage.ru_stime,
            "max_rss_kb": usage.ru_maxrss, "exit_code": process.returncode,
            "involuntary_context_switches": usage.ru_nivcsw, "startup": startup, "finish": finish,
            "loadavg_start": load_start, "loadavg_end": list(os.getloadavg()), "started_utc": started_utc,
        })
        return settled

    def persistent_record(self, job, record, index, cpu, out_dir, load_start, generation):
        status, reason, values = record["status"], record.get("error"), record.get("values")
        file_values = None
        if job.channel != "top":
            out_file = out_dir / f"{job.tag}.tmp"
            # The derived script still writes the old result file through python3, as the fifo script did.
            # Its "\n" separators are literal backslash-n pairs in the python source, i.e. real newlines.
            file_status, file_values = classify(parse_stream(read_text(out_file)))
            if status == "ok" and file_status != "ok":
                status, reason = "malformed", f"result file: {file_status}"
            if status == "ok" and file_values != values:
                status, reason = "malformed", "result file differs from the kernel record"
            if out_file.exists() and not self.args.keep_logs:
                out_file.unlink()
        if status == "ok":
            check, _ = classify(values)
            if check != "ok":
                status, reason, values = "malformed", f"values: {check}", None
        elif status == "aborted":
            status = "error"
        # The kernel records no error text when TimeConstrained stops a request or the request ends without
        # form factors; name the reason as system-call mode does.
        if status == "timeout" and not reason:
            reason = f"time limit {self.args.timeout} s"
        elif status == "incomplete" and not reason:
            reason = "the request ended before the form factors were computed"
        if status != "ok":
            values = None
        return {
            "type": "eval", "point_id": job.point_id, "channel": job.channel, "mode": "persistent", "mass": job.mass,
            "args": job.args, "status": status, "failure_reason": reason, "values": values,
            "wall_s": record["wall_s"], "user_s": record["process_user_s"], "sys_s": record["process_sys_s"],
            "cpu_s": record["cpu_s"], "main_thread_user_s": record["main_thread_user_s"],
            "main_thread_sys_s": record["main_thread_sys_s"], "max_rss_kb": record["vm_hwm_kb"],
            "rss_kb": record["vm_rss_kb"], "peak_bytes_during": record["peak_bytes_during"],
            "mem_in_use_bytes": record["mem_in_use_bytes"], "session_max_bytes": record["session_max_bytes"],
            "marks": record["marks"], "families": record["families"], "transports": record["transports"],
            "index_in_kernel": record["index"], "kernel_generation": generation,
            "worker": index, "cpu": cpu, "loadavg_start": load_start, "loadavg_end": list(os.getloadavg()),
            "finished_utc": utc_now(),
        }

    # ------------------------------------------------------------------------------------------------ main
    def clean_view(self):
        """Remove boundary files that earlier runs left in the grid view (regular files; grid entries are links)."""
        removed = 0
        for family in ("Planar_EW1", "NP_EW1"):
            with os.scandir(self.runtree / "ew" / family / "BClist") as entries:
                for entry in entries:
                    if entry.is_file(follow_symlinks=False):
                        os.unlink(entry.path)
                        removed += 1
        return removed

    def run(self):
        if self.out_path.exists() and not self.args.append:
            for lock in self.cpu_locks:
                lock.unlink(missing_ok=True)
            raise SystemExit(f"{self.out_path} exists; pass --append or choose another --name")
        header = self.header()
        if self.args.clean_view:
            header["stale_boundary_files_removed"] = self.clean_view()
        self.emit(header)
        log(f"{len(self.jobs)} evaluations, mode {self.args.mode}, cpus {[c['cpu'] for c in self.cpus]}, "
            f"loadavg {header['host']['loadavg']}")
        threads = []
        if self.args.mode == "syscall":
            shared = queue.Queue()
            for job in self.jobs:
                shared.put(job)
            for index in range(len(self.cpus)):
                threads.append(threading.Thread(target=self.syscall_worker, args=(index, shared)))
        else:
            # Whole points are dealt round-robin, so that every kernel sees a similar mix of kinematics.
            # All evaluations of one point (channels, repetitions) go to the same kernel, in order: two
            # kernels must never work on the same point and channel at once (shared temporary files).
            shares = [[] for _ in self.cpus]
            owner = {}
            for job in self.jobs:
                if job.point_id not in owner:
                    owner[job.point_id] = len(owner) % len(shares)
                shares[owner[job.point_id]].append(job)
            for index, share in enumerate(shares):
                if share:
                    threads.append(threading.Thread(target=self.persistent_worker, args=(index, share)))
        started = time.monotonic()
        try:
            for thread in threads:
                thread.start()
            for thread in threads:
                thread.join()
        finally:
            for lock in self.cpu_locks:
                lock.unlink(missing_ok=True)
        self.emit({"type": "end", "wall_s": time.monotonic() - started, "licence_retries": self.licence_retries,
                   "loadavg": list(os.getloadavg()), "finished_utc": utc_now()})
        log(f"done in {time.monotonic() - started:.0f} s: {self.out_path}")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--points", type=pathlib.Path, required=True, help="point set (benchmarks/points/*.json)")
    parser.add_argument("--mode", choices=("syscall", "persistent"), required=True)
    parser.add_argument("--channels", default="Z,W", help="comma list out of Z, W, top (default Z,W: the order of the old plugin)")
    parser.add_argument("--name", required=True, help="name of the run (directory under --work)")
    parser.add_argument("--workers", type=int, default=8, help="concurrent kernels (at most 8 on this host)")
    parser.add_argument("--cpus", default="auto", help="'auto' or a comma list of logical CPUs to pin to")
    parser.add_argument("--timeout", type=int, default=700, help="per-evaluation limit in seconds (old grid filler: 700)")
    parser.add_argument("--preload", choices=("once", "none"), default="once",
                        help="persistent mode: load static data once per kernel (default) or per request as the original")
    parser.add_argument("--hj1l-grow", action="store_true",
                        help="top channel: let each worker's copy of the one-loop grid grow, as in the old "
                             "production, instead of resetting it before every evaluation")
    parser.add_argument("--clear-cache", action="store_true",
                        help="persistent mode: ClearSystemCache[] after each request (bounds the kernel's memory; "
                             "not what the old code did)")
    parser.add_argument("--ids", help="comma list of point ids to run (default: all)")
    parser.add_argument("--limit", type=int, help="run only the first N points")
    parser.add_argument("--repeat", type=int, default=1, help="evaluate the selected points this many times")
    parser.add_argument("--licence-attempts", type=int, default=6)
    parser.add_argument("--keep-logs", action="store_true", help="keep the per-call output of successful calls")
    parser.add_argument("--append", action="store_true", help="append to an existing results file")
    parser.add_argument("--clean-view", action="store_true",
                        help="first remove boundary files that earlier runs left in the grid view "
                             "(never while another two-loop run uses the same run tree)")
    parser.add_argument("--runtree", type=pathlib.Path, default=RUNTREE_DEFAULT)
    parser.add_argument("--work", type=pathlib.Path, default=WORK_DEFAULT)
    parser.add_argument("--kernel", default=os.environ.get("WOLFRAM_KERNEL"))
    args = parser.parse_args()
    if not args.kernel:
        raise SystemExit("set WOLFRAM_KERNEL (source SCRATCHPAD/ops/env.sh) or pass --kernel")
    if args.workers > 8:
        raise SystemExit("at most 8 concurrent kernels")
    channels = args.channels.split(",")
    if "top" in channels and len(channels) > 1:
        raise SystemExit("run the top channel in a run of its own")
    points = json.loads(args.points.read_text())["points"]
    if args.ids:
        wanted = args.ids.split(",")
        by_id = {point["id"]: point for point in points}
        points = [by_id[name] for name in wanted]
    if args.limit:
        points = points[: args.limit]
    points = points * args.repeat
    Runner(args, points).run()


if __name__ == "__main__":
    sys.exit(main())
