#!/usr/bin/env python3
"""One measurement of the pp_hj Python module, in a fresh process (started by run_child of common.py).

Reads a JSON specification on standard input and prints one line "RESULT {json}".
Suites (spec["suite"]) and the quantity that each evaluates per phase-space point:

  heft   |HEFT|^2 (g g > H g, tree level)
  top    |top|^2 (g g > H g, finite-mt one loop)
  ew     2 Re(EW HEFT*) (g g > H g, W and Z exchange, two loops; HEFT included)
  ggh    every g g > H piece of the old interface (ew_heft_virtual; one call per point)
  qcd1l  2 Re(qcd1l qcd1l*) of the one-loop quark channels, per process
  qcd2l  2 Re(qcd2l qcd1l*) and |qcd1l|^2 of every subprocess: one point at a time, every piece, masters shared
  ff     complex form factors of one contribution (values for the stability comparison)

Kinds (spec["kind"]):
  time     per-point times: one point per call (threads = 1) and the whole batch (threads > 1)
  rss      peak resident memory of one fresh evaluation of the points
  values   the numbers themselves
"""

import json
import sys
import time
import traceback
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common  # noqa: E402

SUBPROCESSES = [
    "g g > h g",
    "d d~ > h g",
    "d~ d > h g",
    "d g > h d",
    "g d > h d",
    "d~ g > h d~",
    "g d~ > h d~",
]


def calculator(spec):
    import inspect

    import pp_hj

    options = {"precision_target": spec.get("target", 1e-5), "threads": spec.get("threads", 1)}
    if spec.get("banks"):
        options["banks"] = spec["banks"]
    if spec.get("default_banks") is not None:
        options["default_banks"] = spec["default_banks"]
    parameters = None
    if spec.get("parameters"):
        parameters = pp_hj.Parameters(**spec["parameters"])
    for name in ("qcd_banks", "qcd_region", "qcd_transport_charts", "qcd_transport_seconds"):
        if spec.get(name) is not None:
            options[name] = spec[name]
    transport = spec.get("transport", "default")
    if transport != "default":
        known = inspect.signature(pp_hj.Calculator.__init__).parameters
        key = next((k for k in ("qcd_transport", "qcd_transport_route", "transport") if k in known), None)
        if key is None:
            raise RuntimeError(f"this pp_hj has no transport keyword; cannot use transport={transport!r}")
        options[key] = transport
    return pp_hj.Calculator(parameters, **options)


def prepare_suite(calc, spec, points):
    """A zero-argument function that evaluates the points of one suite in one call (arrays are built beforehand)."""
    import numpy as np

    suite = spec["suite"]
    s = np.array([p["s"] for p in points])
    t = np.array([p["t"] for p in points])
    u = np.array([p["u"] for p in points]) if all("u" in p for p in points) else None
    alpha = [p.get("alpha_s") for p in points]
    alpha = np.array(alpha) if all(a is not None for a in alpha) else None
    kinematics = {"s": s, "t": t}
    if u is not None:
        kinematics["u"] = u
    if suite == "heft":
        return lambda: calc.evaluate(**kinematics, terms="|HEFT|^2", alpha_s=alpha, detailed=True)
    if suite == "top":
        return lambda: calc.evaluate(**kinematics, terms="top2", alpha_s=alpha, detailed=True)
    if suite == "ew":
        return lambda: calc.evaluate(**kinematics, terms="ew_heft", alpha_s=alpha, detailed=True)
    if suite == "ggh":
        return lambda: [calc.ggh("ew_heft_virtual") for _ in points]
    if suite == "qcd1l":
        return lambda: calc.evaluate(**kinematics, terms="|qcd1l|^2", process=spec["process"], detailed=True)
    if suite == "qcd2l":
        processes = spec.get("processes", SUBPROCESSES)
        terms = ["2Re(qcd2l qcd1l*)", "|qcd1l|^2"]
        return lambda: [calc.evaluate(**kinematics, terms=terms, process=p, detailed=True) for p in processes]
    raise ValueError(f"unknown suite {suite!r}")


def warm_up(calc, spec):
    """Build the engines (grid banks, compiled evaluators), so that the timed calls contain evaluation only.

    The warm-up point must not be a point of the measurement: pp_hj caches what it has evaluated (the QCD form
    factors of a point, the EW transport vectors). ``spec["warm_point"]`` names one; its cost is reported on its own.
    """
    call = prepare_suite(calc, spec, [spec.get("warm_point") or spec["points"][0]])
    started = time.perf_counter()
    call()
    return time.perf_counter() - started


def kind_time(spec):
    import resource

    started = time.perf_counter()
    calc = calculator(spec)
    startup = time.perf_counter() - started
    first = warm_up(calc, spec) if spec.get("warm", True) else None
    per_point = None
    repeats = spec.get("repeat", 1)
    replicas = spec.get("replicas", 1)  # a point evaluated this many times in one call: the call's Python overhead vanishes
    if spec["threads"] == 1:
        per_point = []
        chunk = spec.get("chunk", 1)  # points per call (>1 where the Python call costs more than the evaluation)
        groups = [spec["points"][i : i + chunk] for i in range(0, len(spec["points"]), chunk)]
        for _ in range(repeats):
            row = []
            for group in groups:
                call = prepare_suite(calc, spec, group * replicas)
                t0 = time.perf_counter()
                c0 = time.process_time()
                call()
                count = len(group) * replicas
                row.append(((time.perf_counter() - t0) / count, (time.process_time() - c0) / count))
            per_point.append(row)
        result = {
            "wall_s": [[w for w, _ in row] for row in per_point],
            "cpu_s": [[c for _, c in row] for row in per_point],
            "mode": "one point per call, one thread",
        }
    else:
        rows = []
        for _ in range(repeats):
            call = prepare_suite(calc, spec, list(spec["points"]) * replicas)
            t0 = time.perf_counter()
            c0 = time.process_time()
            call()
            rows.append((time.perf_counter() - t0, time.process_time() - c0))
        count = len(spec["points"]) * replicas
        result = {
            "wall_s": [w / count for w, _ in rows],
            "cpu_s": [c / count for _, c in rows],
            "batch_wall_s": [w for w, _ in rows],
            "mode": "whole batch per call",
        }
    usage = resource.getrusage(resource.RUSAGE_SELF)
    result.update(
        {
            "startup_s": startup,
            "first_call_s": first,
            "threads": spec["threads"],
            "n_points": len(spec["points"]),
            "peak_rss_bytes": usage.ru_maxrss * 1024,
            "ids": [p.get("id") for p in spec["points"]] if spec.get("chunk", 1) == 1 else [f"chunk{i}" for i in range(len(per_point[0]))] if per_point else [p.get("id") for p in spec["points"]],
            "warnings": list(getattr(calc, "warnings", [])),
        }
    )
    return result


def kind_rss(spec):
    """Peak memory of a process that evaluates the points once (one thread: the batch one by one)."""
    calc = calculator(spec)
    if spec["threads"] == 1:
        for p in spec["points"]:
            prepare_suite(calc, spec, [p])()
    else:
        prepare_suite(calc, spec, spec["points"])()
    return {"peak_rss_bytes": common.peak_rss_bytes(), "threads": spec["threads"], "n_points": len(spec["points"])}


def complex_rows(values):
    return [[[z.real, z.imag] for z in row] for row in values]


def kind_values(spec):
    import numpy as np

    calc = calculator(spec)
    s = np.array([p["s"] for p in spec["points"]])
    t = np.array([p["t"] for p in spec["points"]])
    u = np.array([p["u"] for p in spec["points"]]) if all("u" in p for p in spec["points"]) else None
    kin = {"s": s, "t": t}
    if u is not None:
        kin["u"] = u
    suite = spec["suite"]
    if suite == "ff":
        out = calc.form_factors(spec["contribution"], **kin, tolerance=spec.get("tolerance"))
        return {
            "values": complex_rows(out["values"]),
            "relative_errors": [float(x) for x in out["relative_errors"]],
            "failures": list(out["failures"]),
            "tolerance": float(out["tolerance"]),
        }
    if suite == "heft":
        out = calc.evaluate(**kin, terms="|HEFT|^2", detailed=True)
        return {
            "values": [float(x) for x in out["values"]["|HEFT|^2"]],
            "relative_errors": [float(x) for x in out["relative_errors"]["|HEFT|^2"]],
        }
    if suite == "qcd_ff":
        rows = []
        for p in spec["points"]:
            record = {"id": p.get("id"), "pieces": {}}
            for process in spec["processes"]:
                for piece, order in spec["requests"]:
                    out = calc.qcd_form_factors(
                        piece,
                        s=np.array([p["s"]]),
                        t=np.array([p["t"]]),
                        u=np.array([p["u"]]),
                        process=process,
                        eps_order=order,
                        plugin=True,
                    )
                    record["pieces"].setdefault(process, {}).setdefault(piece, {})[str(order)] = {
                        "values": complex_rows(out["values"])[0],
                        "errors": [float(x) for x in np.asarray(out["errors"])[0]],
                        "failure": out["failures"][0],
                    }
            rows.append(record)
        return {"points": rows}
    raise ValueError(f"unknown value suite {suite!r}")


def main():
    spec = json.load(sys.stdin)
    started = time.perf_counter()
    try:
        result = {"time": kind_time, "rss": kind_rss, "values": kind_values}[spec["kind"]](spec)
        result["seconds"] = time.perf_counter() - started
        result["loadavg"] = list(__import__("os").getloadavg())
        print("RESULT " + json.dumps(result))
    except Exception as error:  # reported to the parent, which records it
        print("RESULT " + json.dumps({"error": f"{type(error).__name__}: {error}", "trace": traceback.format_exc()[-1500:]}))


if __name__ == "__main__":
    main()
