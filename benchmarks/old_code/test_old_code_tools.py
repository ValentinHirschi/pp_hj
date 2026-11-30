#!/usr/bin/env python3
"""Regression tests for the collection and summary tools of the old-code baseline (no kernel is started).

Run from the repository root:  python3 -m unittest discover -s benchmarks/old_code -p 'test_*.py'
Only the Python standard library is used.
"""

import json
import pathlib
import shutil
import statistics
import sys
import tempfile
import types
import unittest

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import collect_reference  # noqa: E402
import run_benchmark  # noqa: E402
import summarize  # noqa: E402

VALUES = ["1e-14"] * 8


def evaluation(run, wall, cpu=None, index=None, cpu_id=7, generation=1, status="ok", **extra):
    """An evaluation entry as collect_reference stores it (persistent when `index` is given)."""
    cpu = wall if cpu is None else cpu
    entry = {"run": run, "status": status, "values": VALUES if status == "ok" else None, "wall_s": wall,
             "user_s": cpu * 0.9, "sys_s": cpu * 0.1, "max_rss_kb": 1024 * 300, "cpu": cpu_id}
    if index is not None:
        entry.update(index_in_kernel=index, kernel_generation=generation, peak_bytes_during=None, transports=None)
    else:
        entry.update(kernel_boot_s=1.3, script_wall_s=wall - 1.3)
    entry.update(extra)
    return entry


def repetition(mode, entry):
    rep = {"mode": mode, "identical_to_reference": True}
    rep.update(entry)
    return rep


def channel(mode, entries):
    """A channel block: the first entry is the reference, the others its repetitions."""
    block = {mode: entries[0]}
    if len(entries) > 1:
        block["repetitions"] = [repetition(mode, e) for e in entries[1:]]
    return block


def point(pid, stratum=None, **channels):
    out = {"id": pid, "matrix_elements": {}}
    if stratum:
        out["stratum"] = stratum
    out.update(channels)
    return out


class CheckSaTiming(unittest.TestCase):
    """The check_sa statistics are true medians over every evaluation of the reference run."""

    def setUp(self):
        # The persistent check_sa run (one kernel, --repeat 3): Z, W, Z, W, Z, W.
        z = [evaluation("cs_per", w, index=i) for w, i in ((31.06, 1), (26.91, 3), (28.28, 5))]
        w = [evaluation("cs_per", t, index=i) for t, i in ((31.03, 2), (28.86, 4), (28.80, 6))]
        # A repetition from another run must not enter the timing statistics.
        w.append(evaluation("other_run", 10.0, index=1, cpu_id=9))
        self.summary = collect_reference.summarise([point("check_sa", W=channel("persistent", w),
                                                          Z=channel("persistent", z))])

    def test_median_over_all_evaluations_of_the_reference_run(self):
        block = self.summary["timing"]["persistent"]["W"]
        self.assertEqual(block["n_evaluations"], 3)
        self.assertAlmostEqual(block["wall_s"]["median"], 28.86)
        self.assertAlmostEqual(block["first_evaluation_wall_s"]["median"], 31.03)
        self.assertEqual(self.summary["failures"]["persistent"]["W"]["n_evaluations"], 3)

    def test_w_plus_z_pairs_the_repeats_in_order(self):
        block = self.summary["timing"]["persistent"]["W+Z"]
        self.assertEqual((block["n_points"], block["n_evaluations"]), (1, 3))
        self.assertAlmostEqual(block["wall_s"]["median"], statistics.median([62.09, 55.77, 57.08]))

    def test_one_off_cost_is_paired_with_repeats_of_the_same_point(self):
        w = self.summary["timing"]["persistent"]["W"]["first_request_one_off"]
        z = self.summary["timing"]["persistent"]["Z"]["first_request_one_off"]
        self.assertEqual((w["n_kernels"], w["n_pairs"]), (1, 1))
        self.assertAlmostEqual(w["wall_s"]["median"], 31.03 - statistics.median([28.86, 28.80]))
        self.assertAlmostEqual(z["wall_s"]["median"], 31.06 - statistics.median([26.91, 28.28]))
        self.assertNotIn("wall_s_excluding_first_request_of_each_kernel", self.summary["timing"]["persistent"]["W"])

    def test_no_pair_without_a_repeated_point(self):
        # Two kernels, different points, no repeats: the first requests are counted, but no estimate is made
        # (comparing them with other points would measure the kinematics of the first points).
        results = [point(f"p{i}", W=channel("persistent", [evaluation("run", 100.0 - i, index=1 + i // 2,
                                                                       cpu_id=i % 2)])) for i in range(4)]
        one_off = collect_reference.summarise(results)["timing"]["persistent"]["W"]["first_request_one_off"]
        self.assertEqual((one_off["n_kernels"], one_off["n_pairs"]), (2, 0))


class OldTimeLimit(unittest.TestCase):
    def test_points_above_700_s_per_w_plus_z(self):
        results = [point("slow", "collinear", W=channel("syscall", [evaluation("s", 360.0)]),
                         Z=channel("syscall", [evaluation("s", 365.0)])),
                   point("fast", "bulk", W=channel("syscall", [evaluation("s", 30.0)]),
                         Z=channel("syscall", [evaluation("s", 30.0)]))]
        limit = collect_reference.summarise(results)["old_time_limit"]
        self.assertEqual(limit["limit_s"], 700.0)
        me = limit["syscall"]["per_w_plus_z_matrix_element"]
        self.assertEqual((me["n_points"], me["n_above"]), (2, 1))
        self.assertEqual(me["above"][0]["id"], "slow")
        self.assertEqual(limit["syscall"]["per_evaluation"]["W"]["n_above"], 0)


class Bootstrap(unittest.TestCase):
    STRATA = [{"name": "a", "n_in_table": 90, "definition": ""}, {"name": "b", "n_in_table": 10, "definition": ""}]

    def results(self, values_a, values_b):
        out = []
        for name, values in (("a", values_a), ("b", values_b)):
            for i, value in enumerate(values):
                out.append(point(f"{name}{i}", name, W=channel("persistent", [evaluation("r", value, index=i + 1)]),
                                 Z=channel("persistent", [evaluation("r", value, index=i + 1)])))
        return out

    def test_fixed_seed_and_plausible_standard_error(self):
        values_a = [10.0 + (7 * i) % 13 for i in range(40)]
        values_b = [100.0 + (11 * i) % 17 * 5 for i in range(20)]
        first = collect_reference.by_stratum(self.results(values_a, values_b), self.STRATA, ("W", "Z"))
        again = collect_reference.by_stratum(self.results(values_a, values_b), self.STRATA, ("W", "Z"))
        boot = first["population_weighted_mean"]["persistent"]["bootstrap"]
        self.assertEqual(boot, again["population_weighted_mean"]["persistent"]["bootstrap"])
        self.assertEqual((boot["seed"], boot["replicates"]), (collect_reference.BOOTSTRAP_SEED,
                                                              collect_reference.BOOTSTRAP_REPLICATES))
        # Standard error of a stratified mean: sqrt(sum_h share_h^2 var_h / n_h) (population variance, as
        # the bootstrap resamples the observed points).
        analytic = (0.9 ** 2 * statistics.pvariance([2 * v for v in values_a]) / len(values_a)
                    + 0.1 ** 2 * statistics.pvariance([2 * v for v in values_b]) / len(values_b)) ** 0.5
        self.assertAlmostEqual(boot["wall_s"]["se"] / analytic, 1.0, delta=0.05)
        low, high = boot["cpu_s"]["ci95"]
        self.assertLess(low, first["population_weighted_mean"]["persistent"]["cpu_s"])
        self.assertGreater(high, first["population_weighted_mean"]["persistent"]["cpu_s"])

    def test_constant_strata_have_no_uncertainty(self):
        boot = collect_reference.by_stratum(self.results([5.0] * 4, [9.0] * 3), self.STRATA,
                                            ("W", "Z"))["population_weighted_mean"]["persistent"]["bootstrap"]
        self.assertAlmostEqual(boot["cpu_s"]["se"], 0.0)


class TableComparison(unittest.TestCase):
    def test_true_median_and_counts(self):
        results = []
        for i, value in enumerate((1e-15, 2e-15, 3e-15, 4e-9)):
            entry = point(f"p{i}", "collinear" if value > 1e-10 else "bulk")
            entry["matrix_elements"] = {"ew_heft_over_table_minus_1": -value}
            results.append(entry)
        table = collect_reference.table_comparison(results, ["bulk", "collinear"])
        self.assertAlmostEqual(table["all"]["median"], 2.5e-15)
        self.assertEqual((table["all"]["n_above_1e-12"], table["all"]["n_above_1e-10"]), (1, 1))
        self.assertEqual(table["worst"]["id"], "p3")
        self.assertEqual(table["by_stratum"]["bulk"]["n"], 3)


class SummaryOutput(unittest.TestCase):
    def test_default_paths(self):
        self.assertEqual(summarize.summary_path(summarize.DEFAULT_REFERENCE), HERE / "SUMMARY.md")
        scratch = pathlib.Path("/nonexistent/scratch")
        self.assertEqual(summarize.summary_path(scratch), scratch / "SUMMARY.md")
        self.assertEqual(summarize.summary_path(scratch, pathlib.Path("x.md")), pathlib.Path("x.md"))

    def test_scratch_reference_does_not_touch_the_committed_summary(self):
        committed = HERE / "SUMMARY.md"
        before = committed.read_bytes()
        with tempfile.TemporaryDirectory() as tmp:
            tmp = pathlib.Path(tmp)
            shutil.copy(HERE.parent / "reference" / "check_sa.json", tmp / "check_sa.json")
            summarize.main(["--reference", str(tmp), "--sets", "check_sa", "--quiet"])
            self.assertTrue((tmp / "SUMMARY.md").exists())
            self.assertIn("check_sa", json.loads((tmp / "summary.json").read_text())["point_sets"])
            summarize.main(["--reference", str(tmp), "--sets", "check_sa", "--quiet",
                            "--summary-out", str(tmp / "other.md")])
            self.assertTrue((tmp / "other.md").exists())
        self.assertEqual(committed.read_bytes(), before)


class PersistentFailureReason(unittest.TestCase):
    def record(self, status):
        return {"status": status, "error": None, "values": None, "wall_s": 20.0, "process_user_s": 18.6,
                "process_sys_s": 1.2, "cpu_s": 19.8, "main_thread_user_s": 18.5, "main_thread_sys_s": 0.9,
                "vm_hwm_kb": 345324, "vm_rss_kb": 337248, "peak_bytes_during": 1, "mem_in_use_bytes": 1,
                "session_max_bytes": 1, "marks": {}, "families": [], "transports": [], "index": 1}

    def persistent_record(self, status, channel_name):
        runner = types.SimpleNamespace(args=types.SimpleNamespace(timeout=20, keep_logs=False))
        job = types.SimpleNamespace(point_id="mc200-07841", channel=channel_name, mass=80.385, args=["1", "-1"],
                                    tag=f"mc200-07841_{channel_name}")
        with tempfile.TemporaryDirectory() as tmp:
            return run_benchmark.Runner.persistent_record(runner, job, self.record(status), 0, 5, pathlib.Path(tmp),
                                                          [0.0, 0.0, 0.0], 1)

    def test_timeout_names_the_limit(self):
        for channel_name in ("W", "top"):
            record = self.persistent_record("timeout", channel_name)
            self.assertEqual(record["status"], "timeout")
            self.assertEqual(record["failure_reason"], "time limit 20 s")
            self.assertIsNone(record["values"])

    def test_incomplete_has_a_reason(self):
        self.assertTrue(self.persistent_record("incomplete", "top")["failure_reason"])


class WolframDrivers(unittest.TestCase):
    """The repository is Mathematica-free: the Wolfram drivers live outside it (PP_HJ_OLD_CODE_DRIVERS)."""

    def test_no_wolfram_language_file_in_the_repository_tree(self):
        repository = HERE.parents[1]
        found = [p for pattern in ("*.wl", "*.wls", "*.m", "*.nb", "*.mx") for p in repository.rglob(pattern)
                 if "target" not in p.parts and ".git" not in p.parts]
        self.assertEqual(found, [])

    def test_a_missing_driver_names_the_variable(self):
        with tempfile.TemporaryDirectory() as tmp:
            saved = run_benchmark.DRIVERS
            run_benchmark.DRIVERS = pathlib.Path(tmp)
            try:
                with self.assertRaises(SystemExit) as raised:
                    run_benchmark.driver("run_syscall.wl")
                self.assertIn("PP_HJ_OLD_CODE_DRIVERS", str(raised.exception))
                (pathlib.Path(tmp) / "run_syscall.wl").write_text("(* a driver *)")
                self.assertEqual(run_benchmark.driver("run_syscall.wl"), pathlib.Path(tmp) / "run_syscall.wl")
            finally:
                run_benchmark.DRIVERS = saved


if __name__ == "__main__":
    unittest.main()
