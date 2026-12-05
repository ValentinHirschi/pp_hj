// Test the Pyodide wheel of pp_hj under Node (24 or later): `just wasm-test`.
//
//   node scripts/wasm/test_wheel.mjs --pyodide DIR [--wheel WHEEL_OR_DIRECTORY] [options] [-- pytest arguments]
//
//   --pyodide DIR    a Pyodide distribution: the directory of pyodide.mjs (the npm package
//                    `pyodide`, or `pyodide config get dist_dir` of the build environment).
//                    Packages it lacks (numpy, micropip, pytest) are fetched from Pyodide's CDN
//                    once and kept there.
//   --wheel PATH     the wheel, or a directory with exactly one (default: dist)
//   --quick          leave out the off-node two-loop QCD transports (minutes)
//   --smoke          the smoke test only, without pytest
//   --report FILE    write what was measured as JSON
//
// What it does, in one Pyodide instance:
//   1. installs the wheel with micropip, numpy from the Pyodide distribution, no directory of the
//      host mounted and no environment variable of pp_hj set;
//   2. the smoke test, with nothing but the wheel in the file system: every case of g g > H g in
//      crates/pp_hj_py/tests/wasm/reference.json that is not marked slow, against its native
//      values (the closed forms |HEFT|^2, |top|^2, |bottom|^2 and 2Re(top HEFT*); the electroweak
//      terms 2Re(W HEFT*), 2Re(Z HEFT*) and |EW|^2; the 13 points of the notebook's W and Z scan;
//      2Re(ytqcd top*) and 2Re(qcd2l qcd1l*) at two shipped QCD nodes);
//   3. copies crates/pp_hj_py/tests and data/cache/qcd to the same places below /repo (the tests
//      find the repository three directories above their own) and runs pytest there: the part of
//      the Python suite that makes sense in a browser (the rest is skipped with a reason, marker
//      `native`) and the tests of this build, tests/wasm. scripts/wasm/export_notebook.py goes
//      there too: it names the release of HEPKit the browser page installs for its Feynman
//      graphs, which one test installs from PyPI next to pp_hj (skipped if PyPI is out of reach).
// Pyodide gets an interrupt buffer, as a notebook page gives it, and a second thread (a worker)
// writes an interrupt into it a given time after a test asks: the interrupt tests are real. The
// module is told to abort on any attempt to start a thread (PP_HJ_ABORT_ON_THREAD), so a run that
// ends at all has started none.
//
// A test can run Python in a Pyodide of its own with a time limit (`pp_hj_wasm_harness.isolated`):
// a second Node process of this script (`--isolated`, the Python on its standard input, the wheel
// installed, the same abort on a thread), which is ended when the limit passes. That is for calls
// that could wait for ever: Pyodide has one thread, and nothing inside it can end such a call.
//
// The exit code is 0 only if everything passed.
import { spawnSync } from "node:child_process";
import { createHash } from "node:crypto";
import { readFileSync } from "node:fs";
import { readFile, readdir, stat, writeFile } from "node:fs/promises";
import path from "node:path";
import { fileURLToPath, pathToFileURL } from "node:url";
import { Worker } from "node:worker_threads";

const root = path.resolve(path.dirname(fileURLToPath(import.meta.url)), "..", "..");
const argv = process.argv.slice(2);
const separator = argv.indexOf("--");
const own = separator < 0 ? argv : argv.slice(0, separator);
const pytestExtra = separator < 0 ? [] : argv.slice(separator + 1);
const flag = (name) => own.includes(name);
const option = (name, fallback) => (own.includes(name) ? own[own.indexOf(name) + 1] : fallback);
const dist = option("--pyodide", process.env.PYODIDE_DIST_DIR);
if (!dist) {
  console.error("usage: node scripts/wasm/test_wheel.mjs --pyodide DIR [--wheel WHEEL_OR_DIRECTORY] [--quick] [--smoke] [--report FILE] [-- pytest arguments]");
  process.exit(2);
}
let wheelPath = path.resolve(option("--wheel", path.join(root, "dist")));
if ((await stat(wheelPath)).isDirectory()) {
  const wheels = (await readdir(wheelPath)).filter((name) => /^pp_hj-.*-pyemscripten_\d+_\d+_wasm32\.whl$/.test(name));
  if (wheels.length !== 1) {
    console.error(`expected exactly one pp_hj Pyodide wheel in ${wheelPath}, found ${wheels.length}: run \`just wasm-wheel\``);
    process.exit(2);
  }
  wheelPath = path.join(wheelPath, wheels[0]);
}

const started = performance.now();
const seconds = () => ((performance.now() - started) / 1000).toFixed(1);
const { loadPyodide } = await import(pathToFileURL(path.join(path.resolve(dist), "pyodide.mjs")).href);
const pyodide = await loadPyodide({ indexURL: path.resolve(dist) + path.sep });

if (flag("--isolated")) {
  // the Pyodide of one test: the wheel, then the Python given on standard input
  const code = readFileSync(0, "utf8");
  await pyodide.loadPackage(["numpy", "micropip"], { messageCallback: () => {} });
  pyodide.FS.writeFile("/" + path.basename(wheelPath), await readFile(wheelPath));
  pyodide.globals.set("WHEEL_URI", "emfs:/" + path.basename(wheelPath));
  await pyodide.runPythonAsync(`
import os
import micropip
await micropip.install(WHEEL_URI)
os.environ["PP_HJ_ABORT_ON_THREAD"] = "1"
`);
  let status = 0;
  try {
    await pyodide.runPythonAsync(code);
  } catch (error) {
    console.error(String(error));
    status = 1;
  }
  const attempts = pyodide.runPython("from pp_hj import _pp_hj; _pp_hj._thread_start_attempts()");
  if (attempts !== 0) {
    console.error(`attempts to start a thread: ${attempts}`);
    status = 1;
  }
  process.exit(status);
}

// An interrupt buffer, as a page sets it for its interrupt button, and a thread that writes
// SIGINT (2) into it after a delay: the main thread is inside Python and cannot.
const interrupt = new Uint8Array(new SharedArrayBuffer(1));
pyodide.setInterruptBuffer(interrupt);
const control = new Int32Array(new SharedArrayBuffer(8)); // [0]: the armed delay in ms (0: idle, negative: stop)
const worker = new Worker(
  `const { workerData } = require("node:worker_threads");
   const { control, interrupt } = workerData;
   for (;;) {
     Atomics.wait(control, 0, 0);
     const delay = Atomics.exchange(control, 0, 0);
     if (delay < 0) break;
     Atomics.wait(control, 1, 0, delay);
     Atomics.store(interrupt, 0, 2);
   }`,
  { eval: true, workerData: { control, interrupt } },
);
worker.unref();

const measured = {};
const expected = { threadAttempts: 0 };
pyodide.registerJsModule("pp_hj_wasm_harness", {
  // write an interrupt `ms` milliseconds from now
  interrupt_after: (ms) => {
    Atomics.store(control, 0, Math.max(1, Math.round(ms)));
    Atomics.notify(control, 0);
  },
  heap_bytes: () => pyodide._module.HEAP8.length,
  record: (name, value) => {
    measured[name] = value;
  },
  expect_thread_attempts: (count) => {
    expected.threadAttempts += count;
  },
  // run Python in a Pyodide of its own (another process of this script), ended after `limit`
  // seconds: {status, timed_out, output}
  isolated: (code, limit) => {
    const done = spawnSync(process.execPath, [fileURLToPath(import.meta.url), "--pyodide", dist, "--wheel", wheelPath, "--isolated"], {
      input: code,
      encoding: "utf8",
      timeout: limit * 1000,
      killSignal: "SIGKILL",
      maxBuffer: 1 << 26,
    });
    return pyodide.toPy({
      status: done.status ?? -1,
      timed_out: done.error?.code === "ETIMEDOUT",
      output: (done.stdout ?? "") + (done.stderr ?? "") + (done.error && done.error.code !== "ETIMEDOUT" ? String(done.error) : ""),
    });
  },
});

await pyodide.loadPackage(["numpy", "micropip"], { messageCallback: () => {} });
const wheel = await readFile(wheelPath);
const wheelName = path.basename(wheelPath);
const sha256 = createHash("sha256").update(wheel).digest("hex");
pyodide.FS.writeFile("/" + wheelName, wheel);
console.log(`Pyodide ${pyodide.version} under Node ${process.version}; ${wheelName}, ${wheel.length} bytes, sha256 ${sha256}`);

const reference = await readFile(path.join(root, "crates/pp_hj_py/tests/wasm/reference.json"), "utf8");
pyodide.globals.set("WHEEL_URI", "emfs:/" + wheelName);
pyodide.globals.set("REFERENCE_JSON", reference);
const smokeFailures = (
  await pyodide.runPythonAsync(`
import json, math, os, time
import micropip
start = time.perf_counter()
await micropip.install(WHEEL_URI)
installed = time.perf_counter() - start
import pp_hj_wasm_harness as harness
start = time.perf_counter()
import pp_hj
print(f"installed in {installed:.1f} s, imported in {time.perf_counter() - start:.2f} s: pp_hj {pp_hj.version()}, {pp_hj.build_info()}, heap {harness.heap_bytes() / 2**20:.0f} MiB")
harness.record("micropip.install [s]", installed)
harness.record("heap after import [MiB]", harness.heap_bytes() / 2**20)

# nothing of the host is mounted and nothing names a grid: the wheel alone
assert not os.path.exists("/repo") and not any(name.startswith("PP_HJ") for name in os.environ)
reference = json.loads(REFERENCE_JSON)
failed = []
calculator = pp_hj.Calculator(qcd=pp_hj.QcdOptions(nf=4))
print("smoke test: the wheel alone against the native values")
for case in reference["cases"]:
    if case.get("slow") or case["process"] != "g g > h g":
        continue
    began = time.perf_counter()
    try:
        out = calculator.evaluate(s=case["s"], t=case["t"], terms=case["terms"], process=case["process"], detailed=True)
    except Exception as error:
        print(f"  FAILED  {case['name']}: {type(error).__name__}: {str(error)[:400]}")
        failed.append(case["name"])
        continue
    took = time.perf_counter() - began
    for term in case["terms"]:
        worst, good = 0.0, True
        for k, (want, want_error) in enumerate(zip(case["values"][term], case["errors"][term])):
            got, got_error = float(out["values"][term][k]), float(out["errors"][term][k])
            worst = max(worst, abs(got - want) / abs(want))
            good = good and math.isfinite(got) and (got == want if term in case["exact"] else abs(got - want) <= got_error + want_error)
        rule = "bit for bit" if term in case["exact"] else "within the error estimates"
        print(f"  {'ok     ' if good else 'FAILED '} {term:20s} {len(case['s'])} points, {rule}, largest relative difference {worst:.1e}")
        if not good:
            failed.append(f"{case['name']}: {term}")
    print(f"          {case['name']}: {took:.1f} s, heap {harness.heap_bytes() / 2**20:.0f} MiB")
    harness.record(f"smoke: {case['name']} [s]", took)
del calculator
failed
`)
).toJs();
console.log(`smoke test: ${smokeFailures.length ? "FAILED: " + smokeFailures.join("; ") : "passed"} (${seconds()} s since the start)`);

let pytestCode = 0;
if (!flag("--smoke")) {
  // the repository skeleton the tests expect: their own directory, and the shipped QCD banks
  const copy = async (relative, keep) => {
    const source = path.join(root, relative);
    for (const entry of await readdir(source, { withFileTypes: true, recursive: true })) {
      if (!entry.isFile() || !keep(entry.name) || entry.parentPath.includes("__pycache__")) continue;
      const target = path.posix.join("/repo", path.relative(root, entry.parentPath).split(path.sep).join("/"));
      pyodide.FS.mkdirTree(target);
      pyodide.FS.writeFile(path.posix.join(target, entry.name), await readFile(path.join(entry.parentPath, entry.name)));
    }
  };
  await copy("crates/pp_hj_py/tests", (name) => /\.(py|json)$/.test(name));
  await copy("data/cache/qcd", (name) => name.endsWith(".pphj"));
  await copy("scripts/wasm", (name) => name === "export_notebook.py");
  await pyodide.loadPackage(["pytest"], { messageCallback: () => {} });
  const args = ["-p", "no:cacheprovider", "-p", "no:faulthandler", "-s", "-v", "-ra", "--durations=12", ...pytestExtra];
  if (!pytestExtra.some((argument) => !argument.startsWith("-"))) args.push("/repo/crates/pp_hj_py/tests");
  pyodide.globals.set("PYTEST_ARGS", pyodide.toPy(args));
  pyodide.globals.set("QUICK", flag("--quick"));
  console.log(`pytest ${args.join(" ")}`);
  pytestCode = pyodide.runPython(`
import os, sys
os.chdir("/repo/crates/pp_hj_py")
# any attempt of the module to start a thread aborts the run from here on
os.environ["PP_HJ_ABORT_ON_THREAD"] = "1"
if QUICK:
    os.environ["PP_HJ_WASM_QUICK"] = "1"
import pytest
int(pytest.main(list(PYTEST_ARGS)))
`);
}

const attempts = pyodide.runPython("from pp_hj import _pp_hj; _pp_hj._thread_start_attempts()");
const heap = pyodide._module.HEAP8.length / 2 ** 20;
const threadsOk = attempts === expected.threadAttempts;
measured["heap at the end [MiB]"] = heap;
measured["total [s]"] = (performance.now() - started) / 1000;
console.log("measured:");
for (const [name, value] of Object.entries(measured)) console.log(`  ${name}: ${typeof value === "number" ? value.toFixed(2) : value}`);
console.log(
  `attempts to start a thread: ${attempts} (${expected.threadAttempts} made by the tests on purpose)${threadsOk ? "" : "  FAILED"}`,
);
const ok = smokeFailures.length === 0 && pytestCode === 0 && threadsOk;
const summary = {
  ok,
  pyodide: pyodide.version,
  node: process.version,
  wheel: { name: wheelName, bytes: wheel.length, sha256 },
  smoke_failures: smokeFailures,
  pytest_exit_code: pytestCode,
  thread_start_attempts: attempts,
  thread_start_attempts_expected: expected.threadAttempts,
  measured,
};
const report = option("--report");
if (report) await writeFile(report, JSON.stringify(summary, null, 1) + "\n");
console.log(
  `${ok ? "PASSED" : "FAILED"}: Pyodide ${pyodide.version}, smoke ${smokeFailures.length ? "failed" : "passed"}, pytest exit code ${pytestCode}, ${seconds()} s, heap ${heap.toFixed(0)} MiB`,
);
Atomics.store(control, 0, -1);
Atomics.notify(control, 0);
process.exit(ok ? 0 : 1);
