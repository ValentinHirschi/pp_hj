# pp_hj: full documentation

The reference for `pp_hj`. [README.md](README.md) has the overview, a short installation
and the examples.

> **Status:** [`docs/benchmark.pdf`](docs/benchmark.pdf) has the final benchmark against the
> old code. The two-loop quantum chromodynamics (QCD) amplitudes are available at any
> physical point; off the nodes of their boundary grid their master integrals are
> transported with RustFlow's single-pass kernel, about half a second per two-loop
> transport in the bulk of the grid and a few seconds in its corners and outside it.

`pp_hj` computes, for Monte Carlo use, the squared matrix elements of `g g > H g` and
`g g > H` that the old MadGraph plugin `higgsew` exposed:

- the Higgs effective theory (HEFT, infinite top mass),
- the one-loop QCD amplitude with the exact top-mass dependence ("top"),
- the two-loop mixed QCD-electroweak amplitude with light quarks, W and Z exchange
  ("EW", `EW = W + Z`),

and every square and interference of them (`|HEFT|^2`, `|top|^2`, `|EW|^2`,
`2Re(EW HEFT*)`, `2Re(top HEFT*)`, W-only, Z-only, coherent sums, ...), summed over
helicities or per helicity configuration, together with the complex helicity amplitudes,
to a relative precision you choose (default `1e-5`), with an error estimate at every
point. It also computes the pure-QCD one- and two-loop amplitudes with exact top- and
bottom-mass dependence of the MadGraph plugin `linlo_pp_hj` for `g g > H g`,
`q q~ > H g` and `q g > H q` with every orientation
([QCD with exact top and bottom masses](#qcd-with-exact-top-and-bottom-masses)). It is a
pure-Rust crate with a command-line tool and a Python module; no Mathematica, no
MadGraph and no Fortran are needed.

The old plugin was written for the computation of the next-to-leading-order QCD
corrections to the light-quark mixed QCD-electroweak contribution to Higgs boson
production in gluon fusion. The real-emission process `g g > H g` needs the two-loop
mixed QCD-electroweak amplitude, which the plugin decomposed on four tensor structures
whose form factors are combinations of canonical two-loop master integrals; these were
evaluated by transporting stored boundary values with their differential equations in
Mathematica (44 to 53 core-seconds per phase-space point for W and Z together in our
measurements). `pp_hj` reproduces the plugin's numbers (same tensor structures,
normalisations and coupling orders) and evaluates the masters with RustFlow's canonical
series kernel in Rust, with about 130 to 270 times fewer core-seconds per phase-space
point: 130 with the shipped point bank only, against the old code with a persistent
Mathematica kernel, up to 270 with the full grid, against the old code started
once per call (see [Performance and validation](#performance-and-validation)).

## Contents

- [The Symbolica licence](#the-symbolica-licence)
- [Installation](#installation): the Rust crate, the tests, the Python module
- [The grid](#the-grid): installing it (`pp_hj grids fetch`), growing it during runs,
  sharing it
- [Quick start: Rust, Python, command line](#quick-start)
- [Examples: a script and a marimo notebook](example/README.md)
- [QCD with exact top and bottom masses](#qcd-with-exact-top-and-bottom-masses)
- [Quantities and the old coupling orders](#quantities-and-the-old-coupling-orders)
- [Conventions](#conventions)
- [Parameters and mass ratios](#parameters-and-mass-ratios)
- [Precision target and error estimates](#precision-target-and-error-estimates)
- [Threads](#threads)
- [Caches: point banks and the compiled projection](#caches-point-banks-and-the-compiled-projection)
- [The browser build (WebAssembly)](#the-browser-build-webassembly): the Pyodide wheel, the
  notebook page, what differs from the native build, measurements, tests, known limits
- [Performance and validation](#performance-and-validation)
- [Dependencies](#dependencies)
- [Licence, acknowledgements and citation](#licence-acknowledgements-and-citation)

## The Symbolica licence

> **`pp_hj` uses [Symbolica](https://symbolica.io) (exact algebra, multi-precision
> arithmetic, and the symbolic kernels of the electroweak engine and of the transports of
> the QCD master integrals). Symbolica has its own licence terms.**
>
> - **Request a licence on the Symbolica website, <https://symbolica.io>.** A licence is
>   **free for one core** (one Symbolica thread).
> - For **multicore use** (several threads, or several `pp_hj` processes at a time, as
>   in parallel Monte Carlo jobs) **request a trial licence** on the same website; its
>   terms can be renewed.
> - Set the licence key in the environment of every process that uses `pp_hj` (shell,
>   batch job script, notebook server), before `pp_hj` starts:
>
>   ```sh
>   export SYMBOLICA_LICENSE=<your licence key>
>   ```
>
> - Check what `pp_hj` sees with `pp_hj licence`, `pp_hj.licence_status()` (Python) or
>   `pp_hj::calculator::licence_status()` (Rust).

**Without a licence key** Symbolica runs restricted: at the time of writing its notice
says *non-commercial use only, limited to one Symbolica thread per user*. Symbolica
enforces this with a per-user lock file (in Symbolica's per-user lock directory, or in
`$SYMBOLICA_LOCK_DIR` if set), and it aborts any second thread or process of the same
user that tries to use it. `pp_hj` applies the same rule itself, so that you get an
error instead of a crash:

- The first thread of a process that uses Symbolica (deriving the parameters, building a
  calculator, building or using the electroweak engine) becomes the owner. Any other
  thread that tries gets `Error::Unsupported` (in Python the exception
  `pp_hj.LicenceError`, a subclass of both `pp_hj.UnsupportedError` and `RuntimeError`),
  naming `SYMBOLICA_LICENSE` and the one-thread rule, before Symbolica is touched. When
  the owner thread exits, the next thread can become the owner; a thread that asks while
  the owner is exiting waits for it (up to 50 ms), so a calculator built in a worker
  thread can be used right after joining the worker (also on CPython 3.10 to 3.12, whose
  `Thread.join()` returns before the thread has quite finished).
- HEFT and top-loop evaluations use no Symbolica per point: a calculator built on the
  owner thread evaluates them from any thread, with all its `threads`.
- Electroweak evaluations run on the owner thread, on one thread whatever `threads` asks
  for (the calculator records a warning), and so do the transports of the QCD master
  integrals (one after the other).
- The rule holds **per user across processes**: while one unlicensed process of yours
  uses Symbolica, a second one cannot. On Linux `pp_hj` checks Symbolica's lock before
  its first use and returns the same error instead of letting Symbolica abort (best
  effort: a process that starts at the same moment can still make Symbolica abort; on
  other systems a second process aborts with Symbolica's notice *Cannot start another
  restricted Symbolica thread*). **Parallel Monte Carlo jobs, process pools and several
  notebooks or scripts at a time therefore need a licence.**
- `SYMBOLICA_LOCK_DIR`, if you set it (for example to keep separate jobs apart), must be a
  directory that only you can access: create it with `mktemp -d` or `chmod 700` it.
  Symbolica aborts on a directory that others can access; `pp_hj` checks the directory
  first and returns the licence error naming it.
- The command-line tool prints a notice on standard error (instead of Symbolica's notice
  on standard output, which would corrupt JSON and CSV output).

**The browser build** ([The browser build](#the-browser-build-webassembly)) asks for no key:
on WebAssembly Symbolica runs without one and `pp_hj.licence_status()` reports it licensed, so
the rules above are not what limits that build. It runs on one thread because the platform has
no more. The wheel and the page carry Symbolica's licence file
([Symbolica's licence in the wheel and the page](#the-notebook-page)).

## Installation

You need a Rust toolchain (edition 2024, `rust-version = 1.96`), a C compiler, `make` and
`m4` (GMP and MPFR are built from source by `gmp-mpfr-sys`), and git access to the
dependencies listed under [Dependencies](#dependencies). A first build takes about ten
minutes.

With [`just`](https://github.com/casey/just#installation), `just dev-install` in a checkout
does what the next sections describe: it builds `pp_hj` and `pp_hj_cache` in release mode,
creates `.venv` unless a virtual environment is active, installs maturin and numpy into the
environment, runs `maturin develop --release` there, and links the two tools from cargo's
target directory (`$CARGO_TARGET_DIR` if set) into the environment's `bin/`. Running it again
rebuilds what changed. `just --list` shows the other tasks: `just grids` (the grid,
`pp_hj grids fetch`), `just test`, `just examples` and `just notebook`, and the five `wasm-*`
recipes of [the browser build](#the-browser-build-webassembly), which has its own toolchain.

### Rust crate and command-line tool

In a checkout of the repository:

```sh
cargo build --release -p pp_hj --bins                # pp_hj, pp_hj_cache and pp_hj_qcd_systems
cargo run --release -p pp_hj --example quickstart
```

The binaries are `target/release/pp_hj`, `target/release/pp_hj_cache` and
`target/release/pp_hj_qcd_systems` (or under `$CARGO_TARGET_DIR/release`); the examples
below assume that directory is on your `PATH`.

To use the crate from another project, depend on it by git:

```toml
[dependencies]
pp_hj = { git = "https://github.com/valentinHirschi/pp_hj" }

# Cargo ignores the patch tables of dependencies, and every crate of the graph must
# resolve Symbolica from the community commit that HEPKit and RustFlow share: copy this.
[patch.crates-io]
symbolica = { git = "https://github.com/symbolica-dev/symbolica", rev = "4b15efef7baa286e41eddf02f72b1088eed0a26b" }
numerica = { git = "https://github.com/symbolica-dev/symbolica", rev = "4b15efef7baa286e41eddf02f72b1088eed0a26b" }
graphica = { git = "https://github.com/symbolica-dev/symbolica", rev = "4b15efef7baa286e41eddf02f72b1088eed0a26b" }
symbolica-typst-plugin = { git = "https://github.com/symbolica-dev/symbolica-typst-plugin", rev = "57b7455b37c30f4f87353c0073e49f5225e937ab" }
```

RustFlow's build script fingerprints the dependency graph that the embedding workspace
resolves, and finds that workspace's manifest through `RUSTFLOW_WORKSPACE_MANIFEST`.
Cargo reads the `.cargo/config.toml` of the project it builds, not those of its
dependencies, so set the variable in your project's `.cargo/config.toml`, as this
repository's own does:

```toml
[env]
# RustFlow fingerprints the dependency graph resolved by the workspace that embeds it.
RUSTFLOW_WORKSPACE_MANIFEST = { value = "Cargo.toml", relative = true }
```

The default features are `native` (GMP/MPFR and the threaded RustFlow engine),
`embedded-bank` (the shipped electroweak point bank, 14.9 MB, compiled into the library so
that no data files are needed at run time), `grid-archives` (`pp_hj grids fetch`, `install`
and `pack`) and `cli` (the command-line tools). A dependency declared with
`default-features = false` must name `native` or `wasm` itself:
[Cargo features](#cargo-features) has the list. The data of the QCD amplitudes and of their
differential equations (`data/qcd`, 9.0 MB) are always compiled in; the QCD point banks
are files (see [The grid](#the-grid)), unless the feature `embedded-qcd-bank` compiles the
44 shipped nodes in as well.

### Running the tests

```sh
export SYMBOLICA_LICENSE=<your licence key>     # see "The Symbolica licence"
cargo test --release -p pp_hj
```

builds and runs the default suite; the long validations against the old code's tables
are `#[ignore]`d and documented in the test files. libtest runs one test per hardware
thread at a time; four at a time,

```sh
RAYON_NUM_THREADS=4 cargo test --release -p pp_hj -- --test-threads 4
```

took about 9-11 minutes and 40 CPU-minutes once built, with cold evaluator caches (on our
384-thread host at a load of 450-550, other users' jobs included). Without a licence, run
the integration tests and the tools' unit tests one at a time, and make sure no other
process of yours uses Symbolica meanwhile (or give the tests a private
`SYMBOLICA_LOCK_DIR`, see above):

```sh
cargo test --release -p pp_hj --bins --test '*' -- --test-threads 1
```

(about 20 minutes and 30 CPU-minutes at a load of about 300). Tests that need several
Symbolica threads then skip themselves, run on one thread or check that the licence error
is returned. The library's own unit tests (`--lib`) need a licence: they share one
process, in which some of them hold Symbolica's one thread while others use it on threads
of their own.

### Python module

The Python module `pp_hj` is built with [maturin](https://www.maturin.rs) from
`crates/pp_hj_py` (pyo3 0.28 and numpy 0.28, stable ABI: one module for every
CPython >= 3.10). In a checkout of the repository, with bash or zsh:

```sh
python3 -m venv .venv
source .venv/bin/activate                     # fish: source .venv/bin/activate.fish
pip install maturin numpy pytest
cd crates/pp_hj_py
maturin develop --release                     # builds pp_hj and installs it into .venv
python -m pytest tests -v                     # with SYMBOLICA_LICENSE set, see above
```

`maturin develop` compiles the Rust code (about ten minutes the first time) and
installs the module into the active virtual environment. Without a licence the tests
that need several Symbolica threads or processes are skipped. To build a wheel to
install elsewhere instead:

```sh
maturin build --release --out dist            # in crates/pp_hj_py
pip install dist/pp_hj-*.whl
```

The wheel (about 49 MB, of which 14.9 MB are the embedded electroweak point bank and
9.0 MB the QCD data) depends only on numpy. It is a native wheel, without the QCD node banks
(see [The grid](#the-grid)). The wheel for the browser is built by `just wasm-wheel`
([The browser build](#the-browser-build-webassembly)).

A wheel holds Symbolica, compiled into its module, and a copy that is passed on should carry
the text of Symbolica's licence ([Symbolica's licence in the wheel and the page](#the-notebook-page)).
`just wasm-wheel` adds it by itself; `maturin build` does not. The same script adds it to a
native wheel, from the Symbolica source that cargo resolved, in the root of the checkout:

```sh
licence=$(cargo metadata --locked --format-version 1 | python3 scripts/wasm/symbolica_licence.py locate)
python3 scripts/wasm/symbolica_licence.py add crates/pp_hj_py/dist/pp_hj-*.whl "$licence"
```

## The grid

pp_hj ships small banks of master integrals: the electroweak bank, embedded in the library,
and 44 nodes per system and mass of the QCD grid in `data/cache/qcd` of a checkout. The
**grid** is the complete set of pre-filled point banks; with it the transports of the master
integrals are short everywhere. Two-loop QCD points away from the 44 shipped nodes need it.
A native wheel installed elsewhere does not carry those nodes and needs it for every two-loop
QCD piece. The browser wheel has the 44 nodes inside the library (cargo feature
`embedded-qcd-bank`) and cannot install the grid: there every two-loop QCD point off the nodes
is transported from them ([The browser build](#the-browser-build-webassembly)).

### The official package

There is one official grid, **`pp_hj-grids-v1.tar.zst`**, an asset of the release
[`grids-v1`](https://github.com/ValentinHirschi/pp_hj/releases/tag/grids-v1): 1.64 GB
(1,639,990,132 bytes), SHA-256
`bf0c5ee8ac782e5cb9b3f592c536d4aa0f0533b8ae28b6dc1f1fffd0039a35af`, 3.9 GB installed. It
holds the electroweak full grid (the two-loop mixed QCD-electroweak masters for W and Z,
65,376 records) and the QCD grid (the one- and two-loop QCD masters with exact top and
bottom masses, 41,800 points per system and mass). Its identity (name, URL, size, SHA-256
and the checksum of every file) is compiled into pp_hj (`pp_hj::grids::OFFICIAL`).

### Installing it

```sh
pp_hj grids fetch            # download, check, install; prints where it went
pp_hj grids status           # what is installed where
```

```python
import pp_hj
pp_hj.grids.fetch()          # the same from Python, with a live progress display
```

`pp_hj grids fetch` downloads the archive (with `curl`, resumed after an interruption),
checks its size and SHA-256, extracts it while hashing every file, checks every file
against the archive's `SHA256SUMS` and the identity compiled into pp_hj, opens every bank
(its family and fingerprint must be this build's), puts the files into place and deletes
the download (`--keep` keeps it). Nothing unchecked is ever put into place, and an
installation interrupted in its last step is finished by the next run (meanwhile runs refuse
the grid instead of reading half of it). It needs about
5.5 GB free while it runs (the archive and the extracted files) and took 85 s on our host
(the checks and the extraction about 16 s of it, 130 MB of memory). It installs into

* `$PP_HJ_CACHE_DIR` if that variable is set, else
* `~/.local/share/pp_hj/grids` (`$XDG_DATA_HOME/pp_hj/grids`), which pp_hj searches by
  default: no variable is needed afterwards.

`--dir DIR` installs elsewhere (then set `PP_HJ_CACHE_DIR=DIR` for the runs), `--from FILE`
uses a copy of the archive on disk instead of the download, `--url URL` a mirror. When the
official grid is installed already, `fetch` says so and downloads nothing (`--force`
installs it again). Ctrl-C stops it cleanly: the next run resumes the download.

**By hand.** The archive can also be downloaded by hand (or copied from a colleague) and
installed with the same checks:

```sh
curl -fL -C - -O https://github.com/ValentinHirschi/pp_hj/releases/download/grids-v1/pp_hj-grids-v1.tar.zst
sha256sum pp_hj-grids-v1.tar.zst      # bf0c5ee8ac782e5cb9b3f592c536d4aa0f0533b8ae28b6dc1f1fffd0039a35af
pp_hj grids install pp_hj-grids-v1.tar.zst
```

or unpacked without pp_hj into any directory with 3.9 GB free, which pp_hj then reads
through `PP_HJ_CACHE_DIR`:

```sh
tar -I zstd -xf pp_hj-grids-v1.tar.zst -C /data/pp_hj       # or: zstd -dc ... | tar -xf - -C /data/pp_hj
cd /data/pp_hj/pp_hj-grids-v1 && sha256sum -c SHA256SUMS    # every file: OK
export PP_HJ_CACHE_DIR=/data/pp_hj/pp_hj-grids-v1          # also in your shell profile
```

From Python, set the variable before the first `Calculator`, or give the files explicitly
(`Calculator(banks=[...], qcd_banks=[...])`; on the command line `--bank FILE` and
`--qcd-bank DIR`).

### Status and checks

```sh
pp_hj grids status           # location, identity (official; or enhanced: base, records added),
                             # records per bank (base and grown), disk use, quick checks
pp_hj grids verify           # the SHA-256 of every file; --deep also decodes every record (minutes)
```

`pp_hj.grids.status()` and `pp_hj.grids.verify(deep=False)` return the same as dicts that
display as tables in marimo and Jupyter; every `grids` command takes `--json`. `pp_hj bank`
lists the electroweak banks a calculator loads.

### How the grid fills during runs

Growth is off by default. With **`grow_grid`** (`Calculator(grow_grid=True)`,
`pp_hj eval --grow-grid`, Rust `CalculatorBuilder::grow_grid(true)`) both engines keep their
useful transported results, so that later points of the run, and later runs, start nearer:

* **QCD.** A transported two-loop master vector becomes a record of the grown QCD bank of
  its loop mass, with its per-coefficient errors, its root sheets and its provenance (pp_hj's
  version and commit, the source record, the path and its Taylor charts). These rules decide
  (`pp_hj::masters::grow`), and a guarantee covers what the records are used for:
  * *usefulness*: only a transport that built at least 4 Taylor charts is kept (the nearest
    record of its cell was far). A target next to a node or to a grown record takes one or
    two charts and adds nothing, so the grown records stay apart and their number is bounded
    by the region a run explores, not by its number of points. One-loop vectors (a few
    milliseconds to transport) and vectors at masses other than the grid's are not kept.
    Measured on the official grid (`g g > H g`, two-loop pieces, 8 threads,
    `examples/grid_growth.rs`): along `example/steer.py`'s line (200 points, `z = 0.37`)
    9 of 400 two-loop transports were kept, and running the line again took 14 % fewer
    Taylor charts; over 1,000 random points (`sqrt(s)` 300-3000 GeV, `z` 0.05-0.95) about
    0.1 records per point were kept (98 records, 3.3 MB), after which new points took 5 %
    fewer charts than on the official grid alone and revisited points 15 % fewer.
    A calculator keeps at most 10,000 records (512 MiB); Rust programs can change the rule
    (`CalculatorBuilder::growth_rule`).
  * *accuracy*: the transport ran at the default target (1e-16, whatever precision the
    caller asked for) and met it; the record claims at least the grid's standard of verified
    digits (17 for the two-loop top bank, 11 for the bottom one); and no master's largest
    error exceeds 1e6 times the official accuracy of that master (the official banks give
    every coefficient of a master the error `rho` times its largest coefficient, `rho` =
    4.6e-25 for the two-loop top bank, 1.8e-20 for the bottom one). A transported vector
    carries the errors of its official source along its path, 4e3 to 1.4e7 times `rho`
    (median 8e4) in a random scan, whatever the transport's own target, so no grown record
    is as accurate as an official one; this test drops the noisiest few per cent. Grown
    records below the standard are ignored when read, and every grown record read is
    checked against its accuracy claim.
  * *away from the singular loci*: no record within 0.01 in `z` of `z = 1/2` or
    `z = (3 -+ sqrt 3)/6`. There the masters cancel: a target next to the locus transported
    from a grown record comes out far less accurate than from the official grid (13 to 190
    times larger errors, enough to miss the default precision), although the record's own
    errors look like any other's.
  * *through complex kinematics*: a vector served that way (a target in a cell without a
    record, see **Cells without a record** below) is kept under the same rules but the
    excess test: its path ends at the real target, and the record gives later targets of
    that cell a real path instead of another bridge (at 346.5 GeV, `z = 0.0051`, next to the
    top threshold: 5 charts instead of 28, the values within the errors of the official
    ones). Its errors carry the official source's, amplified across the locus (there 2.8e7
    times `rho`), as do those of the official banks' own alternative in that cell, also a
    path through complex kinematics. Its provenance names the loci the path passed.
  * *the guarantee*: whatever a grown layer holds, a point that misses its precision target
    (or fails) while grown records are in use is evaluated again from the official banks
    alone, and every term of it that misses the target takes the official value when that
    meets the target or is more accurate; the same holds form factor by form factor for the
    form factors and finite remainders (`pp_hj qcd-form-factors`, `qcd_form_factors`) and
    pole by pole for the pole check. A value served from grown records is therefore kept only
    when it meets the requested precision, and grown records never turn a term the official
    grid serves within the target into a miss.
* **Electroweak.** The engine's verified transport results, under its own write-back rule: at
  least 18 verified digits, a separation from the records of the same chamber, at most
  50,000 records per calculator.

The records go into the grid's **grown layer** `<grid>/grown/`
(`grown_planar.pphj`, `grown_nonplanar.pphj`, `qcd/qcd-2l-top.pphj`,
`qcd/qcd-2l-bottom.pphj`), or into a directory of your choice with `grown_dir`
(`Calculator(grown_dir=...)`, `--grown-dir DIR`, `CalculatorBuilder::grown_dir`), for
example next to a grid installed read-only. The calculator writes them at the end of every
evaluation (also one interrupted with Ctrl-C, in Python and on the command line) and on
`calc.save_grid()`, under the layer's lock (electroweak records appended, QCD records merged
and the file replaced atomically), so Monte Carlo jobs may grow the same grid at once; growth
needs a file system with file locks and says so when the calculator is built. Every run reads the grown layer, growth on or off; without grown
records the results are those of the grid alone, bit for bit. `pp_hj grids status` counts
the grown records. `grow_bank` (Python, Rust) is the same switch under its earlier name,
and `pp_hj eval --grow-bank DIR` stands for `--grow-grid --grown-dir DIR`.

```sh
pp_hj --threads 8 eval points.json --process "d g > h d" --term "2Re((ytqcd+ytmt) top*)" --grow-grid
```

```python
calc = pp_hj.Calculator(threads=8, grow_grid=True)   # grown records go to <grid>/grown
calc.evaluate(s=s, t=t, terms="2Re(qcd2l qcd1l*)")   # written when the call returns
calc.save_grid()                                      # what was written, and the growth counts
```

### Packing and sharing an enhanced grid

```sh
pp_hj grids pack --output my-grid.tar.zst --description "the 2 TeV scan" --author "A. Name"
pp_hj grids pack --output my-records.tar.zst --grown-only      # the grown records alone
```

`pp_hj grids pack` (Python: `pp_hj.grids.pack("my-grid.tar.zst", description=...)`) writes,
at any point, an archive of the current grid (with `--grown-dir DIR`, `grown_dir=`, the grown
layer of runs that grew a grid they could not write to): by default the **full** grid, the base banks
with the grown records merged in (at a point present in both, the more accurate record), in
the layout of the official package; with `--grown-only` an **overlay** of the grown records
alone, small, which installs on top of the same base grid. The archive holds the manifest
`PP_HJ_GRID.json` (the base grid's identity, the records per bank and those added, the
provenance of the grown records, pp_hj's version and commit, your description and author),
`README.txt` and `SHA256SUMS`. It is deterministic: sorted entries, a fixed time, owner
`0:0` and fixed modes, multithreaded zstd (`--level`, default 12; `--zstd-threads`, which
do not change the bytes), so the same records give the same bytes. For the whole pack the base
grid is pinned (an installation waits for it; every base file is hashed again against
`SHA256SUMS`) and the grown layer's lock is held, so runs that grow the grid wait and the
snapshot is consistent; every grown record is decoded and checked first. A pack needs a base
grid its recipients can have (the official grid, or one installed from an archive). It
prints the size, the SHA-256 and the command the recipient runs.

### Installing a shared grid

```sh
pp_hj grids install my-grid.tar.zst --sha256 <the SHA-256 you were given>
pp_hj grids install https://example.org/my-records.tar.zst
```

`pp_hj grids install FILE|URL` (Python: `pp_hj.grids.install(path_or_url, sha256=None)`)
checks and installs any archive made by pp_hj as `fetch` does: the official package or a
full grid replaces the base grid (the grown layer stays), an overlay is merged into the
grown layer after checking that it extends the installed grid (records the base holds at
least as accurately are left out). It prints what it installed: the base, the records added
per bank, and who and what made it. Archives and URLs are treated as untrusted: only
`https://` and `http://` URLs are downloaded; every entry must belong to the layout of a grid
(no hidden files, nothing outside the banks, `SHA256SUMS`, `README.txt` and the manifests,
no two names that differ only in case) and stay within the extraction budgets (64 entries,
1 MiB per metadata file, 4 GiB per bank, 16 GiB in all, a zstd window of 128 MiB) before it is
written; every bank that is not an official file is decoded record by record, its accuracy
claims checked, and it must sit in its slot (family, loop mass of every record, principal
root sheets). A wrong SHA-256, a damaged or truncated archive, a foreign or damaged bank, a
forged accuracy claim, an empty grid and an overlay of another base grid are refused. Nothing
is installed then, and an installation that fails while it puts files into place puts the
previous grid back: runs never see a partial grid.

### Layout and manifests

```text
<grid>/                                     $PP_HJ_CACHE_DIR, or ~/.local/share/pp_hj/grids
  planar-full.pphj, nonplanar-full.pphj     electroweak masters (W, Z), schema version 1
  qcd/qcd-1l-top.pphj, qcd-1l-bottom.pphj   one-loop QCD masters (14), loop mass MT / MB, schema version 2
  qcd/qcd-2l-top.pphj, qcd-2l-bottom.pphj   two-loop QCD masters (447)
  GRID_MANIFEST.json, qcd/QCD_MANIFEST.json the official package's manifests
  PP_HJ_GRID.json                           the manifest of a packed grid (not in the official package)
  README.txt, SHA256SUMS
  grown/                                    the grown layer: runs with grow_grid, overlays
    grown_planar.pphj, grown_nonplanar.pphj
    qcd/qcd-2l-top.pphj, qcd/qcd-2l-bottom.pphj
  .pp_hj-grids/                             downloads, extraction and journal of an installation
```

pp_hj reads every `*.pphj` file at the top of the grid and of `grown/` (electroweak), and
the banks of `qcd/` and `grown/qcd/` (QCD), before the banks it ships. The formats of the
archives, of `PP_HJ_GRID.json` and of the grown layer are specified in
[docs/cache-format.md](docs/cache-format.md), section 15.

**Advanced: the bank tools.** `pp_hj_cache` works on single bank files: `merge` (files or
directories of `*.pphj` files into one file per family, the more accurate record at each
point), `append --to FILE` (fold job files into a shared file without rewriting it),
`compact` (remove superseded records), `verify`, `recover` (salvage the complete records of
a truncated file), `clean` (temporary files of killed jobs), `export-json` and
`import-json`. `Calculator.save_grown(directory, stem)` and `append_grown(...)` write a
calculator's grown electroweak records to files of your choice, and
`pp_hj.merge_banks(...)` and `pp_hj.verify_bank(...)` do the same from Python.
`pp_hj_cache help` lists the rest.

## Quick start

### Rust

```rust
use pp_hj::calculator::{Calculator, NamedTerm};
use pp_hj::matrix_element::{AlphaS, HelicitySelection};

fn main() -> pp_hj::Result<()> {
    // The pp_hj defaults (MH = 125, MT = ymt = 125 sqrt(23/12), MW = 80.385); see
    // "Parameters and mass ratios" for other inputs.
    let calculator = Calculator::new()?;
    let terms: Vec<NamedTerm> = ["GGGHEFT^2==2", "|top|^2", "ew2", "2Re(EW HEFT*)"]
        .iter()
        .map(|t| NamedTerm::parse(t))
        .collect::<pp_hj::Result<_>>()?;
    let points = calculator.invariants(vec![1.0e6], vec![-2.95745822106593405e5])?;
    let evaluation = calculator.evaluate_detailed(
        &terms,
        &points,
        AlphaS::Reference,
        HelicitySelection::Summed,
    )?;
    for (q, name) in evaluation.names.iter().enumerate() {
        println!(
            "{name} = {:e} +- {:.1e}",
            evaluation.values[q][0], evaluation.errors[q][0]
        );
    }
    Ok(())
}
```

This is `crates/pp_hj/examples/readme_api.rs`;
`crates/pp_hj/examples/quickstart.rs` (run with
`cargo run --release -p pp_hj --example quickstart`) also shows momenta, a strong
coupling per point, one helicity configuration and the complex amplitudes. The facade is
`pp_hj::calculator::Calculator` (builder: parameters, precision target, threads, banks,
electroweak engine options); the lower layers
(`matrix_element::MatrixElement`, the providers in `heft`, `top_loop`, `ew`, and `ggh`
for `g g > H`) are public as well. `cargo doc -p pp_hj --no-deps` documents every item
(`target/doc/pp_hj/index.html`).

### Python

```python
import numpy as np
import pp_hj

calc = pp_hj.Calculator()                         # the defaults; inputs: pp_hj.Parameters
momenta = pp_hj.check_momenta()[None]               # shape (1, 4, 4): MadGraph's check point
out = calc.evaluate(momenta, terms=["|HEFT|^2", "GGGHQCD^2==2", "ew2", "ew_heft"], detailed=True)
print(out["values"]["ew_heft"], out["relative_errors"]["ew_heft"], out["point_met"])

s = np.array([1.0e6, 4.0e5]); t = np.array([-2.95745822106593405e5, -1.0e5])
print(calc.evaluate(s=s, t=t, terms="top2", alpha_s=[0.118, 0.13], helicity="+-+"))
print(calc.helicity_amplitudes(["heft", "top"], momenta))     # complex, shape (1, 8)
print(calc.form_factors("w", s=s, t=t)["values"])              # complex, shape (2, 4)
print(calc.ggh("heft_virtual"))                               # g g > H, GeV^2
ew_ref = pp_hj.Calculator(pp_hj.Parameters.electroweak_reference())  # MH = 125.09, MT = 173 GeV
print(ew_ref.ggh("ew_heft_virtual"))  # the electroweak g g > H pieces hold at these masses
```

`evaluate` takes momenta of shape `(n, 4, 4)` or `(n, 16)` or invariants `s`, `t`
(optionally `u`); `alpha_s` is None (the reference value), a number or one value per
point; `helicity` is None (summed), an index 0..7, a tuple `(l1, l2, l4)` or a pattern
such as `"+-+"`. It returns `{term: array}`, or with `detailed=True` the values,
absolute and relative error estimates, target flags and per-point failures. Type stubs
(`pp_hj/_pp_hj.pyi`) document every function. Errors raise `ValueError` (invalid
input), `pp_hj.KinematicsError` (a subclass of `ValueError`, naming the point),
`pp_hj.CacheError`, `pp_hj.AccuracyError`, `pp_hj.UnsupportedError`,
`pp_hj.LicenceError` (a subclass of both `pp_hj.UnsupportedError` and `RuntimeError`:
Symbolica is not licensed and another thread or process holds its allowance, or
`SYMBOLICA_LOCK_DIR` is unusable) or `OSError` (files).

**Progress, interruption, notebooks.** Every evaluation (`evaluate`, `form_factors`,
`qcd_form_factors`, `qcd_pole_check`, `helicity_amplitudes`, `ggh`) takes `progress=`: None
(the calculator's `progress`, by default none), True (a live display: one line on a
terminal with the stage, transports, Taylor charts, points and time left; a progress bar in
marimo; an updated line in Jupyter) or a callable that receives the state about ten times a
second (`pp_hj.progress`). Ctrl-C, or the interrupt button of marimo or Jupyter, stops a call
within about a second (one Taylor chart of a transport, one electroweak point, one QCD
form-factor point): the call raises `KeyboardInterrupt`, what finished stays in the caches,
and the calculator stays usable (the next call returns what an uninterrupted call returns).
Quick calls without a display (HEFT and the one-loop pieces at up to 64 points, `ggh`) run
inline, without the monitor's worker thread; Ctrl-C takes effect when they return.
Without a Symbolica licence, and in [the browser build](#the-browser-build-webassembly), the
work stays on the calling thread and the checks run from its own checkpoints: between points,
between the transports of an electroweak point, before every Taylor chart, and when a set-up
stage starts or ends (an engine or a transport kernel is built, coefficients are compiled), so
that a display names the stage before the thread is busy with it.

**What the first calls build.** Three things are built once, by the first call that needs
them, and that call is longer than every later one by what they take:

| what | built by | kept | took, natively on one core |
|---|---|---|---|
| the compiled coefficient functions of a subprocess at one or two loops | the first evaluation of a QCD piece of that subprocess and loop order | in [the evaluator cache](#the-compiled-projection) of the machine | 22 to 32 s for the two loops of `g g > H g`; 0.3 to 0.9 s for the two loops of a quark channel, less at one loop; 0.3 to 0.4 s to read those of `g g > H g` back |
| the electroweak engine of a calculator, and the compiled projection onto the form factors | the first evaluation of a calculator with the W or Z amplitudes; the projection by the first engine of a process | the engine by its calculator, the projection in the evaluator cache | 7 to 9 s with the compilation of the projection; 1.1 s when the projection is read back; 0.5 to 0.7 s for the engine alone |
| a transport kernel, one per loop order | the first QCD point of a process that is not a stored node, whichever calculator asks for it | by the process, for all its calculators; its exact data in the evaluator cache, from which later processes read it | 42 to 54 s at two loops on one thread, 11 to 17 s on 8 (the threads of the calculator that builds it); 0.12 s to read it back; nothing to speak of at one loop |

Importing pp_hj and making a calculator build none of them, and the one-loop closed forms
(HEFT, the top and bottom loops, the quark channels at one loop) need none. A set of
coefficient functions is compiled whole: the first two-loop piece of `g g > H g` that is asked
for pays for all of them, `ytmt` alone included. The numbers are from our loaded host
(2 x AMD EPYC 9754): each is one range over every native process we ran for it, at the
revision that added these messages (five with an empty evaluator cache, three on one thread
and two on eight, and two with a filled one), in its review, and at the revision that merged
them (five more with an empty cache, one of them without a licence, and four with a filled
one; one kernel on one thread and one on eight). The displays quote the same ranges.

A transport kernel belongs to the process, not to the calculator that asked for it first:
every calculator made later, with whatever options and threads, transports with the same
kernel, builds none and returns the same bits. A kernel is the exact data of its
differential equations, which depend on nothing of a calculator, and it is the same on
however many threads it was built (`crates/pp_hj/src/masters/kernel.rs`, whose tests compare
all it holds and what it transports for one thread and four; `tests/qcd_kernel_shared.rs`
has two calculators, two threads that ask at once, and a construction that is cancelled:
the next transport then builds the kernel). So a script or a notebook cell
that makes a new calculator at every run pays for the kernel at its first run only. The cell
of the example notebook that evaluates at two nodes, changed to points next to them
(`nodes_s = np.array([990.0, 2001.0]) ** 2`, then 995 and 992 GeV) and run three times with
the cell after it, natively on the 44 shipped nodes: with `threads=8` the three runs took
13.5, 1.1 and 1.5 s, the first of them 11.2 s for the two-loop kernel; before the kernels
were shared the second and third took 12.6 and 13.0 s, 11.5 s of each for a kernel of their
own. On one thread they took 44.5, 1.8 and 2.3 s, after 89.2 s (two kernels: the cell's
calculator and the notebook's), 46.3 and 47.2 s, and the process was at 460 MiB after each
run instead of 643 MiB. The values of the three runs are the same bit for bit before and
after, and on one thread and eight. The kernel is not given back when its calculator is
dropped: it stays with the process until it ends. The same holds for the differential
equations of the general route (`qcd_transport="general"`), which are prepared once per
process for each loop order, with the mass ratio as a coordinate and at each of the grid's two
masses (six routes at most).

**The kernel between processes.** A construction keeps the kernel's exact data, RustFlow's
prepared connection of the system, in the evaluator cache (`transport-kernel-qcd-2l-<key>.bin`,
6.9 MB; 2.9 kB at one loop), and the first transport of a later process that needs the kernel
reads it from there and makes the kernel from it, without parsing the equations
(`crates/pp_hj/src/masters/kernel_file.rs`; RustFlow's `PreparedAlgebraicConnection::to_bytes`
and `from_bytes`). The key of the file covers the shipped equations, the orders, the namespace
of the kernel's symbols, the Symbolica version, RustFlow's format version and source digest, and
the source that parses the equations; RustFlow checks the file's hash, version, source, key and
symbols, and the indices and bounds of its data, before it is used. A file that is missing or
refused costs only the construction, which replaces it, and `PP_HJ_EVALUATOR_CACHE=off` keeps
nothing. Files are written whole (a temporary file and a rename), a read marks its file as used,
and a store or a read removes the kernel files of another key that no process read for 30 days. The kernel read is the
kernel built, bit for bit (the tests of `crates/pp_hj/src/masters/kernel.rs` compare all it
holds and what it transports). The same cell as above, run once by a second process after a
first one that built the kernel, natively on the 44 shipped nodes (the node cell at 990 GeV,
with the one at 2001 GeV; peak resident memory of the process):

| second process | 1 thread | 8 threads |
|---|---|---|
| before (every process builds the kernel) | 55.4 s, 52.5 s of them the two-loop kernel; 468 MiB | 16.5 s, 14.5 s of them the kernel; 702 MiB |
| now (it reads the kernel) | 2.7 s, 0.12 s of them the read; 256 MiB | 1.8 s, 0.12 s of them the read; 374 MiB |

The first process took as long as before (77.8 against 80.8 s on one thread, the coefficient
functions compiled too), and the values of all eight processes were the same bit for bit. The
stage of the read says `read the two-loop transport kernel from the evaluator cache` and states
no duration.

While such a set-up stage runs, the state of the call has `stage = "setup"` and a sentence as
its `detail`: what is being built, that it is built once and for what, and what it took where
we measured it, for instance

```
compiling the two-loop coefficient functions of g g > H g for their first use, once on this machine (22 to 32 s in our measurements)
```

or, in a later process, `reading the compiled two-loop coefficient functions of g g > H g
from the evaluator cache for their first use, once per process`, or `building the two-loop
transport kernel on 8 threads, once on this machine (11 to 17 s in our measurements)`, and in a
later process `reading the two-loop transport kernel from the evaluator cache, once per
process`. The durations in these
sentences are our measurements, quoted so that a reader knows whether to expect a second or a
minute; they are no bounds. `once on this machine` is said where a file can be stored in the
evaluator cache; with the cache switched off, or a directory that cannot be made or written,
the sentence says `once per process`.

A terminal has one line, cut at its width, and the sentence is wider than most terminals: the
terminal display writes it once, whole, on a line of its own that stays, and redraws below it
its usual line, which reads `one-time set-up · 12.3 s` (the seconds of the call so far) until
the stage is over. Without a Symbolica licence no state arrives while a stage runs, since the
work is on the calling thread: every display then shows the sentence at once, followed by
`this display stands still until it is done`, and the line below it has no seconds. A stage
whose sentence states no duration is a brief one (`setup_brief` in the state of the call):
compiled evaluators read back from the evaluator cache, which every process does at its
first two-loop call in a fraction of a second, a transport kernel read from it, or a
one-loop kernel. The displays treat it as
any other work: a terminal gives it no line of its own, and no display appears for it before
its usual delay.

When the stage is over, the display says `one-time set-up done in
25.1 s`, its closing line names the stage (`... of which one-time set-up: compiled the
two-loop coefficient functions of g g > H g in 25.1 s (once on this machine)`), and the
result of the call carries it: `result.setup` is a list with one dict per stage (`kind`,
`loops`, `subject`, `what`, `kept`, `once`, `seconds`, `text`), and its table reads
`25.89 s, of which 25.12 s one-time set-up`, with the sentence below it (the
numbers of one of our runs). A stage of less than half a
second (a one-loop kernel, a file read from the evaluator cache) is in these lists and is not
mentioned by the displays. They say what was done: a file of the cache that fails its checks
is compiled again, and the stage that was announced as a read is reported as `compiled ...`
(a kernel file that RustFlow refuses: `built ...`).
`pp_hj.progress.setup_log()` returns the stages of the whole
process, in order: it is empty until a call needs one, and what the process keeps is in it
once. In Rust the same
are `pp_hj::progress::{Setup, SetupRecord, setup_log}` and `Snapshot::setups`, and the
sentences are made in `pp_hj::setup`. [The browser build](#what-is-built-and-when) has the
same stages with other durations, kept for one visit of a page, or by the browser where a
page keeps its evaluator cache there.

The results are the dicts above with displays for marimo and Jupyter (`pp_hj.results`:
values ± errors, targets met or missed, eps-order tables), `pp_hj.amplitudes()` lists the
named amplitudes with their Feynman graphs, and `pp_hj.laurent(calc, "ytqcd", s=..., t=...)`
gives the eps expansion of a two-loop piece with its poles against Catani's prediction.
[`example/`](example/README.md) has a standalone script (`python example/steer.py`) and a
marimo notebook (`just notebook`, which runs `python -m marimo edit example/notebook.py` in the
environment of pp_hj) that steer every two-loop matrix element.
In Rust the same monitor is `pp_hj::progress::Monitor` (`monitor.run(|| calc.evaluate(...))`,
`monitor.cancel()` from any thread, `Error::Cancelled`).

### Command line

`pp_hj check` prints the evaluation at MadGraph's standalone check point in the layout of
the old `check` program. The old plugin's `param_card.dat` has the masses of
`--electroweak-reference` (`MH = 125.09`, `MT = ymt = 173`) and truncates `aEWM1` to
`132.2319`:

```sh
pp_hj check --electroweak-reference --aEWM1 132.2319
pp_hj check --electroweak-reference --aEWM1 132.2319 --process "g g > H g GGGHQCD^2==2"
pp_hj check --electroweak-reference --aEWM1 132.2319 --process "g g > H GGHEFT^2==1 GGHEW^2==1 QCD^2==6"
pp_hj check --electroweak-reference --aEWM1 132.2319 --process "GGGHQCD^2==2" --helicity all
```

The first command prints

```text

 Phase space point:

 -----------------------------
 n   E   px   py   pz   m 
 1   0.5000000E+03  0.0000000E+00  0.0000000E+00  0.5000000E+03  0.0000000E+00
 2   0.5000000E+03  0.0000000E+00  0.0000000E+00 -0.5000000E+03  0.0000000E+00
 3   0.5078238E+03  0.1091886E+03  0.4378703E+03 -0.1964304E+03  0.1250900E+03
 4   0.4921762E+03 -0.1091886E+03 -0.4378703E+03  0.1964304E+03  0.1078959E-04
 -----------------------------
 1) Matrix element for (QCD=6 GGGHEW=2 GGGHEFT=0) =    5.8687347248142010E-008
 2) Matrix element for (QCD=6 GGGHEW=1 GGGHEFT=1) =    2.1698253411734960E-005
 3) Matrix element for (QCD=6 GGGHEW=0 GGGHEFT=2) =    2.1754014903880938E-003
 Selected squared coupling orders combination for the sum below:

 Total Matrix element =    2.1698253411734960E-005  GeV^           0
 -----------------------------
```

where the old program printed `5.8687340870758073E-008`, `2.1698252286841051E-005`,
`2.1754014903880943E-003` and the same momenta: the momenta agree digit for digit (the
RAMBO generator and RANMAR seeds of `check_sa.f` are reproduced exactly), `|HEFT|^2` to
1e-15, and the two electroweak entries to 1.1e-7 and 5.2e-8, the effect of the mass
ratios at which the old code evaluated the electroweak amplitudes (see
[Parameters and mass ratios](#parameters-and-mass-ratios)). The old program's parameter
printout and its calls of the Mathematica scripts are not reproduced. `--point` takes
another point (16 comma-separated numbers, MadGraph order), which is validated first.

Batches go through `pp_hj eval`, with JSON or CSV input and output (format from the file
extensions, or `--input-format` and `--format`):

```sh
cat > points.json <<'EOF'
{"s": [1.0e6, 4.0e5], "t": [-2.95745822106593405e5, -1.0e5], "alpha_s": [0.118, 0.13]}
EOF
pp_hj eval points.json --term "|HEFT|^2" --term top2 --term "GGGHEW^2==1 GGGHEFT^2==1" --output values.json
printf 's,t,u\n1.0e6,-2.95745822106593405e5,-688629.1778934\n' > points.csv
pp_hj eval points.csv --term heft2 --term top2 --helicity +-+ --output values.csv
```

The JSON input holds `"momenta"` (a list of points of 16 numbers, or of four
four-vectors, MadGraph order) or `"s"`, `"t"` and optionally `"u"`, plus optional
`"alpha_s"` and `"mu_r"` arrays with one value per point. The CSV input has a header row
with columns `s`, `t` (and `u`; other columns are then ignored with a notice) or exactly
16 momentum columns (MadGraph order), plus optional `alpha_s` and `mu_r` and the label
columns `index` and `id` (any text, ignored), and at least one data row; a UTF-8
byte-order mark, as spreadsheet programs write it, is accepted. Lines starting with `#`
are comments only before the header; after it every non-empty line is a data row, so a
label such as `#1` keeps its row and a stray comment line is an error. `mu_r` is the
renormalisation scale of the QCD pieces at each point (it replaces `--qcd-mu-r`, which
may then not be given) and is passed through to the output; the strong coupling is not
run, so give `alpha_s(mu_r)` with it. Malformed input (an `alpha_s` or `mu_r` column of
the wrong length, a header that is not a list of column names, no points) is an error
before anything is evaluated. The output has the inputs used (JSON: `"inputs"`, with the
masses and the QCD options; CSV: a `#` comment line before the header), and for every
quantity the values, the estimated absolute errors, the relative errors (JSON) and the
target flags, plus a flag and a failure message per point. Points that fail are
reported, not fatal.

Form factors, optionally in the layout of the old Mathematica scripts (`expew.wls`,
`exphj1l.wls`: four real parts, then four imaginary parts):

```sh
pp_hj form-factors --electroweak-reference --aEWM1 132.2319 --s 1.00000000000000000e+06 --t -2.95745822106593405e+05 --contribution w --old-layout
pp_hj form-factors --s 4e5 --t -1e5 --contribution top --json
```

Global options (before or after the command): `--param-card PATH` (a MadGraph
`param_card.dat`: `Block SMINPUTS` 1-3, `MASS` 5, 6, 23, 25, `YUKAWA` 5, 6, and `MU_R`
and `PPHJ_nf` as the defaults of `--qcd-mu-r` and `--nf`), `--electroweak-reference`
(start from `MH = 125.09`, `MT = ymt = 173` instead of the defaults), single inputs
`--aEWM1 --Gf --MZ --MH --MT --ymt --MB --ymb --alpha-s` (each replaces that input only,
after the card), the QCD options of the next section, `--precision TARGET`, `--threads N`,
`--bank PATH` (repeatable), `--no-default-banks`, `--momentum-tolerance`,
`--work-budget UNITS` (see [Precision target](#precision-target-and-error-estimates)).
`pp_hj terms` lists the named quantities, `pp_hj licence` the licence state, `pp_hj
bank` the point bank, `pp_hj grids` installs, checks and packs the grid
([The grid](#the-grid)); `eval --grow-grid` grows it. `pp_hj help <command>` documents the
rest.

## QCD with exact top and bottom masses

This part extends `pp_hj` with the pure-QCD one- and two-loop amplitudes with exact top-
and bottom-mass dependence of the MadGraph plugin `linlo_pp_hj`
([arXiv:2206.10490](https://arxiv.org/abs/2206.10490)): the subprocesses, the one-loop
amplitudes and HEFT for every subprocess, the two-loop pieces with every output mode, the
infrared subtraction and the schemes, at any physical point and masses.

> **Status:** the two-loop master integrals come from the boundary grid of the plugin
> ([The QCD grid](#the-qcd-grid-and-the-cost-of-a-two-loop-point)): at its nodes in
> milliseconds, elsewhere transported with RustFlow's single-pass kernel, about half a
> second per two-loop transport in the bulk of the grid, a few seconds next to its edges,
> in its corners and outside it, with an error estimate for every coefficient. RustFlow's
> general route (minutes per transport) remains selectable for validation.

**Subprocesses.** `g g > h g`, `q q~ > h g`, `q~ q > h g`, `q g > h q`, `g q > h q`,
`q~ g > h q~` and `g q~ > h q~`, with `q` any massless quark (`d u s c b`; one amplitude
serves every flavour). The points keep pp_hj's convention for every subprocess:
MadGraph order `p1 p2 > H j`, `s = (p1+p2)^2`, `t = (p1-p4)^2`.

**Pieces**, named after the plugin's switches (`yt`/`yb`: the quark the Higgs couples to;
`mt`/`mb`: a further closed top or bottom loop; `qcd`: everything else):

| name | loops | status |
|---|---|---|
| `top` (`yt`), `bottom` (`yb`) | 1 | `eps^0` for every subprocess (closed forms); `eps^1`, `eps^2` for the quark channels (closed forms) and for `g g > h g` (from the one-loop master integrals: a second at most) |
| `ytqcd`, `ytmt`, `ytmb`, `ybqcd`, `ybmb`, `ybmt` | 2 | everywhere: at the grid's nodes at once, elsewhere after transporting the two-loop masters (about a second) |

Groups: `qcd1l = top + bottom`, `qcd2l` (all six two-loop pieces), `qcd2lt`, `qcd2lb`. So
`2Re((ytqcd+ytmt) top*)` is the plugin's validation card and `2Re(qcd2l qcd1l*)` its
two-loop output with every switch on; the plugin's coupling orders (`GGHG1LQCD^2==2`,
`QQHG1LQCD^2==1 QQHG2LQCD^2==1`, ...) are accepted too. Every constraint applies, as in
MadGraph: each of the plugin's amplitudes carries `PPHJ=1`, `QCD=5` and `QED=1`, so
`PPHJ^2==2`, `QCD^2==10` and `QED^2==2` hold for every term. Constraints that select
nothing, such as `GGHG1LQCD^2==2 PPHJ^2==0`, are refused, and so is an order given twice
with different values (`GGHG1LQCD` and `QQHG1LQCD` count as the same order). An unnamed
one- or two-loop order counts as `0`, so the two must add up to 2. A sum names each
amplitude once: `|qcd1l+bottom|^2` is refused because `qcd1l` already contains `bottom`.

**Electroweak and two-loop QCD terms.** The W and Z amplitudes (`W`, `Z`, `EW`) do not
interfere with the two-loop QCD pieces here. Neither old plugin had these interferences,
and this release does not include them, so `2Re(W ytqcd*)` and `|EW+ytqcd|^2` raise
`Unsupported`. Separate terms of the two kinds, such as `2Re(EW HEFT*)` and
`2Re(ytqcd top*)`, also cannot share one call (`Unsupported`; the electroweak terms are
evaluated at `eps^0` by the generic `g g > H g` evaluator, the two-loop QCD terms by the QCD
evaluator). Evaluate them in two calls, which give the same values.

**Steering** (`QcdOptions`; command line `--nf`, `--qcd-mu-r`, `--qcd-mu-m`,
`--mass-scheme`, `--yukawa-scheme`, `--bottom-mass-scheme`, `--bottom-yukawa-scheme`,
`--qcd-output`): `nf` (default 5, or the card's `PPHJ_nf`), `mu_r` (default `MH`, or the
card's `MU_R`; per point: the `mu_r` column of `eval`, the `mu_r` argument of Python's
`evaluate`, `RenormalisationScale::PerPoint` in Rust), `mu_m` (the scale of the MSbar
masses and Yukawa couplings, default `mu_r`), the mass and Yukawa schemes (`msbar`
default, `on-shell`; the bottom quark's may differ, e.g. the top on shell and the bottom
MSbar) and the output:

| output | what a term evaluates to |
|---|---|
| `orders:a,b` (default `orders:0,0`) | the plugin's output: `eps^a` of every one-loop and `eps^b` of every two-loop amplitude, renormalised and not IR-subtracted (`orders:0,0` reproduces `pphj_validation_results.txt`) |
| `laurent:k` | `eps^k` of the squared terms, cross terms included: `[|A1|^2]_k` for `k = 0..2`, `[2Re(A2 A1*)]_k` for `k = -2..0`, `[|A2|^2]_k` for `k <= -2` (four-dimensional helicity sums); orders below a term's leading power give exact zeros, orders above its known range are refused |
| `remainder` | the Catani-subtracted finite remainder: each two-loop amplitude replaced by `F^(2) = [A2 - Ihat A1/(8 pi^2)]_(eps^0)` with the full one-loop amplitude of the same Yukawa coupling, so `2Re(A2 A1*)` gives `2Re(F^(2) A1^(0)*)`; one-loop squares as `orders:0,0`; not defined for `|A2|^2` |

The remainder is that of the MSbar convention with `S_eps = (4 pi)^eps e^(-eps gammaE)` per
loop and Catani's `I^(1)` (prefactor `e^(eps gammaE)/Gamma(1-eps)`, phase
`(-mu^2/(s_ij + i0))^eps`); the plugin's two-loop amplitudes carry `e^(-eps gammaE)
Gamma(1-eps)` per extra loop beyond that convention, which cancels the prefactor exactly,
so `F^(2)` subtracts `Ihat` (the operator without its prefactor) from the plugin's
amplitude. Details: the module documentation of `pp_hj::qcd::ir`. A bottom-mass piece
(`bottom`, `ytmb`, `ybqcd`, `ybmb`, `ybmt`) with `nf = 5` or `6` counts the bottom quark
both as a massless flavour and as a massive loop. A top-mass piece (`top`, `ytqcd`, `ytmt`,
`ytmb`, `ybmt`) with `nf = 6` counts the top quark twice in the same way. pp_hj then records
a warning (printed once, `Calculator::warnings`).

**Scale variations.** `mu_r` costs nothing (the amplitudes are polynomials in
`ln(mu_r^2/MH^2)`, also per point). A separate `mu_m` keeps the masses `m(mu_m)` and so the
master integrals; it costs one more evaluation of the coefficients of `ytqcd` and `ybqcd`
(their on-shell counterterms), no transport. Running masses, `m(mu)` in the propagators at
every scale, change the masses of the master integrals: every value needs its own
transports, like any other mass; pp_hj does not run masses.

**Masses.** The defaults of pp_hj are the masses of the QCD boundary grid, `MH = 125`,
`MT = ymt = 125 sqrt(23/12)` and `MB = ymb = 4.2` (see
[Parameters and mass ratios](#parameters-and-mass-ratios)), so that default evaluations
start on the grid; every mass and Yukawa mass can be changed (`--MH`, `--MT`, `--ymt`,
`--MB`, `--ymb`, one at a time). `MB = 0` removes the bottom loop (its pieces vanish; the
two-loop pieces with a massive bottom loop are then refused) and `ymb = 0` the bottom
Yukawa coupling.

**Precision.** The one-loop quark amplitudes are evaluated to `0.25 x` the precision
target with bounds that include the rounding of every cancelling sum: binary64 in
general, double-double and MPFR (256 to 1024 bits) where needed, in practice next to the
soft limit `s12 -> mH^2` of the quark line (binary64 loses about three digits per decade
of `(s12 - mH^2)/mH^2`). Next to the threshold `s12 = 4 m^2` the amplitudes vary like
`sqrt(4 m^2 - s12)`, and the bounds include the effect of the rounding of `s12` itself
(about `1e-10` relative at `|s12/(4 m^2) - 1| = 1e-12`), which no arithmetic removes; this
term takes the worst case of the rounding and is conservative (targets of `1e-13` and
below are flagged as missed within about 0.3% of the threshold, although the values are
usually better).
`g g > h g` uses the top loop's own escalation.

The command-line examples use `points.json` of [Command line](#command-line) and two
nodes of the QCD grid that the shipped subset holds (`sqrt(s)` = 999 GeV at `z` = 403/1400
and 2001 GeV at `z` = 667/1400), so that the node examples run in seconds without the
grid; the two-loop examples at other points transport the master integrals, which is
meant to be done with [the grid](#the-grid) installed:

```sh
echo '{"s": [998001.0, 4004001.0], "t": [-282783.94857142857, -1900176.28]}' > nodes.json
pp_hj eval points.json --process "d g > h d" --term top2 --term "2Re(top HEFT*)"
pp_hj --qcd-output laurent:1 eval points.json --process "u u~ > h g" --term qcd1l2
pp_hj qcd-form-factors --process "g d > h d" --s 1e6 --t -2.9575e5 --contribution bottom --eps-order 2 --plugin
# two loops at the grid's nodes, as the plugin or IR-subtracted: seconds
pp_hj --qcd-output remainder --nf 4 eval nodes.json --term "2Re(qcd2l qcd1l*)"
pp_hj --qcd-region nodes eval nodes.json --term "2Re(qcd2l qcd1l*)"   # grid nodes only, no transport
pp_hj qcd-form-factors --s 998001 --t -282783.94857142857 --contribution ytqcd --remainder
# two loops elsewhere: about a second per point (the transports of a batch on 8 threads)
pp_hj --threads 8 eval points.json --process "d g > h d" --term "2Re((ytqcd+ytmt) top*)"
pp_hj qcd-check        # the plugin's validation numbers next to pp_hj's (two-loop rows: seconds)
# next to a collinear edge (here sqrt(s) = 450.1 GeV, z = 0.0052): one Taylor chart
echo '{"s": [202590.01], "t": [-972.218052]}' > edge.json
pp_hj eval edge.json --term "2Re(ytqcd top*)"
# the same with RustFlow's general route, for validation: about an hour (60 charts), so
# raise both limits of its budget (20 charts, 3600 s by default)
pp_hj --qcd-transport general --qcd-transport-charts 200 --qcd-transport-seconds 21600 eval edge.json --term "2Re(ytqcd top*)"
```

```python
import pp_hj
momenta = pp_hj.check_momenta()[None]                    # shape (1, 4, 4), MadGraph order
calc = pp_hj.Calculator(qcd=pp_hj.QcdOptions(nf=4))     # the defaults: grid masses
calc.evaluate(momenta, terms=["top2", "|qcd1l|^2"], process="d g > h d", mu_r=250.0)
calc.qcd_form_factors("bottom", momenta, process="d d~ > h g", eps_order=2, plugin=True)
nodes = pp_hj.Calculator(qcd=pp_hj.QcdOptions(output="remainder"), qcd_region="nodes")
nodes.evaluate(s=[998001.0], t=[-282783.94857142857], terms=["2Re(qcd2l qcd1l*)"], process="g g > h g")
calc = pp_hj.Calculator(threads=8, qcd_transport_charts=128)  # transports on 8 threads, twice the budget
general = pp_hj.Calculator(qcd_transport="general")      # RustFlow's general route, for validation
calc.inputs()                                           # the masses and options in use
calc = pp_hj.Calculator(pp_hj.Parameters(mt=173))       # one mass changed, the rest default
```

```rust
use pp_hj::calculator::{Calculator, NamedTerm};
use pp_hj::matrix_element::{AlphaS, HelicitySelection};
use pp_hj::qcd::{QcdOptions, RenormalisationScale, Subprocess};

fn main() -> pp_hj::Result<()> {
    let calc = Calculator::builder()
        .qcd_options(QcdOptions { nf: 4, ..QcdOptions::default() })
        .mt("173")? // one mass changed, the rest default
        .build()?;
    // d(p1) g(p2) > H d(p4) at s = 1e6 GeV^2, t = (p1 - p4)^2 = -3e5 GeV^2
    let points = calc.invariants(vec![1.0e6], vec![-3.0e5])?;
    let values = calc.evaluate_subprocess(
        Subprocess::QgHq,
        &[NamedTerm::parse("top2")?, NamedTerm::parse("2Re(top HEFT*)")?],
        &points,
        AlphaS::Reference,
        RenormalisationScale::Reference,
        HelicitySelection::Summed,
    )?;
    println!("|top|^2 = {:e}, 2Re(top HEFT*) = {:e}", values[0][0], values[1][0]);
    Ok(())
}
```

This is `crates/pp_hj/examples/readme_qcd.rs` (`cargo run --release -p pp_hj --example
readme_qcd`).

### The QCD grid and the cost of a two-loop point

The two-loop pieces need the master integrals of the two-loop basis (447 masters) at the
loop mass of the piece, and the one-loop basis (14 masters) at both masses for the two-mass
pieces `ytmb`, `ybmt`; `pp_hj::qcd::grid_provider::GridProvider` (registered by default)
obtains them from the boundary grid of the plugin, 41,800 points per system and mass
(`sqrt(s)` = 129..30099 GeV at `MH = 125`, `-t/(s - MH^2)` = 0.005..0.995), stored as point
banks:

* **The banks** are those of [the grid](#the-grid) (`pp_hj grids fetch` installs it).
  Without it pp_hj uses the test subset shipped in `data/cache/qcd` of the source tree it
  was built from (44 points per system and mass; not part of a native wheel installed
  elsewhere, which then needs the grid for the two-loop pieces), from which other points are
  far away and slow to reach. A build with the cargo feature `embedded-qcd-bank` (the browser
  wheel) has the same subset inside the library, searched after the grid and the source tree.
  `--qcd-bank PATH` (Python `qcd_banks=`, Rust `CalculatorBuilder::qcd_bank`) adds banks,
  searched first. With `grow_grid` the
  transported vectors that shorten later transports are added to the grid's grown layer
  ([How the grid fills during runs](#how-the-grid-fills-during-runs)).
* **At a node of the grid** (exactly, or within `1e-13` relative in `s` and `t` for
  binary64 inputs; either orientation `t <-> u`) the masters are read from the bank: a
  piece costs about 2 ms (one loop) to 0.15 s (two loops) for the quark channels and up to
  0.6 s for `g g > h g` (`ytqcd`: its coefficients in double-double, MPFR where they
  cancel); every piece of every subprocess at a point, about 1.4 s of one core.
* **Elsewhere** the masters are transported from the nearest record of the target's cell
  of the differential equations' singular set (or of the crossed target's, `t <-> u`) whose
  straight segment avoids every singular locus (exact test), else along two segments; at
  another mass ratio than the grid's (`MT`, `MB` off the grid) the segment also moves in
  `mH^2/m^2`. The transport is RustFlow's single-pass kernel for general algebraic systems
  (`AlgebraicKernel`): it extracts the exact data of a system once, on the threads of the
  calculator that needs it first (`threads`, one by default: about 44 s and 0.4 GB for the
  two-loop system, 42 to 54 s in our runs; 11 to 17 s on 8 threads with a licence), keeps them
  in the evaluator cache, from which a later process reads them in about a tenth of a second
  ([The kernel between processes](#python)), and every calculator of the process transports
  with it,
  then carries all masters and `eps` orders along the path in one numerical pass, in
  double-double arithmetic at the default 16 digits. A two-loop transport takes about
  0.4-1.2 s next to a node and next to the collinear edges (one or two Taylor charts; C4,
  450.1 GeV at `z = 0.0052`: one chart), 1-8 s between the nodes and in the 129 GeV
  corners (up to 12 charts), up to about 15 s outside the grid (21 charts at 2 TeV and
  `z = 0.997`), on our loaded host; a one-loop transport a few milliseconds. Every piece
  of every subprocess at a point costs, on one thread with the kernels built: about 1.4 s at
  a node (the coefficients), 3 s next to one, 5-6 s at the collinear edges and between the
  nodes and 10 s in the grid's corners and outside the grid (the transports most of it); on
  16 threads a batch takes 0.7 s (nodes) to 6 s (corners, outside) per point.
  The first use on a machine adds the construction of the kernels and the compilation of
  the coefficients (half a minute to a minute and a half, depending on the threads); both are
  kept on disk, and a later process reads them in a fraction of a second (see [the compiled
  projection](#the-compiled-projection)). A point needs at most two two-loop transports (top and bottom loop),
  only those of the pieces asked for (top pieces never touch the bottom banks), shared by
  every piece and orientation at that point; with a Symbolica licence the transports of a
  batch run in parallel on `--threads` threads (Python `threads=`, Rust
  `CalculatorBuilder::threads`; the default, one thread, runs them one after the other).
  **The general route** (`--qcd-transport general`, Python `qcd_transport="general"`, Rust
  `CalculatorBuilder::qcd_transport(QcdTransport::GeneralRoute)`) remains selectable to
  check the kernel's values: it transports the values with RustFlow's general route (an
  exact pullback and preparation of every segment, 4-6 minutes, then about a minute of one
  core per chart: 6-18 minutes per two-loop transport in the bulk, an hour and more next to
  the collinear edges) and takes the errors from the kernel along the same segments. The
  two agree to `4e-13` of the form factors' scale on the campaign below.
* **Errors.** Every transported master carries an error estimate per coefficient: the
  source record's errors carried along the path by the kernel's propagators, plus the
  transport's own truncation and rounding (held below `1e-16` of `max(1, |coefficient|)`:
  `EngineOptions::transport_target`, five digits below the form factors' default target
  `1e-11`; a transport that misses it is repeated with more digits). Nothing is assumed
  about the amplification, which is far from uniform: small masters inherit the errors of
  large ones, by factors of `1e2-1e4` between neighbours in the bulk and up to `1e8-1e10`
  next to the collinear edges at high energy and in the corners (tests move every source
  coefficient by its error and check that the transported change stays within these
  estimates: `tests/qcd_transport_errors.rs`). The banks' error claims dominate (the
  two-loop bottom bank claims about `2e-20` of each master's largest coefficient, its
  values are good to 60 digits and more), so the estimates are conservative: `ybqcd`, whose
  coefficients cancel most, is estimated to `2e-12..1e-9` of its scale at the grid's nodes
  for `g g > h g` and below `5e-12` for the quark channels, to `3e-13..3e-8` after a
  transport in the bulk and `3e-5` at 9 TeV next to the collinear edge (C8), while its
  actual deviation from the old code is at most `4e-13`; the terms `2Re(ybqcd bottom*)` are
  estimated to `4e-12..1e-6` (`g g > h g`, the largest at C8) and below `3e-11` (quark
  channels), `2Re(qcd2l qcd1l*)` below `7e-9`, the top pieces to `2e-10` and better:
  every term meets the default target `1e-5`.
* **Budget** (`--qcd-transport-charts N`, `--qcd-transport-seconds S`; Python
  `qcd_transport_charts=`, `qcd_transport_seconds=`; Rust
  `CalculatorBuilder::qcd_transport_budget`): a two-loop transport may build at most 64
  Taylor charts (one-loop transports 640), counted over all its segments and repetitions,
  and run at most 600 s; the general route's defaults are 20 charts and 3600 s (it needs
  1-13 charts in the bulk of the grid and 60 and more next to the collinear edges). The
  chart count is deterministic (independent of the machine, its load and the threads) and
  is the limit that binds; the wall-clock cap is a safety net, checked before every chart,
  after the progress display that a chart's announcement may run, before a transport that came
  back complete is accepted and, natively, by a timer that also stops a chart in progress (the
  browser build has no timer and finishes that chart first; on the general route the cap is
  also checked before and after every stage of a segment, so it can be overrun by one
  exact stage, 2-10 minutes; the general route's error-carrying kernel runs within the same
  budget, with at least the kernel's 64 charts of its own, and its construction, like that of
  every kernel, is not counted, nor is the time a progress display takes when that
  construction is announced and when it ends). A
  transport whose repetition at
  more digits (after its own error missed the target) uses up the budget returns the attempt
  that finished, with its honest, larger errors, flagged in the transport's report
  (`target_met = false`) and in the terms' error estimates, instead of failing. Every kernel transport we measured stays far below it (at
  most 21 charts, outside the grid), while a pathological one stops instead of running for
  long: that point fails with a budget error (Rust `Error::Budget`, Python `BudgetError`)
  naming the point, the system, the plan and how to raise the budget; the other points of
  the batch are served, and the same point fails at once when asked again. The budget is
  per transport, not per batch. Other transport failures are `Error::Transport`
  (`TransportError`), a missing bank `Error::MissingBank` (`MissingBankError`, which fails
  the whole call; both, like `BudgetError`, are `CacheError`s in Python). The reports of
  `Calculator::qcd_grid()` list the charts, digits and own error of every transport.
* **Region** (`--qcd-region`, Python `qcd_region=`, Rust `CalculatorBuilder::qcd_region`):
  `anywhere` (default) transports from the nearest admissible record also outside the
  grid's range, as the plugin did: the two-loop transports to the targets we tried at
  127 GeV, 40 TeV, `z = 0.003` and `z = 0.997` take 2-15 s; `grid` refuses points outside
  the range at once; `nodes` serves the
  grid's nodes only. Points on a singular locus (`t = u` exactly, `s = 4 MT^2`, ...) are
  refused. Next to `t = u` the two-loop errors grow like `(z - 1/2)^-2` and the transports
  need many charts: at 1 TeV the default budget serves `|z - 1/2| = 1e-5` (the two-loop
  bottom form factors then to `2e-6` of their scale), not `1e-6` (budget error), and from
  about `1e-8` the transport is refused for its error.
* **Cells without a record.** Some cells of the differential equations' singular set hold
  no record of the grid: below its lowest energy at large angles for the two-loop top
  system (`z > 0.79` and `t > -545 GeV^2`, or `z < 0.21` and `u > -545 GeV^2`, i.e. below
  `sqrt(s)` = 127.2-127.7 GeV depending on `z`), below `sqrt(s)` = 125.07 GeV for the
  two-loop bottom system (`s = mH^4/(mH^2 - MB^2)`), in thin slivers next to the top
  threshold at the angular edges (two of them inside the grid's range for the two-loop top
  system, `sqrt(s)` = 346.11-346.90 GeV at `z < 0.00524` and `z > 0.99476`), and beyond the
  grid's angles for the two-loop bottom system (`z (1 - z) < MB^2/mH^2`: `z < 0.00113`,
  `z > 0.99887`). No real path reaches a target there; its masters are transported along a
  path through complex kinematics with the `+i0` continuation of the physical amplitude.
  From a nearby record whose straight segment crosses the loci in between at simple
  points (one, else two), every crossing is passed off the real section, between two real
  points on either side of the locus and through a complex point, on the side that the
  `+i0` prescription selects: the sign of the locus' imaginary part when the loop mass takes
  `m^2 - i0`, or, for a locus that does not move with the mass, when the invariants
  `s, t, u, mH^2` take `+i0`. Both are directions in which the integrals are analytic, so
  they select the same side of every locus on which the integrals are singular. Across a
  branch locus of a square root it is the side on which the root arrives on its physical,
  principal sheet, which the transports check: at the old code's point B029 (1265.7 GeV,
  `1 - z = 1.2e-4`) the top system's path crosses `(u - mH^2)^2 + 16 MT^2 u = 0`, and its
  other side is refused. The other loci bridged at the points we tried are poles of the
  differential equations only (`pp4 t u = (t + u)^2` next to the bottom system's collinear
  edges, `1 - 6z + 6z^2 = 0`, `s = mH^4/(mH^2 - MB^2)`), and a detour on their other side
  gives the same masters. Before any numerical work the path is planned and tested in
  exact arithmetic (every segment avoids the singular set; the detour encloses no other
  zero of it; `pp_hj_cache qcd source` shows such a plan). The kernel transports along the
  complex segments of the path as along real ones (RustFlow's complex segments: the exact
  restriction to a Gaussian line, every root followed by its value, the sheets at the end
  reported), in one call with the path's real segments and with its error estimate per
  coefficient as everywhere; such a transport may build one plus its crossings times the
  chart budget, and it runs with 4 more working digits than a real path. Every piece of
  every subprocess at such a point costs 43-86 core-s on one thread (median 53: the old
  code's points B002-L013 below; 234 at B039, next to the collinear edge at 19.6 TeV, whose
  bottom transport is repeated with 40 working digits; 25 at a sliver), against 2-24 at the
  points served before; a kernel per complex segment, as before RustFlow's complex segments,
  cost 120-525. RustFlow's general route takes the same paths, preparing each bridge once on the real
  line between its ends and following that line's parameter through the complex vertex; at
  B026 and at a sliver (346.5 GeV) it agrees with the kernel to `3e-26` or better (relative to
  `max(1, |value|)`), after four to six hours of one core (`tests/qcd_complex.rs`). Where no such path can be
  planned (more than two loci between the target and every nearby record), the pieces that
  need that system fail with an error (`Error::Cache`) naming the loci in the way, under
  every region policy, and the others are served; with the full grid every such target we
  tried was reached (the old code's points below, L001 and L013 at 125.02 and 125.60 GeV,
  the slivers).

**Validation of the two-loop pieces at grid nodes** (`tests/qcd_ir.rs`). The poles of
`ytqcd` and `ybqcd` equal Catani's operator on the one-loop amplitude (to `2e-13` of the form
factors' scale, mostly `1e-15`) and those of the closed-loop pieces vanish, for every
subprocess, top and bottom, `nf = 3..5`, both schemes and scales from 62.5 to 500 GeV. The
old worker's form factors at four exact grid nodes (all pieces, `eps` orders, `nf`, scales
and schemes; 9216 values) agree to `7e-14`, every output mode built from them to `7e-12`;
the printed two-loop validation numbers are reproduced to `2.3e-14` (with the old worker's
transported masters at the validation point, which is off the grid), its Laurent
coefficients of `2Re(A2 A1*)` too; the one-loop `g g > h g` at `eps^1, eps^2` to `5e-15`. The
scale dependence follows the renormalisation group (`alpha_s`, and the masses and Yukawa
couplings in MSbar; the on-shell counterterms are `-C_F (4 + 3 ln(mu^2/m^2))` times the
one-loop amplitude and times its mass derivative). The poles also cancel at points whose
masters are transported (to `1e-12` of the poles' scale at 30 TeV next to the collinear
edge, `1e-15` in the bulk; with the full grid at the campaign's twelve near and off-node
points to `8e-14`).

**Validation of the grid provider** (transported master integrals included;
`tests/qcd_provider.rs`). At all 22,000 nodes of the plugin's interpolation tables
(`sqrt(s)` = 129..3126 GeV, top loop, `MB = 0`, every order and power of `ln(mu)`: 1.76
million coefficients) the form factors agree with the tables to `2.3e-14` (`g g > h g`)
and `1e-15` (quark channels) of their scale, within pp_hj's estimates, and so do 2,200 of
those nodes when their masters are transported with the kernel from the neighbouring
energies instead. They agree with the old worker at the validation point (every
subprocess, orientation, piece and order) to `4.6e-14`, also at `MT = 173.0547`, off the
grid (the masters are transported in the mass ratio), and at four grid nodes and twelve
points near and between the nodes (`sqrt(s)` = 150..9009 GeV, the collinear edges at 450
and 9009 GeV included) to `2e-14` (one loop), `9e-14` (top pieces) and `4e-13` (bottom
pieces, within their estimates): the old worker's own precision is the limit there (its
`g g > h g` form factors violate Bose symmetry by `7e-15..7e-14` at the same points). The
kernel and the general route agree to `4e-13` of the form factors' scale at those twelve
points. `pp_hj qcd-check` reproduces the printed two-loop numbers to `2.3e-14` with
pp_hj's own transported masters, and transports between stored neighbours reproduce the
banks to 29-30 digits (one loop and two-loop top; 21 for the two-loop bottom bank, whose
values are rounded 24 bits below its claim), within their estimates.

**Validation of the one-loop pieces.** The one-loop form factors reproduce the plugin's own (its final
amplitude files with its processed master integrals at exact grid points) to `2.3e-13`
for all channels, `eps^0..eps^2`, top and bottom loops and two scales. The plugin's four
one-loop validation numbers (`pphj_validation_results.txt`, `pp_hj qcd-check`) are
reproduced to `2e-15`; note that they were produced with `MT = ymt = 173.0547` GeV, not
with the `173.05466381079324` of the `restrict_validation.dat` printed next to them (which
moves them by `-2.6e-7`..`-5.4e-7`; `pp_hj --MT 173.05466381079324 --ymt
173.05466381079324 qcd-check` shows them, single inputs apply on top of the validation
card). The one-loop values of `g g > H g` depend on the pinned revision of OneLoopMaster
([Dependencies](#dependencies)): with the one that brought the WebAssembly build, 474 of 6,528
native one-loop values changed (408 points, four terms, four subprocesses, without a grid),
all of them in `g g > H g`: the bottom-loop terms by up to `4.4e-11` relative and the top-loop
terms by `3.4e-15` at two points next to the threshold, all below `2e-4` of the summed error
estimates, while the quark channels stayed bit-identical. A row that cannot be computed, such
as a two-loop row with `--qcd-region nodes`,
which forbids its transport, shows its error in the table, and `qcd-check` then exits with
status 1. Helicity-resolved values are available for every
subprocess (the configuration `(l1, l2, l4)` gives the helicities of `p1`, `p2`, `p4`).
Conventions: the module documentation of `pp_hj::qcd`.

## Quantities and the old coupling orders

A quantity can be written as a readable name, an identifier or the old coupling orders
(`pp_hj terms` prints the list):

| quantity        | identifier     | old coupling orders            |
|-----------------|----------------|--------------------------------|
| `\|HEFT\|^2`    | `heft2`        | `GGGHEFT^2==2`                 |
| `\|top\|^2`     | `top2`         | `GGGHQCD^2==2`                 |
| `\|EW\|^2`      | `ew2`          | `GGGHEW^2==2`                  |
| `2Re(EW HEFT*)` | `ew_heft`      | `GGGHEW^2==1 GGGHEFT^2==1`     |
| `2Re(top HEFT*)`| `top_heft`     | `GGGHQCD^2==1 GGGHEFT^2==1`    |
| `2Re(EW top*)`  | `ew_top`       | `GGGHQCD^2==1 GGGHEW^2==1`     |
| `\|W\|^2`, `\|Z\|^2`, `2Re(W Z*)` | `w2`, `z2`, `w_z` | `WW^2==2`, `ZZ^2==2`, `ZZ^2==1 WW^2==1` |
| `2Re(W HEFT*)`, `2Re(Z HEFT*)`, `2Re(W top*)`, `2Re(Z top*)` | `w_heft`, `z_heft`, `w_top`, `z_top` | |
| `\|HEFT+top\|^2`, `\|HEFT+EW\|^2`, `\|top+EW\|^2`, `\|HEFT+top+EW\|^2` | `heft_top2`, `heft_ew2`, `top_ew2`, `heft_top_ew2` | `GGGHEW^2==0`, `GGGHQCD^2==0`, `GGGHEFT^2==0`, `QCD^2==6` |

The first four are the entries of the old interface. A coupling-order constraint
`X^2==n` (also written `X=n`, as the old check output printed it) selects every product
of two amplitudes whose orders `X` add up to `n`, as MadGraph's squared-order
constraints did, with the amplitude orders of the old UFO model (HEFT `GGGHEFT=1`, top
`GGGHQCD=1`, W `GGGHEW=1 WW=1`, Z `GGGHEW=1 ZZ=1`; `QCD=3` for all). Names of sums such
as `2Re((HEFT+top) EW*)` and sums of names such as `|HEFT|^2 + |top|^2` work as well. A
coherent sum names each amplitude once (`|EW+W|^2` is refused), and a sum of names counts
each product of amplitudes once.

`g g > H` (two-to-one kinematics) has the pieces of the old interface: HEFT at tree level
(`GGHEFT^2==2 QCD^2==4`) and one loop (`QCD^2==6`), and the interference of the
electroweak two- and three-loop amplitudes with HEFT (`GGHEFT^2==1 GGHEW^2==1` with
`QCD^2==4` or `QCD^2==6`, optionally `WW^2==1` or `ZZ^2==1`), with the old switches
`eps_order_HEFT` and `n_loops_EW` (`--eps-order` and `--ew-loops` of `pp_hj check`; given
on the command line they take precedence over a `--param-card`'s values). The HEFT pieces
hold at any masses, the one-loop piece at `muR = mH` (to 1e-4). The electroweak pieces use
the old analytic constants, which are valid only at the masses `mH = 125.09`, `mW = 80.385`
and `mZ = 91.1876` (to 1e-4) and at `muR = mH` (to 1e-5). Elsewhere they return an
`Unsupported` error. The default `MH = 125` is outside that range, so use
`--electroweak-reference` (`SmInputs::electroweak_reference`,
`pp_hj.Parameters.electroweak_reference()`) for the electroweak `g g > H` pieces. Only the
amplitudes that a request selects are evaluated, so the HEFT pieces work at the default
masses, also through coupling orders (`GGHEFT^2==2 QCD^2==6`).

The helicities `l1 l2` of the two gluons are indexed `2[l1=+] + [l2=+]` (`--`, `-+`, `+-`,
`++`). The Higgs boson is a scalar and couples only gluons of equal helicity, so `--` and
`++` each carry half of the helicity sum and `-+`, `+-` are exact zeros (Rust
`GgHHelicity`, Python `helicity=` of `ggh` and `ggh_orders`, `pp_hj check --helicity` with
an index 0..3, two signs or `all`). The pieces are closed forms of the parameters and of
the old constants, so their error estimate bounds the binary64 rounding of the evaluation,
about `1e-14` relative. It does not include the accuracy of the constants themselves.
`Calculator::ggh_detailed`, `ggh_orders_detailed` and `ggh_pairs_detailed` (Python
`detailed=True`, the `Estimated error of the total` line of `pp_hj check`) return it with
the target flag, which follows the rule of the H + jet terms. A target below the rounding
is reported as missed.

## Conventions

- **Momenta**: MadGraph order `g(p1) g(p2) > H(p3) g(p4)` (for the QCD subprocesses the
  same order with their partons, e.g. `d(p1) g(p2) > H(p3) d(p4)`), physical momenta
  (incoming `p1`, `p2`, outgoing `p3`, `p4`), each `(E, px, py, pz)` in GeV, metric
  `(+,-,-,-)`.
  Momenta are validated (on-shell gluons, `p3^2 = mH^2`, momentum conservation, to a
  relative tolerance of 1e-6 by default) and converted with cancellation-free products.
- **Invariants**: `s = (p1+p2)^2`, `t = (p1-p4)^2`, `u = (p2-p4)^2`, with
  `s + t + u = mH^2`; `mH` is the Higgs mass of the parameters, not `p3^2`. Given only
  `s` and `t`, pp_hj completes `u = mH^2 - s - t` from the exact `mH^2` of the parameters
  with compensated arithmetic, exact up to the rounding of `u` itself (a plain binary64
  `mH^2 - s` would round `u` to the units of `s`), and adds the effect of that rounding to
  the error estimates. A `u` given explicitly is taken as exact (a small `s + t + u - mH^2`
  then moves `s`), unless it is that rounding of `mH^2 - s - t`: pp_hj cannot tell it from
  a completion and adds the effect of its rounding too (about `1e-15` relative). Near the
  soft and collinear limits give the `u` of the momenta when `s` and `t` are themselves
  rounded: the `u` column or array of `eval` and `evaluate`, `--u` of `form-factors` and
  `qcd-form-factors`, the `u` argument of Python's form-factor methods. Every provider
  evaluates at `(mH^2, t, u)`, including the one-loop `g g > H g` form factors of the QCD
  evaluator and the form-factor methods; an `s` further than `1e-6 s` from `mH^2 - t - u`
  is refused. `form-factors --json` and `qcd-form-factors` print the `u` they evaluated,
  so that a printed point replays to the same numbers.
- **Amplitude**: `f^{abc} A(l1, l2, l4)` with `A = sum_i C_i S_i`, where `S_1..S_4` are the
  tensor structures `gggHTensStruc1..4` of the old UFO model contracted with the
  polarisation vectors, `C_i = prefactor * F_i`, and `F_i` the form factors in the
  normalisation of the old scripts (top: including `i/(16 pi^2) mt^-3`; EW: including
  `-1/(4 pi)^4 mV^-4`; HEFT: `F1 = -4/t, F2 = 4/s, F3 = -4/s, F4 = -4(1/s+1/t+1/u)`).
- **Helicities** are physical: `l1`, `l2` of the incoming gluons, `l4` of the outgoing
  gluon. Configurations are indexed `4[l1=+] + 2[l2=+] + [l4=+]`, i.e. MadGraph order
  `---, --+, -+-, -++, +--, +-+, ++-, +++`. Polarisation vectors and phases are those of
  HELAS (`vxxxxx`) as implemented by FeynKIT; phases are defined for beams exactly on the
  z axis. The overall sign of the complex amplitudes relative to the old ALOHA code
  could not be checked (it cancels in every squared quantity).
- **Normalisation**: squared matrix elements are summed over colours and helicities and
  averaged over the initial state, `(24/256) sum |A|^2` (24 = `f^{abc} f^{abc}`,
  256 = 2 x 2 helicities x 8 x 8 colours); interferences are `2 Re(A_L conj A_R)` with
  the same factor. A per-helicity value carries the same `24/256`, so the eight
  configurations add up to the helicity sum (the old per-helicity entry point multiplied
  by 4, i.e. averaged over colours only). No symmetry factor or flux is included.
- **Units**: GeV. `g g > H g` matrix elements are dimensionless (`GeV^0`), `g g > H` ones
  are in `GeV^2`.
- **Strong coupling**: the H + jet amplitudes of HEFT, of the one-loop top and bottom
  loops and of the two-loop mixed QCD-electroweak W and Z exchange are proportional to
  `aS^(3/2)`, and the two-loop QCD pieces (`ytqcd`, `ytmt`, `ytmb`, `ybqcd`, `ybmb`,
  `ybmt`) to `aS^(5/2)`. So `|top|^2` scales as `aS^3` and `2Re(ytqcd top*)` as `aS^4`.
  Give `aS` per point (`AlphaS::PerPoint`, the `alpha_s` argument or column) or use the
  reference value. The `g g > H` amplitudes are proportional to `aS` (HEFT at tree level,
  the electroweak two-loop amplitude) or `aS^2` (HEFT at one loop, the electroweak
  three-loop amplitude). They use the reference value unless `GgHOptions::alpha_s` (the
  `alpha_s` argument of Python's `ggh`) gives another.

## Parameters and mass ratios

**Parameters.** The inputs are those of the `(aEWM1, Gf, MZ)` scheme of the Standard
Model UFO with `MH`, `MT`, `ymt`, `aS` and the bottom mass `MB` and Yukawa mass `ymb` of
the QCD pieces; every derived quantity (`MW`, `sw2`, `vev`, couplings) is taken
symbolically from FeynKIT's model. pp_hj has **one default parameter set**, the same in
Rust (`SmInputs::pp_hj_default`, `Calculator::new()`), Python (`pp_hj.Parameters()`,
`pp_hj.Calculator()`) and on the command line (no input options), whatever is
evaluated: the masses of the QCD boundary grid, **`MH = 125`**,
**`MT = ymt = 125 sqrt(23/12)`** (`mt^2/mH^2 = 23/12`) and **`MB = ymb = 4.2`**, with
`aEWM1 = 132.2319487142026`, chosen so that **`MW = 80.385`** (to better than 1e-15),
`Gf = 1.16639e-5`, `MZ = 91.1876` and `aS = 0.118`. The inputs are exact rationals, so
the default `MT` is `125 sqrt(23/12)` to 40 significant digits
(`173.0546638107932260955054738522394168798`): its `mt^2/mH^2` is `23/12` to `1e-39`,
far below the 25-30 digits of the grid, and pp_hj recognises it (any mass within `1e-35`
of the grid's ratio, `SmInputs::top_on_qcd_grid`) as the grid's mass. Other inputs are
set explicitly, each option changing that input only:

| | Rust | Python | command line |
|---|---|---|---|
| single inputs | `CalculatorBuilder::mt("173")?` (and `mh`, `ymt`, `mb`, `ymb`), or `inputs(SmInputs { aewm1: decimal("132.2319")?, ..SmInputs::pp_hj_default() })` | `pp_hj.Calculator(pp_hj.Parameters(mt=173))` | `--MT 173` (and `--aEWM1`, `--Gf`, `--MZ`, `--MH`, `--ymt`, `--MB`, `--ymb`, `--alpha-s`) |
| the old electroweak code's masses (`MH = 125.09`, `MT = ymt = 173`) | `SmInputs::electroweak_reference()` | `pp_hj.Parameters.electroweak_reference()` | `--electroweak-reference` |
| a MadGraph `param_card.dat` | `calculator::madgraph::parse_param_card` | `pp_hj.Parameters.from_param_card(path)`, `pp_hj.QcdOptions.from_param_card(path)` | `--param-card PATH` |

`eval` echoes the inputs it used, `Calculator.inputs()` returns them in Python. The old
electroweak plugin's `param_card.dat` has the masses of `electroweak_reference` and
truncates `aEWM1` to `132.2319` (`MW = 80.38499404477372`). The electroweak values move
by about 3e-7 between the two values of `aEWM1`; HEFT and top do not move.

**Mass ratios.** The electroweak master integrals depend on `s`, `t`, `u` and the ratio
`b = mH^2/mV^2` (`V = W, Z`). The point bank stores boundary values at two fixed ratios
(those of the old code's grid, `13074/5399` and `14631/7775`, i.e. `MH = 125.09`). The
electroweak engine evaluates every point at the exact ratio of your parameters: when it
differs from the stored one, as at the default `MH = 125`, the transport also moves in
`b`, and the error estimate refers to the point you asked for. On 400 random rows of the
old Monte Carlo table (W and Z, tolerance 1e-6, the rows' `s - mH^2`, `t` and `u` kept)
the default `MH = 125` costs about 10-20% more core-seconds per point than
`MH = 125.09` with the full grid (about 0.17-0.23 core-s per point on 1 to 16 threads;
repeated runs spread by about 10%, so the split by thread count is noise), and no
measurable difference with the shipped bank (about 0.35 core-s per point); the work
counted per point is the same, no point fails and every estimate meets the tolerance
(`crates/pp_hj/examples/ew_engine_bench.rs`, `card=default` with and without
`mh=125.09`). Pass `MH = 125.09` (or `--electroweak-reference`) for electroweak work at
the bank's ratios.

**Comparison with the old numbers.** With the old plugin's `param_card.dat`
(`--electroweak-reference --aEWM1 132.2319`), HEFT and the top loop agree with the old
numbers to about 1e-15. The electroweak ones differ by
about 1e-7 at the check point: the old code evaluated the electroweak amplitudes at the
mass ratios of its grid instead of its masses, keeping `s` and `t`, which moved `u` by
`2.3e-3 GeV^2` with its card. On the old Monte Carlo table this changes
`2Re(EW HEFT*)` by more than 1e-5 at 240 of the 29,175 points (all with `|t|` or `|u|`
below 100 GeV^2, up to 4.6e-2); at 60 of them we compared with 22-digit references at
the requested masses, and there the old code's numbers are the ones that are off.
The tests
that compare with the old code rebuild its inputs (its card, and its points at the
grid's mass ratios) and reproduce its numbers to about 1e-15 at the check point and to
better than 1e-5 on the whole table.

## Precision target and error estimates

Every evaluated quantity aims at a relative precision `target`, **default `1e-5`**, at
every point. Set it with:

- Rust: `Calculator::builder().precision_target(1e-7)`, or
  `calculator.set_precision_target(1e-7)?` on an existing calculator;
- command line: `--precision 1e-7` (a global option, before or after the command:
  `pp_hj --precision 1e-7 eval points.json --term ew_heft`);
- Python: `pp_hj.Calculator(precision_target=1e-7)` or
  `calc.set_precision_target(1e-7)`.

The target applies as

```text
error <= target * scale,   scale = |value|                                for |A_L|^2,
                           scale = max(|value|, 0.01 * 2 ||A_L|| ||A_R||)  for 2 Re(A_L conj A_R).
```

An interference that crosses zero is thus measured against 1% of its Cauchy-Schwarz
bound. The error is a bound built from each provider's estimate of the relative error
of its amplitude in the helicity-summed Gram norm (HEFT: rounding only; top loop:
empirical bounds of the scalar integrals in binary64, double-double or MPFR; EW: the
propagated errors of the transported master integrals and of the projection) plus the
binary64 rounding of the assembly. Providers are first asked at `0.25 * target`; points
that miss the target are re-requested from the dominant provider at a tighter tolerance
(at most four rounds). Points that still miss it keep their best value and are flagged
(`met`, `point_met`, `*_met` columns); a point at which a provider cannot produce a
value at all is reported as a failure naming the contribution and the point. The plain
values API (Rust `Calculator::evaluate` and `evaluate_subprocess`, Python `evaluate`
without `detailed`) raises such a failure instead. It also raises `Error::Accuracy`
(Python `pp_hj.AccuracyError`) for a value without a significant digit, an estimated
relative error of 1 or more, naming the point; values that miss the target by less are
returned with one warning per call (Rust `Calculator::warnings`, which keeps 100 of them,
Python a `pp_hj.PrecisionWarning`; the command line reports misses on standard error).

**What the target governs in the QCD pieces.** In the QCD evaluator (the quark
subprocesses, the two-loop QCD pieces and the QCD output modes other than `eps^0`) the
one-loop amplitudes are evaluated to `0.25 * target`, escalating the arithmetic where
binary64 does not reach it, and HEFT is a closed form (rounding only). The two-loop QCD form
factors do not depend on the target. Their rational coefficients are evaluated to a fixed
relative `1e-11` of each form factor's scale (raising the MPFR precision up to 848 bits),
and their master integrals come from the grid's records or from transports that aim at
`1e-16`. The errors of both enter the estimate. So a two-loop term has the same value and
the same estimate at every target, at least as accurate as the target asks wherever it is
flagged as met. Its flags follow the rule of every term: `met` when its estimated relative
error is at most the target, otherwise missed (the plain API warns). It is never
re-requested at a tighter tolerance (`rerequested_points` is 0 for an evaluation through
the QCD evaluator). Targets below about `1e-11` are therefore generally missed by the two-loop
terms, and a looser target does not make them faster.

**The error estimates are estimates, not proofs.** They combine rounding analysis with
bounds calibrated on measurements, and they were checked against independent
high-precision references: electroweak estimates on 1,200 evaluations (300 rows of the
old Monte Carlo table, W and Z, tolerances 1e-6 and 1e-10) against 24-, 22- or 20-digit
references (no true error above its estimate; true/estimate median 0.014 at 1e-6 and
0.028 at 1e-10, at most 0.51: `docs/benchmark/data/validation.json`),
top-loop estimates on 6,006 points against 512-bit references. They are not rigorous
bounds, and points can exist where they are too small. The estimates of returned form
factors (`form_factors`, `qcd_form_factors`) are those of the binary64 values returned:
they include the rounding of the values to binary64 (for the electroweak form factors a
rigorous bound, `2^-53` of every component, in the Gram norm; for the HEFT closed form a
bound on its binary64 arithmetic), so a tolerance below binary64 precision (about `1e-16`)
cannot be met: the electroweak engine flags it (`met = false`, with a note) and
`form_factors` warns. Known limits, all flagged:

- Per-helicity values of the configurations `l1 = l2 = -l4` are limited by binary64
  rounding at very high energies (about 1e-7 relative at 13 TeV for the top loop), and
  per-helicity values of strongly suppressed configurations near collinear limits can
  miss the target, because the form factors are controlled on the helicity sum (the plain
  API then warns, or raises `AccuracyError` for a value without a significant digit; ask
  for the helicity sum, or with `detailed=True`). The configurations that a quark channel's
  helicity rules exclude are exact zeros.
- The electroweak engine rejects points outside its supported region at once, as
  failures naming the bound (`ew::engine::SupportedRegion`): soft points with
  `(s - mH^2)/s < 1e-6`, and collinear points whose `min(|t|,|u|)/(s - mH^2)` lies below
  a bound that depends on the energy `s - mH^2` and on which invariant is small (small
  `t` is served down to `1e-10` at high energy, small `u` only to `1e-7`; both bounds
  rise towards the soft corner). Every row of the old Monte Carlo table is inside except
  row 6634 (soft, small `u`), which no budget serves.
- Each electroweak point has a **deterministic work budget**, counted in kernel charts
  (one unit is about 10 ms of one core) from what the transports do, not from time: by
  default 15,000 units per phase of a point (about 3 core-minutes; the old Monte Carlo
  table needs a median of 30 units per row, W and Z together, and at most 688). Set it
  with `CalculatorBuilder::work_budget(units)`, `--work-budget UNITS` or
  `pp_hj.Calculator(work_budget=units)`; below 46 units only points stored in the bank
  are served, since a transport starts only when the remaining work pays for one chart
  at the price of RustFlow's MPFR fallback. The result of a point therefore depends only on
  its inputs, the bank and the settings, not on the machine, its load or the number of
  threads. A point that uses up its budget returns its best value with its honest
  estimate (flagged when it misses the target), or fails when a master integral could
  not be obtained at all. Points near the region's edges can do so for tight targets.
  Behind the work budget a wall-clock cap of 15 minutes per point
  (`EngineOptions::escalation_budget`, 120 s before) stops pathological cases; only a
  result cut off by that cap depends on the machine's load. Each of a point's seven
  master-integral vectors may use the whole budget in its first round, so the worst case
  of one point is about seven budgets (20 core-minutes); the points we measured that use
  up the budget stayed near one (under a core-minute).

## Threads

`threads = n` (`--threads n`) gives the calculator a private pool of `n` threads for the
HEFT and top-loop evaluation and gives the electroweak engine `n` threads of its own;
the default is one thread and the global rayon pool is never touched. The transports of
the QCD master integrals use the same `n` threads (one after the other for `n = 1`).
Results do not depend on the number of threads (tested bit for bit). Without a Symbolica
licence the electroweak engine and the QCD transports use one thread, and only the owner
thread may build calculators and evaluate electroweak amplitudes (see
[The Symbolica licence](#the-symbolica-licence)).
The browser build cannot start threads: it takes `threads = n` as one thread, with one warning
(`Calculator.warnings`, and once per process on standard error), and gives the same results
([What differs in the browser](#what-differs-in-the-browser)).
The primary cost measure is core-seconds per phase-space point: threads shorten the wall
time of a batch, not its cost.

## Caches: point banks and the compiled projection

### The point bank

The electroweak engine starts every transport from a stored boundary value of the master
integrals: the *point bank*, files `*.pphj` in a portable binary format (exact rationals,
independent of the build; specified in [docs/cache-format.md](docs/cache-format.md)).
Every computation uses `pp_hj::cache::default_banks`, which merges, in this order:

1. the banks you give explicitly (`CalculatorBuilder::bank`, `banks=[...]`, `--bank`;
   files or directories of `*.pphj` files);
2. every `*.pphj` file of [the grid](#the-grid) (`$PP_HJ_CACHE_DIR`, else
   `~/.local/share/pp_hj/grids` if it exists) and of its grown layer `grown/`;
3. the **shipped bank, embedded in the library** (`data/cache/planar.pphj` and
   `nonplanar.pphj`, 1,177 records per family, 14.9 MB; cargo feature `embedded-bank`),
   so that no data files are needed at run time.

At points present in several sources the more accurate record wins. `--no-default-banks`
(`default_banks(false)`, `default_banks=False`) keeps only the explicit banks.
`pp_hj bank` shows what a calculator loads, `pp_hj_cache defaults` what the lookup
finds. A `*.pphj` file of the grid that is not a readable bank (damaged, or
not a bank at all) stops electroweak evaluations with a cache error naming the file:
every one when its header or index is damaged, otherwise those that need a damaged
record (which also hides the shipped bank's intact copy of it). HEFT and top-loop
evaluations are not affected. A file cut short (an interrupted
download or write) is read up to its last complete record. Check a file with
`pp_hj_cache verify FILE`, then delete or replace a damaged one, or salvage the complete
records of a truncated one with `pp_hj_cache recover --output NEW.pphj FILE`.

**The full grid.** The shipped bank serves the whole physical region; the electroweak
full grid of [the grid](#the-grid) (the complete boundary grid of the old implementation
converted to point banks, `planar-full.pphj` and `nonplanar-full.pphj`, 65,376 records)
makes transports shorter, in particular near the soft and collinear limits, and about
halves the cost per point. `pp_hj_cache convert-grid` produces the same two files from the
grid directories of the old implementation ([docs/cache-format.md](docs/cache-format.md),
section 5). How runs add records to the bank and how to share them:
[How the grid fills during runs](#how-the-grid-fills-during-runs) and
[Packing and sharing an enhanced grid](#packing-and-sharing-an-enhanced-grid);
[docs/cache-format.md](docs/cache-format.md) is the reference for the format, the merge and
locking rules and the measurements.

### The compiled projection

The electroweak engine projects the master integrals onto the form factors with a
compiled Symbolica evaluator. Building it takes about 7 s; `pp_hj` therefore stores it
on disk on first use (about 4 MB per Symbolica and `pp_hj` version) and later processes
load it in about 0.1 s (engine start-up then about 1 s). The directory is
`$PP_HJ_EVALUATOR_CACHE` if set (`off`, `0` or an empty value disable the cache), else
`$XDG_CACHE_HOME/pp_hj`, else `~/.cache/pp_hj`. A file is used only if its digest
matches and it reproduces recorded values bit for bit; otherwise the evaluator is
rebuilt and stored again, so deleting the directory is always safe. Files of other
versions that no process has loaded for 30 days are removed when a new one is stored.
The coefficients of the QCD amplitudes are compiled the same way, once per amplitude set
and loop order (22 to 32 s for the two-loop `g g > H g` on our loaded host, less than a
second for every other set), and stored in the same
directory as `qcd-*.bin`: a program is stored only if it reproduces Symbolica's own
evaluator bit for bit at a check point, and loaded only if it reproduces the values
recorded there. The keys of these files cover the source that builds the evaluators, so an
update of pp_hj that touches it compiles them once more (the update that brought the
WebAssembly build did, and so did the one that made the set-up stages say what they build;
the sentences themselves are in `pp_hj::setup`, outside that source). The `qcd-*.bin` files of
an earlier key are not removed: after such an update they can be deleted by hand (29 MB).
The transport kernels of the QCD masters are kept there too, as `transport-kernel-*.bin`
(6.9 MB for the two-loop one, [Off the nodes: one kernel for the page](#off-the-nodes-one-kernel-for-the-page)):
those of another key that no process has read for 30 days are removed when one is stored or read.
Which of the two happens, a compilation or a read, is said by the progress display of the
call that needs the evaluators, and recorded
([What the first calls build](#python)). In the browser build the directory lies in the
page's memory and is gone when the page is closed, unless the page keeps it in the storage of
the browser, as the page of `just wasm-notebook` does
([Keeping the compiled evaluators](#keeping-the-compiled-evaluators)).

## The browser build (WebAssembly)

pp_hj builds for WebAssembly (`wasm32-unknown-emscripten`) as a wheel for
[Pyodide](https://pyodide.org), CPython in the browser, and its example notebook exports as a
static [marimo](https://marimo.io) page that computes in the visitor's browser, without a
server. The wheel comes from the same workspace and lock file as the native build. It holds
the Python module only, runs on one thread, and is **grid-less**: it computes from the data
inside it, the electroweak point bank and the 44 shipped nodes of the QCD grid, and a page
cannot load a grid.

```sh
just wasm-wheel             # dist/pp_hj-0.1.0-cp310-abi3-pyemscripten_2026_0_wasm32.whl
just wasm-test              # the wheel under Node in Pyodide, against the native values
just wasm-notebook          # example/notebook.py as a static page in dist/notebook
just wasm-notebook-serve    # the page on http://127.0.0.1:8000/
just wasm-notebook-test     # the page in a headless browser
```

### Cargo features

| feature of `pp_hj` | default | what it selects |
|---|---|---|
| `native` | yes | GMP and MPFR arithmetic and the threaded RustFlow engine, forwarded to every dependency; selects `grid-archives` |
| `wasm` | no | Symbolica's pure-Rust arithmetic (Malachite integers, Astro floats) and no SymJIT, forwarded to every dependency: the configuration of the WebAssembly build |
| `embedded-bank` | yes | the shipped electroweak point bank (14.9 MB) inside the library |
| `embedded-qcd-bank` | no | the 44 shipped QCD nodes (`data/cache/qcd`, 3.6 MB) inside the library, searched after the grid and the source tree |
| `grid-archives` | yes | `pp_hj::grids::{fetch, install, pack}` (tar, zstd, a `curl` subprocess); without it, which only a `wasm` build can be, the three return `Error::Unsupported` |
| `cli` | yes | the tools `pp_hj`, `pp_hj_cache` and `pp_hj_qcd_systems` and the tests that start them (clap, signal-hook); selects `grid-archives` |

Exactly one of `native` and `wasm` selects the arithmetic of the whole dependency graph: none
or both is a compile error that says so. A dependency declared with `default-features = false`
therefore names one of the two, and whichever of the other four it wants. `native` brings
`grid-archives` with it: a native library always has the three grid functions, also for a
dependant that names `native` alone, and only a `wasm` build is without them. The Python module
does so (`crates/pp_hj_py/Cargo.toml`): it takes `pp_hj` without default features plus
`embedded-bank`, and has two features of its own, `native` (the default: `pp_hj`'s default
features) and `wasm` (`pp_hj/wasm` and `pp_hj/embedded-qcd-bank`, so neither the archives nor
the tools). RustFlow's build script checks the graph that the embedding workspace resolves
([Installation](#rust-crate-and-command-line-tool)). A build without the default features
tells it the same selection, as `scripts/wasm/build_wheel.sh` does:
`RUSTFLOW_WORKSPACE_FEATURES` (comma-separated `package/feature`) and
`RUSTFLOW_WORKSPACE_NO_DEFAULT_FEATURES=1`.

The `wasm` feature selects the arithmetic only. What a platform without threads does
differently follows the target (`pp_hj::platform`), so the feature also builds for the host,
with threads and tools. That is how the pure-Rust arithmetic is told apart from the 32-bit
target ([Known limits](#known-limits) has the result):

```sh
export RUSTFLOW_WORKSPACE_FEATURES="pp_hj/wasm,pp_hj/embedded-bank,pp_hj/grid-archives,pp_hj/cli"
export RUSTFLOW_WORKSPACE_NO_DEFAULT_FEATURES=1
cargo test --release -p pp_hj --no-default-features --features wasm,embedded-bank,grid-archives,cli
```

### Toolchain and recipes

The recipes need `uv`, `rustup`, `git`, GNU `make`, a C compiler and `ar` for the host (build
scripts run there), `python3`, `curl`, `tar`, `sha256sum`, Node 24 or later, and network access
(`git`: Pyodide's cross-build environment clones the Emscripten SDK with it; `curl`, `tar`,
`sha256sum` and Node: `just wasm-test`). They install everything else on first use. Most of it
goes into `.wasm-tools` of the checkout (or `$PP_HJ_WASM_TOOLS`), apart from pp_hj's own
environment `.venv`; the Rust toolchain goes where `rustup` keeps its toolchains (about
0.7 GB) and the Python 3.14 of the two tool environments where `uv` keeps its Pythons. A first
build from a fresh clone took about 7 GB of disk in all (sizes of the files, on a file system
that does not compress them). If another `cargo` comes first on the `PATH` (a distribution's),
`just wasm-wheel` puts that of the toolchain before it. The versions are pinned in the
`justfile`:

| tool | version | used by |
|---|---|---|
| Rust toolchain with the target `wasm32-unknown-emscripten` | 1.98.0 (`RUSTUP_TOOLCHAIN` names another, at least 1.96) | `wasm-wheel` |
| pyodide-build and maturin, in a Python 3.14 environment | 0.39.0 and 1.15.0 | `wasm-wheel` |
| Pyodide's cross-build environment, with its Emscripten SDK and Pyodide's headers (1.7 GB) | 314.0.7 | `wasm-wheel` |
| Pyodide, the npm package; numpy, micropip and pytest from Pyodide's CDN | 314.0.0, the release that marimo 0.26.0 loads | `wasm-test` |
| marimo and Playwright, in a Python 3.14 environment | 0.26.0 and 1.61.0 | `wasm-notebook`, `wasm-notebook-test` |
| Playwright's Chromium (or the browser asked for) | Playwright's | `wasm-notebook --offline`, `wasm-notebook-test` |

marimo is pinned because a release of marimo fixes the Pyodide its pages load.

| recipe | what it does | arguments |
|---|---|---|
| `just wasm-wheel [OUTDIR]` | builds the wheel into `OUTDIR` (default `dist`): the Zstandard wheel, the one to host, with its `.sha256`, and in `OUTDIR/pypi` the Deflate wheel, the form PyPI accepts | the settings below |
| `just wasm-test [ARGUMENTS]` | installs the wheel in Pyodide under Node and runs the smoke test and pytest ([Tests](#tests-of-the-browser-build)), once per Pyodide release | `--quick` (without the off-node two-loop QCD transports), `--smoke` (the smoke test only), `--wheel PATH` (a wheel, or a directory with exactly one; default `dist`), `--report FILE` (what was measured, as JSON), `-- PYTEST ARGUMENTS` |
| `just wasm-notebook [OUTDIR]` | exports `example/notebook.py` with the wheel as a static page into `OUTDIR` (default `dist/notebook`), an editable notebook ([The notebook page](#the-notebook-page)), with the licence files of the wheel in `licenses/`, and writes `pp_hj-page.json`, what was exported from what. The page is built beside `OUTDIR` and takes the place of an earlier one only when it is complete: a failed or interrupted export leaves the earlier page as it was. Files in `OUTDIR` that are not part of a page stay; a directory that holds such files and no page is refused | `--mode edit` (default) or `run`, `--offline`, `--no-graphs` (a page that loads no HEPKit), `--hepkit-wheels DIRECTORY` (with `--offline`: HEPKit's wheels from there, not from PyPI), `--wheel PATH`, `--if-needed` (nothing when the page is up to date), `--keep-ld-library-path` (with `--offline`: start marimo's browser with the caller's `LD_LIBRARY_PATH`; by default without it, as the test does) |
| `just wasm-notebook-serve [DIRECTORY]` | serves the page with Python's own server and the two isolation headers ([The notebook page](#the-notebook-page)) | `--port PORT` (default 8000; 0: a free port), `--bind ADDRESS` (default 127.0.0.1), `--no-isolation` |
| `just wasm-notebook-test [DIRECTORY]` | exports the page if it is not up to date, serves it and checks it in a headless browser | `--browser chromium` (default), `firefox` or `webkit`; `--mode`, `--offline`, `--no-graphs`, `--hepkit-wheels` and `--wheel` as for the export; `--color-scheme light` (default) or `dark` (the theme the browser asks for); `--block-graphs`, `--stall-graphs`, `--manifest missing` or `refused` (the page that cannot get HEPKit: [Tests](#tests-of-the-browser-build)); `--visits N` (N visits in one browser context: the later ones must read what the first compiled), with it `--stale` and `--new-worker`, and `--storage unavailable`, `unanswered` or `full` (the storage that keeps the compiled evaluators fails); `--no-isolation` (a host without the two isolation headers), `--service-workers block`, `--subpath PATH` (the page below a path of Python's own server); `--no-export`, `--interrupt`, `--off-nodes` (at the end, the node cell at points off the nodes, twice; with `--visits` also at the end of the first visit, and the last visit must read the kernel: [Off the nodes](#off-the-nodes-one-kernel-for-the-page)), `--screenshot FILE` (with `--screenshot-stages` also the page on the way), `--report FILE`, `--timeout SECONDS` (the whole test, default 1500, 400 more for every visit after the first, 600 more with `--off-nodes` and 300 more with both), `--open-timeout` and `--cell-timeout` (default 600 each), `--keep-ld-library-path` (start the browser with the caller's `LD_LIBRARY_PATH`) |

| variable | meaning |
|---|---|
| `PP_HJ_WASM_TOOLS` | the directory of the tools (default `.wasm-tools`): `venv`, `xbuildenv`, `pyodide-dist-<version>`, `notebook`, `playwright-browsers` |
| `PP_HJ_WASM_PYODIDE` | the Pyodide releases `just wasm-test` tests in, separated by spaces (default `314.0.0`; `"314.0.0 314.0.7"` adds the release of the cross-build environment) |
| `RUSTUP_TOOLCHAIN`, `PYODIDE_XBUILDENV_PATH` | another toolchain, another place for the cross-build environment (default `$PP_HJ_WASM_TOOLS/xbuildenv`) |
| `PLAYWRIGHT_BROWSERS_PATH` | browsers that Playwright uses instead of downloading its own, for systems on which its own do not start |
| `CARGO_BUILD_JOBS`, `CARGO_TARGET_DIR` | honoured by the build; `CARGO_BUILD_JOBS` also bounds Binaryen's threads |
| `WASM_ROUTE` | `pyodide` (default: pyodide-build drives maturin) or `maturin` (maturin alone, for a toolchain that is already complete; not tested) |
| `WASM_FEATURES`, `WASM_PROFILE` | the cargo features of `crates/pp_hj_py` (default `wasm`) and the cargo profile (default `wasm-release`) |
| `WASM_OPT_LEVEL`, `WASM_OPT_DEDUPLICATE` | the level of the Binaryen pass after the link (default `-O0`; `default` for Emscripten's own) and whether it merges identical functions (default 1) |
| `WASM_ZSTD` | 1 (default): the Zstandard wheel plus the Deflate one; 0: the Deflate wheel only |
| `WASM_FETCH` | 1 (default): `cargo fetch --locked` first |
| `WASM_KEEP_PATHS` | 1: do not fail when the wheel names directories of the build machine |

The `WASM_*` settings are those of `scripts/wasm/build_wheel.sh`, whose header describes them.
The module is built with the profile `wasm-release` of the root `Cargo.toml` (`opt-level = 3`,
16 codegen units, no debug information, stripped) and only its entry point is exported. The
directories of the build machine are replaced by neutral names at compile time and in the
wheel's metadata. A wheel that still names one, holds byte code or holds anything but the one
WebAssembly module is refused.

**Without `just`.** The steps of `just wasm-wheel`, from the root of a checkout:

```sh
uv venv --python 3.14 .wasm-tools/venv
uv pip install --python .wasm-tools/venv/bin/python pyodide-build==0.39.0 maturin==1.15.0
rustup toolchain install 1.98.0 --profile minimal --target wasm32-unknown-emscripten
export PATH="$PWD/.wasm-tools/venv/bin:$PATH"
export PYODIDE_XBUILDENV_PATH="$PWD/.wasm-tools/xbuildenv"
pyodide xbuildenv install 314.0.7        # the Emscripten SDK and Pyodide's headers
bash scripts/wasm/build_wheel.sh dist    # dist/pp_hj-*.whl, its .sha256, dist/pypi/pp_hj-*.whl
```

and of `just wasm-test`:

```sh
bash scripts/wasm/fetch_pyodide.sh 314.0.0 .wasm-tools/pyodide-dist-314.0.0
node scripts/wasm/test_wheel.mjs --pyodide .wasm-tools/pyodide-dist-314.0.0
```

The other three recipes each run one script of `scripts/wasm` (`export_notebook.py`,
`serve_notebook.py`, `test_notebook.py`) with the Python of `.wasm-tools/notebook`; the header
of each script has its usage.

**The wheel.** `pp_hj-0.1.0-cp310-abi3-pyemscripten_2026_0_wasm32.whl` is 29.7 MB with
Zstandard entries and 42.9 MB with Deflate; its 15 files unpack to 115.1 MB, of which the
module is 114.5 MB. Next to pp_hj's own `LICENSE` its `dist-info/licenses` holds
`symbolica/License.md`, the licence of the Symbolica inside the module
([Symbolica's licence in the wheel and the page](#the-notebook-page)). Pyodide 314
(Python 3.14) reads Zstandard wheels: host that one and
install it in a page with `micropip.install` and its URL, with numpy from the Pyodide
distribution. Ten full builds took 396 to 635 s with `CARGO_BUILD_JOBS=16` on our loaded
host (the largest compiler process 4.5 to 4.8 GB); four builds that compiled only pp_hj again
took 326 to 389 s, and a repack without Rust changes 90 s. The checkout may lie in a directory whose name
has spaces (one of the nine was built so, and its wheel passed the smoke test).

### What differs in the browser

`pp_hj.build_info()` tells the builds apart. The browser build returns
`{"platform": "webassembly", "arithmetic": "portable", "threads": False, "grid_archives": False,
"embedded_bank": True, "embedded_qcd_bank": True}`, a native build from `just dev-install`
`"native"`, `"gmp-mpfr"`, `True`, `True`, `True` and `False`.

- **One thread.** A WebAssembly module in Pyodide cannot start a thread. A calculator asked
  for more takes one and records one warning, `the WebAssembly build of pp_hj runs on one
  thread: threads=8 is taken as threads=1` (`Calculator.warnings`, and once per process on
  standard error); `threads` and `ew_threads` then read 1. The electroweak engine, the
  transport kernels and the grid provider take one thread in the same way, and a batch gives
  the numbers of `threads=1`.
- **Calls run on the calling thread.** Natively with a licence a monitored call works on a
  worker thread while the calling thread polls. Here, as natively without a licence, the work
  stays on the calling thread, and the progress display and the interrupt are served from the
  checkpoints of the work: between points, between the transports of an electroweak point,
  before every Taylor chart, and when a set-up stage starts.
- **Interrupts.** Pyodide has no signals. A page writes an interrupt into Pyodide's interrupt
  buffer (marimo's interrupt button does), and the next checkpoint raises `KeyboardInterrupt`;
  the calculator stays usable and returns what an uninterrupted call returns. Under Node the
  exception came 0.01 to 0.17 s after the write during an electroweak batch and 1.6 to 3.7 s
  after it during a two-loop QCD transport (more than ten runs). The buffer is shared memory, which a
  browser gives only to a cross-origin isolated page ([The notebook page](#the-notebook-page)).
  The page of `just wasm-notebook` makes itself such a page where its host does not.
- **Time limits.** The wall-clock cap of a QCD transport (`qcd_transport_seconds`) has no
  timer thread here. It is checked before every Taylor chart, again after the progress display
  of that chart has returned, and before a transport that came back complete is accepted (on
  the general route also before and after every stage of a segment). A chart or a stage in
  progress is finished first ([Known limits](#known-limits) has how long a stage can be); the
  error is the same `BudgetError`. Under a cap of 12 s a transport stopped after 8 to 11 Taylor
  charts.
  The cap of an electroweak point (15 minutes) is compared with the clock between the
  transports of the point. The chart budget and the work budget remain the limits that bind.
- **Progress displays.** No state arrives while a set-up stage runs (building the electroweak
  engine or a transport kernel, compiling coefficient functions: a second to more than a
  minute), and nothing on a page can update meanwhile. A display therefore appears with the
  state that announces such a stage, without its usual delay of 0.4 s, and shows the sentence
  of the stage ([What the first calls build](#python)) followed by `the page cannot update
  until it is done`. The sentence says what is built, that it is built once per visit of the
  page (once in this browser, on a page that keeps its evaluator cache between visits), what
  it took when we measured it and, for the one stage that needs it, the memory it
  takes ([What is built, and when](#what-is-built-and-when)). The display is called again as
  soon as the stage is over, and then reads `one-time set-up done in 34.1 s`. During an
  8-point electroweak call 38 to 40 states arrived. A display may compute: it is called while pp_hj
  holds nothing but what belongs to the request in flight, so an evaluation with another
  calculator from inside a display returns its values at any stage, also when it needs the
  very coefficients whose compilation the display was just told of. A display must not call
  the calculator it reports on: `set_precision_target` from a display is refused at once
  (`UnsupportedError`), since it would wait for the evaluation that called the display, and an
  evaluation of the point in flight is not recognised as such in this build and transports
  that point a second time.
- **The QCD nodes are inside the library.** The four banks of `data/cache/qcd` (44 nodes per
  system and mass) are found with no directory and no environment variable. The two-loop QCD
  pieces work at those nodes at once and elsewhere after a transport from them, which is long
  ([Measurements](#measurements)); `Calculator(qcd_region="nodes")` refuses other points
  instead.
- **No grid.** `pp_hj.grids.fetch`, `install` and `pack` raise `UnsupportedError`: `pp_hj
  grids fetch is not part of the WebAssembly build of pp_hj, which runs in the browser on the
  data it ships (the electroweak bank and the 44 QCD nodes): it has no grid archives, no
  download and no installation. ...`. `Calculator(grow_grid=True)` (and `grow_bank`) raise it
  too: `the grid cannot grow in the WebAssembly build of pp_hj (grow_grid): growth writes a
  grown layer under file locks, which this platform does not have. ...`. `pp_hj.grids.status()`
  and `verify()` work; the status displays as one sentence, `the browser build runs without a
  grid: it computes from the data inside the library (the electroweak bank and the 44 shipped
  QCD nodes)`, and its dict is what it is anywhere (`kind` is `"none"`).
- **No command line.** The wheel holds the Python module; `pp_hj`, `pp_hj_cache` and
  `pp_hj_qcd_systems` are not built.
- **No licence key.** `pp_hj.licence_status()` reports `licensed`, `max_threads` 1 and the
  summary `WebAssembly build: Symbolica needs no licence key here, and every computation runs
  on one thread (a request for more threads is taken as one).`
  ([The Symbolica licence](#the-symbolica-licence)).
- **Files live in memory.** Pyodide's file system is in the page's memory: banks can be
  written and read there (without file locks, which `pp_hj.verify_bank` reports), and the
  cache of compiled evaluators starts empty at every visit, unless the page fills it from the
  storage of the browser. What a native installation compiles once on a machine, a page
  compiles once per visit, or once in a browser when it keeps the cache there, as the page of
  `just wasm-notebook` does
  ([Keeping the compiled evaluators](#keeping-the-compiled-evaluators)); its displays say
  which.
- **Arithmetic.** Symbolica's pure-Rust numbers replace GMP and MPFR. Their `Float::to_f64`
  loses digits on a 32-bit target: a number of at most 32 bits comes back with 10 digits
  ([symbolica-dev/symbolica#181](https://github.com/symbolica-dev/symbolica/issues/181)).
  pp_hj carries its own exact conversion for that backend; with MPFR the conversion is
  MPFR's.
- **Feynman graphs need HEPKit in the same Pyodide.** HEPKit, which draws them, is the
  `symbolica` Python package, with a WebAssembly module and a Symbolica of its own. pp_hj's
  wheel does not contain it: with the wheel alone `pp_hj.amplitudes()` lists the amplitudes
  without graphs and says so. With the package installed (`await
  micropip.install("symbolica")`) the graphs are drawn as natively. pp_hj needed no change
  for that: Symbolica asks for no licence key on WebAssembly, so the guard that keeps a second
  unlicensed Symbolica out of a native process lets HEPKit in, and the two copies run side by
  side (pp_hj's electroweak reference values come out bit for bit next to it, whichever is
  imported first). `pp_hj.amplitudes().draw_graphs()` looks for the package again when it
  arrived after a table was displayed. typst has no build for Pyodide, so the labels are
  MathML in a font of the reader's system; otherwise the pictures are those native HEPKit
  draws without typst, the same bytes for all 12 graphs (symbolica 3.0.3, after pp_hj's
  clean-up, which cuts coordinates to a tenth of a point). The page of `just wasm-notebook`
  loads the package by itself ([The notebook page](#the-notebook-page)).

### What is built, and when

Nothing long happens before a call asks for it. Under Node 24 in Pyodide 314.0.0, each step in
the order of the page, with the WebAssembly memory after it and what pp_hj's log of set-up
stages gained (`pp_hj.progress.setup_log()`). The ranges are over two sets of eight Pyodide
instances, three of each in the page's order: at the revision that added the messages (host
load 216 to 265) and at the one that merged them with the Feynman graphs (load 127 to 138).

| step | time | heap after | what it builds |
|---|---|---|---|
| `micropip.install` of the wheel | 1.5 to 2.4 s | 275 MiB | nothing: the module and the data inside it are loaded |
| `import pp_hj` | 0.5 to 1.0 s | 275 MiB | nothing |
| `Calculator(qcd=QcdOptions(nf=4), progress=True)`, the first of a page | 0.2 to 0.3 s | 275 MiB | nothing (it derives its parameters) |
| the other cells that run when the page opens: the inputs, the grid status, the catalogue, a second calculator and its four `g g > H` pieces | less than 0.1 s | 275 MiB | nothing |
| HEFT, the top and bottom loops and their interferences at a point; the same for a quark channel | less than 0.1 s | 275 MiB | nothing: closed forms |
| a one-loop piece with its orders in ε (`output="orders:1,0"`, the Laurent series, the remainder) at a node | 0.9 to 1.4 s | 275 MiB | the one-loop coefficient functions of the subprocess |
| the first electroweak evaluation, one point | 13 to 15 s | 396 MiB | the electroweak engine, and with it the compiled projection |
| the first electroweak evaluation of a further calculator | 1.6 to 1.8 s | 396 MiB | the engine of that calculator |
| the first two-loop QCD evaluation of `q g > H q` or `q q~ > H g`, three terms at two nodes | 5 to 8 s | 275 MiB | the two-loop coefficient functions of that subprocess |
| the first two-loop QCD evaluation of `g g > H g`: three terms at two nodes, or `ytmt` alone at one | 39 to 47 s, or 31 to 51 s | 1188 to 1211 MiB | the two-loop coefficient functions of `g g > H g` |
| the same call again by a new calculator, also with another `nf`, scale, output or precision target | 5 to 12 s | unchanged | nothing |
| the same call again by the same calculator | 0.01 s | unchanged | nothing: its results are kept |
| the first two-loop point of a page that is not a node, `g g > H g` | 156 to 198 s | 1226 to 1260 MiB | the two-loop transport kernel (the one-loop kernel takes 0.2 s or less) and the coefficient functions as above; the rest is the transport |
| another such point, of the same calculator or of a new one | 75 to 78 s (the same calculator) | unchanged | nothing: it is transported, with the kernel of the page |

The heap of each row is that of a page that has done only this step and the cheap ones above
it; it never shrinks, so a page that has compiled the coefficient functions of `g g > H g`
stays at 1188 to 1211 MiB whatever it does next.

**What each stage took.** A display quotes one range for each stage, and this document, the
README and the notes of the page quote the same one wherever they speak of that stage. The
range covers every run we made of it that no other job of ours disturbed: the instances
above, the page in headless Chromium at both revisions and in their reviews
([Measurements](#measurements)), with and without the Feynman graphs, and the page at the
revision that keeps its compiled evaluators between visits
([Keeping the compiled evaluators](#keeping-the-compiled-evaluators)).

| stage of the browser build | the displays quote | what the runs gave |
|---|---|---|
| compiling the two-loop coefficient functions of `g g > H g` | 30 to 50 s; memory grows by about 0.9 GiB | 29.6 to 38.5 s in every run but two, which took 43.4 s (the page in Chromium) and 49.9 s (a first call for `ytmt` alone, under Node); the WebAssembly memory grew by 865 to 1035 MiB (to 1.2 GiB under Node, 1.3 GiB on a page without HEPKit and 1.4 GiB on one with it) |
| compiling the two-loop coefficient functions of a quark channel | about 1 s | 0.6 to 1.0 s |
| building the electroweak engine and compiling its projection | 11 to 18 s | 11.1 to 14.8 s, and 17.3 s in one visit of the page |
| building the engine of a further calculator | about 1 s | 0.9 to 1.0 s |
| building the engine with the projection read from a kept cache | 1 to 2 s | 1.2 to 1.6 s |
| building the two-loop transport kernel | 60 to 90 s | 61 to 87 s |
| the one-loop coefficient functions, a one-loop kernel, a set or a transport kernel read back from a kept cache | no duration | 0.6 s or less (0.5 to 0.6 s for the two-loop set of `g g > H g`, 27.7 MB; 0.12 to 0.13 s for the two-loop transport kernel, 6.9 MB) |

Visits of the page that were made while a compilation started on the same host took longer:
44.1 and 51.2 s for the coefficient functions, 15.2, 16.7, 18.4 and 18.7 s for the engine with
its projection. Of these, 51.2 s, 18.4 s and 18.7 s are outside the range the displays quote.

- **Is any two-loop set-up done before a two-loop evaluation is asked for?** No. Installing,
  importing, making calculators, the cells of the page that run on opening and every one-loop
  closed form leave the log empty and the heap at 275 MiB. The test `first_call_probe.py`
  fails if any of them builds anything
  ([Tests of the browser build](#tests-of-the-browser-build)).
- **What does the first two-loop QCD evaluation pay?** The compilation of the coefficient
  functions of its subprocess, and of no other: a quark channel evaluated first costs about a
  second of compilation and stays at 275 MiB. The set of a subprocess is compiled whole, so
  the first evaluation of `g g > H g` pays the 30 to 50 s whatever piece it asks for, `ytmt`
  alone included, although only `ytqcd` and `ybqcd` need the large program (27.7 MB
  in the evaluator cache, against 2 kB for each of the other three). The first two-loop
  call of a page takes about a second more than a later one beyond that, which no stage
  announces (the rules that express the masters of the amplitudes through the stored ones are
  parsed then).
- **What is repeated within a visit?** No compilation: not by a second click, another
  subprocess that was evaluated before, another `nf`, scale, output or precision
  target, nor by a second or third calculator (the coefficient functions and the projection
  belong to the page). A later evaluation of two-loop terms costs their evaluation, 5 to 12 s
  for three terms at two nodes with a new calculator, as the page's cell makes one per
  click; the same calculator returns the same points in 0.01 s. Each calculator builds its
  own electroweak engine (about 1 s without the projection). The transport kernels are the
  page's: the first point off the nodes builds the two-loop one (60 to 90 s), or reads it
  where an earlier visit in this browser built it, whichever calculator asks for it, and no
  calculator of the visit builds it again
  ([Off the nodes](#off-the-nodes-one-kernel-for-the-page)). A second run of the W and Z
  scan on the same calculator took 18 to 20 s after 30 to 38 s: it evaluates its 26 terms
  again.
- **What is repeated at the next visit?** Under Node, and on a page that does not keep its
  evaluator cache, everything in the table: a reload is a new visit, and the cache lies in
  the memory of the page. The page of `just wasm-notebook` keeps the cache in the storage of
  the browser, and a later visit in the same browser reads the coefficient functions and the
  projection instead of compiling them: its first two-loop evaluation of `g g > H g` took
  11 to 13 s instead of 40 to 55 s and left the heap at 0.4 to 0.7 GiB instead of 1.3 to
  1.4 GiB, and its first electroweak evaluation built the engine in 1.2 to 1.6 s
  ([Keeping the compiled evaluators](#keeping-the-compiled-evaluators)). The page keeps the
  transport kernels too: a later visit that leaves the nodes reads the two-loop one in a
  tenth of a second instead of building it for 60 to 90 s
  ([Off the nodes](#off-the-nodes-one-kernel-for-the-page)). The download, the installation
  and the evaluations themselves are repeated.

### Measurements

All on our shared host (2 x AMD EPYC 9754), which was loaded throughout, so single timings
are rough. The heap is the WebAssembly memory of the page, the memory of pp_hj and Python
inside the browser; it never shrinks. The browser needs more than that for the page as a
whole, which the second table below gives for the processes of the browser.

Under Node 24 in Pyodide 314.0.0 the steps of a page, with what each builds, are in
[What is built, and when](#what-is-built-and-when). The first calls are long because they
compile the coefficient functions and the projection, which a native installation reads from
[its cache](#the-compiled-projection) from the second process on, and the page of `just
wasm-notebook` from the storage of the browser from the second visit on:
[Keeping the compiled evaluators](#keeping-the-compiled-evaluators) has those visits.

HEPKit next to pp_hj (symbolica 3.0.3 and symbolica-fonts 3.0.3, 43.2 MB, without their
further requirements), under Node 24 in Pyodide 314.0.0 and 314.0.7: two runs of ours from
local files, one for each order, and the two tests of `just wasm-test`, which fetch the wheels
from PyPI.

| | time | heap before and after |
|---|---|---|
| `micropip.install` of the two wheels after pp_hj, which loads the module | 3.1 to 3.7 s | 275 and 411 MiB (229 and 411 MiB in the Pyodide of the tests) |
| the same before pp_hj is installed | 2.8 s | 36 and 283 MiB |
| `import symbolica`, then HEPKit's Standard Model | 0.2 s, then 0.01 to 0.05 s | unchanged |
| the 12 graphs of the catalogue | 0.5 to 1.2 s | unchanged |

HEPKit's module is a file of 160 MiB with 5 MiB of static data, and loading it alone raised
the heap by 194 MiB. The heap never shrinks, but most of that is free again afterwards and
pp_hj's computations use it: loaded first, HEPKit raises the largest heap of a visit by 0.1 to
0.2 GiB (the table of the page below), and loaded after the first two-loop call it did not raise
it at all (1306 MiB before and after, one run). The wheel's metadata asks for more on this
platform, `anywidget` and what it brings: 19 packages, 5.6 MB, for HEPKit's interactive
displays. A still picture needs none of them and the page leaves them out; with them the
installation took 10.4 s (one run). symbolica-fonts is needed: without it HEPKit refuses to
draw.

In the page of `just wasm-notebook`, headless, with `just wasm-notebook-test`: the page as it
is exported, and the page without HEPKit (`--no-graphs`), at a first visit in a browser. The
Chromium columns are the runs of the revision that merged the Feynman graphs with the
messages of the set-up stages: nine complete tests with the graphs and five without, at the
two commits whose wheels were tested (they differ in the figures the page quotes), on the
host at load 120 to 182; and the first visits of ten tests at the revision that keeps the
compiled evaluators, six with the graphs and four without (load 50 to 110), which were a
second faster in places and moved the lower end of some ranges by as much. The memory of the
browser's processes also covers the runs of the revision that added the graphs. A later visit
in the same browser reads what the first one compiled:
[Keeping the compiled evaluators](#keeping-the-compiled-evaluators) has its figures.
The Firefox column with the graphs is five runs: one at the revision that added the graphs,
one in its review, one at the revision that merged them with the messages, and the first
visits of two at the revision that keeps the compiled evaluators. The Firefox column without
graphs is from earlier revisions (host load 100 to 290).

| | Chromium 149 | Chromium 149, without graphs | Playwright's Firefox 151 | Playwright's Firefox 151, without graphs |
|---|---|---|---|---|
| idle after opening | 18 to 27 s | 14 to 21 s | 75 to 82 s | 58 to 72 s |
| of that the Feynman graphs: HEPKit's download and installation, its import, the drawing | 3.7 to 5.3 s: 2.7 to 3.8 s, 0.1 s, 0.9 to 1.3 s | | 15.0 to 15.9 s | |
| "Evaluate at the two nodes", first click | 41 to 55 s | 40 to 49 s | 226 to 235 s | 222 to 259 s |
| "Scan W and Z", first click | 32 to 37 s | 32 to 40 s | 231 to 252 s | 228 to 263 s |
| heap after opening | 541 MiB | 308 MiB | 541 MiB | 256 to 308 MiB |
| largest heap | 1406 to 1424 MiB | 1236 to 1294 MiB | 1410 to 1422 MiB | 1253 to 1294 MiB |
| the largest browser process: after opening, and at most during the visit | 1.2 GiB, and 2.1 to 2.5 GiB | 0.7 GiB, and 1.7 to 1.8 GiB | 3.7 to 4.0 GiB, and 4.6 to 5.1 GiB | 1.7 to 1.9 GiB, and 2.6 to 2.7 GiB |
| all browser processes, at most | 2.4 to 2.8 GiB | 2.0 to 2.2 GiB | 5.2 to 5.8 GiB (four of the runs) | 2.9 to 3.2 GiB |
| received in a whole test | 98.0 MB | 54.7 MB | 97.8 MB (one run) | |

The first click on each button contains its one-time stage, whose duration is in
[What each stage took](#what-is-built-and-when): in the fourteen Chromium tests of the first
of these revisions the coefficient functions of `g g > H g` compiled in 30.8 to 43.4 s and
the electroweak engine with its projection was built in 11.3 to 13.3 s, and in the ten
first visits of the second in 29.6 to 32.7 s and 11.1 to 12.0 s. The progress bar appeared
1.4 to 2.0 s after the click on the first button, with the sentence of the stage, and 0.1 to
0.2 s after the
click on the scan; it said `one-time set-up done` when the stage was over, and the cells of
the first button were done 9 to 12 s after that. A later click on the first button, with
another precision target, took 7 to 11 s and built nothing; the first click for `q g → H q`
took 8 to 11 s, 0.6 to 1.0 s of which compile its coefficient functions. A click on a button
whose controls are unchanged runs nothing: marimo sees no new value. The page had built
nothing when it was idle after opening.

The buttons in another order, one visit of each page: with the scan pressed first it took 33
and 40 s (the engine 11.7 and 17.3 s of that) and left the heap at 638 MiB with the graphs
and 443 MiB without; with `q g → H q` evaluated first the heap stayed where it was after
opening, 541 and 308 MiB, and the click took 9 s. These are the figures of the notes under
the two buttons, which quote the memory of the page they stand on: 1.4 GiB after the first
button, 0.5 GiB after opening and 0.6 GiB after the scan alone with HEPKit loaded; 1.3, 0.3
and 0.4 GiB without it.

A fifteenth test, of the page without graphs, ran while a compilation of another project
started on the same host: 67.0 s for the first click, 51.2 s of them the compilation, 52.9 s
for the scan, 18.4 s of them the engine, and 11.1 s for the later click. It is in none of the
ranges of this section.

The other figures. "Idle after opening" also covers six visits that pressed one button or
none. The memory of the browser's processes is resident memory, sampled every second in each
complete test. "After opening" is one visit of each page left alone for 70 s, by which time
the browser has collected its garbage: the largest process then held 1190 MiB with the graphs
and 747 MiB without (right after HEPKit was loaded it held up to 1651 MiB, right after
opening without HEPKit up to 995 MiB). The self-contained page, which takes HEPKit from
itself, was idle after 19.8 and 22.0 s in its two tests, 3.9 s of that for HEPKit and the
graphs, and received 105.6 MB, all from its own host; its other figures are within the first
column. The editable page has a table of its own below.
A machine with less than 2 GB free was not tried.
The page was served from the same machine in all of this, and PyPI over a fast line: a
visitor first downloads about 98 MB, the wheel 29.7 MB and HEPKit 43.2 MB of them, and 55 MB
when the page has no graphs (the page test counts the bytes of every run).

**The editable page.** The tables above are those of a run-mode page, which `just
wasm-notebook` exported by default until this revision. The page it exports now is marimo's
editor, and the published one is self-contained; at this revision (headless Chromium 149,
host load 180 to 200), each test with three visits in one browser:

| | editable, self-contained, isolated by its service worker (3 tests) | the same in run mode (2 tests) | editable, without graphs, its runtime from a CDN (2 tests) |
|---|---|---|---|
| idle after opening: first visit, later visits | 21.4 to 27.0 s, 20.0 to 25.2 s | 20.0 to 20.4 s, 18.5 to 19.9 s | 18.2 to 18.4 s, 15.0 to 15.4 s |
| "Evaluate at the two nodes", first click: first visit, later visits | 42.3 to 45.1 s, 11.3 to 12.2 s | 41.8 to 43.1 s, 10.9 to 11.4 s | 42.4 to 43.3 s, 10.8 to 11.2 s |
| "Scan W and Z", first click: first visit, later visits | 33.9 to 34.6 s, 23.1 to 27.4 s | 34.2 to 35.2 s, 22.8 to 23.5 s | 33.5 s, 22.9 to 23.4 s |
| heap after opening; at its largest in a first visit, in a later one | 540 MiB; 1411 to 1428 MiB, 645 MiB | 540 MiB; 1410 to 1411 MiB, 645 MiB | 308 MiB; 1253 to 1292 MiB, 443 MiB |
| the largest browser process, left alone for 70 s after opening (one visit) | 1.3 GiB | 1.2 GiB | 0.9 GiB |
| the largest browser process at most: first visit, later visits | 2.4 to 2.6 GiB, 2.0 to 2.2 GiB | 2.2 to 2.5 GiB, 1.8 GiB | 2.1 GiB, 1.4 to 1.5 GiB |
| all browser processes at most: first visit, later visits | 2.9 to 3.0 GiB, 2.6 to 2.8 GiB | 2.5 to 2.8 GiB, 2.1 GiB | 2.6 GiB, 1.9 to 2.0 GiB |

The clicks take what they take in run mode: they are the same Python. The editor costs the
rest. It starts a second worker with a Pyodide of its own, which saves the notebook: the page
has two workers with a Python instead of one, its tab holds 0.1 GiB more when it has settled
after opening and 0.2 to 0.4 GiB more at a later visit, and it is ready up to 7 s later on
our loaded host. Of that, 0.4 to 1.5 s are the second load of a first visit on a host without
the isolation headers; the service worker is a process of its own, 0.2 to 0.4 GiB of "all
browser processes". The same page on a host that sends the headers (one test): idle after
20.4 s and 20.5 to 20.7 s, the largest process 2.5 GiB at most at the first visit and 2.1 GiB
at the later ones, all processes 2.8 and 2.4 GiB. A whole test of one visit received 98.6 to
109.2 MB with the runtime from a CDN (six tests; 98.0 MB in run mode). Served as GitHub Pages
serves it (one probe), the self-contained editable page took 115.6 MB over the network at a
first visit, the run-mode page 104.8 MB: the editor's second Python fetches `pyodide.asm.wasm`
(9.6 MB) once more. These are the figures
of the notes under the two buttons of an editable page (`EDITOR_COSTS` in
`example/_display.py`): 2.4 to 2.6 GiB for the tab at a visit that compiles and 2.0 to 2.2 GiB
at one that reads, 2.1 GiB and 1.4 to 1.5 GiB without HEPKit; the WebAssembly memory is that
of a run-mode page.

Playwright's Firefox 151 runs WebAssembly without its optimising compiler
([Known limits](#known-limits)), and everything takes about five times as long as in
Chromium. In the run at the revision that merged the graphs with the messages the
coefficient functions of `g g > H g` compiled in 174 s and the engine with its projection was
built in 69 s; the progress bar appeared 7.4 s after the click on the first button; a later
click took 34 s and the first one for `q g → H q` 37 s (176 and 180 s, 69 and 71 s, 6.7 and
7.4 s, 33 s and 36 to 37 s in the first visits of the two runs at the revision that keeps
the compiled evaluators, whose largest process held 3.8 to 3.9 GiB after opening and 4.6 GiB
at its largest). HEPKit costs far more memory there than in Chromium. The largest process
held 2.1 GiB before HEPKit was loaded and 3.7 to 4.0 GiB after opening in the three runs
before those, 3.5 to 4.5 GiB at the end of the test and 4.6 to 5.1 GiB at its largest,
against 1.7 to 1.9 GiB after opening and 2.6 to 2.7 GiB at the end without the graphs.
"After opening" is here what the process held when the test went on, not a settled value. A
release build of Firefox was not tested.

### Values against the native build

The reference is the native build without a grid: the electroweak bank inside the library and
the 44 QCD nodes, the data the browser build has. In Pyodide 314.0.0 and 314.0.7 the browser
build gives

- **bit for bit**: `|HEFT|^2`, `|top|^2` and `|bottom|^2` of `g g > H g` at 4 points;
  `2Re(W HEFT*)`, `2Re(Z HEFT*)` and `|EW|^2` at 3 points, and the 13 points of the notebook's
  W and Z scan; `2Re(ytqcd top*)` at a point between the nodes (41 Taylor charts from the
  nearest node); the four `g g > H` pieces; the calculator's inputs;
- **within the sum of the two error estimates**: `2Re(top HEFT*)` of `g g > H g` (1 ulp apart
  at one of 4 points), the one-loop terms of the quark channels (1 to 62 ulp), and the
  two-loop QCD terms at the nodes (at most 5 ulp).

The second group differs in the last places because the two builds use different arithmetic
(GMP and MPFR against Symbolica's pure-Rust numbers), another C library for the elementary
functions, and RustFlow's double-double kernel with or without a fused multiply-add. The page
test makes the same comparisons, and passes them in Chromium and in Playwright's Firefox.

### Tests of the browser build

**`just wasm-test`** needs the wheel in `dist` and Node. In one Pyodide instance per release
it

1. installs the wheel with micropip, with nothing of the host mounted and no variable of pp_hj
   set, and runs a smoke test against the reference values: the wheel alone;
2. copies `crates/pp_hj_py/tests` and `data/cache/qcd` to the same places below `/repo` and
   runs pytest there: the Python suite, and the tests of this build in
   `crates/pp_hj_py/tests/wasm/test_browser_build.py` (the values above; threads taken as one
   with one warning; the embedded nodes; the wall-clock cap of a QCD transport, also when the
   display of a chart takes longer than the cap; interrupts through the interrupt buffer,
   written by a second thread of the harness; progress states during a call; displays that
   evaluate with another calculator at every stage of a call, also from inside the
   announcement of a kernel, which that calculator then builds for the page; the transport
   kernels, built once per visit; the errors of `pp_hj.grids` and
   of growth; the displays; the two licence files in the wheel; the set-up stages: what is
   built and when, below; and the Feynman graphs: none with the wheel alone, and all of them,
   as still pictures, with HEPKit in the same Pyodide, which the test installs from PyPI at the
   release the page installs, imported after pp_hj and before it, while pp_hj's electroweak
   reference values stay bit for bit; it is skipped when PyPI is out of reach);
3. aborts on any attempt of the module to start a thread, so a run that ends has started none.
   One test also calls the Rust entry points that Python does not reach and that go to a
   thread pool natively (a batch of the one-loop top form factors, the bank conversion
   helpers): none may try.

A call that waited for itself could not be ended from inside Pyodide, which has one thread.
The tests of displays that compute therefore run in a Pyodide of their own, a second Node
process that the harness ends after a time limit (5 to 20 minutes), so that such a call
fails its test instead of stopping the run.

**What is built and when** is tested where nothing has been built yet: a Pyodide of its own
is a page that has just been opened. `crates/pp_hj_py/tests/first_call_probe.py` runs there
(and natively in child processes, with an evaluator cache of its own, with and without a
Symbolica licence: `test_progress.py`) and fails if importing pp_hj, making calculators, the
displays a notebook shows on opening or any one-loop closed form builds anything
(`pp_hj.progress.setup_log()` must stay empty and no progress state may be a set-up stage); if
the one-loop pieces with their orders in ε build anything of two loops; if the first two-loop
evaluation of a subprocess builds more or less than the coefficient functions of that
subprocess, or its display does not name the subprocess, say `once per visit of the page` and
`the page cannot update until it is done`, and then that the set-up is done; if the same
call, a new calculator or another `nf`, scale or output builds anything again; and if a second
calculator compiles a second projection. Natively the same script must find `once on this
machine` and, in a second process with the same cache, `reading the compiled ... from the
evaluator cache` and `once per process`; a third process, which finds two files of that cache
damaged, must report that it compiled them. In each of these processes a terminal display of
80 columns is fed along: where the call works on the calling thread (this build, and the
native child process without a licence) it must have written the whole sentence of a stage,
and what holds until the stage is done, before the stage ended. A further test compiles the two-loop coefficient
functions of `g g > H g` from inside a display and checks the sentence of that stage, that
the log holds it once, and that a third calculator with other options compiles nothing.

**The transport kernels** are tested in a Pyodide of their own too
(`test_the_transport_kernels_are_built_once_per_visit`, left out with `--quick`): the first
calculator evaluates a two-loop point next to a node under a wall-clock cap of 30 s for each
of its transports, which is shorter than the construction of the kernel. It must build both
kernels, say `once per visit of the page` in the sentence and in the record of the stage,
and return its value: the construction is not part of the cap. A second calculator at
another point must then build nothing, show no set-up state and take less than the
construction took, and a third one at the first point must return the first one's value bit
for bit ([Off the nodes](#off-the-nodes-one-kernel-for-the-page)). In the Pyodide of the
other tests the kernel is built by the first test that leaves the nodes, and the test of
the wall-clock cap reads what it took from the log.

The exit code is 0 only if everything passed. With the transport kernels shared, a full run
in one release took 655 and 658 s (host load 120 to 140; 73 tests passed, 54 skipped): the
Pyodide of the tests builds the two-loop kernel once where it built it three times, and the
seven tests in a Pyodide of their own take 267 to 271 s of it, the one of the kernels 108 to
114 s. At the revision
before, a full run took 759 s (host load 150 to 175), and 697 to 909 s at the two revisions
that one merges (load 195 to 290, one of the five runs beside a build); 172 s of the 759 were
its six tests in a Pyodide of their own, the two with HEPKit 26 s each, its download included.
Before those six tests were added a run took 541 to 674 s, and 299 s with `--quick`. The smoke
test alone (`--smoke`) took 80 s. Natively `test_browser_build.py` is skipped.

**The `native` marker.** A test of the Python suite that needs what the browser build does not
have (threads, child processes, signals, file locks, grid archives) carries
`@pytest.mark.native("the reason")` and is skipped in Pyodide with that reason; natively the
marker does nothing.

**The reference values** are `crates/pp_hj_py/tests/wasm/reference.json`, with the list of
terms that must agree bit for bit. Regenerate them with the native module (`just dev-install`)
and a Symbolica licence:

```sh
python crates/pp_hj_py/tests/wasm/make_reference.py            # rewrite reference.json
python crates/pp_hj_py/tests/wasm/make_reference.py --check    # compare, write nothing
```

The script evaluates without a grid whatever is installed, and takes one to two minutes for
its point between the nodes.

**`just wasm-notebook-test`** opens the page in a headless browser (Playwright) and fails
unless: opening started no long computation, built nothing (the log of set-up stages is
empty) and every other cell succeeded; each button shows
a progress display while its cells run, and they succeed; while the first click on each
button builds what it builds once, the display names it (the coefficient functions with their
subprocess, the electroweak engine), says `once in this browser`, what it took and that
the page cannot update, and then that the one-time set-up is done; the table of the nodes says
what part of its seconds was set-up; the log holds exactly what the clicks needed; a later
click for the same subprocess, with another precision target, builds nothing again and is
much shorter; the inputs, the `g g > H` pieces,
the two-loop QCD terms at the two nodes and the W and Z scan equal the reference, bit for bit
where it says so, and the page displays them; another choice of the controls drives the
cells; the outputs advise nothing a browser cannot do; there is no console error, uncaught
exception or failed request; and the page holds and delivers Symbolica's licence file, the one
of its wheel, and shows the sentence about it with its two links. The Feynman graphs: after
opening, every row of the catalogue, in each of its four tabs, must show a graph, a still
picture with the loop in the colour of its quark or boson, and the page must name the release
of HEPKit that drew them, the one its export names; the test reports what loading HEPKit cost
(the seconds of each step as the page measured them, the WebAssembly memory before and after,
the bytes of the wheels as received, which must be those its manifest names). What the page
says of the graphs elsewhere must fit the page it is: the notes under the two buttons must
quote the memory of a page with HEPKit or of one without, and the test compares the
WebAssembly memory it sees after opening and after the first button with those figures, to
0.1 GiB; the section text may promise a graph, and the page name HEPKit's own Symbolica, only
where HEPKit is loaded. With `--offline` every request
to another host is refused and
must not have been made; with `--interrupt` it presses marimo's interrupt button
during the scan, which must stop within seconds. Further variants test the page that has no graphs: `--block-graphs`
refuses every request for HEPKit and `--stall-graphs` leaves them without an answer (the page
must open, stop waiting after its minute, show the table without graphs and say why),
`--manifest missing` answers the page's request for its manifest with a 404 and `--manifest
refused` refuses it (the page must say which of the two happened, and ask for no HEPKit);
these four end there. `--no-graphs` tests a page that was exported without them, to its end.
The compiled evaluators between visits
([Keeping the compiled evaluators](#keeping-the-compiled-evaluators)): in every run the
evaluator cache directory must be mounted on the storage of the browser and filled without
an error when the page opens, the cells of the two buttons must depend on the cell that does
it in marimo's dataflow, pp_hj must be told that its cache is kept, and the notice and the
notes must say that the page keeps what it compiles; after each button the storage must hold
the files of the directory, with their times; and marimo's own database in that storage must
be as empty at the end as marimo left it. `--visits N` visits the page N times in one browser
context, whose storage lasts from visit to visit: every later visit must find what the visits
before it left, say so with the number and the size of the files, read at its first clicks
and compile nothing (pp_hj's log of set-up stages must say `read ... from the evaluator
cache`, the first click must be much shorter than at the first visit, and the WebAssembly
memory must be the figure the note quotes for a visit that reads), and give the values of the
first visit bit for bit, error estimates included. `--stale`, with it, puts a file into the
storage that no visit used for 31 days and ages a file of the first visit to 29 days before
the second visit, which must remove the first from the directory and the storage and keep the
second, whose time in the storage is that of this visit once it was loaded. `--storage` makes
the storage fail, with a line that the test's own server puts in front of marimo's worker
script: `unavailable` (opening the page's database fails), `unanswered` (it is never
answered: the page must go on after its 20 s) and `full` (every write is refused with a
`QuotaExceededError`). The page must pass as otherwise, say `once per visit of the page`
from then on, and say in its notice and under both buttons that this browser does not keep
what it compiles, or that a write to the browser's storage failed, with the browser's
error; with `--visits 2` the second visit must compile again.
The page it tests is the editable one unless `--mode run` says otherwise, and three things
are checked in every run:

- *Cross-origin isolation.* A page whose host sends the two headers must be isolated, be
  loaded once and register no service worker. `--no-isolation` serves it without them, as a
  static host: an edit-mode page must then be isolated by its own service worker, after
  loading itself once more at the first visit and at once at every later one, and a
  run-mode page must stay as it is. `--service-workers block` makes the browser refuse the
  worker: the page must be loaded once, work, and say that ■ cannot stop an evaluation on
  it. `--subpath /pp_hj/` serves the page with Python's own server (`python3 -m
  http.server`, which adds no header) below that path, as GitHub Pages serves a project's
  page. `--new-worker`, with `--visits 2`, delivers another version of the worker from the
  second visit on: it must take over while the page stays isolated and is not loaded again
  (Chromium, whose service workers Playwright shows). The notice under the title must say
  what holds in each case. The requests that the first load of a page had open when the
  page loaded itself again are ended by the browser; the test tells them from a request of
  the page that failed.
- *The two themes.* `--color-scheme dark` makes the browser ask for the dark theme, as a
  visitor's system does (the default asks for the light one). marimo must show that theme,
  and what pp_hj draws must read on its ground, by the computed colours of the elements and
  not by a picture: every text of pp_hj's tables against the ground behind it; every line,
  filled shape and label of every Feynman graph, in each tab of the catalogue, against the
  page's ground; and of the two drawings of a chart the page must show the one for this
  ground, whose specification names inks that read on it, and on whose canvas nothing but
  the faint lines of axes and grid may be near the ground in luminance, with most of the
  canvas left empty (a chart with a ground of its own, or with a text in the ink of the
  other theme, fails here: the first drafts of this revision did, in dark). The theme must
  be a default of the page that marimo's settings can change, not an override.
- *An editable page* (edit mode). Its mount configuration must override what a static page
  cannot do, and marimo's menu must offer the export, the app view and a restart of the
  kernel, and no sharing. Before a button is pressed the test changes the cell that
  defines the calculator and runs it: the cells that depend on it must run again, nothing
  may be built and neither long cell may start. It then saves, as a visitor's Ctrl-S:
  marimo's three copies of the notebook must be in the browser, and with `--visits 2` the
  second visit, a reload at the address the save left, must show the notebook as it was
  published. After the scan it makes the call with which marimo's kernel writes every
  mount of the page back to the browser's storage after an operation of its file panel:
  the storage of the evaluators must then hold what the directory holds, and marimo's own
  database its notebook only.
- **Off the nodes** (`--off-nodes`, an edit-mode page). At the end of the last visit the test
  changes the first energy of the node cell from 999 GeV, a node, to 990 GeV and runs the
  cell, then to 995 GeV and runs it again, as a visitor would. The cell makes a new
  calculator at every run. The first run must build the two-loop transport kernel, say
  `once in this browser` where the storage works (else `once per visit of the page`) and
  name it in its table; the second must build nothing, show no set-up in its table, and be
  shorter than the first by most of the kernel's construction. With `--visits 2` or more the
  same runs end the first visit too, after which the browser's storage must hold the two-loop
  kernel; at the last visit the first run must then read it (`read the two-loop transport
  kernel from the evaluator cache`), be shorter than the first visit's first run by most of
  the construction, and the page's calculator must give the first visit's value at 990 GeV
  bit for bit ([Off the nodes](#off-the-nodes-one-kernel-for-the-page)). It is left out by
  default: it adds the kernel's 60 to 90 s and four transports to a visit.

`--screenshot FILE` writes a picture of the whole page at the end, and with
`--screenshot-stages` also after opening, during each one-time set-up and after both buttons.
The exit code is 0 when it passed, 1 for a failed check, 2 for wrong usage
and 124 when the deadline expired. It observes the cells through marimo's event stream, which
is internal to marimo: it was written for marimo 0.26.0 and fails rather than passes when the
stream is missing.

What the export does with its directory is tested without marimo and without a browser, in the
native Python suite (`crates/pp_hj_py/tests/test_browser_recipes.py`, with a stand-in for
marimo): a failed export leaves the earlier page as it was, what an interrupted export left is
not refused, files that are not part of a page are kept, a wheel without Symbolica's
licence is not exported, the page's manifest names the packages that draw its graphs, and a
self-contained page holds their wheels, in its own package index, with their licence files;
the page is an editable one unless `--mode run` asks for the other, with the configuration,
the overrides, the script and the service worker of its mode, and a page of marimo that is
not shaped as the export expects is refused.
`crates/pp_hj_py/tests/test_amplitudes.py` tests the graphs themselves without HEPKit, on a
drawing of the shape HEPKit writes, and with it where it is installed: a graph is a still
picture, with the ink of a light theme and the rule that gives it the ink of a dark one, and
without a ground of its own.
`crates/pp_hj_py/tests/test_browser_page.py` runs the page's own Python
(`example/_display.py`) with stand-ins for the browser: every way in which the manifest or
HEPKit can fail must give its own sentence, HEPKit that draws fewer graphs than it should
must count as a failure, and the texts and the memory figures of the page must follow; the
notice under the title must say what a visitor can do on a page of each mode, isolated or
not, by the mode its manifest names, which the page reads once; and each chart must be
drawn for a light ground and for a dark one, in the ink of that ground and of its series
only. The
same file tests how the page keeps its evaluators, against a stand-in with IDBFS's behaviour:
a first visit, a later one, the files that no visit used for 30 days, a storage that cannot
be read or does not answer, a write that fails and the next one that succeeds, a cache that
is switched off; that only the page's own mount is ever exchanged; that natively nothing is
mounted, set or written; and, on the notebook's source, that every cell that evaluates
through a button runs after the cell that fills the directory, and each cell that writes back
after the cells whose compilations it keeps.

### The notebook page

`just wasm-notebook` exports a copy of `example/notebook.py` that names its packages (marimo,
numpy, altair and the wheel); marimo copies the wheel into the page, and the page installs it
before its first cell. The notebook is one source for both builds and adapts through
`pp_hj.build_info()`. On the page

- a note under the title says that the page computes in the browser, on one thread and
  without a grid, what a visitor can do on it (edit the notebook, and stop an evaluation or
  not: below), and that it runs Symbolica, under whose terms it may be run (below);
- the two cells that compute for long wait for a button with its cost next to it ("Evaluate
  at the two nodes", "Scan W and Z"), so that opening the page starts no long computation and
  compiles nothing;
- the first click on each button builds something once in the visitor's browser, and pp_hj's
  own display says so while it is built and after
  ([What is built, and when](#what-is-built-and-when)):
  the progress bar shows `compiling the two-loop coefficient functions of g g > H g for their
  first use, once in this browser (30 to 50 s in our measurements; memory grows by about
  0.9 GiB) · the page cannot update until it is done`, then `one-time set-up done in
  34.1 s` while the terms are evaluated, and the table of the result reads
  `42.55 s, of which 34.08 s one-time set-up`, with the sentence below it (the
  numbers of one run under Node). The notes under the buttons give the cost of a click and of
  that one-time part, with the memory of the page they stand on: a page that has loaded
  HEPKit quotes other figures than one that has not (`COSTS` in `example/_display.py`), and
  the notes are shown again when the graphs have arrived or failed;
- the page keeps what it compiled in the storage of the browser, and a later visit reads it
  instead of compiling: the notice under the title and the notes under the buttons say which
  of the two this visit does
  ([Keeping the compiled evaluators](#keeping-the-compiled-evaluators));
- the scan between the nodes, which needs the grid, is left out with one sentence;
- the Feynman graphs of the named amplitudes come last: the table is there at once, and the
  page's last cell loads HEPKit and draws them (below).

Of its 29 cells, 21 have run when the page is idle after opening and 27 after both buttons;
the two cells of the left-out scan never run.

**The Feynman graphs.** HEPKit is not in pp_hj's wheel; it is the `symbolica` package, whose
Pyodide wheel (42.7 MB, a module of 160 MiB) holds a Symbolica of its own. The page installs
it with micropip while it runs, in the notebook's last cell, so that everything else is
there and usable first: the table of the named amplitudes appears without graphs, with a
line that says they are on their way, and is shown again with them when they are drawn. In
Chromium that was 4 to 5 s after the rest of the page ([Measurements](#measurements)), for
43 MB more to download and, for the tab, 0.4 GiB more memory after opening and 0.4 to 0.7 GiB
more at its largest. The page then also prints the ε expansion under the Laurent series with
Symbolica, as the native notebook does.

- *Which release.* One place names it, `GRAPHS` in `scripts/wasm/export_notebook.py`:
  `symbolica==3.0.3` and the fonts package that release requires, `symbolica-fonts==3.0.3`,
  with what a browser downloads for the two next to it (`GRAPHS_BYTES`, 43.2 MB).
  The export writes them into the page's manifest (`pp_hj-page.json`, `graphs`), which the
  page reads when it opens, and the page installs exactly these two, without their further
  requirements (widgets for HEPKit's interactive displays). To move to another release, change
  both versions and `GRAPHS_BYTES` there, run `just wasm-notebook-test`, `just
  wasm-notebook-test --offline` and `just wasm-test`, and put the size of the new wheels into
  this document. The release must have a wheel for the platform
  of pp_hj's wheel (`pyemscripten_2026_0_wasm32`), which symbolica has from 3.0.0 on.
- *If it fails.* The page never depends on the graphs. If HEPKit cannot be fetched, does not
  arrive within a minute or cannot be loaded, the table stays as it is without graphs and one
  sentence under it says what happened; so it does when the page cannot read its manifest,
  with one sentence for a manifest that is missing and another for one that could not be
  fetched. If HEPKit is loaded and draws fewer graphs than it should, the table shows the
  graphs there are (pp_hj's own three drawings of the effective vertex at least) and the
  sentence says how many HEPKit drew. Everything else works in each case, and the section text
  then reads as on a page without graphs. So do the notes under the buttons, unless HEPKit's
  module was loaded: it then holds its memory whatever it drew, and the notes keep the
  figures of a page with HEPKit. A manifest that the page's host refuses (any answer but
  "not found") is told as one that could not be loaded, not as a missing one. While the
  last cell waits for the download, a click on a button waits too (the page's Python does one
  thing at a time), which is why the wait is bounded.
- *Without them.* `just wasm-notebook --no-graphs` exports a page that loads no HEPKit and
  says so, from its first cell on: 43 MB less to download, 0.2 GiB less WebAssembly memory
  after opening and 0.1 to 0.2 GiB less at its largest, and 0.4 to 0.7 GiB less memory for
  the tab.
- *What is drawn.* Each graph is a still picture of 10 to 25 kB, HEPKit's drawing without its
  interactive viewer and without the font it embeds (0.7 MB per graph). The labels are MathML
  in a font of the reader's system, since typst, which outlines them natively, has no build
  for Pyodide. Once the module is loaded the page removes its file from its file system,
  which is memory: the tab then settled at 1.2 GiB after opening instead of 1.36 GiB.

**Modes.** `--mode edit` (the default) gives marimo's editor in the browser, with the
notebook's cells run when the page opens. A visitor changes a cell and runs it (Ctrl-Enter;
⌘ instead of Ctrl on a Mac), adds cells, runs every cell that is out of date (▶ at the bottom
right), stops an evaluation (■ above it), and switches to the page without code and back (marimo's app view: Ctrl-., or
`Present as` in the menu at the top right). `--mode run` gives what marimo calls an app: the
results with their code; nothing is editable and there is no interrupt button, so a started
cell runs to its end. The page reads its mode in its manifest (`pp_hj-page.json`,
`made_from.mode`), which its first cell fetches: marimo's Python in a browser is an editor's
on either page (`mo.app_meta().mode` says `edit` on both), so the notice under the title
cannot ask marimo. A page that cannot read its manifest names neither mode, and its notes
quote the figures of a run-mode page.

**What the export changes in marimo's page.** marimo copies its default configuration into
every page (`config` of the page's mount configuration) and lays what the page overrides over
it (`configOverrides`). `configure` in `scripts/wasm/export_notebook.py` changes two of the
defaults, which a visitor of an edit-mode page can change back in marimo's settings:

- the theme is that of the visitor's system, light or dark (`display.theme`: `system`), in
  both modes. marimo's export writes its default there, `light`, or the theme of whoever
  exports, whose display settings it copies into the page;
- an edit-mode page runs its cells when it opens (`runtime.auto_instantiate`), as a run-mode
  page does. marimo 0.26.0 reads this one from the configuration itself, not from the
  overrides; without it an edit-mode page opens with nothing computed and nothing shown,
  the notice about Symbolica included.

And an edit-mode page overrides what needs a server that a static page does not have, so that
no setting switches it on: marimo's AI features (`ai.enabled`, with the chat panel and the
prompts in the cells), Copilot (`completion.copilot`) and the language servers
(`language_servers`); and marimo's three ways to share a notebook (`sharing`), which take its
code to marimo's own services, where pp_hj's wheel is not: the menu has no `Share`. Its
pairing with a coding agent is switched off in the same place (`pairConfig.hostEnabled`: the
buttons that send an error to an agent). The export fails, and leaves the page that was
there, when marimo's page does not have one of these settings where the script looks for it.
What is left in marimo's menus asks another host only at a visitor's click: the links to
marimo's documentation and repository, and the package panel, which installs from PyPI (a
self-contained page has an index of its own, which holds the page's packages only). marimo saves a change of its settings on a server, which the page does not have: the
change holds for the visit, and the browser's console shows the refused request.

**Editing, and what an edit runs.** An edit runs the cells that depend on the edited cell, as
in every marimo notebook. The two long cells are behind their buttons: the cell that reads
the form of the two nodes, and the cell that reads the button of the scan, stop while nothing
was pressed (`mo.stop`), and marimo 0.26.0 does not run a cell whose ancestor is still
stopped, whichever cell was edited. The page test changes the cell that defines the
calculator, on which 15 of the 29 cells depend, the long ones among them, before a button is
pressed: the others run again, the Feynman graphs are drawn again, nothing is built and
neither long cell starts. Once a button was pressed its cells are cells like the others: an
edit of a cell they depend on runs them again, with what was compiled (one run, after both
buttons: the edit of the calculator's cell ran everything again in 29 s, the two nodes and the
scan included, with 0.9 s for the electroweak engine of the new calculator and nothing
compiled).
`Restart kernel` in the menu asks and then loads the page again: that is a later visit, with
the notebook as it was published and with what the browser kept (tried once, with an edit
that was not saved).

Edits are not kept between visits. marimo 0.26.0 keeps a copy of the notebook at a save
(Ctrl-S, or its save button; nothing is saved by itself): in the page's address
(`#code/...`), in the site's storage (`marimo:file` of `localStorage`) and in its own
database (`/marimo/notebook.py` in IndexedDB, written by a second worker). But a page that
carries its notebook, as an exported page does, opens that notebook at every visit and after
every reload: the copies are only read by a page without a notebook of its own, and the file
in the database only under another file name, which the page gives no way to choose. So a
visitor who reloads loses unsaved and saved edits alike, and an old edit never hides a new
version of the page; the notice under the title says both. To keep a changed notebook:
`Export...` in the menu at the top right, `Python`. The page test saves an edited notebook,
finds the three copies, loads the page again at the address the save left and must find the
notebook as it was published.

**Cross-origin isolation, and the service worker.** marimo's interrupt button writes into
memory that the page shares with the worker its Python runs in, and a browser gives shared
memory only to a cross-origin isolated page: one on a secure address (HTTPS, or localhost:
over plain HTTP on another name Chromium ignores the headers) whose host sends

```text
Cross-Origin-Opener-Policy: same-origin
Cross-Origin-Embedder-Policy: require-corp
```

`just wasm-notebook-serve` sends both (`--no-isolation` leaves them out). To our knowledge a
host on which you can set response headers can send them (your own nginx, Apache or Caddy;
Netlify and Cloudflare Pages through a `_headers` file; Vercel), and GitHub Pages cannot. An
edit-mode page therefore isolates itself where its host does not:

- *The worker.* `pp_hj-isolation.js` (`scripts/wasm/pp_hj-isolation.js`, 51 lines of our own,
  which the export copies into the page) is a service worker that answers the requests for
  the page's own files, those below its directory, with the host's answer and the two headers
  added. It does nothing else: it keeps no copy of anything (the browser's cache works as
  without it), it does not touch requests to other hosts (a page with its runtime from a CDN
  gets it as before, under the same rules as on a host that sends the headers), and it has no
  state. A changed file is a new worker, which the browser fetches when the page is opened
  and which takes over at once.
- *The registration.* A script in the head of `index.html`, before marimo's own
  (`scripts/wasm/pp_hj-isolation-register.js`), does nothing on a page that is isolated
  already: by its host, or by the worker at every visit but the first. Else it registers the
  worker and loads the page again once the worker controls it; that second load, through the
  worker, is isolated. It notes the reload in the tab's session storage and never loads the
  page twice in a row. What became of it is the attribute `data-pp-hj-isolation` of `<html>`
  (`by the host`, `by the service worker`, or `none: ...` with the reason).
- *Without service workers.* Where a browser has none or refuses the registration (some
  private windows, a policy, an address that is not secure), the script leaves the page as it
  is: the page works, a started cell runs to its end, and the notice under the title says
  that ■ cannot stop an evaluation on this page, and why.

In headless Chromium, served without the headers by the test's own server and by `python3 -m
http.server` under a sub-path (as GitHub Pages serves a project's page): the page was asked
for twice at the first visit and once at every later one, the second load began 0.4 to
1.5 s after the first, and the requests the first load had open were ended by it
(several hundred in a self-contained page, which marimo starts to fetch at once; none is
the page's failure). ■ then stopped the scan and the page was idle 1.8 to 2.2 s after the
click (1.5 s of which the test waits itself), in every run that pressed it; on a page
isolated by its host, 2.5 s in the one run of this revision. After a hard
reload, which goes around a service worker, the page loaded itself once more and was
isolated again (one run). A new version of the worker,
delivered from the second visit on, took over while the page stayed isolated and was not
loaded again. With service workers blocked (Playwright's `service_workers="block"`) the page
was loaded once, said `none: the service worker was refused`, and passed the rest of its
test. The interrupt on a page isolated by its host: in 16 of 17 tests of an earlier revision
the scan stopped 1.8 to 2.2 s after the click; in one the page was idle only 21.4 s after it,
which is what the scan takes to its end; we have not found why, and it did not happen again.

**Dark mode.** The page follows the theme of the visitor's system and changes with it while
it is open; marimo's settings (the gear at the top right, `User settings`, `Display`) pin
light or dark for a visit. marimo marks a dark page with the class `dark`, on the page and on
the frame of each of its components, and what pp_hj draws follows that class, not the
system's setting:

- *Tables and badges* (`pp_hj._html`): ink, hairlines, washes and the status colours are
  variables of the `.pphj` block with a second set under `:is(.dark,[data-theme="dark"])`.
- *Feynman graphs.* HEPKit's drawing gives its inks through CSS variables, and pp_hj keeps its
  rules for the light theme and sets the two inks for the dark one (`--feynkit-ink`,
  `--feynkit-ink-sink`; HEPKit's own dark rules follow the system's setting and its palette,
  not the notebook's); pp_hj's three drawings of the effective vertex are in `currentColor`.
  The loop keeps the colour of its quark or boson. A graph has no ground of its own: an
  earlier revision put a light ground under the graphs of a dark page.
- *Charts.* marimo draws a chart on a canvas, which cannot follow a class. `currentColor` is
  no way out: on marimo's dark page Chromium painted it black, although the canvas's own text
  colour was light. So `example/_display.py` draws every chart twice, with the ink of a light
  ground and of a dark one and no ground of its own, and the page shows the one of its theme
  (`_on_both_grounds`).
- *The series colours* are the same on both grounds. On marimo's dark ground (`#181c1a`)
  their contrast is 3.2 (top), 3.8 (bottom) and 4.9 (Z); W, at 2.9, is also told by its
  solid line and filled markers. As pairs (top and bottom, W and Z) they are as far apart
  for colour-vision deficiencies on a dark ground as on a light one.
- *Progress.* In marimo the progress bar is marimo's own. The line of a Jupyter output takes
  the colour of the notebook's text.

The native notebook (`just notebook`) is the same code under marimo's own theme setting.

**Self-contained or not.** By default the page is 53 MB (528 files, the wheel 29.7 MB of
them) and loads the Python runtime and its packages from `cdn.jsdelivr.net`,
`files.pythonhosted.org`, `pypi.org` and `wasm.marimo.app` at every visit: 33 requests in our
runs. Four of them are for packages from PyPI (`marimo-base`, `markdown`, `pymdown-extensions`,
`narwhals`), which the page takes at the versions and SHA-256 that marimo's lock file for its
release names (`wasm.marimo.app/pyodide-lock.json`), and four for HEPKit, at the
release the export names (its two wheels and their two entries in PyPI's index). `--offline`
copies all of it into the page: 121.8 MB in 578 files, HEPKit's two wheels 43.2 MB of them
(78.4 MB in 566 files with `--no-graphs`), and the page asks no other host for anything, so
it keeps working as it was exported; prefer it for a page that is meant to last. HEPKit's
wheels are downloaded from PyPI when such a page is exported and checked against the SHA-256
PyPI gives (`--hepkit-wheels DIRECTORY` takes them from a directory instead); they go next to
the page's other packages, with an entry each in the page's own package index, where the
page's installer looks. The export then
needs Playwright's Chromium, which the recipe installs (marimo starts it without the caller's
`LD_LIBRARY_PATH`, which breaks a downloaded browser on some systems;
`--keep-ld-library-path` keeps it). The export itself needs network access either way.

**Publishing.** The folder is static: a web server serves it as it is, over HTTP or HTTPS, at
the root of a site or under a sub-path (its references are relative; the address ends in `/`).
A page opened from the disk does not run. The page runs without special headers. At an
earlier revision, before the service worker, we served both forms with Python's `http.server`, Caddy 2.11, npm's `http-server` 14.1 and nginx 1.30 as
they come, at the root and under a sub-path, and the page test passed on each but one: the
self-contained page needs its `.wasm` files served as `application/wasm` and its `.mjs` files
as JavaScript, and nginx as it comes has no type for `.mjs`, so that page never starts there
(`types { application/javascript mjs; }` cures it; the default page takes both kinds of file
from the CDN). A wrong type for `.wasm` stops it too. The type of `.whl`, compression on the
fly, and `index.html` answered for a missing file did not matter. The largest file is the
wheel, 29.7 MB (HEPKit's in a self-contained page, 42.7 MB): a host that limits a file to
25 MiB refuses them. A visitor's browser keeps about 32 MB of compiled functions (39 MB with the
transport kernels of a visit that left the nodes) for the
page's origin ([Keeping the compiled evaluators](#keeping-the-compiled-evaluators)), over HTTP
as over HTTPS; serve the page from one origin (redirect `http://` to `https://`), since each
origin keeps its own. The interrupt button needs a cross-origin isolated page, which an
edit-mode page makes of itself where its host does not send the two headers (above): for
that its service worker, `pp_hj-isolation.js`, must lie beside `index.html`, be served as
JavaScript, and the address be a secure one (HTTPS, or localhost). Give the page a directory
(or a site) of its own: the worker adds the two headers to everything below that directory.
A visitor's browser keeps a worker it has once installed: a later page at the same address
that does without it should keep a `pp_hj-isolation.js` that removes itself (one that calls
`self.registration.unregister()` when it activates), or keep the current file.

**On GitHub Pages.** This repository's page, <https://valentinhirschi.github.io/pp_hj/>, is the
self-contained page of a `browser-*` release, whose assets are the page's archive (with
`HOSTING.md`, a note for anyone who hosts the page) and the wheel. `.github/workflows/pages.yml`
downloads the archive of the release, checks the SHA-256 of the archive and of every file in it,
and deploys `pp_hj-page/` as it is: it builds nothing. It runs when a `browser-*` release is
published, if its tag points at a commit that has the workflow (the `github-pages` environment
admits tags `browser-*` besides `main`), or by hand with the release's tag (`gh workflow run
pages.yml -f tag=browser-...`). GitHub Pages sends `.wasm` as `application/wasm` and `.mjs` as
`text/javascript`, redirects `/pp_hj` to `/pp_hj/`, and answers the page's lookups in its own
package index with 404, as the page expects. It sends no isolation headers: an edit-mode page
there isolates itself with its service worker, whose scope is the page's own path (`/pp_hj/`).
That was tested here with `python3 -m http.server` under that path, not on GitHub Pages itself.
GitHub Pages lets a browser keep the page's files for ten minutes. For that long after a new
release, a browser that kept the previous `index.html` may open that old page once and find
its wheel gone (a private window, whose cache holds no wheel); a reload brings the new page,
whose package index has a name of its own content (`packages/index-<digest>/`), so that no
kept index of the previous page is taken for it.
Two visits of the live editable page of the release `browser-983923a` in headless Chromium 149
from our host, in a fresh browser profile: the first loaded itself once more, was isolated by
its service worker and ready after 24.8 s, its first click took 43.1 s (32.0 s of it compiling)
and the scan 34.4 s; the second was isolated at once, read the 6 files that the first had kept
(31.8 MB), and its first click took 11.6 s and the scan 24.0 s. The 1490 requests all went to
`valentinhirschi.github.io`, without an error (the page's lookups in its own package index
aside, answered with 404 as it expects); the page followed a dark system theme there too, its
Feynman graphs drawn in light ink. (The run-mode page of `browser-f29e6aa` before it: 43.1 s,
then 11.3 s.) GitHub
documents a limit of 1 GB for a site and a soft limit of 100 GB of traffic a month, which at
about 116 MB for a first visit of the editable page is about 850 first visits a month.

**Symbolica's licence in the wheel and the page.** The wheel and the page hold Symbolica,
compiled to WebAssembly and unchanged. pp_hj's own licence does not cover it: Symbolica comes
under the "Symbolica Source-Available License 1.0" of the pinned revision
(<https://symbolica.io/license/>), and the recipes ship its text with every copy:

- `just wasm-wheel` takes the licence file from the very Symbolica source it compiled and puts
  it into the wheel unchanged, as `licenses/symbolica/License.md` of the wheel's `dist-info`,
  next to pp_hj's `LICENSE`; without the file there is no wheel. The wheel's metadata names
  both licences (`License-Expression: 0BSD AND LicenseRef-Symbolica-Source-Available-1.0`),
  since that expression describes the whole archive;
- `just wasm-notebook` copies both files from the wheel into `licenses/` of the page, and
  refuses a wheel without them;
- the note under the page's title says that the page runs Symbolica, with links to the file
  and to Symbolica's licence terms; where the page loads HEPKit, the note under the catalogue
  says that HEPKit holds a Symbolica of its own, under the same licence;
- the description inside the wheel (its `METADATA`) names Symbolica's licence as well.

HEPKit's wheel holds its own Symbolica, another revision of the same repository whose licence
file is the same, byte for byte, as the one the page carries. That wheel does not carry the
file. A page with its runtime from a CDN does not hold HEPKit: the visitor's browser fetches
it from PyPI. A self-contained page does hold the two wheels, and `just wasm-notebook
--offline` copies the licence files they carry into `licenses/hepkit/` of the page (the MIT
licence of Symbolica's community modules, typst's Apache licence and notice, and the notices
of the fonts).

The browser build asks for no licence key.

### Keeping the compiled evaluators

The evaluator cache of a page lies in its memory, so a page by itself compiles its evaluators
at every visit. The page of `just wasm-notebook` keeps the cache directory in the storage of
the browser (IndexedDB, through Emscripten's IDBFS, `pyodide.FS.filesystems.IDBFS`), and a
later visit in the same browser reads the coefficient functions and the projection instead of
compiling them, and a transport kernel that an earlier visit built for a point off the nodes
instead of building it ([Off the nodes](#off-the-nodes-one-kernel-for-the-page)). Nothing compiled is shipped: the wheel and what a visitor downloads are what
they were, and each browser compiles once for itself.

**What the page does.** All of it is in `example/_display.py` (`restore_evaluators`,
`keep_evaluators`), called from three hidden cells of the notebook; natively the three do
nothing, since the cache is a directory on disk.

- *It fills the directory when it opens.* A cell mounts pp_hj's evaluator cache directory
  (`~/.cache/pp_hj` of Pyodide, which the page also names to pp_hj in `PP_HJ_EVALUATOR_CACHE`)
  on IDBFS and fills it from the storage, before any cell that computes. marimo's dataflow
  holds that order, not the order of the cells in the file: the cell defines `evaluators`, the
  two cells that wait for a button name it, and every cell that evaluates uses what those two
  define. Opening the page still builds nothing and reads nothing.
- *It writes the directory back after the cells of each button*, if a file changed since the
  last exchange: pp_hj compiled one, or loaded one and so set its modification time. The cell
  that writes uses a result of the button's last cell (the Laurent series, the scan), so it
  runs after them every time they run.
- *It exchanges its own mount only.* `FS.syncfs` exchanges every IDBFS mount of the Pyodide
  instance with the storage, and marimo 0.26.0 has one of its own: its worker mounts its
  working directory `/marimo` on IDBFS and fills it with `FS.syncfs(true)` before the notebook
  starts, in run mode and in edit mode alike, and an edit-mode page saves its notebook into
  that database from a second worker with a Pyodide of its own. The page therefore calls the
  exchange of its mount alone (`mount.type.syncfs(mount, populate, callback)`), so that
  nothing of marimo's is read again or written: on a run-mode page the page test finds
  marimo's database as empty after its visits as marimo left it. On an edit-mode page
  marimo writes there itself: its second worker at a save, and its kernel after an operation
  of its file panel (a file made, renamed or deleted there), with `FS.syncfs(false)`, which
  writes every mount back, the evaluators' too. That does what a write of the page's own
  does, and the page's next write finds it done; the page test makes that call and then finds
  the evaluators' storage equal to the directory and marimo's database with its notebook
  only. The two databases have different names (`/marimo`, and the directory of the
  evaluator cache), and marimo's kernel fills its mounts only once, before the page's is
  there.
- *It tells pp_hj.* `PP_HJ_EVALUATOR_CACHE_KEPT` is set once the directory was filled without
  an error and removed when a write fails; pp_hj's sentence of a compilation, and of the
  construction of a transport kernel, reads `once in this browser` while it is set and `once
  per visit of the page` otherwise. pp_hj itself was
  not changed for this: it finds its files, uses one only if its digest matches and it
  reproduces its recorded values, and its cache keys cover what a file depends on, so a page
  built from another revision of pp_hj compiles its own.
- *It says what this visit costs*, in the notice under the title and in the notes under the
  two buttons: at a first visit that the first click of each kind builds something once in
  this browser and that the page keeps it; at a later visit that this browser has kept what an
  earlier visit compiled (`compiled and built` when a transport kernel is among it), with the
  number of files and their size, and for each button whether
  its first click reads (the coefficient functions of `g g → H g`, the projection) or still
  compiles; once a write has succeeded, what the browser now holds; and in each case how to
  remove it.

**What it saves.** The page test with `--visits 3` in headless Chromium 149: six browser
contexts with the page as it is exported and four with the page without HEPKit, three visits
in each, both buttons pressed at every visit; half of them at each of the two commits of this
revision, whose pages differ in the figures they quote (host load 50 to 110, nothing else of
ours running). A browser context is one browser profile, and its later visits are reloads;
the same was measured with the browser closed between the visits (below).

| | first visit | later visits |
|---|---|---|
| filling the directory when the page opens | less than 0.01 s, nothing found | 0.09 s: 10 files, 32.5 MB |
| idle after opening | 18.1 to 19.4 s; 14.5 to 15.7 s without HEPKit | 18.0 to 20.1 s; 14.1 to 16.3 s without HEPKit |
| "Evaluate at the two nodes", first click | 40.1 to 43.5 s, 29.6 to 32.7 s of them the compilation | 10.8 to 12.8 s, 0.5 to 0.6 s of them reading |
| WebAssembly memory after that click | 1406 to 1414 MiB; 1253 to 1292 MiB without HEPKit | 644 to 646 MiB; 443 MiB without HEPKit |
| "Scan W and Z" | 32.0 to 34.5 s, 11.1 to 12.0 s of them the engine with its projection | 22.1 to 24.0 s, 1.2 to 1.6 s of them the engine |
| the largest browser process during the visit, at most | 2.3 to 2.5 GiB; 1.8 GiB without HEPKit | 1.7 to 2.1 GiB; 1.1 to 1.2 GiB without HEPKit |
| the largest browser process after the first button | 2.1 to 2.2 GiB; 1.7 to 1.8 GiB without HEPKit | 1.4 to 1.5 GiB; 1.0 to 1.1 GiB without HEPKit |
| writing the directory back | 0.10 to 0.14 s after the first button (5 files, 27.9 MB), 0.02 to 0.03 s after the scan (the projection, 4.0 MB) | 0.10 to 0.16 s after the first button (the files it loaded, with their new times), 0.02 to 0.04 s after the scan |

After both buttons the storage holds 6 files, 31.8 MB: the two-loop program of `ytqcd` and
`ybqcd` for `g g > H g` is 27.7 MB of them and the projection 4.0 MB. A quark channel adds 4
files, 0.7 MB: the first visit of these runs also evaluated `q g → H q`, hence the 10 files.
A visit that leaves the nodes adds the two transport kernels, 2 files, 6.9 MB (the one-loop
one 2.9 kB): the page test with `--off-nodes` and two visits found 12 files, 39.4 MB, after
its first visit (the write after the runs off the nodes took 0.03 to 0.04 s in two runs), and
its second visit filled the directory with them in 0.12 to 0.14 s. The page writes its storage
back after the cell after the node cell and after the scan: a kernel built by a run of the node
cell that was stopped or failed before the cell after it, or by a cell a visitor added, reaches
the storage at the next of these writes, and a visit that ends before it leaves the kernel to
be built again at the next visit.
The values of every visit were those of the first, bit for bit, with their error estimates.
So a later visit is spared the compilations and, more important on a small machine, the
gigabyte of memory that the compilation for `g g → H g` takes. It is not spared the download,
as far as the browser's own cache does not hold it, the opening, and the evaluations: 7 to
11 s at the nodes and 20 to 33 s for the scan.

The order of the buttons, two later visits of each page with the scan pressed first: the scan
took 22.6 to 26.0 s and left the WebAssembly memory at 369 MiB without HEPKit and at 541 MiB
with it, which is where that page opens; the first button then brought it to 532 and 744 MiB.
Hence the figures in the notes of a visit that reads (`COSTS` in `example/_display.py`): 0.4
to 0.5 GiB after the first button and 0.4 GiB after the scan alone, 0.6 to 0.7 GiB and
0.5 GiB with HEPKit.

A later visit of a browser context is a reload in a browser that stayed open. With the
browser closed between the visits and its profile on disk (a probe of ours, three visits of
each page; the page test does not do this), a new browser process found the 6 files, filled
the directory in 0.09 to 0.15 s and read them: the first click took 10.9 to 11.1 s, the
WebAssembly memory was 644 and 443 MiB after it, and the largest browser process held 1.8 GiB
at most with HEPKit and 1.2 GiB without, against 2.3 and 1.7 GiB at the first visit. A write
took 0.17 to 0.23 s there after the first button.

**Stale files.** A page built from another revision of pp_hj finds the files of the earlier
one, does not use them and compiles its own, and something has to remove the others, 28 to
33 MB for each such revision. The rule is pp_hj's own one for the files of its projection
([The compiled projection](#the-compiled-projection)), applied to the whole directory: when
the page fills the directory it removes the files that no visit used for 30 days, and writes
that back at once. Nothing new is needed for it: pp_hj sets a file's modification time when
it loads it, IDBFS keeps the times, and since the page writes back after every click that
loaded something, a file's time in the storage is that of the last visit that used it. A file
that a visitor still uses is therefore never dropped, whatever its age, and a visitor who
returns after more than 30 days compiles once more. The other rule we considered, to empty
the storage when the build of the page is not the one that filled it, needs a mark of the
build that changes exactly when the cache keys do, and the page has none: by the bytes of the
wheel it would drop valid files at every rebuild, and two pages of different builds on one
host would empty each other's. With the rule as it is, the storage holds the files of two
such builds for up to 30 days, and at a visit in between the notes of the page promise a read
where pp_hj compiles (its own display says which, once the click is made).

**If the storage fails**, the page works as it did before it kept anything: the directory is
then a part of its memory. It is never stopped by it, and says what happened in one sentence
under its title and under each button.

- *The page's database cannot be opened, or opening it is never answered.* The page compiles
  at every visit, pp_hj says `once per visit of the page`, and the notice reads `This browser
  does not keep what the page compiles, so every visit compiles again: its storage for this
  site (IndexedDB) could not be read (SecurityError: The operation is insecure)`. It waits
  20 s for an answer, no longer.
- *A write is refused* (a quota that is used up, a transaction that the browser aborts). The
  page says `A write to the browser's storage failed (QuotaExceededError: The quota has been
  exceeded), so a later visit may compile again some of what this visit compiled` (some: what
  an earlier write kept stays, and a write that the browser refuses changes nothing), pp_hj says `once per visit of the page` from then on, and the write after the next click
  tries again.
- *The browser emptied the storage between two visits.* The visit is a first one: it
  compiles, and keeps.
- *A browser without IndexedDB at all* does not get that far, with this or without: marimo
  0.26.0 opens its own database before it runs a cell, and where that fails its page shows
  `Something went wrong` with the browser's error, and where it is never answered the page
  stays at `Loading marimo...`. That was tried on the page as it was before it kept anything.

The first three are what `just wasm-notebook-test --storage unavailable`, `--storage
unanswered` and `--storage full` test, the last with a second visit that finds nothing and
compiles again ([Tests of the browser build](#tests-of-the-browser-build)); they make the
storage fail for the page's own database, since a real browser in that state was not at hand.
A private window was not tried either: browsers give such a window a storage of its own that
ends with it, so each would be a first visit. The page does not ask the browser to protect
its files from eviction (`navigator.storage.persist()`): a browser that is short of space may
remove them, and the next visit compiles again.

**Two tabs.** A write makes the storage the copy of the writing tab's directory, in one
transaction of the database, so no tab reads half a file. A tab that opens after another has
written finds its files and reads them (measured twice: 6 files, and a first click of 10.8
and 11.0 s). Two
tabs that both opened before either had written know nothing of each other, and the one that
writes last removes from the storage what it does not have itself. In our run tab A compiled
the coefficient functions and wrote 5 files, 27.9 MB; tab B, open since before, then ran the
scan and wrote its one file, the projection, after which the storage held that file alone; a
third tab found it, compiled the coefficient functions again and left all 6 files. Nothing
wrong is read that way; something is compiled once more.

**Removing it.** The files are in the browser's storage for the site that serves the page:
the IndexedDB database `/home/pyodide/.cache/pp_hj` (IDBFS names a database after the
directory it holds). Clearing the site's data in the browser removes them, and so does
deleting that database in the browser's developer tools; the next visit is a first one. The
storage belongs to the origin of the page (scheme, host and port): every page of pp_hj on one
origin shares it, whatever its path, and uses the files whose keys are its own, while
`http://` and `https://` of one host, other ports and other subdomains keep apart. Keeping
needs no secure address: over plain HTTP on a name other than localhost a first visit kept 5
files (27.9 MB) and the second read them (first click 10.9 s).

**Other browsers.** Measured in Chromium, and twice in Playwright's Firefox 151, which runs
WebAssembly five times slower ([Known limits](#known-limits)): two tests of two visits of
the page with HEPKit passed there. The first visit took 229 and 235 s for the first click,
176 and 180 s of them the compilation, and 232 and 234 s for the scan, 69 and 71 s of them
the engine. The later visit filled the directory in 0.3 s (10 files, 32.5 MB), took 52 and
54 s for the first click, 2.0 and 2.1 s of them reading, and 166 and 167 s for the scan,
6.0 and 6.1 s of them the engine; its WebAssembly memory was 644 and 646 MiB after the first
button instead of 1411 and 1417 MiB, and the tab, which HEPKit fills there, held 3.9 GiB
instead of 4.5 GiB. A write took 0.3 s. Safari, a release build of Firefox or Chrome and a
phone were not tried.

### Off the nodes: one kernel for the page

A two-loop point that is not one of the 44 nodes is transported from a node with RustFlow's
kernel, and the kernel of a system is made once per visit: by the first such point,
whichever calculator asks for it, for every calculator of the page
(`crates/pp_hj/src/masters/kernel.rs`), built at the first such visit and read at the later
ones in a browser that keeps the page's evaluators (below). Before that, each calculator built its own. The node
cell of the page makes a new calculator at every run, so a visitor who changed its points to
points off the nodes built the two-loop kernel at every run, 60 to 90 s each time, and once
more for the notebook's own calculator, which the cell after it uses.

That case, measured in the self-contained page served without the isolation headers, in
headless Chromium 149 on our loaded host: the button of the two nodes is pressed (the
coefficient functions of `g g > H g` compile, 31 to 32 s), then the first energy of the node
cell is changed to 990 GeV and the cell run with Ctrl-Enter, then to 995 GeV, then to
992 GeV (`nodes_s = np.array([990.0, 2001.0]) ** 2`, the three default pieces). The seconds
are until the page is idle again: the node cell and the two cells after it.

| | before (each calculator its own kernel) | now (one kernel for the page) |
|---|---|---|
| first run, 990 GeV | 143.9 s: two two-loop kernels, 64.6 and 62.2 s | 77.9 s: one two-loop kernel, 62.2 s |
| second run, 995 GeV | 75.7 s: a kernel, 64.0 s | 11.5 s: nothing built |
| third run, 992 GeV | 76.2 s: a kernel, 61.6 s | 13.9 s: nothing built |
| WebAssembly memory after each run | 1422 MiB | 1422 MiB |
| largest process of the browser during a run | 2.55 to 2.62 GiB | 2.45 to 2.48 GiB |

A repetition of the right-hand column at the final revision gave 80.7, 12.0 and 14.7 s.
The WebAssembly memory is that of the compilation before it in both columns: the kernels fit
into what the compilation left free. On a later visit, which reads its coefficient functions
from the browser's storage instead, the memory was 644 MiB before the first point off the
nodes and 1030 MiB after it where that visit built the kernel (revision `7d906d3`, the page
test with `--off-nodes`, at its second visit): the construction of the kernel takes about
0.4 GiB. A visit that reads the kernel instead stays at 741 MiB. The values of the three runs are the same
bit for bit before and after, and they are the values of the native build on the same 44
nodes. While
the kernel is built the display says `building the two-loop transport kernel on 1 thread,
once in this browser (60 to 90 s in our measurements)`, and the table of the call that built
it `built the two-loop transport kernel on 1 thread in 62.2 s (once in this browser)`, where
the browser keeps the page's evaluators (`once per visit of the page` where it does not, as
all sentences said at revision `7d906d3`); a later run shows no set-up. `just wasm-notebook-test --off-nodes`
repeats the first two runs as a test, at the end of its last visit (74 to 78 s for the first
run in three tests, 11.6 to 12.0 s for the second; with `--visits 2` also at the end of the
first visit, below), and `just wasm-test` has the same case in a Pyodide
of its own: 97 to 104 s for the first calculator in four runs, which also compiles the
coefficient functions there, and 1.8 to 1.9 s for a new one at another point
([Tests of the browser build](#tests-of-the-browser-build)).

**The kernel is kept between visits.** A construction keeps the kernel's exact data,
RustFlow's prepared connection of the system, next to the compiled evaluators in pp_hj's
evaluator cache (`crates/pp_hj/src/masters/kernel_file.rs`, with RustFlow's
`PreparedAlgebraicConnection::to_bytes` and `from_bytes` of
[alphal00p/RustFlow#40](https://github.com/alphal00p/RustFlow/pull/40)), and the page writes
that directory back to the browser's storage after the node cells as it did: the cell that
writes uses a result of the cell after the node cell, so a kernel that a visitor's points off
the nodes build reaches the storage in the visit that built it. A later visit in a browser
that keeps the evaluators reads the kernel instead of building it, and so does a native
process after another one built it ([What the first calls build](#python)). The parts of the
construction, natively on one thread for the two-loop system (eight in brackets), and what a
read costs instead:

| part | built | read |
|---|---|---|
| parsing the matrices of the differential equations (447 masters, three variables, six orders in ε) | 2.2 to 2.4 s | not done: the reader names its 3 variables and 35 roots, and RustFlow matches them by name |
| RustFlow's exact connection (`ExactConnection`: 15,274 nonzero entries, 1,000,223 numerator terms over 56 irreducible factors) | 40.2 s (8.9 s) | its file, 6.9 MB, read and checked: 0.12 s natively, 0.12 to 0.13 s in Chromium |
| the kernel from that connection (`AlgebraicKernel::from_prepared`) | 0.015 s | the same |

Leaving the parse out matters in the browser too: with the Symbolica that HEPKit brings to
the page, the page's own Python parses the same 41,633 entries and 35 radicands in 2.8 to
3.0 s in Chromium (2.0 s natively with the same Symbolica), and unpacks the document in
0.15 s more: a read that parsed the equations first would take about 3 s instead of 0.12 to
0.13 s.

The owner's case at a second visit, with the page test
(`just wasm-notebook-test DIR --offline --visits 2 --no-isolation --interrupt --color-scheme
dark --off-nodes`) in headless Chromium 149 on our loaded host: at the end of the first visit
the node cell is changed to 990 GeV and run, then to 995 GeV; the second visit opens the page
again in the same browser profile, presses the button of the two nodes (which reads the
coefficient functions) and does the same. Before is the released page of revision `7d906d3`
under its own test, whose second visit builds the kernel again; the seconds are until the page
is idle again, the node cell and the two cells after it.

| second visit | before | now |
|---|---|---|
| first run, 990 GeV | 77.3 s: the two-loop kernel built again, 62.7 s | 14.3 and 15.6 s: the kernel read, 0.12 and 0.13 s |
| second run, 995 GeV | 12.0 s | 11.8 and 12.6 s |
| WebAssembly memory after the first run | 1030 MiB | 741 MiB |

Now is two runs of the test at the final revision. At their first visits the first run took
75.7 and 81.9 s, 62.3 and 67.1 s of them the kernel, built `once in this browser`, and the write that followed added the two kernels to the storage in 0.03 and 0.04 s: 12
files, 39.4 MB, against 10 files, 32.5 MB, before. The value of the page's calculator at
990 GeV was the same at both visits, bit for bit. The display of the read says `reading the
two-loop transport kernel from the evaluator cache, once per visit of the page` and states no
duration, and the run's table names no set-up: a stage of less than half a second is not
mentioned.

The page test checks all of it with `--off-nodes` and `--visits 2`
([Tests of the browser build](#tests-of-the-browser-build)), and pp_hj's tests check that a
read kernel is the kernel built, bit for bit, that a damaged, truncated, foreign or emptied
file is refused and replaced, and that a second native process reads what the first stored
(`crates/pp_hj/src/masters/kernel.rs`, `crates/pp_hj_py/tests/test_setup_calls.py`).

### Known limits

- **WebKit and Safari.** Playwright's WebKit build (26.5, Linux) cannot load the page: the tab
  crashes about 49 s after opening, before any cell runs. Pyodide and numpy alone run there as
  fast as in Chromium, while `micropip.install` of the wheel never returns, with the Zstandard
  and the Deflate wheel alike; the 114 MB module is the likely cause. Safari itself was not
  tested.
- **Firefox.** Playwright's Firefox 151 passes the page test five to six times slower than
  Chromium ([Measurements](#measurements)): every WebAssembly program, CPython and numpy
  included, runs 5 to 10 times slower in that build, while plain JavaScript is as fast. A
  release build of Firefox was not tested, so what a Firefox visitor waits is not known.
  The editable page, self-contained and served without the isolation headers, passed its
  test there in two visits and in dark once, and once more with only its three dark-theme
  checks failing (Playwright's colour-scheme limitation below, which the test now works
  around): its service worker isolated it after one more
  load, ■ stopped the scan 3.3 and 3.7 s after the click, and the second visit read what the
  first had kept (idle after 80 and 96 s; the first clicks 237 and 262 s, and 173 s for the
  scan; 54 and 55 s for the nodes at the second visit; the largest process 5.2 and 5.4 GiB at
  most). Playwright's Firefox does not
  pass the colour scheme of its context on to a cross-origin isolated page; the test asks
  the page itself, and marimo then changes its theme at once. With the
  Feynman graphs the page passed its test there three times, at two revisions and in a
  review: HEPKit was loaded and had drawn after 15 to 16 s, and the tab took about 2 GiB more
  than without it after opening. It also kept its compiled evaluators there and read them at
  a second visit ([Keeping the compiled evaluators](#keeping-the-compiled-evaluators)).
- **The Feynman graphs cost a second module.** HEPKit adds 43 MB to the download of a visit,
  0.2 GiB to the WebAssembly memory after opening (0.1 to 0.2 GiB to its largest size) and 0.4 to
  0.7 GiB to the memory of the tab ([Measurements](#measurements)); `just wasm-notebook
  --no-graphs` exports the page without it. Those are the figures of Chromium; in Playwright's
  Firefox the tab took about 2 GiB more with HEPKit after opening (3.7 to 4.0 GiB in three
  runs). On a slow line the
  43 MB take longer than the 3 to 4 s measured here, and a click made meanwhile waits until
  the graphs are drawn or the page has given up (60 s). A browser that fails to load the
  second module was not at hand: the page's answer to a failure was tested with requests
  that are refused and requests that are never answered. The graphs' labels use a font of
  the reader's system and can sit a little off the positions HEPKit computed for its own
  font.
- **Not tested at all:** release builds of Chrome, phones, a machine with less than 2 GB of
  free memory, a public host, and the browsers Playwright downloads itself (our runs used
  browsers named by `PLAYWRIGHT_BROWSERS_PATH`). Of the storage that keeps the compiled
  evaluators: a private window, a browser that removes a site's data by itself, and a quota
  that is really used up (the page test makes the storage fail instead).
- **An edit while a set-up stage runs for more than a minute.** marimo 0.26's editor gives an
  edit 60 s to reach the kernel; one made while the page is held by the construction of the
  transport kernel (60 to 90 s) is lost, and the editor runs no cell until the page is reloaded
  (what the page compiled stays in the browser). An edit during the shorter compilation of a first
  click is dropped and the next run works. The node section says to leave the code alone while the
  kernel is built.
- **What cannot be interrupted.** A set-up stage has no checkpoint: the construction of a
  two-loop transport kernel (60 to 90 s), the compilation of the two-loop coefficient
  functions of `g g > H g` (30 to 50 s) and the construction of the first electroweak engine
  (11 to 18 s). The page cannot update either while one runs; its display says so.
  An interrupt written meanwhile takes effect when the stage ends (one run: the page was
  idle 29 s after ■, pressed 4.6 s into the compilation for `g g > H g`). A
  run-mode page has no interrupt button, and an edit-mode page cannot interrupt where the
  browser allows it no service worker and its host sends no isolation headers. A hard reload
  (Ctrl-Shift-R), which passes the worker by, leaves the page without the interrupt until the
  next reload; the note under the title then says so (Chromium, two probes).
- **The service worker.** It was tested in Playwright's Chromium and Firefox, served by the
  test's own server and by `python3 -m http.server` under a sub-path. Not tested: GitHub
  Pages itself and other hosts, Safari and WebKit, phones, a real private window (the test
  blocks service workers instead), a browser extension or a policy that interferes, and a
  page embedded in a frame of another site (which stays without isolation). A page under
  the two headers cannot load a file from another host that neither allows it (CORS) nor
  says it may be embedded: an image from elsewhere in a cell a visitor adds, say. That
  holds on a host that sends the headers as with the worker.
- **Edits are not kept**, by marimo 0.26.0, as said above; another release of marimo may
  read its copies again, and then show a visitor an old edit instead of a new version of
  the page. The page test fails when a saved edit comes back.
- **A set of coefficient functions is compiled whole.** The first two-loop evaluation of
  `g g > H g` compiles all four programs of that subprocess, the large one of `ytqcd` and
  `ybqcd` included, also when it asks for `ytmt`, `ytmb`, `ybmb` or `ybmt` alone, whose own
  programs are a few kilobytes
  (`CompiledAmplitude::new` in `crates/pp_hj/src/qcd_amplitude/coefficients.rs`). Compiling
  each program at its first use would spare such a call the 30 to 50 s and the 0.9 GiB; it was
  not done, because that file is part of the evaluator cache keys and of the numerics.
- **No compiled evaluators are shipped.** The first visit in a browser compiles them, and
  so does a visit after 30 days without one, after the visitor cleared the site's data, in
  another browser or in a browser that does not keep them; the other visits read them
  ([Keeping the compiled evaluators](#keeping-the-compiled-evaluators)).
- **A browser without IndexedDB cannot open the page.** That is marimo's part, not that of
  the kept evaluators: marimo 0.26.0 opens its own IndexedDB database before the notebook
  starts, and its page shows `Something went wrong` when the browser has no IndexedDB or
  refuses to open it, and stays at `Loading marimo...` when the browser never answers
  (tried on the page as it was before it kept anything, with the worker's `indexedDB`
  removed, throwing, answering with an error, and silent).
- **Two tabs that are open together can undo each other's keeping**: the tab that writes
  last makes the storage the copy of its own directory
  ([Keeping the compiled evaluators](#keeping-the-compiled-evaluators)). What the other
  compiled is then compiled once more at a later visit; nothing wrong is read.
- **The transport kernel is built once per browser.** The first visit that leaves the nodes
  builds the two-loop kernel, 60 to 90 s, whatever calculators its cells make (the kernels
  are the page's, one per loop order: `crates/pp_hj/src/masters/kernel.rs`), and keeps its
  memory for the visit; the page keeps its exact data with the compiled evaluators, and a
  later visit in the same browser reads it in a tenth of a second
  ([Off the nodes](#off-the-nodes-one-kernel-for-the-page)). As for the evaluators, a browser
  that does not keep them builds it at every visit, and so does a visit after 30 days without
  one, after the site's data were cleared, or after an update of the page whose pp_hj or
  RustFlow changes the kernel's key. The page of `just wasm-notebook` transports nothing as
  it is published; a visitor who changes the points of its node cell to points that are not
  nodes pays for the kernel at the first run of that cell.
- **Off the nodes** every transport starts from one of 44 nodes and is long. Batches of
  hundreds of points and the quark channels off the nodes on the kernel were not run in
  WebAssembly.
- **The general route** (`qcd_transport="general"`, for validation) runs at two loops, slowly.
  One point of `d g > H d` next to a node, under Node: the value came after 12.3 minutes, of
  which 66 s built the error-carrying kernel and the rest was one segment (its route and exact
  pullback 4.6 minutes, preparation and compilation 3.7 minutes, its one Taylor chart 2.8
  minutes). No stage of a segment can be interrupted from outside, and the pullback has no
  checkpoint at all, so the wall-clock cap is seen only where a stage ends: with
  `qcd_transport_seconds=12` the same request raised `BudgetError` after 5.8 minutes, 3.6
  minutes of them in the pullback (the kernel and the route, about a minute each and built
  once per visit, are not counted by the cap). A bound inside a stage needs checkpoints in
  RustFlow.
- **Records written with the pure-Rust arithmetic.** pp_hj's Rust tests built for x86-64 with
  the `wasm` feature ([Cargo features](#cargo-features)): 488 passed, 5 failed, 53 ignored.
  Three failures have one cause: Symbolica's pure-Rust floats keep whole limbs, so a number
  can hold more bits than its stated precision, and a record written by such a build can fail
  to read back (`mantissa exceeds the declared precision`; two unit tests of the codec and
  `cache_grid::a_small_grid_directory_is_converted`). The other two are a printed constant one
  unit in the last place off and a timing assertion. Do not write or convert banks with a
  host build of the `wasm` feature. The browser build is not exposed as built: it adds no
  records without growth, and a bank it saves decodes record by record.
- **Not run:** the Rust tests on the WebAssembly target itself, `WASM_ROUTE=maturin`, and an
  installation of the Deflate wheel.
- **marimo.** The page and its test are tied to marimo 0.26.0: the rule that hides marimo's
  notice under a waiting cell follows that release's markup, the export changes settings
  where that release writes them (and fails when they are not there), the page follows the
  class by which that release marks a dark page, and the test reads its event
  stream. Another release needs all of it looked at again, and with them what marimo mounts on
  IDBFS itself: the page keeps its evaluators apart from that
  ([Keeping the compiled evaluators](#keeping-the-compiled-evaluators)), and the page test
  fails if anything is written into marimo's database.

## Performance and validation

*Earlier measurements over the whole old Monte Carlo table;
[`docs/benchmark.pdf`](docs/benchmark.pdf) reports measured distributions on a sample of
phase-space points, with the old code next to pp_hj.* Host: 2 x AMD EPYC 9754 (256 cores, 384 logical
CPUs), shared and loaded (load average 80-260); cost in CPU core-seconds per
phase-space point, averaged over the 29,175 points of the old Monte Carlo table (old
code: table-weighted mean of 200 stratified points, with its standard error).

| quantity | old plugin (Mathematica) | pp_hj | ratio |
|---|---|---|---|
| EW two-loop W + Z, core-s per point, full grid | 44.0 +- 3.2 (persistent kernel); 53.0 +- 2.9 (new process per call) | 0.199 (all 29,175 points, 12 threads) | 222 (persistent); 267 (new process) |
| same, shipped bank only | as above | 0.340 (6,000 random points, 14 threads) | 130; 156 |
| HEFT and top loop together, core-s per point | not compared | 2.3e-5 (1 thread) | |
| HEFT, core-s per point | not measured | 1.9e-7 | |
| EW wall clock per point on one core | 44.9 +- 3.2 s | about 0.21 s (estimate) | |
| peak memory, EW | 340 MiB per process (median); 3.30 GiB per persistent kernel after 50 requests | 311 MiB (1 thread, 400 points) to 2.0 GiB (12 threads, full table) | |

The one-loop amplitudes are not compared: pp_hj evaluates closed forms there, while the
old code transports numerically.

The EW numbers of the table were measured at the old code's electroweak points (its
grid's mass ratios); at the exact masses the cost was about 10% more with the full grid
(0.22-0.23 core-s per point in full-table runs) and nothing measurable with the shipped
bank. With RustFlow's reviewed kernel (the current pin) the full table takes 0.17
core-s per point with the full grid (12 threads), as its soft points no longer fall back
to MPFR, while transports that need no fallback cost about 8% more: a 400-point batch
takes 0.15 (full grid) and 0.30 (shipped bank) core-s per point on 1 or 16 threads. The
memory has since been reduced: a 400-point batch at 16 threads peaks at about 0.54 GB
(shipped bank) to 0.66 GB (full grid), and the full table at 12 threads at about 1.6 GB
when it is evaluated as one
batch of 29,175 rows and at about 1.1 GB in batches of 2,000 rows (`tests/ew_table.rs`,
resident memory sampled every 5 s).
The difference is the batch's results: the engine returns the estimates of a batch
together, several kB per point with the reports of the seven master vectors, so very
large batches should be split. Python measurements of this module
(`crates/pp_hj_py/tests/test_performance.py`) agree: a 10,000-point HEFT + top batch
takes 21-23 core-us per point on one thread; a 200-point EW batch with the shipped bank
takes 0.26-0.31 core-s per point.

The QCD pieces with exact top and bottom masses (every piece of every subprocess at a
point, the full QCD grid, `mu = 125` GeV; measured on the same host at load 210-470 with
RustFlow main `681d581d`; per point, the two-loop masters transported with the kernel; machine-readable data with the
benchmark data):

| point (provider campaign) | old plugin, wall per point | general route, core-s per point | pp_hj (kernel), one thread | pp_hj, 16 threads: core-s per point | pp_hj, 16 threads: wall per point |
|---|---|---|---|---|---|
| grid node (N1-N4) | 204-263 s | 5 s (no transport) | 1.4 s | 2.1 s | 0.7 s |
| next to a node (C1-C3, C5-C7) | 687-868 s | 762-829 s | 3.0 s | 4.1 s | 1.0 s |
| between nodes (F1-F4) | 828-1114 s | 872-2277 s | 6.0 s | 6.2 s | 2.1 s |
| collinear edge (C4, C8) | 794, 995 s | 4704 s; C8 not reached in 2 h | 5.1 s | 3.7 s | 1.8 s |
| 129 GeV corner, outside the grid | not measured | budget used up | 10 s | 9-13 s | 5.6-5.7 s |

The kernel's columns are after the first use in the process (the kernels built, the
coefficients compiled: half a minute to a minute and a half more for the first point);
peak memory 0.8-1.0 GB on one thread and 0.8-1.6 GB on 16. Core-seconds per point (the cost
measure) depend on the machine's load only through shared cores (tens of percent here); the
wall time of a batch on 16 threads depends on it directly: these runs were made at a load of
310-470 of 384 logical CPUs, and earlier runs at 300-400 gave 0.8-2.7 s per point next to a
node. The old plugin's and the
general route's numbers are those of the provider campaign (one old worker per point; the
general route on 16 threads, core-seconds summed).

The old code's second campaign (`tests/qcd_oracle2.rs`, ignored, full grid; 59 points where it finished:
43 of the bulk, the collinear edges beyond the grid's angles, 125-129 GeV, the top threshold and `MT = 173.0547`,
and campaign 1's 16), with the validation point: 243,868 form factors (every piece, subprocess, orientation, `eps`
order, scale, `nf` and scheme; 240,048 of the eight pieces, the rest the old code's switch combinations) agree to a
median `5e-17` of their scale, all but 566 (554 of the eight pieces) within pp_hj's estimate plus
`1e-13`. Those 566, in 14 point-piece pairs (up to `3e-7` in `g g > H g` `ybmt`), are the old code's errors: its He values
where pp_hj's kernel and the general route agree to `1e-32`, or it violates Catani's double pole or the
vacuum-polarisation relation of `ytmt` there. The 14 pieces at 6 of these points in cells of the singular set that
no record shares (refused before; see [Cells without a record](#the-qcd-grid-and-the-cost-of-a-two-loop-point)) are
served through complex kinematics: their 3,612 values agree within the estimates, the largest deviation `1.3e-8` of
the scale (L009 `ytqcd` below the grid, within its estimate), largest deviation/estimate 0.51. The test compares
107,616 values; at L009 the old code's `g g > H g` `ytmt` (a form factor of `9e-11`) is off by `2e-13` of it, while
pp_hj's value is the same to 16 digits along two paths across different loci and at tighter targets. Next to the
collinear edges, give `u` exactly (`KinematicsBatch`): `mH^2 - s - t` in binary64 moved values by `1e-13..1e-12`
there. At the 43 points where both codes finished and pp_hj served every piece when timed, a point (all eight pieces,
every subprocess and orientation, three scales) costs pp_hj 2.1-24 core-s on one thread (median 5.6) against the old
code's 320-6,900 CPU-s (median 1,850); the median of the per-point ratios is 314 (140-612). A point reached through
complex kinematics costs 43-234 core-s (median 53), and a point where the old code did not finish in four hours 8-120 core-s
(15 points). [`docs/benchmark.pdf`](docs/benchmark.pdf) has the speed-up per amplitude and point class.

Validation against the old code (all tests are in the repository):

The tests evaluate at the old code's inputs, rebuilt in the tests: its parameter card
and, for the electroweak amplitudes, its points at the grid's mass ratios (see
[Parameters and mass ratios](#parameters-and-mass-ratios)).

- Check point: `|HEFT|^2`, `|top|^2`, `|EW|^2`, `2Re(EW HEFT*)` and the `g g > H` pieces
  agree with the old printed numbers to 2.2e-15 or better; the W, Z and top form factors
  to 2e-16 of the largest one.
- The full Monte Carlo sample of the old code (29,175 points, `2Re(EW HEFT*)`, full
  grid, amplitude tolerance 1e-6): every point within 1e-5 of the old value, median
  deviation 1.8e-15, largest 1.8e-8; one point (0.046 GeV^2 above threshold) lies
  outside the electroweak engine's supported region and is refused.
  `|HEFT|^2` on the same sample: largest deviation 8.3e-9, the old code's rounding.
- Top-loop form factors against the old script at 44 points (soft, collinear,
  thresholds, high energy): Gram-norm distance at most 1.1e-12; error estimates honest
  on 6,006 random points against 512-bit references.
- Electroweak error estimates against 24-, 22- or 20-digit references on 1,200
  evaluations (300 rows, W and Z, tolerances 1e-6 and 1e-10): every true error below its
  estimate, true/estimate at most 0.51.

## Dependencies

All from public git repositories (versions pinned in `Cargo.lock`):

- [HEPKit / FeynKIT](https://github.com/alphal00p/gammaloop) (`main` at commit
  `cd79757a`, pinned by revision as RustFlow pins it): the Standard Model, the effective
  vertices, tensor algebra and polarisation vectors.
- [Symbolica](https://github.com/symbolica-dev/symbolica) (community commit `4b15efef`,
  pinned by revision because the `community` branch was rewritten after it; the tag
  `rustflow-4b15efef` of github.com/ValentinHirschi/symbolica keeps it reachable): exact
  algebra, multi-precision arithmetic, compiled evaluators. **Needs a licence for more
  than one core**, see [The Symbolica licence](#the-symbolica-licence).
- [RustFlow](https://github.com/alphal00p/RustFlow) (`symbolica-amflow`): the canonical
  differential equations of the electroweak master integrals and their series
  transport, the single-pass kernel of the QCD masters' algebraic systems, and the
  general route. RustRed comes in through it (commit `7142e80e`, pinned by revision).
- [OneLoopMaster](https://github.com/alphal00p/oneloopmaster): scalar one-loop integrals
  in binary64, double-double and MPFR for the top loop. Pinned to the revision `ffdf9b1f` of
  its `main`, the merge of
  [alphal00p/oneloopmaster#41](https://github.com/alphal00p/oneloopmaster/pull/41), which
  gives it the features `native` and `wasm`.
- rayon, serde, serde_json, flate2, blake3, sha2, bincode, thiserror; clap and signal-hook
  for the command-line tools (cargo feature `cli`), tar and zstd for the grid archives
  (`grid-archives`); pyo3 and numpy for the Python module.

The WebAssembly build takes the same crates from the same lock file with their `wasm`
features: Symbolica's pure-Rust arithmetic instead of GMP and MPFR, and neither the tools nor
the archives ([Cargo features](#cargo-features)).

The workspace `Cargo.toml` pins RustFlow to the revision `8e5cb6cf` of its `main`, with
[alphal00p/RustFlow#38](https://github.com/alphal00p/RustFlow/pull/38) (the single-pass
kernel of general algebraic systems, which transports the QCD masters),
[#39](https://github.com/alphal00p/RustFlow/pull/39) (that kernel's transport along complex
paths, which carries the points reached through complex kinematics),
[#37](https://github.com/alphal00p/RustFlow/pull/37) (a whole-step bound of the canonical
kernel's truncation) and [#40](https://github.com/alphal00p/RustFlow/pull/40) (a prepared
connection written to bytes and read back, with which the kernel of the QCD masters is kept
between processes and visits) merged. Every GammaLoop crate, Symbolica and RustRed follow RustFlow's
own pins (its `docs/dependency-embedding.md`), as Cargo requires one source per crate.

## Licence, acknowledgements and citation

The code of `pp_hj` and everything it ships or fetches are released under the
[BSD Zero Clause License](LICENSE) (0BSD): the electroweak point banks, and the QCD data
derived from the plugin `linlo_pp_hj` (the amplitude, master-integral and
differential-equation data in `data/qcd`, the QCD point banks in `data/cache/qcd` and the
grid `pp_hj-grids-v1` of the release `grids-v1`, with its manifests). As a courtesy, please cite the boundary conditions
the QCD data are derived from, "LINLO_pp_hj_boundary_conditions", V. Hirschi, v1.0 (2022),
UCLouvain Dataverse, [doi:10.14428/DVN/046TAO](https://doi.org/10.14428/DVN/046TAO), and
the work below. `pp_hj licence` prints the licence. Symbolica, a dependency, has its own
licence terms (see [above](#the-symbolica-licence)).

`pp_hj` re-implements the MadGraph plugin `higgsew` (the tensor structures and coupling
orders of its UFO model `UFO_model_gggH`, its form-factor normalisations and its
standalone `check` output), the two-loop master integrals and boundary-value grids of its
electroweak form factors, and the one-loop top-quark form factors of its
`ComputationFormFacGGHGLOQCD` scripts. If you use `pp_hj`, please cite the work for
which the plugin was written,

- M. Becchetti, R. Bonciani, V. Del Duca, V. Hirschi, F. Moriello and A. Schweitzer,
  *Next-to-leading order corrections to light-quark mixed QCD-EW contributions to Higgs
  boson production*, Phys. Rev. D 103 (2021) 054037, arXiv:2010.09451,

and, for the `g g > H` electroweak constants,

- M. Bonetti, K. Melnikov and L. Tancredi, *Three-loop mixed QCD-electroweak corrections
  to Higgs boson gluon fusion*, Phys. Rev. D 97 (2018) 034004, arXiv:1711.11113,
- M. Bonetti, K. Melnikov and L. Tancredi, *Higher order corrections to mixed QCD-EW
  contributions to Higgs production in gluon fusion*, Phys. Rev. D 97 (2018) 056017,
  arXiv:1801.10403,

for the QCD amplitudes with exact top and bottom masses, which re-implement the
amplitudes, master integrals and boundary grid of the MadGraph plugin `linlo_pp_hj`,

- R. Bonciani, V. Del Duca, H. Frellesvig, M. Hidding, V. Hirschi, F. Moriello,
  G. Salvatori, G. Somogyi and F. Tramontano, arXiv:2206.10490, the next-to-leading-order
  QCD prediction of the Higgs transverse momentum with the exact dependence on the quark
  masses in the loops, for which `linlo_pp_hj` was written, and its boundary conditions,
  V. Hirschi, "LINLO_pp_hj_boundary_conditions", UCLouvain Dataverse (2022),
  doi:10.14428/DVN/046TAO,

together with Symbolica, RustFlow, HEPKit and OneLoopMaster.
