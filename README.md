# pp_hj

> **Status: work in progress (2026-11-28).** This first push builds only on the
> development machine: the workspace `Cargo.toml` still patches RustFlow to a local
> checkout of its canonical-kernel branch, which is under review upstream
> ([alphal00p/RustFlow#33](https://github.com/alphal00p/RustFlow/pull/33), #34, #35).
> The patch will be replaced by a pinned GitHub revision shortly. The numbers in
> [`docs/benchmark.pdf`](docs/benchmark.pdf) are provisional until the final benchmark campaign.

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
point. It is a pure-Rust crate with a command-line tool and a Python module; no
Mathematica, no MadGraph and no Fortran are needed.

The old plugin was written for the computation of the next-to-leading-order QCD
corrections to the light-quark mixed QCD-electroweak contribution to Higgs boson
production in gluon fusion. The real-emission process `g g > H g` needs the two-loop
mixed QCD-electroweak amplitude, which the plugin decomposed on four tensor structures
whose form factors are combinations of canonical two-loop master integrals; these were
evaluated by transporting stored boundary values with their differential equations in
Mathematica (44 to 53 core-seconds per phase-space point for W and Z in our
measurements). `pp_hj` reproduces the plugin's numbers (same tensor structures,
normalisations and coupling orders) and evaluates the masters with RustFlow's canonical
series kernel in Rust, with 150 to 340 times fewer core-seconds depending on the point
bank (see *Performance and validation*).

## Contents

- [Installation](#installation)
- [The Symbolica licence](#the-symbolica-licence)
- [Quick start: Rust, Python, command line](#quick-start)
- [Quantities and the old coupling orders](#quantities-and-the-old-coupling-orders)
- [Conventions](#conventions)
- [Precision target and error estimates](#precision-target-and-error-estimates)
- [Threads](#threads)
- [The point bank](#the-point-bank)
- [Performance and validation](#performance-and-validation)
- [Dependencies](#dependencies)
- [Licence, acknowledgements and citation](#licence-acknowledgements-and-citation)

## Installation

You need a Rust toolchain (edition 2024, `rust-version = 1.96`), a C compiler (GMP and
MPFR are built from source by `gmp-mpfr-sys`), and git access to the dependencies listed
under [Dependencies](#dependencies). A first build takes about ten minutes.

### Rust crate and command-line tool

In a checkout of the repository:

```sh
cargo build --release -p pp_hj --bin pp_hj
cargo run --release -p pp_hj --example quickstart
cargo test --release -p pp_hj -j 16
```

The binary is `target/release/pp_hj` (or `$CARGO_TARGET_DIR/release/pp_hj`); the
examples below assume that directory is on your `PATH`.

To use the crate from another project, depend on it by git:

```toml
[dependencies]
pp_hj = { git = "https://github.com/valentinHirschi/pp_hj" }

# Cargo ignores the patch tables of dependencies, and every crate of the graph must
# resolve Symbolica from the community branch that HEPKit and RustFlow share: copy this.
[patch.crates-io]
symbolica = { git = "https://github.com/symbolica-dev/symbolica", branch = "community" }
numerica = { git = "https://github.com/symbolica-dev/symbolica", branch = "community" }
graphica = { git = "https://github.com/symbolica-dev/symbolica", branch = "community" }
symbolica-typst-plugin = { git = "https://github.com/symbolica-dev/symbolica-typst-plugin", rev = "57b7455b37c30f4f87353c0073e49f5225e937ab" }
```

The default features are `native` (GMP/MPFR and the threaded RustFlow engine) and
`embedded-bank` (the shipped point bank, 14.9 MB, compiled into the library so that no
data files are needed at run time).

### Python module

The Python module `pp_hj` is built with [maturin](https://www.maturin.rs) from
`crates/pp_hj_py` (pyo3 0.28 and numpy 0.28, stable ABI: one wheel for every
CPython >= 3.10):

```sh
python3 -m venv .venv
.venv/bin/pip install maturin
cd crates/pp_hj_py
../../.venv/bin/maturin build --release --out dist
../../.venv/bin/pip install dist/pp_hj-0.1.0-cp310-abi3-*.whl
```

The wheel (about 39 MB, of which 15 MB are the embedded point bank) depends only on
numpy. Its tests run with `pytest` from `crates/pp_hj_py`
(`../../.venv/bin/pip install pytest`, then `../../.venv/bin/python -m pytest tests -v`).

## The Symbolica licence

> **`pp_hj` uses [Symbolica](https://symbolica.io) for exact algebra, multi-precision
> arithmetic and, in the electroweak engine, symbolic kernels. Symbolica has its own
> licence terms: without a licence key it runs in single-core mode.**
>
> - **Request a licence on the Symbolica website, <https://symbolica.io>.** A licence is
>   **free for one core**: without one, Symbolica runs in single-core mode.
> - For **multicore use**, request a **trial licence**; its terms can be renewed.
> - Set the licence key in the environment of every process that uses `pp_hj`:
>
>   ```sh
>   export SYMBOLICA_LICENSE=<your licence key>
>   ```
>
> - Check what `pp_hj` sees with `pp_hj licence` or, in Python,
>   `pp_hj.licence_status()`.

What happens without a licence:

- Symbolica prints a notice with the terms of unlicensed use (at the time of writing:
  non-commercial use only, one Symbolica thread per user). The command-line tool prints
  its own notice on standard error instead, so that its output stays clean.
- The electroweak engine runs on **one thread**, whatever `threads` you ask for; the
  calculator records a warning and does not abort. HEFT and top-loop evaluations, which
  use no symbolic kernel, still use all requested threads.
- Symbolica allows **one process per user** at a time: a second `pp_hj` process of the
  same user started while the first one runs aborts with the notice *Cannot start another
  restricted Symbolica thread*. Monte Carlo runs with several processes per machine
  therefore need a licence.
- Use a calculator from the thread that created it and its parameters (in Python: the
  thread that called `pp_hj.Calculator(...)`); evaluations release the GIL but stay on
  that thread.

## Quick start

### Rust

```rust
use pp_hj::calculator::{Calculator, NamedTerm};
use pp_hj::matrix_element::{AlphaS, HelicitySelection};

fn main() -> pp_hj::Result<()> {
    // legacy_param_card(): the old plugin's inputs; Calculator::new() uses MW = 80.385.
    let calculator = Calculator::builder().legacy_param_card().build()?;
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

`crates/pp_hj/examples/quickstart.rs` (run with
`cargo run --release -p pp_hj --example quickstart`) also shows momenta, a strong
coupling per point, one helicity configuration and the complex amplitudes. The facade is
`pp_hj::calculator::Calculator` (builder: parameters, precision target, threads, banks,
electroweak engine options); the lower layers (`matrix_element::MatrixElement`, the
providers in `heft`, `top_loop`, `ew`, and `ggh` for `g g > H`) are public as well.
`cargo doc -p pp_hj --no-deps` documents every item (`target/doc/pp_hj/index.html`).

### Python

```python
import numpy as np
import pp_hj

calc = pp_hj.Calculator(legacy=True)              # pp_hj.Calculator() for MW = 80.385
momenta = pp_hj.check_momenta()[None]               # shape (1, 4, 4): MadGraph's check point
out = calc.evaluate(momenta, terms=["|HEFT|^2", "GGGHQCD^2==2", "ew2", "ew_heft"], detailed=True)
print(out["values"]["ew_heft"], out["relative_errors"]["ew_heft"], out["point_met"])

s = np.array([1.0e6, 4.0e5]); t = np.array([-2.95745822106593405e5, -1.0e5])
print(calc.evaluate(s=s, t=t, terms="top2", alpha_s=[0.118, 0.13], helicity="+-+"))
print(calc.helicity_amplitudes(["heft", "top"], momenta))     # complex, shape (1, 8)
print(calc.form_factors("w", s=s, t=t)["values"])              # complex, shape (2, 4)
print(calc.ggh("ew_heft_virtual"))                            # g g > H, GeV^2
```

`evaluate` takes momenta of shape `(n, 4, 4)` or `(n, 16)` or invariants `s`, `t`
(optionally `u`); `alpha_s` is None (the reference value), a number or one value per
point; `helicity` is None (summed), an index 0..7, a tuple `(l1, l2, l4)` or a pattern
such as `"+-+"`. It returns `{term: array}`, or with `detailed=True` the values,
absolute and relative error estimates, target flags and per-point failures. Type stubs
(`pp_hj/_pp_hj.pyi`) document every function. Errors raise `ValueError`,
`pp_hj.KinematicsError` (a subclass of `ValueError`, naming the point),
`pp_hj.CacheError`, `pp_hj.AccuracyError` or `pp_hj.UnsupportedError`.

### Command line

`pp_hj check` prints the evaluation at MadGraph's standalone check point in the layout of
the old `check` program; `--legacy-card` reproduces the old numbers:

```sh
pp_hj check --legacy-card
pp_hj check --legacy-card --process "g g > H g GGGHQCD^2==2"
pp_hj check --legacy-card --process "g g > H GGHEFT^2==1 GGHEW^2==1 QCD^2==6"
pp_hj check --legacy-card --process "GGGHQCD^2==2" --helicity all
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
 1) Matrix element for (QCD=6 GGGHEW=2 GGGHEFT=0) =    5.8687340870758013E-008
 2) Matrix element for (QCD=6 GGGHEW=1 GGGHEFT=1) =    2.1698252286841040E-005
 3) Matrix element for (QCD=6 GGGHEW=0 GGGHEFT=2) =    2.1754014903880943E-003
 Selected squared coupling orders combination for the sum below:

 Total Matrix element =    2.1698252286841040E-005  GeV^           0
 -----------------------------
```

where the old program printed `5.8687340870758073E-008`, `2.1698252286841051E-005`,
`2.1754014903880943E-003` and the same momenta: the momenta agree digit for digit (the
RAMBO generator and RANMAR seeds of `check_sa.f` are reproduced exactly), the matrix
elements to 1e-15. The old program's parameter printout and its calls of the
Mathematica scripts are not reproduced.

Batches go through `pp_hj eval`, with JSON or CSV input and output (format from the file
extensions, or `--input-format` and `--format`):

```sh
cat > points.json <<'EOF'
{"s": [1.0e6, 4.0e5], "t": [-2.95745822106593405e5, -1.0e5], "alpha_s": [0.118, 0.13]}
EOF
pp_hj eval points.json --term "|HEFT|^2" --term top2 --term "GGGHEW^2==1 GGGHEFT^2==1" --output values.json
printf 's,t,u\n1.0e6,-2.95745822106593405e5,-688606.6697934\n' > points.csv
pp_hj eval points.csv --term heft2 --term top2 --helicity +-+ --output values.csv
```

The JSON input holds `"momenta"` (a list of points of 16 numbers, or of four
four-vectors, MadGraph order) or `"s"`, `"t"` and optionally `"u"`, plus optional
`"alpha_s"` and `"mu_r"` arrays; the CSV input has a header row with columns `s`, `t`
(and `u`) or 16 momentum columns, plus optional `alpha_s` and `mu_r`. `mu_r` is passed
through to the output (the strong coupling is not run: give `alpha_s(mu_r)` with it).
The output has, for every quantity, the values, the estimated absolute errors, the
relative errors (JSON) and the target flags, plus a flag and a failure message per
point. Points that fail are reported, not fatal; `pp_hj eval --grow-bank DIR` lets the
electroweak engine add its results to the bank and appends them to
`DIR/grown_{planar,nonplanar}.pphj`.

Form factors, optionally in the layout of the old Mathematica scripts (`expew.wls`,
`exphj1l.wls`: four real parts, then four imaginary parts):

```sh
pp_hj form-factors --legacy-card --s 1.00000000000000000e+06 --t -2.95745822106593405e+05 --contribution w --old-layout
pp_hj form-factors --s 4e5 --t -1e5 --contribution top --json
```

Global options (before or after the command): `--param-card PATH` (a MadGraph
`param_card.dat`: `Block SMINPUTS` 1-3, `MASS` 6, 23, 25, `YUKAWA` 6),
`--legacy-card`, single inputs `--aEWM1 --Gf --MZ --MH --MT --ymt --alpha-s`,
`--precision TARGET`, `--threads N`, `--bank PATH` (repeatable), `--no-default-banks`,
`--momentum-tolerance`. `pp_hj terms` lists the named quantities, `pp_hj licence` the
licence state, `pp_hj bank` the point bank; `pp_hj help <command>` documents the rest.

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
as `2Re((HEFT+top) EW*)` and sums of names such as `|HEFT|^2 + |top|^2` work as well.

`g g > H` (two-to-one kinematics) has the pieces of the old interface: HEFT at tree level
(`GGHEFT^2==2 QCD^2==4`) and one loop (`QCD^2==6`), and the interference of the
electroweak two- and three-loop amplitudes with HEFT (`GGHEFT^2==1 GGHEW^2==1` with
`QCD^2==4` or `QCD^2==6`, optionally `WW^2==1` or `ZZ^2==1`), with the old switches
`eps_order_HEFT` and `n_loops_EW`. They use the old analytic constants, valid at the
masses `mH = 125.09`, `mW = 80.385`, `mZ = 91.1876` (to 1e-4) and at `muR = mH` only;
elsewhere they return an `Unsupported` error.

## Conventions

- **Momenta**: MadGraph order `g(p1) g(p2) > H(p3) g(p4)`, physical momenta (incoming
  `p1`, `p2`, outgoing `p3`, `p4`), each `(E, px, py, pz)` in GeV, metric `(+,-,-,-)`.
  Momenta are validated (on-shell gluons, `p3^2 = mH^2`, momentum conservation, to a
  relative tolerance of 1e-6 by default) and converted with cancellation-free products.
- **Invariants**: `s = (p1+p2)^2`, `t = (p1-p4)^2`, `u = (p2-p4)^2`, with
  `s + t + u = mH^2`; `mH` is the Higgs mass of the parameters, not `p3^2`. Give `u`
  explicitly near the soft and collinear limits, where `mH^2 - s - t` loses digits.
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
- **Parameters**: the `(aEWM1, Gf, MZ)` scheme of the Standard Model UFO with `MH`, `MT`,
  `ymt` and `aS`; every derived quantity (`MW`, `sw2`, `vev`, couplings) is taken
  symbolically from FeynKIT's model. The pp_hj defaults are `aEWM1 = 132.2319487142026`
  (so that `MW = 80.385` exactly), `Gf = 1.16639e-5`, `MZ = 91.1876`, `MH = 125.09`,
  `MT = ymt = 173`, `aS = 0.118`. **The old reference numbers were produced with the old
  plugin's `param_card.dat`, which truncates `aEWM1` to `132.2319`
  (`MW = 80.38499404477372`)**: use `--legacy-card`, `legacy_param_card()` or
  `Calculator(legacy=True)` to reproduce them; it also selects the old code's convention
  for snapping `mH^2/mW^2` to the stored mass ratio (keep `s` and `t`). The electroweak
  values move by about 3e-7 between the two cards; HEFT and top do not move.
- **Strong coupling**: every amplitude is proportional to `aS^(3/2)`; give `aS` per point
  (`AlphaS::PerPoint`, the `alpha_s` argument or column) or use the reference value.

## Precision target and error estimates

Every evaluated quantity aims at a relative precision `target` (default `1e-5`,
`precision_target`, `--precision`) at every point:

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
value at all is reported as a failure naming the contribution and the point (the plain
values API raises it instead). Per-helicity values of the configurations
`l1 = l2 = -l4` are limited by binary64 rounding at very high energies (about 1e-7
relative at 13 TeV for the top loop) and are flagged where that matters.

## Threads

`threads = n` (`--threads n`) gives the calculator a private pool of `n` threads for the
HEFT and top-loop evaluation and gives the electroweak engine `n` threads of its own;
the default is one thread and the global rayon pool is never touched. Results do not
depend on the number of threads (tested bit for bit). Without a Symbolica licence the
electroweak engine uses one thread (see [above](#the-symbolica-licence)). The primary
cost measure is core-seconds per phase-space point: threads shorten the wall time of a
batch, not its cost.

## The point bank

The electroweak engine starts every transport from a stored boundary value of the master
integrals: the *point bank*, files `*.pphj` in a portable binary format (exact rationals,
independent of the build; specified in [docs/cache-format.md](docs/cache-format.md)).
Every computation uses `pp_hj::cache::default_banks`, which merges, in this order: the
banks you give explicitly (`banks=[...]`, `--bank`), every `*.pphj` file of the
directory `$PP_HJ_CACHE_DIR`, and the shipped bank embedded in the library
(`data/cache/planar.pphj` and `nonplanar.pphj`, 1,177 records per family, 14.9 MB). At
points present in several sources the more accurate record wins. `pp_hj bank` shows what
is loaded.

The shipped bank serves the whole physical region; the full legacy cache (the complete
boundary grid of the old implementation, about 65,000 records) makes transports
shorter, in particular near the soft and collinear limits. Download it into
`$PP_HJ_CACHE_DIR`:

```sh
# Full legacy cache: the complete boundary grid of the old implementation,
# 296 MB download, 395 MB on disk. Any directory works; pp_hj finds the banks
# through PP_HJ_CACHE_DIR.
export PP_HJ_CACHE_DIR="$HOME/.cache/pp_hj"      # or "$PWD/data/cache" in a checkout
mkdir -p "$PP_HJ_CACHE_DIR" && cd "$PP_HJ_CACHE_DIR"
for f in legacy_planar.pphj.gz legacy_nonplanar.pphj.gz SHA256SUMS; do
    curl -fL --retry 3 -O "<HOSTING_URL>/$f"
done
sha256sum -c --ignore-missing SHA256SUMS         # the downloads (macOS: shasum -a 256 -c ...)
gunzip legacy_planar.pphj.gz legacy_nonplanar.pphj.gz
sha256sum -c --ignore-missing SHA256SUMS         # the decompressed banks
# Optional, with pp_hj built: decode every record and compare with the manifest.
pp_hj_cache verify --manifest <pp_hj checkout>/data/cache/LEGACY_MANIFEST.json \
    legacy_planar.pphj legacy_nonplanar.pphj
```

(`<HOSTING_URL>` is a placeholder until the files are hosted.)

**Growing banks in Monte Carlo jobs.** With `grow_bank` (`Calculator(grow_bank=True)`,
`CalculatorBuilder::grow_bank(true)`, `pp_hj eval --grow-bank DIR`) the engine inserts
its verified transport results into the bank, so that later points of the run start
nearer. Persist them with `save_grown(directory, stem)` (one file per job, written
atomically) or `append_grown(directory, stem)` (one shared file appended to under a
file lock, safe for concurrent processes where the file system supports locks), and
merge job files afterwards:

```sh
pp_hj_cache merge jobs/ --output-dir merged --prefix grown_
pp_hj_cache verify merged/grown_planar.pphj merged/grown_nonplanar.pphj
```

(`pp_hj.merge_banks(...)` and `pp_hj.verify_bank(...)` do the same from Python.) Put the
merged files into `$PP_HJ_CACHE_DIR` and every later run uses them.
**Serialisation** goes both ways: `pp_hj_cache export-json` and `import-json` convert
between banks and the JSON seed format of `data/seeds` (every number as an exact
`[numerator, denominator, bits]` triple; section 10 of the format document). `pp_hj_cache` (`cargo build --release -p pp_hj
--bin pp_hj_cache`) also converts the old grid, thins, compacts, recovers and inspects
banks; see [docs/cache-format.md](docs/cache-format.md) for the format, the locking
rules and the measurements.

## Performance and validation

*Preliminary numbers from the development reports; the benchmark document
[docs/benchmark.pdf](docs/benchmark.pdf) will supersede them.* Host: AMD EPYC 9754,
shared and loaded (load average 100-300 on 384 threads); cost in core-seconds per
phase-space point.

| quantity | old plugin (Mathematica) | pp_hj |
|---|---|---|
| EW (W + Z form factors), random points of the old Monte Carlo sample | 44 core-s (persistent kernels; 53 per system call) | 0.13 core-s with the full legacy bank; 0.22 over the whole 29,175-point sample including its soft corner; 0.26-0.34 with the shipped bank only |
| top loop | 49 core-s | 21-23 core-us for HEFT + top together (binary64 for 99.9% of the points) |
| HEFT | - | 0.2-0.4 core-us |
| one-off cost per process | kernel start-up 1.3-7 s | 7 s to build the EW projection (on first EW use); parameters 30 ms |
| peak memory | 0.3-4 GB per kernel | 42-54 MB (HEFT + top batch of 10,000 points), 0.4 GB (200-point EW batch, 8 threads), up to 3 GB with the full legacy bank on 14 threads |

Python measurements of this module (`crates/pp_hj_py/tests/test_performance.py`, two
runs at load averages of 150 and 290): a 10,000-point HEFT + top batch takes 21-23
core-us per point on one thread and 3.3-5.2 us of wall time per point on 8 threads
(peak memory 42-54 MB); a 200-point EW batch (`|EW|^2` and `2Re(EW HEFT*)`, shipped
bank, default target, points between 200 GeV and 2 TeV) takes 0.26-0.31 core-s per point
and 6.8-8.2 s of wall time on 8 threads (peak memory 0.39-0.44 GB), after a set-up of
7.5-9.3 s.

Validation against the old code (all tests are in the repository):

- Check point: `|HEFT|^2`, `|top|^2`, `|EW|^2`, `2Re(EW HEFT*)` and the `g g > H` pieces
  agree with the old printed numbers to 2.2e-15 or better; the W, Z and top form factors
  to 2e-16 of the largest one.
- The full Monte Carlo sample of the old code (29,175 points, `2Re(EW HEFT*)`, full
  legacy bank, amplitude tolerance 1e-6): every point within 1e-5 of the old value,
  median deviation 1.7e-15. The largest deviation, 5.6e-6, is at a point 0.035 GeV^2
  above threshold whose error estimate reports that the tolerance was not reached; the
  next ones were traced to the requested tolerance or to the old code's own accuracy
  against 24-digit references. `|HEFT|^2` on the same sample: largest deviation 8.3e-9,
  the old code's rounding.
- Top-loop form factors against the old script at 44 points (soft, collinear,
  thresholds, high energy): Gram-norm distance at most 1.1e-12; error estimates honest
  on 6,006 random points against 512-bit references.
- Electroweak error estimates against 24-digit references on 600 evaluations: every true
  error below its estimate.

## Dependencies

All from public git repositories (versions pinned in `Cargo.lock`):

- [HEPKit / FeynKIT](https://github.com/alphal00p/gammaloop) (branch `feynkit`): the
  Standard Model, the effective vertices, tensor algebra and polarisation vectors.
- [Symbolica](https://github.com/symbolica-dev/symbolica) (branch `community`): exact
  algebra, multi-precision arithmetic, compiled evaluators. **Needs a licence for more
  than one core**, see above.
- [RustFlow](https://github.com/alphal00p/RustFlow) (`symbolica-amflow`): the canonical
  differential equations of the two-loop master integrals and their series transport.
- [OneLoopMaster](https://github.com/alphal00p/oneloopmaster): scalar one-loop integrals
  in binary64, double-double and MPFR for the top loop.
- rayon, serde, serde_json, clap, flate2, blake3, sha2, bincode, thiserror; pyo3 and
  numpy for the Python module.

During development the workspace `Cargo.toml` patches RustFlow to a local checkout
(`[patch."https://github.com/alphal00p/RustFlow"]`); that table is removed when the
RustFlow changes are merged upstream.

## Licence, acknowledgements and citation

`pp_hj` is released under the [BSD Zero Clause License](LICENSE) (0BSD). Symbolica, a
dependency, has its own licence terms (see above).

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

- M. Bonetti, K. Melnikov and L. Tancredi, *Higher order corrections to mixed QCD-EW
  contributions to Higgs boson production in gluon fusion*, Phys. Rev. D 97 (2018)
  056017, arXiv:1711.11113,

together with Symbolica, RustFlow, HEPKit and OneLoopMaster.
