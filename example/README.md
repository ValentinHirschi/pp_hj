# pp_hj examples

Two ways to steer pp_hj from Python, both with a live progress monitor and a clean Ctrl-C:

| file | what it is |
|---|---|
| [`steer.py`](steer.py) | a standalone script: every two-loop matrix element, the output modes, error estimates, per helicity, a scan |
| [`notebook.py`](notebook.py) | a [marimo](https://marimo.io) notebook: the same API, results as tables, the named amplitudes with their Feynman graphs, scans, interactive controls |
| `_display.py` | the notebook's figures (its hidden cells import it) |

## Install

In a checkout of the repository (a Rust toolchain is needed, see [Installation](../DOCUMENTATION.md#installation)):

```sh
python3 -m venv .venv && source .venv/bin/activate
pip install maturin marimo altair
(cd crates/pp_hj_py && maturin develop --release)     # about ten minutes the first time
pip install "symbolica[notebook-display]"              # optional: the Feynman graphs (HEPKit) and formulas
export SYMBOLICA_LICENSE=<your licence key>            # see the README, "Symbolica licence"
```

Without `symbolica` the notebook shows the same tables without graphs; its `notebook-display`
extra (typst) draws the graphs' labels as outlines (without it HEPKit embeds a math font in every
graph). Without a licence
everything runs on one thread; the monitor and Ctrl-C still work between points and transports
([The Symbolica licence](../DOCUMENTATION.md#the-symbolica-licence)).

## The QCD grid

The two-loop QCD pieces read their master integrals from the boundary grid of `linlo_pp_hj`. A
source checkout ships 44 nodes per system and mass, and both examples evaluate two of them at
once. Points between the nodes need the full grid. It comes with the electroweak grid in one
archive, `pp_hj-grids-v1.tar.zst` (1.64 GB; checksum and details in
[Pre-filled grids](../DOCUMENTATION.md#pre-filled-grids-one-archive)):

```sh
curl -fL -C - -O https://github.com/ValentinHirschi/pp_hj/releases/download/grids-v1/pp_hj-grids-v1.tar.zst
mkdir -p ~/pp_hj-data && tar -I zstd -xf pp_hj-grids-v1.tar.zst -C ~/pp_hj-data   # 4.3 GB unpacked
export PP_HJ_CACHE_DIR=~/pp_hj-data/pp_hj-grids-v1
```

or the QCD grid alone (3.5 GB), with `PP_HJ_CACHE_DIR` set to a directory with 4 GB free:

```sh
cargo build --release -p pp_hj --bins                  # pp_hj, pp_hj_cache (in target/release)
./target/release/pp_hj_cache qcd fetch
```

Without it the off-grid parts are skipped with a note. The electroweak point bank is embedded in
the module.

## Run

```sh
python example/steer.py              # the tour: about half a minute with the full grid on 8 threads
python example/steer.py --smoke      # the grid nodes only: seconds
marimo edit example/notebook.py      # the notebook (interruptible with its ■ button)
marimo run example/notebook.py       # the notebook as an app (code hidden; no interrupt button)
```

The first two-loop call of a process loads (or, the first time on a machine, compiles) the
coefficients of the amplitudes, and the first transport of a calculator builds its kernel: up to a
minute or two on one thread, less with `threads=8` as in the examples.

**Progress and interruption.** `Calculator(progress=True)` shows every call live: one line on a
terminal (stage, transports, Taylor charts, points, time left), a progress bar in marimo, an
updated line in Jupyter; a call's own `progress=` overrides it, and a callable receives the state
(`pp_hj.progress`). Ctrl-C, or the ■ button of `marimo edit`, stops a calculation within about a
second: `KeyboardInterrupt` is raised, finished work stays cached, and the next call returns
exactly what an uninterrupted one returns.

## The notebook

Inputs (folded) · the named amplitudes, one tab per group, with HEPKit's graphs · two grid nodes
with controls (subprocess, pieces, output mode, precision target) · the Laurent series of `ytqcd`
with its poles against Catani's prediction · a scan between the nodes for both Yukawa couplings
and the three channels · W and Z against the angle · `g g → H`.

## Every two-loop matrix element

```python
calc = pp_hj.Calculator(qcd=pp_hj.QcdOptions(nf=4))                     # nf = 4: b only as a massive loop
ew_ref = pp_hj.Calculator(pp_hj.Parameters.electroweak_reference())    # MH = 125.09, MT = 173 GeV
```

`s`, `t` in GeV² (`t = (p1 − p4)²`, MadGraph order). A two-loop piece enters an NLO cross
section through its interference with the one-loop amplitude of its Yukawa coupling; `|A|^2`,
`2Re(A B*)` and `|A+B|^2` all work. QCD pieces exist for every subprocess (`process="g g > h g"`,
`"q q~ > h g"`, `"q g > h q"` and their crossings; `q` is any light quark) and every output mode
(`QcdOptions(output="orders:0,0" | "laurent:k" | "remainder")`).

| piece | what it is | subprocesses | one call |
|---|---|---|---|
| `ytqcd` | Higgs on a top loop, QCD corrections (gluons, light-quark loops) | all | `calc.evaluate(s=s, t=t, terms="2Re(ytqcd top*)")` |
| `ytmt` | Higgs on a top loop, a further closed top loop | all | `calc.evaluate(s=s, t=t, terms="2Re(ytmt top*)", process="q g > h q")` |
| `ytmb` | Higgs on a top loop, a further closed bottom loop | all | `calc.evaluate(s=s, t=t, terms="2Re(ytmb top*)", process="q q~ > h g")` |
| `ybqcd` | Higgs on a bottom loop, QCD corrections | all | `calc.evaluate(s=s, t=t, terms="2Re(ybqcd bottom*)")` |
| `ybmb` | Higgs on a bottom loop, a further closed bottom loop | all | `calc.evaluate(s=s, t=t, terms="2Re(ybmb bottom*)", process="q g > h q")` |
| `ybmt` | Higgs on a bottom loop, a further closed top loop | all | `calc.evaluate(s=s, t=t, terms="2Re(ybmt bottom*)", process="q q~ > h g")` |
| `qcd2l`, `qcd2lt`, `qcd2lb` | the six, the three top-Yukawa, the three bottom-Yukawa pieces | all | `calc.evaluate(s=s, t=t, terms="2Re(qcd2l qcd1l*)")` |
| `w`, `z` | light-quark loop coupled to the Higgs through two W, two Z bosons (mixed QCD–EW) | `g g > h g` | `calc.evaluate(s=s, t=t, terms=["2Re(W HEFT*)", "2Re(Z HEFT*)", "\|EW\|^2"])` |
| `ew_heft_born` | `2Re(EW₂ HEFT₀*)` of `g g → H` (light quarks, W and Z) | `g g > h` | `ew_ref.ggh("ew_heft_born")` |
| `ew_heft_virtual` | `2Re(EW₃ HEFT₀* + EW₂ HEFT₁*)` of `g g → H` (one more gluon) | `g g > h` | `ew_ref.ggh("ew_heft_virtual")` |

`g g → H` also has `heft_born` and `heft_virtual` (HEFT at tree level and one loop). The form
factors themselves: `calc.qcd_form_factors("ytqcd", s=s, t=t, eps_order=-2)` (`remainder=True`
for the finite remainder), `calc.qcd_pole_check("ytqcd", s=s, t=t)` (the poles against Catani's
prediction), `pp_hj.laurent(calc, "ytqcd", s=s, t=t)` (both), `calc.form_factors("w", s=s, t=t)`.
