# pp_hj examples

Two ways to steer pp_hj from Python, both with a live progress monitor and a clean Ctrl-C:

| file | what it is |
|---|---|
| [`steer.py`](steer.py) | a standalone script: every two-loop matrix element, the output modes, error estimates, per helicity, a scan |
| [`notebook.py`](notebook.py) | a [marimo](https://marimo.io) notebook: the same API, results as tables, the named amplitudes with their Feynman graphs, scans with error bands, interactive controls |
| `_display.py` | the notebook's figures (its hidden cells import it) |

## Install

In a checkout of the repository (a Rust toolchain is needed, see the main README):

```sh
python3 -m venv .venv && source .venv/bin/activate
pip install maturin marimo altair
(cd crates/pp_hj_py && maturin develop --release)     # about ten minutes the first time
pip install symbolica                                  # optional: the graphs and formulas (HEPKit)
export SYMBOLICA_LICENSE=<your licence key>            # see "The Symbolica licence"
```

Without `symbolica` the notebook shows the same tables without the Feynman graphs and with plain
formulas. Without a licence everything runs on one thread: Ctrl-C and the monitor still work,
between points and transports.

## The QCD grid

The two-loop QCD pieces read their master integrals from the boundary grid of `linlo_pp_hj`.
A source checkout ships 44 nodes per system and mass; both examples evaluate two of them at
once. Points between the nodes need the full grid (3.5 GB):

```sh
export PP_HJ_CACHE_DIR=/a/directory/with/4GB/free
pp_hj_cache qcd fetch          # cargo build --release -p pp_hj --bins builds pp_hj_cache
```

Without it the off-grid parts are skipped with a note. The electroweak point bank is
embedded in the module; nothing to fetch.

## Run

```sh
python example/steer.py              # the tour: about half a minute with the full grid on 8 threads
python example/steer.py --smoke      # grid nodes only: seconds (a quick check)
marimo edit example/notebook.py      # the notebook, editable
marimo run example/notebook.py       # the notebook as an app (code hidden)
```

The first two-loop call of a process also loads (or, the first time on a machine, compiles)
the coefficients of the amplitudes and builds the transport kernels: up to a minute or two
once.

**Progress and interruption.** `Calculator(progress=True)` gives every call a live display: one
line on a terminal with the stage, the transports and Taylor charts, the points and an
estimate of the time left; a progress bar in marimo; an updated line in Jupyter.
`progress=` of a single call overrides it, and any callable receives the state ten times a
second (`pp_hj.progress`). Ctrl-C, or marimo's interrupt button, stops the calculation within
about a second (one Taylor chart of a transport, one electroweak point): `KeyboardInterrupt`
is raised, what finished stays cached, and the calculator is ready for the next call, which
returns exactly what an uninterrupted call returns.

## What the notebook shows

1. **Inputs**: the masses, couplings and QCD options of the calculator (`calc.inputs()`).
2. **The named amplitudes**: every piece with its graph (HEPKit, coloured by the quark the Higgs
   couples to), loops, couplings, `eps` orders, subprocesses and one call (`pp_hj.amplitudes()`).
3. **Two grid nodes**: the selected two-loop pieces for the selected subprocess, values ±
   error estimates, target met or missed; the output modes (plugin orders, Laurent coefficients,
   finite remainder) from a dropdown.
4. **The Laurent series** of `ytqcd`'s form factors in `eps`, with its poles against Catani's
   prediction (`pp_hj.laurent`); the expansion is built and printed by Symbolica.
5. **A scan between the nodes**: two loops over one loop for each Yukawa coupling against
   `sqrt(s)`, for the three channels, with the error estimates under the precision target.
6. **Mixed QCD–electroweak**: W and Z against the angle, with their errors.
7. **`g g → H`** pieces, and the wall time of the calls.

## Every two-loop matrix element

`calc = pp_hj.Calculator()`; `s`, `t` in GeV² (`t = (p1 − p4)²`, MadGraph order); the
interference of a two-loop piece with the one-loop amplitude of its Yukawa coupling is what
enters an NLO cross section (`|A|^2`, `2Re(A B*)`, `|A+B|^2` all work). QCD pieces: every
subprocess (`process="g g > h g"`, `"u u~ > h g"`, `"d g > h d"`, and their crossings), output
`QcdOptions(output="orders:0,0" | "laurent:k" | "remainder")`.

| piece | what it is | subprocesses | one call |
|---|---|---|---|
| `ytqcd` | Higgs on a top loop, QCD corrections (gluons, light-quark loops) | all | `calc.evaluate(s=s, t=t, terms="2Re(ytqcd top*)")` |
| `ytmt` | Higgs on a top loop, a further closed top loop | all | `calc.evaluate(s=s, t=t, terms="2Re(ytmt top*)", process="d g > h d")` |
| `ytmb` | Higgs on a top loop, a further closed bottom loop | all | `calc.evaluate(s=s, t=t, terms="2Re(ytmb top*)", process="u u~ > h g")` |
| `ybqcd` | Higgs on a bottom loop, QCD corrections | all | `calc.evaluate(s=s, t=t, terms="2Re(ybqcd bottom*)")` |
| `ybmb` | Higgs on a bottom loop, a further closed bottom loop | all | `calc.evaluate(s=s, t=t, terms="2Re(ybmb bottom*)", process="d g > h d")` |
| `ybmt` | Higgs on a bottom loop, a further closed top loop | all | `calc.evaluate(s=s, t=t, terms="2Re(ybmt bottom*)", process="u u~ > h g")` |
| `qcd2l`, `qcd2lt`, `qcd2lb` | the six, the three top-Yukawa, the three bottom-Yukawa pieces | all | `calc.evaluate(s=s, t=t, terms="2Re(qcd2l qcd1l*)")` |
| `w`, `z` | light-quark loop coupled to the Higgs through two W, two Z bosons (mixed QCD–EW) | `g g > h g` | `calc.evaluate(s=s, t=t, terms=["2Re(W HEFT*)", "2Re(Z HEFT*)", "\|EW\|^2"])` |
| `ew_heft_born` | `2Re(EW₂ HEFT₀*)` of `g g → H` (light quarks, W and Z) | `g g > h` | `old.ggh("ew_heft_born")` |
| `ew_heft_virtual` | `2Re(EW₃ HEFT₀* + EW₂ HEFT₁*)` of `g g → H` | `g g > h` | `old.ggh("ew_heft_virtual")` |
| `heft_virtual` | `2Re(HEFT₁ HEFT₀*)` of `g g → H`, one virtual gluon | `g g > h` | `old.ggh("heft_virtual")` |

`old = pp_hj.Calculator(pp_hj.Parameters.electroweak_reference())`: the `g g → H` electroweak
constants hold at the old code's masses (`MH = 125.09 GeV`). The form factors themselves:
`calc.qcd_form_factors("ytqcd", s=s, t=t, eps_order=-2)`, `remainder=True` for the finite
remainder, `calc.qcd_pole_check("ytqcd", s=s, t=t)` for the poles against Catani's
prediction, `calc.form_factors("w", s=s, t=t)` for W and Z.
