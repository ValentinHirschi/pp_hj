# pp_hj examples

Two ways to steer pp_hj from Python, both with a live progress monitor and a clean Ctrl-C:

| file | what it is |
|---|---|
| [`steer.py`](steer.py) | a standalone script: every two-loop matrix element, the output modes, error estimates, per helicity, a scan |
| [`notebook.py`](notebook.py) | a [marimo](https://marimo.io) notebook: the same API, results as tables, the named amplitudes with their Feynman graphs, scans, interactive controls; it also exports as a page that runs [in the browser](#the-notebook-in-the-browser) |
| `_display.py` | the notebook's figures (its hidden cells import it) |

## Install

In a checkout of the repository (the prerequisites, `just` among them, are in the
[README](../README.md#install)):

```sh
just dev-install && source .venv/bin/activate    # pp_hj and its tools: about ten minutes the first time
just examples                                    # marimo and altair (example/requirements.txt), then steer.py --smoke
pip install "symbolica[notebook-display]"        # optional: the Feynman graphs (HEPKit) and formulas
export SYMBOLICA_LICENSE=<your licence key>      # see the README, "Symbolica licence"
```

Without `symbolica` the notebook shows the same tables without graphs; its `notebook-display`
extra (typst) draws the graphs' labels as outlines (without it they are MathML in a font of your
system). Without a licence
everything runs on one thread; the monitor and Ctrl-C still work between points and transports
([The Symbolica licence](../DOCUMENTATION.md#the-symbolica-licence)).

## The grid

The two-loop QCD pieces read their master integrals from the grid. A source checkout ships 44
nodes per system and mass, and both examples evaluate two of them at once; other points are
transported from the nearest node, which from the shipped nodes alone takes minutes. The official
grid gives every point a near node. Install it once (1.64 GB download, 3.9 GB on disk):

```sh
pp_hj grids fetch            # (or just grids) into $PP_HJ_CACHE_DIR, else ~/.local/share/pp_hj/grids
```

or from Python (in the notebook: a cell, then restart the kernel):

```python
import pp_hj
pp_hj.grids.fetch()          # with a progress display; Ctrl-C stops it, the next call resumes
pp_hj.grids.status()         # what is installed where
```

Without it the off-grid parts are skipped with a note; the electroweak point bank is embedded in
the module. `Calculator(grow_grid=True)` keeps the useful transports of a run in the grid's grown
layer (`<grid>/grown/`) and `pp_hj.grids.pack("my-grid.tar.zst")` packs the grown grid to share it
([The grid](../DOCUMENTATION.md#the-grid)). The archive can also be downloaded by hand, or a grid
shared by a colleague installed: see [the end of this page](#installing-the-grid-by-hand-or-from-a-colleague).

## Run

```sh
python example/steer.py              # the tour: about half a minute with the grid on 8 threads
python example/steer.py --smoke      # the grid nodes only: seconds (what `just examples` runs)
just notebook                        # the notebook in marimo (interruptible with its ■ button)
python -m marimo run example/notebook.py    # the notebook as an app (code hidden; no interrupt button)
```

`just notebook` installs marimo and altair into pp_hj's environment if they are missing, then runs
`python -m marimo edit example/notebook.py` with that environment's Python. Start marimo by hand
the same way, as `python -m marimo`: a `marimo` installed elsewhere (pipx, uv, Homebrew) runs the
notebook in its own environment, where `pp_hj` and `altair` are missing.

Some things are built once, by the first call that needs them. The first two-loop evaluation
of a subprocess compiles its coefficient functions (22 to 32 s for `g g > H g`, once on a
machine: later processes read them from the evaluator cache in less than a second), the first
electroweak evaluation builds the engine and compiles its projection (7 to 9 s, once on a
machine), and the first point of a process that is not a grid node builds the transport kernel
(42 to 54 s at two loops on one thread, 11 to 17 s with `threads=8` as in
the examples; once on a machine: later processes read it from the evaluator cache in about a
tenth of a second, and a calculator made later, as a notebook cell makes one at every run, uses
the same kernel). The progress display says what is being built, that it is built once, and what it
took: a terminal writes that sentence on a line of its own and counts the seconds below it. The
result of such a call says what part of its seconds was this one-time set-up, and
`pp_hj.progress.setup_log()` lists what the process has built
([What the first calls build](../DOCUMENTATION.md#python)).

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

## The notebook in the browser

The same notebook exports as a static page that computes in the visitor's browser, on pp_hj's
WebAssembly build (its prerequisites are in the [README](../README.md#in-the-browser)). The
page is an editable notebook, marimo's editor, in the light or dark theme of the visitor's
system:

```sh
just wasm-wheel              # the Pyodide wheel, once: 5 to 11 minutes on our host
just wasm-notebook           # the page, in dist/notebook (--mode run: nothing to edit)
just wasm-notebook-serve     # http://127.0.0.1:8000/ (a page opened from the disk does not run)
```

The page is the notebook above without what the browser build cannot do. That build has one
thread and no grid: the scan between the nodes is left out, and `pp_hj.grids.status()` says so in
one sentence.
The Feynman graphs of the named amplitudes come last: HEPKit is not in pp_hj's wheel, so the page
loads it when everything else is there (the `symbolica` package for Pyodide, 43 MB from PyPI,
4 to 5 s in Chromium) and then draws them; if that fails the table stays without graphs and says
why, and `just wasm-notebook --no-graphs` exports a page that does not try. The two long cells,
the grid nodes and the W and Z scan, wait for a button with its cost under it, so that opening
the page computes nothing long and compiles nothing. The first click on each builds something
once in the visitor's browser: the two-loop coefficient functions of the chosen subprocess (30 to
50 s for `g g → H g`, about a second for a quark channel), the electroweak engine with its
projection (11 to 18 s). While it is built the progress bar says what it is, that it is built
once in this browser, what it took when we measured it in Chromium, and that the page cannot
update until it is done; then it says that the one-time set-up is done, and the table of the
result says what part of its seconds it was. A later click takes 7 to 11 s for the nodes (the
button runs its cells when a control has changed) and 20 to 33 s for the scan. The page keeps
what it compiled in the browser's storage for its site (IndexedDB, 32 MB; 39 MB with the
transport kernel that a point off the nodes builds, which a later visit reads too), and a later visit in
the same browser reads it in about half a second, and builds the engine in 1 to 2 s, instead of
compiling; the notice under the title and the notes under the buttons say which of the two this
visit does, and say so too when a browser does not keep it. The notes under the buttons also
say what memory a click takes on the page they stand on, with HEPKit loaded or without.

A visitor edits the page as the notebook is edited here: change a cell and run it, add cells,
stop an evaluation with ■. An edit runs the cells that depend on it, and a long cell among
them only once its button was pressed. Edits are not kept between visits (marimo 0.26 opens
the published notebook every time, also after a save): export a changed notebook from the
menu at the top right to keep it. ■ needs a cross-origin isolated page, which the page makes
of itself with a small service worker where its host does not send the headers for it; where
a browser allows none, a started cell runs to its end and the notice under the title says so.
What `_display.py` and pp_hj draw follows marimo's theme, here and in `just notebook`: the
tables and the Feynman graphs through their style rules, and each chart is drawn for a light
ground and for a dark one, of which the page shows one.
[The notebook page](../DOCUMENTATION.md#the-notebook-page) has the modes, the service
worker, the self-contained export, publishing, the browsers that were tested and the limits.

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

## Installing the grid by hand or from a colleague

Download the official archive yourself, check it, and let pp_hj install it with the same checks
as `pp_hj grids fetch`:

```sh
curl -fL -C - -O https://github.com/ValentinHirschi/pp_hj/releases/download/grids-v1/pp_hj-grids-v1.tar.zst
sha256sum pp_hj-grids-v1.tar.zst   # bf0c5ee8ac782e5cb9b3f592c536d4aa0f0533b8ae28b6dc1f1fffd0039a35af
pp_hj grids install pp_hj-grids-v1.tar.zst
```

A grid a colleague packed (`pp_hj grids pack`) installs the same way, with the SHA-256 they give:
`pp_hj grids install their-grid.tar.zst --sha256 <hex>` (or `pp_hj.grids.install(path, sha256)`).

