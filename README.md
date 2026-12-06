# pp_hj

Squared matrix elements of Higgs plus jet production for Monte Carlo use: `g g > H g`,
`q q~ > H g`, `q g > H q` (and their crossings) and `g g > H`. pp_hj is a Rust crate
with a command-line tool and a Python module. It re-implements two MadGraph plugins
without Mathematica, MadGraph or Fortran:

- `higgsew`: the Higgs effective field theory (HEFT), the one-loop amplitude with the exact top
  mass, and the two-loop mixed quantum chromodynamics (QCD) and electroweak amplitudes
  (light quarks, W and Z);
- `linlo_pp_hj`: the one- and two-loop QCD amplitudes with exact top and bottom masses.

Every square and interference is available, summed over helicities or per helicity, to
a chosen relative precision (default `1e-5`), with an error estimate at every point. The
one exception is the interference of the W and Z amplitudes with the two-loop QCD
pieces, which neither plugin had. Evaluate W or Z terms and two-loop QCD terms in
separate calls.

**Try it in your browser:** <https://valentinhirschi.github.io/pp_hj/> runs the example notebook
there, as a notebook you can edit, with nothing to install ([In the browser](#in-the-browser)).

| two-loop amplitudes | speed-up over the old Mathematica code (per point, one core) |
|---|---|
| `ytqcd + ytmt` (QCD, top loop) | ×540 between the grid nodes; ×43–830 over the point classes |
| `ybqcd + ybmb` (QCD, bottom loop) | ×520 between the grid nodes; ×160–740 over the point classes |
| `ytmb + ybmt` (QCD, both quark masses) | ×2,400 between the grid nodes; ×2,000–3,700 over the point classes |
| `w`, `z` (mixed QCD-electroweak) | ×280 and ×250 over the 300 benchmark points; ×130–440 by region |

Ratios of the medians over the points of a class. The classes are the grid nodes, points next to them, between them, at
the collinear edges, at the top threshold, below the grid and at another top mass. Beyond the grid (30–60 TeV)
the old code did not finish in 4 h. [docs/benchmark.pdf](docs/benchmark.pdf) has the distributions of time,
memory and stability.

## Named amplitudes

| name | what it is | processes |
|---|---|---|
| `heft` | the Higgs effective field theory (infinite top mass) | all H + jet |
| `top`, `bottom` | one loop, the Higgs on a top or a bottom loop | all H + jet |
| `ytqcd`, `ybqcd` | two loops, the Higgs on a top or a bottom loop, QCD corrections | all H + jet |
| `ytmt`, `ytmb`, `ybmt`, `ybmb` | two loops, the Higgs on a top (`yt`) or a bottom (`yb`) loop, plus a closed top (`mt`) or bottom (`mb`) loop | all H + jet |
| `w`, `z` (`ew = w + z`) | two loops, mixed QCD-electroweak: a light-quark loop coupled to the Higgs through two W or two Z bosons | `g g > H g` |
| `heft_born`, `heft_virtual`, `ew_heft_born`, `ew_heft_virtual` | the squared HEFT and electroweak pieces of `g g > H`, from `calc.ggh(...)` (the electroweak ones with `Parameters.electroweak_reference()`) | `g g > H` |

For H + jet, terms combine the amplitudes, for example `|top|^2`, `2Re(ytqcd top*)`,
`2Re(EW HEFT*)` or `2Re(qcd2l qcd1l*)`, where `qcd1l = top + bottom` and `qcd2l` is the sum of the six
two-loop QCD pieces. The plugins' coupling orders, such as `GGGHQCD^2==2`, are also
accepted. `pp_hj terms` lists the standard terms, and `pp_hj.amplitudes()` lists the named
amplitudes with their Feynman graphs. By default the QCD pieces give the plugin's output
(`orders:0,0`). The orders of their Laurent series in `eps` (`d = 4 - 2 eps`) and the
Catani-subtracted finite remainder are also available.

## Install

You need a Rust toolchain (1.96 or later), a C compiler, `make`, `m4`, Python 3.10 or later
and [`just`](https://github.com/casey/just#installation). The first build takes about ten
minutes.

```sh
git clone https://github.com/ValentinHirschi/pp_hj && cd pp_hj
just dev-install            # pp_hj, pp_hj_cache and the Python module, in .venv
source .venv/bin/activate   # fish: source .venv/bin/activate.fish
just grids                  # the grid, once (or: pp_hj grids fetch)
```

`just dev-install` builds the command-line tools and the Python module into the active
virtual environment, else into a new `.venv`, and puts the tools on that environment's
`PATH`; running it again updates them. `just --list` shows the other tasks (`just test`,
`just examples`); [Installation](DOCUMENTATION.md#installation) has the steps without `just`.

**Symbolica licence.** pp_hj uses [Symbolica](https://symbolica.io), which has its own
licence terms. A licence is free for one core. For several cores or parallel jobs, request
a trial licence on the same website. Set the key before pp_hj starts:

```sh
export SYMBOLICA_LICENSE=<your licence key>
```

Without a key, pp_hj runs on one thread, in one process at a time. `pp_hj licence` shows
the state.

## The grid

pp_hj ships small banks of master integrals; the official pre-filled grid gives every point
a near node, so that transports are short everywhere. From the 44 shipped grid nodes alone,
two-loop QCD points elsewhere are transported from far away (minutes per point). A native wheel
installed elsewhere does not carry those nodes and needs the grid for every two-loop QCD piece;
the [browser wheel](#in-the-browser) carries them and cannot install the grid. Install it once
(1.64 GB download, 3.9 GB on disk):

```sh
pp_hj grids fetch      # (or just grids) into $PP_HJ_CACHE_DIR, else ~/.local/share/pp_hj/grids
pp_hj grids status     # what is installed where; in Python: pp_hj.grids.fetch(), pp_hj.grids.status()
```

**Growing and sharing it.** Off by default: with `Calculator(grow_grid=True)` (or
`pp_hj eval --grow-grid`) a run keeps its useful transports in the grid's grown layer,
`<grid>/grown/`, so that later points and runs start nearer. `pp_hj grids pack --output
my-grid.tar.zst` (Python: `pp_hj.grids.pack(...)`) packs the grown grid at any point into a
shareable archive, which others install with `pp_hj grids install my-grid.tar.zst`
([how the grid fills during runs](DOCUMENTATION.md#how-the-grid-fills-during-runs)).

The same archive downloaded by hand
([`pp_hj-grids-v1.tar.zst`](https://github.com/ValentinHirschi/pp_hj/releases/tag/grids-v1)),
or a grid a colleague shared, installs with `pp_hj grids install FILE`
([The grid](DOCUMENTATION.md#the-grid)).

## In the browser

**The page is online** at <https://valentinhirschi.github.io/pp_hj/>: the self-contained,
editable page of the latest `browser-*` [release](https://github.com/ValentinHirschi/pp_hj/releases),
whose assets are that page and the wheel.

pp_hj also builds for WebAssembly: a wheel for [Pyodide](https://pyodide.org) (Python in the
browser), and the example notebook as a static [marimo](https://marimo.io) page that computes
in the visitor's browser, without a server and without an installation. The page is an editable
notebook, in the light or dark theme of the visitor's system. You need `uv`, `rustup`,
`git`, GNU `make`, a C compiler with `ar`, `python3`, `curl`, `tar`, `sha256sum`, Node 24 or later
and network access. The recipes install the rest, once: a Rust toolchain through `rustup` (where
`rustup` keeps its toolchains), and everything else into `.wasm-tools`. A first build from a
fresh clone took about 7 GB of disk, 1.7 GB of it Pyodide's cross-build environment.
`just wasm-notebook --offline` and `just wasm-notebook-test` start a headless Chromium that
Playwright downloads; where it does not start for want of system libraries,
`PLAYWRIGHT_BROWSERS_PATH` can name browsers that do.

```sh
just wasm-wheel             # the Pyodide wheel in dist/ (29.7 MB); 5 to 11 minutes on our host
just wasm-test              # the wheel under Node, against the native values; 12 to 15 minutes
just wasm-notebook          # example/notebook.py as a static, editable page in dist/notebook (53 MB)
just wasm-notebook-serve    # serves the page on http://127.0.0.1:8000/
just wasm-notebook-test     # opens the page in headless Chromium, checks its cells and its numbers
```

**What the browser build is.** The same code on one thread, with the data inside the wheel: the
electroweak bank and the 44 shipped nodes of the QCD grid. It reproduces the native build
without a grid, bit for bit or within the error estimates. It asks for no Symbolica licence key
(Symbolica's licence terms apply to it all the same: see Publishing below).
It has no grid (`pp_hj.grids.fetch`, `install` and `pack` and `Calculator(grow_grid=True)` raise
`UnsupportedError`; two-loop QCD points off the 44 nodes are transported from far away), no
`pp_hj grids` and no other command line. Its page draws the Feynman graphs of the named
amplitudes with HEPKit, which is not in the wheel: the page loads it last, as a package of its
own (`symbolica` for Pyodide), and shows its table without graphs if that fails.

**An editable notebook.** The page is marimo's editor with the notebook's cells run, all but
the two long ones: a visitor changes a cell and runs it (Ctrl-Enter; ⌘ instead of Ctrl on a
Mac), adds cells, runs everything that is out of date (▶ at the bottom right), stops an
evaluation (■ above it), or
reads the page without code (app view, Ctrl-.). An edit runs the cells that depend on it, as in
every marimo notebook; a long cell is among them only once its button was pressed, so no edit
sets off a compilation by itself. Edits are not kept between visits: marimo 0.26 writes a copy
into the browser at a save (Ctrl-S) but opens the published notebook at every visit and after
every reload, so an old edit never hides a new version of the page. Export a changed notebook
to keep it (the menu at the top right). The page follows the theme of the visitor's system,
light or dark, and marimo's settings change it for a visit; pp_hj's tables, badges, Feynman
graphs and charts read in both. `just wasm-notebook --mode run` exports the page marimo calls
an app instead: the results with their code, nothing to edit and no interrupt.

**The interrupt on a static host.** ■ stops an evaluation within seconds (1.8 to 2.5 s after
the click in headless Chromium, 3.3 and 3.7 s in Playwright's Firefox; a one-time set-up that
has begun, such as the compilation at a first click, finishes first), on a page that is
cross-origin isolated: one whose host sends
`Cross-Origin-Opener-Policy: same-origin` and `Cross-Origin-Embedder-Policy: require-corp`. A
static host such as GitHub Pages cannot send them, so the page carries a service worker of its
own for that (`pp_hj-isolation.js`, 51 lines): it adds the two headers to what the page's own
host delivers and does nothing else. It keeps no copy of anything and leaves requests to other
hosts alone. At the first visit the page registers it and loads itself once more, 0.4 to 1.5 s
after it began; later visits are isolated at once, and a changed worker takes over by
itself. Where the host sends the headers (`just wasm-notebook-serve` does) the page registers
nothing. Where a browser allows no service worker (some private windows, a policy) the page
works as it is, a started cell runs to its end, and the note under the title says so.

**What a visitor waits for.** A first visit downloads about 99 to 109 MB, the wheel 29.7 MB and
HEPKit 43 MB of them. With the page served from the same machine, in headless Chromium 149 on
our loaded host, it was ready 21 to 28 s after opening, the last 4 to 5 s of that for HEPKit and
the graphs (the second load of a first visit on a static host is within that). Opening it
computes nothing long and compiles nothing: the two long cells wait for a button. The first click of each kind builds something once in the visitor's browser, and the
progress bar says what, that it is once, and what it took when we measured it; the page cannot
update while it is built:

- "Evaluate at the two nodes" compiles the two-loop coefficient functions of `g g → H g` at
  its first click, 30 to 50 s, and then evaluates, which is all a later click does: 7 to 11 s.
  A quark channel compiles its own in about a second;
- "Scan W and Z" builds the electroweak engine and compiles its projection at its first click,
  11 to 18 s, and then evaluates its 26 terms with a live bar, 20 to 33 s.

The editable page took as long for its clicks as the run-mode page of the same build, and up
to 7 s longer to be ready (that one after 20 s): the editor starts a second Python, which
saves the notebook, and a first visit on a static host loads the page twice.

The page is a notebook, and a visitor can change the points of the node cell to points that
are not nodes: their master integrals are then transported from the nodes. The first such run
builds the two-loop transport kernel, 60 to 90 s: the kernel belongs to the page, not to the
calculator that the cell makes at every run, so a later run with other points costs its
transports and its evaluation only (11 to 15 s for the cell's two points in our runs, 76 s
before the kernel was shared). The page keeps the kernel with its compiled evaluators, and a
later visit in the same browser reads it in a tenth of a second instead of building it: its
first run off the nodes took 14 to 16 s, where it took 77 s when every visit built the kernel
([Off the nodes](DOCUMENTATION.md#off-the-nodes-one-kernel-for-the-page)).

**What a later visit repeats.** Not the compilations: the page keeps what it compiled in the
browser's storage for its site (IndexedDB, 32 MB after both buttons, 39 MB with the transport
kernels of a visit that left the nodes; clearing the site's data removes it), and a later visit
in the same browser, a reload included, reads it. The first
click on "Evaluate at the two nodes" then took 11 to 13 s, half a second of it reading, and
"Scan W and Z" 22 to 24 s, 1 to 2 s of it building the engine. Nothing compiled is in the wheel
or in the page: each browser compiles once for itself. Files that no visit used for 30 days are
removed at the next one. Where the browser refuses the page's own database, or a write, the
page says so and compiles at every visit; a browser without IndexedDB cannot open the page at
all, since marimo keeps a database of its own there
([Keeping the compiled evaluators](DOCUMENTATION.md#keeping-the-compiled-evaluators)).

Memory: the WebAssembly memory of the page is 0.5 GiB after opening and 1.4 GiB once the
coefficient functions of `g g → H g` are compiled, for as long as the page is open; the browser
tab as a whole took 1.3 GiB after opening and 2.4 to 2.6 GiB at most in Chromium. A visit that
reads them instead stays at 0.6 to 0.7 GiB of WebAssembly memory, and its tab took 2.0 to
2.2 GiB at most. The editor's second Python costs the tab 0.1 to 0.4 GiB of that: a run-mode
page took 1.2 GiB after opening, 2.1 to 2.5 GiB at most and 1.7 to 2.1 GiB at a visit that
reads. `just wasm-notebook --no-graphs` exports the page without HEPKit: 55 MB to download,
ready after 15 to 19 s, 0.3 and 1.3 GiB of WebAssembly memory (0.4 to 0.5 GiB at a visit that
reads), and 0.9 and 2.1 GiB for the tab (1.4 to 1.5 GiB at most at a visit that reads). The
notes under the page's two buttons quote the memory of the page they stand on, for the visit
it is.
Playwright's Firefox build passed the same test about five times slower and with far more
memory for the tab: 3.7 to 4.0 GiB after opening in three runs, against 1.7 to 1.9 GiB
without the graphs;
Playwright's WebKit build could not load the module. Safari and the release builds of Firefox
and Chrome were not tested.

**Publishing.** `dist/notebook` is a static folder that a web server serves as it is, at the
root of a site or under a sub-path, over HTTP or HTTPS, without special headers (a page opened
from the disk does not run). `just wasm-notebook --offline` makes it self-contained (122 MB,
HEPKit's wheels 43 MB of them); otherwise the page loads at every visit its Python runtime from
a CDN, four packages at the versions that marimo's lock file for its release names, and HEPKit
from PyPI at the release the export names (`GRAPHS` in `scripts/wasm/export_notebook.py`), so a
page that is meant to last is better self-contained. The self-contained page needs its `.wasm`
files served as `application/wasm` and its `.mjs` files as JavaScript: Python's `http.server`,
Caddy and npm's `http-server` do so as they come, while nginx as it comes has no type for
`.mjs` and the page never starts (`types { application/javascript mjs; }` cures it). Its largest
file, the wheel, is 29.7 MB: a host that limits a file to 25 MiB refuses it. A visitor's browser
keeps about 32 MB of compiled functions (39 MB with the transport kernels of a visit that left
the nodes) for the page's origin (scheme, host and port; over HTTP
as over HTTPS): serve the page from one origin, since `http://` and `https://` of one host keep
apart.
The interrupt button needs a secure address (HTTPS, or localhost) and, on a host that does not
send the two headers, the page's service worker: `pp_hj-isolation.js` beside `index.html`,
served as JavaScript. Give the page a directory (or a site) of its own: its service worker
adds the two headers to everything below that directory. This repository publishes its page with
`.github/workflows/pages.yml`: when a `browser-*` release is published, or by hand, it deploys
the page archive of that release to GitHub Pages, building nothing.

The wheel and the page hold Symbolica, compiled and unchanged, under Symbolica's own licence,
not pp_hj's (<https://symbolica.io/license/>). The recipes put its licence file into the wheel
and into the page (`licenses/symbolica/License.md`), and the page names it under its title.
HEPKit holds a second copy of Symbolica, under the same licence, and a page that loads it says
so under its table of amplitudes; a self-contained page holds HEPKit's wheels and the licence
files they carry (`licenses/hepkit/`). The browser build asks for no licence key.
[The browser build](DOCUMENTATION.md#the-browser-build-webassembly) has the cargo features, the
toolchain, the steps without `just`, the measurements, the tests and the known limits.

## Quick start

```python
import pp_hj

calc = pp_hj.Calculator(qcd=pp_hj.QcdOptions(nf=4), progress=True)  # live progress; Ctrl-C stops cleanly
s, t = [998001.0], [-282783.94857142857]          # GeV^2, t = (p1 - p4)^2: a node of the QCD grid
print(calc.evaluate(s=s, t=t, terms=["|top|^2", "2Re(qcd2l qcd1l*)"]))           # g g > H g
print(calc.evaluate(s=s, t=t, terms="2Re(ytqcd top*)", process="q g > h q"))
print(calc.evaluate(s=s, t=t, terms=["2Re(W HEFT*)", "|EW|^2"], detailed=True))  # with errors
```

The command line does the same:

```sh
pp_hj check                                    # MadGraph's standalone check point
echo '{"s": [998001.0], "t": [-282783.94857142857]}' > points.json
pp_hj --nf 4 eval points.json --term "2Re(ytqcd top*)" --output values.json   # JSON or CSV
pp_hj help
```

From Rust, `cargo run --release -p pp_hj --example quickstart` runs a short example. The
[Rust quick start](DOCUMENTATION.md#rust) covers the crate's API.

## Examples

[`example/`](example/README.md) steers every two-loop matrix element from Python. It
holds a script and a [marimo](https://marimo.io) notebook, both with a live progress
monitor and a clean Ctrl-C. In the virtual environment above:

```sh
just examples                       # marimo and altair, then the script on the grid nodes: seconds
python example/steer.py             # the tour: off-grid points and a scan (needs the grid)
just notebook                       # the notebook in marimo: tables, Feynman graphs, plots, controls
pip install "symbolica[notebook-display]"   # optional: the notebook draws the Feynman graphs
```

`just wasm-notebook` exports the same notebook as an editable page that runs
[in the browser](#in-the-browser).

## Tests

```sh
just test          # the Rust and Python suites, with SYMBOLICA_LICENSE set
```

## Documentation

[DOCUMENTATION.md](DOCUMENTATION.md) has everything else:

- the [Symbolica licence](DOCUMENTATION.md#the-symbolica-licence) without a key;
- [installation](DOCUMENTATION.md#installation) details and [the grid](DOCUMENTATION.md#the-grid):
  installing, growing and sharing it;
- the [Rust, Python and command-line](DOCUMENTATION.md#quick-start) interfaces;
- [QCD with exact top and bottom masses](DOCUMENTATION.md#qcd-with-exact-top-and-bottom-masses):
  subprocesses, output modes, schemes and scales, and the QCD grid;
- [quantities](DOCUMENTATION.md#quantities-and-the-old-coupling-orders),
  [conventions](DOCUMENTATION.md#conventions) and
  [parameters](DOCUMENTATION.md#parameters-and-mass-ratios);
- [precision and error estimates](DOCUMENTATION.md#precision-target-and-error-estimates),
  [threads](DOCUMENTATION.md#threads) and
  [caches](DOCUMENTATION.md#caches-point-banks-and-the-compiled-projection);
- [the browser build](DOCUMENTATION.md#the-browser-build-webassembly): the WebAssembly wheel
  and the notebook page;
- [performance and validation](DOCUMENTATION.md#performance-and-validation) against the old
  code, and [dependencies](DOCUMENTATION.md#dependencies).

`cargo doc -p pp_hj --no-deps` documents the Rust API. The type stubs in
`crates/pp_hj_py/python/pp_hj/_pp_hj.pyi` document the Python API.

## Licence and citation

pp_hj and its data are released under the [BSD Zero Clause License](LICENSE) (0BSD). This
covers the point banks, the QCD data and the grid. As a courtesy, please cite
arXiv:2010.09451 (the mixed QCD-electroweak amplitudes of `higgsew`) and arXiv:2206.10490
(the QCD amplitudes with exact quark masses of `linlo_pp_hj`), and the boundary data of the
QCD grid, [doi:10.14428/DVN/046TAO](https://doi.org/10.14428/DVN/046TAO). The full
list is in [DOCUMENTATION.md](DOCUMENTATION.md#licence-acknowledgements-and-citation).
