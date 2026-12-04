# pp_hj (Python)

Python interface of the Rust crate `pp_hj`: squared matrix elements of `g g > H g` and
`g g > H` (HEFT, finite-top one loop, two-loop mixed QCD-electroweak) and the one- and
two-loop QCD amplitudes with exact top and bottom masses of every `p p > H j`
subprocess, per helicity or helicity-summed, to a requested precision, with numpy arrays
in and out.

Build and install from a checkout of the repository:

```sh
cd crates/pp_hj_py
maturin build --release        # wheel in ../../target/wheels or $CARGO_TARGET_DIR/wheels
pip install <the wheel printed by maturin>
```

The electroweak engine and the QCD transports use Symbolica. In a native wheel they run on
one thread without `SYMBOLICA_LICENSE`, and the two-loop QCD pieces need the QCD point banks
of the grid (`pp_hj.grids.fetch()` or `pp_hj grids fetch` installs it). The browser wheel
(WebAssembly, for Pyodide; `just wasm-wheel` builds it) always runs on one thread and asks
for no key; it carries 44 nodes of the QCD grid and cannot install the grid.

A wheel of pp_hj holds Symbolica, compiled into its module and unchanged, and Symbolica has
its own licence. Runtime rights for Symbolica are not included in or transferred with a
wheel of pp_hj: before installing or running it, each user must qualify under Symbolica's
free-use terms, hold a Symbolica licence or be covered by a written agreement with Ruijl
Research (<https://symbolica.io/license/>). The browser wheel carries the text of that
licence, `licenses/symbolica/License.md` in its `dist-info`, and names both licences in its
metadata;
the repository's DOCUMENTATION.md ("Python wheel") says how a native wheel gets it.

The repository's DOCUMENTATION.md documents pp_hj's own licence (the code, the QCD data
embedded in the module and the QCD point banks are 0BSD; as a courtesy, cite the boundary
conditions of the QCD data, doi:10.14428/DVN/046TAO, and arXiv:2206.10490), the conventions,
the precision target, threads, the point banks, the QCD grid and the browser build.

If you use pp_hj, please cite the works it re-implements:

- the MadGraph plugin `higgsew` (`g g > H g` and `g g > H`: HEFT, the top loop, the mixed
  QCD-electroweak amplitudes and their point banks): M. Becchetti, R. Bonciani,
  V. Del Duca, V. Hirschi, F. Moriello and A. Schweitzer, Phys. Rev. D 103 (2021) 054037,
  arXiv:2010.09451;
- the electroweak `g g > H` constants: M. Bonetti, K. Melnikov and L. Tancredi,
  Phys. Rev. D 97 (2018) 034004, arXiv:1711.11113, and Phys. Rev. D 97 (2018) 056017,
  arXiv:1801.10403;
- the MadGraph plugin `linlo_pp_hj` (the QCD amplitudes with exact top and bottom masses):
  R. Bonciani, V. Del Duca, H. Frellesvig, M. Hidding, V. Hirschi, F. Moriello,
  G. Salvatori, G. Somogyi and F. Tramontano, arXiv:2206.10490, and its boundary
  conditions, V. Hirschi, "LINLO_pp_hj_boundary_conditions", UCLouvain Dataverse (2022),
  doi:10.14428/DVN/046TAO.
