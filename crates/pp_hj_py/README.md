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

The electroweak engine and the QCD transports use Symbolica: without
`SYMBOLICA_LICENSE` they run on one thread. The two-loop QCD pieces need the QCD point
banks (`pp_hj_cache qcd fetch` installs the full grid into `$PP_HJ_CACHE_DIR/qcd`). The
repository's README.md documents the licences (the code is 0BSD; the QCD data embedded
in the module and the QCD point banks are CC BY-SA 4.0, see `LICENSE-DATA`, derived from
doi:10.14428/DVN/046TAO; cite arXiv:2206.10490), the conventions, the precision target,
threads, the point banks and the QCD grid.
