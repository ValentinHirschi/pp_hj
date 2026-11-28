# pp_hj (Python)

Python interface of the Rust crate `pp_hj`: squared matrix elements of `g g > H g` and
`g g > H` (HEFT, finite-top one loop, two-loop mixed QCD-electroweak), per helicity or
helicity-summed, to a requested precision, with numpy arrays in and out.

Build and install from a checkout of the repository:

```sh
cd crates/pp_hj_py
maturin build --release        # wheel in ../../target/wheels or $CARGO_TARGET_DIR/wheels
pip install <the wheel printed by maturin>
```

The electroweak engine uses Symbolica: without `SYMBOLICA_LICENSE` it runs on one
thread. The repository's README.md documents the licence, the conventions, the
precision target, threads and the point bank.
