# Shipped subset of the QCD point banks

Schema-v2 point banks (`docs/cache-format.md`, section 14) of the one- and two-loop QCD
master integrals, cut from the full banks of the boundary grid of the `linlo_pp_hj`
plugin by `pp_hj_cache qcd subset`. They hold the 44 grid points

| region | sqrt(s) [GeV] | angle index m, z = (7 + 66 m)/1400 |
|---|---|---|
| around the validation point (sqrt(s) = 1000 GeV, z = 0.3004) | 996, 999, 1002, 1005 | 5, 6, 7, 8 |
| the corner of the grid | 129, 132 | 20, 21 |
| a high-energy line | 3009, 3012 | 10, 11 |
| the end of the grid | 30069, 30099 | 0, 1 |
| both sides of the two-loop loci `z = (3 -+ sqrt 3)/6` and `z = 1/2` (`t = u`) | 2001, 2004 | 4, 5, 10, 11, 16, 17 |
| both sides of the threshold `s = 4 MT^2` (346.1 GeV) | 345, 348 | 6, 7 |

for each system and loop mass:

| file | system | mass | pp4 = mH^2/m^2 |
|---|---|---|---|
| `qcd-1l-top.pphj` | `qcd-1l` (14 masters) | top, `MT^2 = 359375/12` | 12/23 |
| `qcd-1l-bottom.pphj` | `qcd-1l` | bottom, `MB = 21/5` | 390625/441 |
| `qcd-2l-top.pphj` | `qcd-2l` (447 masters) | top | 12/23 |
| `qcd-2l-bottom.pphj` | `qcd-2l` | bottom | 390625/441 |

They are test data (`crates/pp_hj/tests/qcd_systems.rs`, `qcd_provider.rs`) and seeds:
without the full grid the two-loop provider transports every other point from these
records (slowly, from far away). A build with the cargo feature `embedded-qcd-bank` compiles
the four files into the library and needs neither this directory nor a grid for them; the
WebAssembly wheel (`just wasm-wheel`), which cannot install the grid, is built so. A native
wheel is not: installed elsewhere it finds these records only in the grid. The full banks
(41,800 records per system and mass, 3.5 GB in all) are part of the official grid
`pp_hj-grids-v1.tar.zst` (release `grids-v1`), with their sizes and SHA-256 in its `qcd/QCD_MANIFEST.json`:

```sh
pp_hj grids fetch            # downloads, checks and installs the grid (its QCD banks in qcd/)
```

`pp_hj::masters::banks::default_bank_dirs` searches the grid's `qcd/` first
(`$PP_HJ_CACHE_DIR/qcd/`, else `~/.local/share/pp_hj/grids/qcd/`), then here (in the source tree
the crate was built from, if it is still there; never in the WebAssembly build), then the copy
inside the library of a build with `embedded-qcd-bank`. The reference values of the browser
tests (`crates/pp_hj_py/tests/wasm/reference.json`) are computed from these files: regenerate
them when the files change. These files are not version-1 banks: the electroweak loaders read
only the `*.pphj` files of this directory's parent and skip version-2 files with a note.

Each record stores its cell, the signs of the factors of its system's singular set
(`data/qcd/systems/*-singular.json`). Provenance and accuracy are those of the full banks
(`pp_hj::masters::banks`): values rounded 24 bits below an error of `rho` times each
master's largest `eps` coefficient, with `rho` from the plugin solver's own error
estimates.

Licence: these banks, like the full banks of the official grid, the rest of pp_hj's
QCD data and its code, are released under the BSD Zero Clause License (0BSD, `LICENSE` at
the repository root). They are derived from the boundary conditions of the MadGraph plugin
`linlo_pp_hj`; as a courtesy, please cite those, "LINLO_pp_hj_boundary_conditions"
(V. Hirschi, v1.0, 2022, UCLouvain Dataverse, doi:10.14428/DVN/046TAO), and R. Bonciani et
al., arXiv:2206.10490.
