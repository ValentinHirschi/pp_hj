# Shipped subset of the QCD point banks

Schema-v2 point banks (`docs/cache-format.md`, section 14) of the one- and two-loop QCD
master integrals, cut from the full banks of the boundary grid of the `linlo_pp_hj`
plugin by `pp_hj_cache qcd subset`. They hold the 28 grid points

| region | sqrt(s) [GeV] | angle index m, z = (7 + 66 m)/1400 |
|---|---|---|
| around the validation point (sqrt(s) = 1000 GeV, z = 0.3004) | 996, 999, 1002, 1005 | 5, 6, 7, 8 |
| the corner of the grid | 129, 132 | 20, 21 |
| a high-energy line | 3009, 3012 | 10, 11 |
| the end of the grid | 30069, 30099 | 0, 1 |

for each system and loop mass:

| file | system | mass | pp4 = mH^2/m^2 |
|---|---|---|---|
| `qcd-1l-top.pphj` | `qcd-1l` (14 masters) | top, `MT^2 = 359375/12` | 12/23 |
| `qcd-1l-bottom.pphj` | `qcd-1l` | bottom, `MB = 21/5` | 390625/441 |
| `qcd-2l-top.pphj` | `qcd-2l` (447 masters) | top | 12/23 |
| `qcd-2l-bottom.pphj` | `qcd-2l` | bottom | 390625/441 |

They are test data (`crates/pp_hj/tests/qcd_masters.rs`) and seeds; the full banks
(41,800 records per system and mass, 3.5 GB in all) are release assets listed in
`QCD_MANIFEST.json` of the release `qcd-banks-v1`. These files are not version-1 banks:
`PointBank::load_dir` reads only this directory's parent, never this directory.

Provenance and accuracy are those of the full banks (`pp_hj::masters::banks`): values
rounded 24 bits below an error of `rho` times each master's largest `eps` coefficient,
with `rho` from the plugin solver's own error estimates; please cite arXiv:2206.10490.
