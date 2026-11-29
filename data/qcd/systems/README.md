# Differential equations of the pure-QCD master integrals

Exact data read by `pp_hj::masters::systems` (embedded in the library).

| file | system | basis | masters | square roots | non-zero matrix orders | fingerprint |
|---|---|---|---:|---:|---|---|
| `1l.json.gz` | `qcd-1l` | `1LCombined` | 14 | 11 | `A^(1)` only (eps form) | `a2ee236a5747a9b64458485c7c7ff0559e0a5c298adaf1be5c0e600a03d218d6` |
| `2l.json.gz` | `qcd-2l` | `2LCombined` | 447 | 35 | `A^(0)` .. `A^(5)` | `6a32a113bdab4f7a02abc084baa02f6082fe0013e1487c671bac4332ae86cf6c` |

`pp_hj_qcd_systems info` prints these facts, the non-zero counts and the checksums.

## Content

Each file is gzip-compressed JSON (schema `pp_hj-qcd-de-system-v1`):

- `variables`: `pp4, s, t`, with `pp4 = mH^2/m^2` and `s, t` divided by the loop mass
  squared `m^2`, so that one system serves the top and the bottom loop;
- `masters`: the basis in order, `[family, index, permutation]` (the plugin's
  `SWAPMAS[family, index, permutation]`);
- `roots`: `[r_n, R_n]`, the registered square roots `r_n = sqrt(R_n)`;
- `prescriptions`: `[polynomial, sign]`, the `+i0` prescriptions of the plugin's solver
  (the singular loci it knows of);
- `matrices[v][k]`: the non-zero entries `[row, column, expression]` (zero-based) of
  `A_v^(k)` in `dI/dv = sum_{k=0}^{5} eps^k A_v^(k) I`; expressions in Symbolica input
  syntax, exact (rationals, `𝑖` for the imaginary unit, `r_n` for the roots; a half-integer
  power `R^(j/2)` is `r_n^j`, and distinct radicands are never merged);
- `provenance`: the export file and its SHA-256, the export tools, the solver settings.

Conventions (part of the fingerprint, see `pp_hj::masters::systems::CONVENTIONS`): the
masters are normalised to start at `eps^0`; the matrices are truncated after `eps^5`, which
is exact for the master orders `eps^0..eps^5` that the amplitudes need; every root is
continued with `+i0` on its radicand, i.e. it is on the principal branch at real points.

The fingerprint is the SHA-256 of the schema, the conventions, the coordinates, the basis,
the roots, the prescriptions and every matrix entry in a canonical order
(`SystemDocument::fingerprint`); the point banks of these systems carry it in their header.

## Provenance

The matrices are the `DiffExp`Private`ExpansionMatrices` of the DiffExp sessions
`Dependencies/Server/Sessions/{1L,2L}.mx` of the MadGraph plugin `linlo_pp_hj`, written for
arXiv:2206.10490. They exist only in those binary sessions; they were exported once to
text with the Wolfram Language (used as a data oracle, DiffExp 1.0.8, Wolfram 15.0.1), and
the export was checked by re-importing it (identical, `SameQ`, for all matrices) and by
parsing every entry with Symbolica (node counts equal). The session version replaced in the
plugin's git history (commit `332f7f9`) has identical matrices. The export files are

| export | SHA-256 |
|---|---|
| `de_systems/current/1L.json` | `8cf3f95620e20e7222d04815dd53aafd8d29aaf67341bba0e130288168c9a84e` |
| `de_systems/current/2L.json` | `48a81ad8966d99d60bb5e70bc64f665106df0631c15bb7b8ea68603b6097ee72` |

and the shipped files are rebuilt from them, without Mathematica, by

```text
pp_hj_qcd_systems pack 1L.json data/qcd/systems/1l.json.gz --name de_systems/current/1L.json
pp_hj_qcd_systems pack 2L.json data/qcd/systems/2l.json.gz --name de_systems/current/2L.json
```

(`pack` is deterministic and checks that its output reads back to the same content).

The plugin's third system, the two-mass family `He` (32 masters), is not shipped: its
masters are products of one-loop masters, `He_k = sigma_k 1L_i(mb) 1L_j(mt)` times mass
factors, so its values follow from the one-loop system.

## Checks

- **Integrability**, order by order: `d_a A_b - d_b A_a = sum_j [A_a^(j), A_b^(n-j)]` for
  `n = 0..5` and every coordinate pair, at random real points with central differences
  in MPFR (`pp_hj_qcd_systems integrability`): residuals of 1e-77 (one loop, 512 bits) and
  2e-57 (two loops, 320 bits) relative to the size of the terms, i.e. the size of the
  difference error.
- **Weight**: the coordinates are in units of the loop mass, so `sum_v v A_v != 0`; the
  derivative in the loop mass squared at `m^2 = 1` is `-L eps 1 - sum_v v A_v` for
  masters of weight `(m^2)^(-L eps)` (`pp_hj::masters::systems::mass_derivative`). The
  two-mass system, whose coordinates carry every scale, satisfies
  `sum_v v A_v = -2 eps 1` exactly (`pp_hj_qcd_systems euler He.json`).
- **Transport**: grid records of the plugin transported to their neighbours with
  RustFlow reproduce the stored values (`pp_hj_qcd_systems transport`).

## Licence and citation

The data are distributed with `pp_hj` under its licence (0BSD). If you use them, please
cite arXiv:2206.10490, the work for which `linlo_pp_hj` was written, and DiffExp
(M. Hidding, Comput. Phys. Commun. 269 (2021) 108125, arXiv:2006.05510).
