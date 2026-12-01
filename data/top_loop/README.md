# Data of the finite-top one-loop form factors (`pp_hj::top_loop`)

| File | Origin | Used by |
|---|---|---|
| `FFlist_HJ1L.txt` | The old `higgsew` MadGraph plugin's `ComputationFormFacGGHGLOQCD/mathematicaRoutines/HJ1L/FFlist_HJ1L.txt`, converted textually (regular expressions, no Wolfram kernel) to plain language-neutral syntax: one form factor per line, `F1` to `F4`, each a linear combination of canonical one-loop masters `canMI(k, o, x, y, z)` (master `k` at order `o` in epsilon, its invariants crossed to `(x, y, z)`: `(s, t, b)`, `(s, -s - t + b, b)`, `(-s - t + b, t, b)` or `(t, s, b)`) with algebraic coefficients, in `s = s/mt^2`, `t = t/mt^2`, `b = mH^2/mt^2` and `ieps` (the `i0` of the square roots). Tokens: integers, these symbols, `+ - * / ^`, parentheses, `sqrt(...)` and `canMI(...)`; Symbolica's parser reads every line as it is, sympy after `^` -> `**`. The conversion maps `vv[1], vv[2], vv[3]` to `s, t, b`, `ieps0` to `ieps`, `Sqrt[x]` to `sqrt(x)`, `canMI[k, o, {x, y, z}]` to `canMI(k, o, x, y, z)` and the outer list to four lines; the generator reproduces the committed coefficient table byte for byte from it. | `generate_coefficients.py` |
| `generate_coefficients.py` | Written for this crate (Python + sympy, no Mathematica). Rewrites the masters as scalar integrals and writes `crates/pp_hj/src/top_loop/coefficients.rs`. | by hand, see below |
| `hj1l_boundary_values.txt` | Extracted from the 362 numerical boundary files `HJ1L/HJ1L/BClist/BClist_HJ1L_p*.txt` of the old plugin (the symbolic origin file is left out). Per line: `s t b` (exact rationals, units of `mt^2`), the error `delta` the old code assigned to the point, then real and imaginary parts (40 digits) of `canMI[2,1] canMI[3,1] canMI[4,1] canMI[5,2] canMI[6,2] canMI[7,2] canMI[8,2] canMI[9,2] canMI[1,2]`. | unit tests of `top_loop` (identification of the masters with scalar integrals) |
| `exphj1l_reference.txt` | Output of the old plugin's ORIGINAL `exphj1l.wls`, run unchanged through a Wolfram kernel (Mathematica 15) as an external oracle on 2026-11-27. Per line: `label s t mH mt`, then `Re FF1..FF4`, `Im FF1..FF4`. The arguments were passed to the script exactly as printed. 44 points; a 45th, at `mH = 2 mt` exactly, is missing because the old code stops there with `spurious sing @ x=1`. | `crates/pp_hj/tests/top_loop.rs` |
| `sampling_points.txt` | `s t u` in GeV^2 of every sixth phase-space point of the old plugin's `Results/cross_sections/MadFKS/sampling_points/processed_v3_fm_grid_30k.dat` (real-emission points of the NLO computation, including soft and collinear ones), computed from the printed momenta as `s = 4 E1 E2`, `t = -2 p1.pg`, `u = -2 p2.pg`. | `crates/pp_hj/tests/top_loop_stability.rs` |

Regenerating the coefficient table:

```
python generate_coefficients.py FFlist_HJ1L.txt ../../crates/pp_hj/src/top_loop/coefficients.rs
```

(needs `sympy`; for instance `uv run --no-project --with sympy==1.14.0 python generate_coefficients.py ...`,
the version that reproduces `coefficients.rs` byte for byte).
The generator asserts that every coefficient is a rational function of the invariants once the
square roots of the canonical basis are absorbed into the scalar integrals, and that the bubble
coefficients of each form factor add up to zero.

No file in this directory is read at run time: the coefficient table is compiled into the crate
and the other files are test references.
