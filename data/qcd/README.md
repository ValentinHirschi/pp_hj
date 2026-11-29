# Data of the QCD form factors (`pp_hj::qcd_amplitude`, in development)

Generated, compact data of the one- and two-loop QCD amplitudes of `g g > H g`, `q q~ > H g`
and `q g > H q` with exact top- and bottom-mass dependence (the linlo_pp_hj MadGraph plugin,
arXiv:2206.10490). Both files are embedded in the library and read at run time; nothing here
needs Mathematica.

| File | Content | Used by |
|---|---|---|
| `masters.json.gz` (66 kB) | Evaluator #1: the rule maps from the DiffExp basis vectors to the `MS[family, mass, index, permutation, k]` values of the amplitudes. One loop: the 54 integrals (9 masters x 6 permutations) as elements of the 14-element basis, with their root-convention phases. Two loops: the 2,052 integrals of the families A, Bs, C, D, F, G (x 6 permutations) as combinations of the 447-element basis, with the 4,304 distinct coefficients (algebraic in 29 principal square roots, rational in `eps`, expanded to `eps^5`) and the phases of the 447 basis elements. The He factorisation table (12 masters, sign and one-loop factors). Schema `pp_hj-qcd-masters-v1`. | `qcd_amplitude::masters` |
| `amplitudes/<set>-<L>l.json.gz` (6.3 MB in all; `gghg-2l` 5.9 MB) | Evaluator #2: the final amplitude files `FFs1Loop`/`FFs2Loop` decomposed into terms `kernel(eps) eps^p ln(mu^2)^q nq^a Kmos^b Kyos^c c(s,t,u,pp4,mt,mb,r) MS(label,k)` per piece (`top`; `ytqcd`, `ytmt`, `ytmb`, `ybmt`), with the coefficient expressions `c` in Symbolica syntax, the radicands of their roots and the scale kernels `pi^j exp(eps(...)) Gamma(1-eps)^g`. Sets `gghg` (4 form factors), `qqhg1`, `qqhg2` (2). Schema `pp_hj-qcd-amplitude-v1`. | `qcd_amplitude::coefficients` |

## Provenance

* **Rule maps and phases** come from the plain-text files of the plugin,
  `ComputationFormFac_PPHJ_Shared/Dependencies/Dependencies/`: `Bases/*.m` (master
  definitions, DiffExp bases), `1LRules.m`, `AToAf.m`, `HjalteRulesProcessed.m`, `RootFlips.m`.
  The phases reproduce the plugin's `m / (m /. RootFlips)` with principal roots, written as
  `i^(c + sum_j e_j n(R_j))` with `n(R) = 1` where `R < 0`.
* **Amplitudes** come from the final amplitude files `Data/Amplitude/{gghg,qqhg1,qqhg2}-{top,topbottom}.mx`
  of the complete plugin copy, exported once to Symbolica syntax with Mathematica used only as a
  reader (see the project notes; the export and its round trips are documented there). `qqhg3`
  is not used: it equals `qqhg2` with the two form factors exchanged, and its own two-loop files
  hold one wrong master coefficient.
* **He** (the two-mass family) factorises into one-loop masters of both masses; the table was
  established and verified against the plugin's processing code on 2,592 series.

The generator `crates/pp_hj_qcd_data` (Rust, Symbolica) checks while it writes the files:

* every half-integer power of a master and every root-flip rule is a consistent product of
  principal roots (exact checks at rational points);
* the top-only and the top-bottom amplitude files agree on the top pieces (exactly), and the
  bottom pieces `ybqcd`, `ybmb` (and one-loop `yb`) of the top-bottom files equal the top
  pieces with the loop mass `mt -> mb` (numerically, binary64);
* the terms carrying the plugin's `ORDER(..)` markers lie beyond the stored orders.

## Regenerating

```
cargo run --release -p pp_hj_qcd_data -- masters <plugin>/ComputationFormFac_PPHJ_Shared/Dependencies/Dependencies data/qcd/masters.json.gz
for set in gghg qqhg1 qqhg2; do for l in 1 2; do
  cargo run --release -p pp_hj_qcd_data -- amplitude <export>/amplitudes $set $l data/qcd/amplitudes/$set-${l}l.json.gz
done; done
```

(`<export>/amplitudes` is the plain-text export of the amplitude files: `<set>-{top,topbottom}/ff{1,2}l_<j>.sym`
and `radicands.json`.) The two-loop `gghg` file takes about 90 s and 0.7 GB.

## Conventions of the form factors

The values are the plugin's `FF_i` per unit Yukawa coupling, without the fudge factor
(`1/(2 sqrt 2)` for `g g > H g`, `1/sqrt 2` for the quark channels) and without switches;
renormalised (MSbar `alpha_s` with `nq` light flavours; masses and Yukawas MSbar, or on shell
with `Kmos`, `Kyos`), not IR-subtracted; one loop to `eps^2`, two loops from `eps^-3` (zero) to
`eps^0`; polynomial in `ln mu^2`. Bottom pieces evaluate the top expressions at the bottom mass.
