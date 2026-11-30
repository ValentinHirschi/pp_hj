# Data of the QCD form factors (`pp_hj::qcd_amplitude`)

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
  of the complete plugin copy (`ComputationFormFac_PPHJ_Shared/Dependencies/`), exported once to
  Symbolica syntax (one file `<set>-<mode>/ff<L>l_<i>.sym` per form factor and loop order, plus
  the radicand table `radicands.json`) with Mathematica used only as a reader; every exported
  file was read back and compared with the original (identical). The SHA-256 of the `.mx`
  sources and of the exported files are listed at the end of this file. `qqhg3` is not used:
  it equals `qqhg2` with the two form factors exchanged, and its own two-loop files hold one
  wrong master coefficient.
* **He** (the two-mass family) factorises into one-loop masters of both masses; the table was
  established and verified against the plugin's processing code on 2,592 series.
* The plain-text rule files are those of the public plugin repository at commit `fdb9368`
  (SHA-256: `1LRules.m` `b65ead3ec144b6f62a984a3ffa32e4e151334300ae3652b1a3400433cd9a0772`,
  `AToAf.m` `90df6ccfd7582fa32157e6b2ca7bdbaab5c606bccf1907a43b21b778d013a13c`,
  `HjalteRulesProcessed.m` `84f7937c50ff26ea454196359e02b9702bf76fc505b2ea67e7535af6517dfe79`,
  `RootFlips.m` `1d5a56dd0a6cd1070cca3906db91da9a4b1b773b820ebb337ccfbf55ee170ab9`).

The generator `crates/pp_hj_qcd_data` (Rust, Symbolica) checks while it writes the files:

* every half-integer power of a master and every root-flip rule is a consistent product of
  principal roots (exact checks at rational points);
* the top-only and the top-bottom amplitude files agree on the top pieces, and the bottom
  pieces `ybqcd`, `ybmb` (and one-loop `yb`) of the top-bottom files equal the top pieces with
  the loop mass `mt -> mb`: both evaluated at a rational point in 256-bit MPFR, to a relative
  `1e-50` (worst differences 0 and 1.0e-70);
* the terms carrying the plugin's `ORDER(..)` markers lie beyond the stored orders.

## Licence

These data are licensed under CC BY-SA 4.0
(<https://creativecommons.org/licenses/by-sa/4.0/>), separately from the code's 0BSD, like
the rest of pp_hj's QCD data: they are derived from the plugin `linlo_pp_hj` and its
boundary conditions, "LINLO_pp_hj_boundary_conditions" (V. Hirschi, v1.0, 2022, UCLouvain
Dataverse, doi:10.14428/DVN/046TAO), which are licensed CC BY-SA 4.0. Please cite
arXiv:2206.10490. See `LICENSE-DATA` at the repository root.

## Regenerating

```
cargo run --release -p pp_hj_qcd_data -- masters <plugin>/ComputationFormFac_PPHJ_Shared/Dependencies/Dependencies data/qcd/masters.json.gz
for set in gghg qqhg1 qqhg2; do for l in 1 2; do
  cargo run --release -p pp_hj_qcd_data -- amplitude <export>/amplitudes $set $l data/qcd/amplitudes/$set-${l}l.json.gz
done; done
```

(`<export>/amplitudes` is the plain-text export of the amplitude files: `<set>-{top,topbottom}/ff{1,2}l_<j>.sym`
and `radicands.json`.) The two-loop `gghg` file takes about 90 s and 0.7 GB. The generator
writes deterministic gzip streams (no file name, modification time 0, level 9), and the
committed files are its own output: a regeneration reproduces them byte for byte.

## Conventions of the form factors

The values are the plugin's `FF_i` per unit Yukawa coupling, without the fudge factor
(`1/(2 sqrt 2)` for `g g > H g`, `1/sqrt 2` for the quark channels) and without switches;
renormalised (MSbar `alpha_s` with `nq` light flavours; masses and Yukawas MSbar, or on shell
with `Kmos`, `Kyos`), not IR-subtracted; one loop to `eps^2`, two loops from `eps^-3` (zero) to
`eps^0`; polynomial in `ln mu^2` (`mu` in GeV, as the plugin). Bottom pieces evaluate the top
expressions at the bottom mass. Every form factor has mass dimension -3. pp_hj evaluates the
coefficients at the point in units of `mH^2` and restores the dimension afterwards (in GeV the
two-loop `g g > H g` coefficients leave the exponent range of binary64 and double-double
above about 0.6 TeV), and returns polynomials in `L = ln(mu^2/mH^2)`.

## The two-mass (He) masters

The amplitude files multiply the He masters by `(mu^2)^(2 eps)` with `mu` in GeV: they expect
the masters of the dimensionful integrals, `MS(He, topbottom, k) = s_k O_i(bottom) O_j(top)
(mb^2 mt^2)^(-eps)` with the masses in GeV (and the mirror for `bottomtop`). The old code
computed exactly that until commit `c5a0a74` (2 May 2022), which evaluated He at the point in
GeV^2. Since `c5a0a74` and `bcb3827` (3 May 2022) it divides the He point by the squared mass
of the Higgs-coupled loop, `(mb^2/mt^2)^(-eps)`; the amplitude files (January 2022) were not
changed. As a result the old code's two-mass pieces of the quark channels, `ytmb` and `ybmt`,
depend on the unit of mass: their finite parts are off by `-(4/3) ln(m^2/GeV^2)` times the
one-loop amplitude over `16 pi^2`, `m` the Higgs-coupled loop mass (110-175 % of the values at
the validation point; `g g > H g` is not affected, its He block has no pole). With the GeV-unit
masters these pieces are the one-loop amplitude times the decoupled vacuum polarisation of the
other quark, like `ytmt` and `ybmb`, and obey dimensional analysis (tests
`qcd_form_factors::two_mass_pieces_are_the_vacuum_polarisation`,
`dimensional_analysis_of_the_pieces`). pp_hj uses the GeV-unit masters only; the old code's
normalisation is reproduced in the tests, to compare with the old worker.

## SHA-256 of the amplitude sources and their export

The `.mx` sources are paths below the plugin's `ComputationFormFac_PPHJ_Shared/Dependencies/`;
the exported files are paths of the export (`<set>-<mode>/ff<L>l_<i>.sym`, `radicands.json`).
The export's manifest (which lists the same digests) has SHA-256
`37a3dc3ccf215adc54570043f407f60f981f5411ead81937655d75e774b12193`.

| File | SHA-256 |
|---|---|
| `radicands.json` | `ddf4fbf5b555a988db1145c3591ec4817c1fb7689697a204f29d3d0cb9469867` |
| `Data/Amplitude/gghg-top.mx` | `8417f4ef6c920af52393ed73a19c71852cf2bbb57ebb0a02848cad182aa39703` |
| `gghg-top/ff1l_1.sym` | `7afc9dbd55c651ed92f7bd47661b849d50d86807179637de26a8b8fa2996911e` |
| `gghg-top/ff1l_2.sym` | `4465d1465aa34ac85008f55fe52e3d0c07934ba22900b9260914ab9e017cc7b8` |
| `gghg-top/ff1l_3.sym` | `47b394d649ebb5c078d1cc250e83d6b9a0094dd8473450534f551debda853128` |
| `gghg-top/ff1l_4.sym` | `2bcfbeba7e1f0ceb47deb804f280e4bda7bd323a2065ea91ff9a880656a68d51` |
| `gghg-top/ff2l_1.sym` | `a085106902024dfcdcf96839980fcb20a3bddc28a7969c548bc8dd5e5e2a69f3` |
| `gghg-top/ff2l_2.sym` | `e62868309351d8e377981654f03a76605768348ec982f52a97d08c28473e317f` |
| `gghg-top/ff2l_3.sym` | `171494520b6296eff19e0f35b5bb2d4ec8edc83c630a1c4f0774305ca3230a24` |
| `gghg-top/ff2l_4.sym` | `1966c2509aa5af5e514203022c0218e1ef42d0464918dceacf3e370438c929e3` |
| `Data/Amplitude/gghg-topbottom.mx` | `7e0dffac573351d0d5032366a6881d1d09f382228b20e483cc483cce24c25a4a` |
| `gghg-topbottom/ff1l_1.sym` | `6b34946415e79bdaaf9c15d1ba968d26a737e8888078b12805ee05a8e636546e` |
| `gghg-topbottom/ff1l_2.sym` | `53683106e40aef5d5c51f88f0467c49dbd1c54029ef1929776317373c25a7417` |
| `gghg-topbottom/ff1l_3.sym` | `dc1dcbe86d847e0a9d958bba6432eaa1d735b1cf0b67bb72412c60f41634d094` |
| `gghg-topbottom/ff1l_4.sym` | `9e1328048c0f9e1540586369ce60207d615c9809eb0f7a867d58660b9df9a30f` |
| `gghg-topbottom/ff2l_1.sym` | `ae9a51183b41b9be0f5a49d570c35a04468363c8202c4844d1f0988f0a083deb` |
| `gghg-topbottom/ff2l_2.sym` | `73ace399f9ca931e7cac309b09148f6a89136781d30f738d15fc1c84b8325897` |
| `gghg-topbottom/ff2l_3.sym` | `1ef2b48ea894b1c2f085dbd1e6b4e3493cb063eea631c068c8765e11acde054a` |
| `gghg-topbottom/ff2l_4.sym` | `2534aec3f860cfd3addd938a0a70f4f60bb11edfe4359657c42be043496c5457` |
| `Data/Amplitude/qqhg1-top.mx` | `dc20477d5c876f02c322bff70e2b29df170697aa3d1d72c251a969869dc559bd` |
| `qqhg1-top/ff1l_1.sym` | `12d10896a9b4f19e6d15c964f30469e7d272f682ffa24ecf32200356e9f87d0e` |
| `qqhg1-top/ff1l_2.sym` | `12d10896a9b4f19e6d15c964f30469e7d272f682ffa24ecf32200356e9f87d0e` |
| `qqhg1-top/ff2l_1.sym` | `072208fe6d4c3cf3b809be13853057ee9fa21719bcfe9833b78ffcccb44fca79` |
| `qqhg1-top/ff2l_2.sym` | `147290349bf231edef04a1e99d7af8a790d95c80359f9546932a9ce21df4f29c` |
| `Data/Amplitude/qqhg1-topbottom.mx` | `f95e8327df9c77230b31fff998d57cfb44269afb680e5bf3c2bba8ae2c250008` |
| `qqhg1-topbottom/ff1l_1.sym` | `ec259b71fc7a10891ca3a57dc7dd087fe8c5a1050794fc5c01e46f336d1d2415` |
| `qqhg1-topbottom/ff1l_2.sym` | `ec259b71fc7a10891ca3a57dc7dd087fe8c5a1050794fc5c01e46f336d1d2415` |
| `qqhg1-topbottom/ff2l_1.sym` | `7e2a8438fa4ea75874976e9c76d01a749ab1349f874510ba08ae9c912008842f` |
| `qqhg1-topbottom/ff2l_2.sym` | `dce16bfd33fd8c00b3a7d6ce75cbb620ef65fe11b14dabb96ab55e5045823af7` |
| `Data/Amplitude/qqhg2-top.mx` | `81209fa38dad9d4c3fd6f16815c65adc1bdac0ff04c2268e2517a8aa71148e7e` |
| `qqhg2-top/ff1l_1.sym` | `200666af962e193e419e26af1dd50e95959b8bcd2fc93449fb335d738e0df451` |
| `qqhg2-top/ff1l_2.sym` | `200666af962e193e419e26af1dd50e95959b8bcd2fc93449fb335d738e0df451` |
| `qqhg2-top/ff2l_1.sym` | `53bb9a36def4dd712447547907d63ad5ee705b8175880a22d0aaa6885c143349` |
| `qqhg2-top/ff2l_2.sym` | `ca782c00ac046b43cb9bb6f0f465383a7a622b9fa24050fa3be89bdd793c27fb` |
| `Data/Amplitude/qqhg2-topbottom.mx` | `ee435e7c199b411d3d56e9e8701435800d5d630f6977e18c8af398eac1e42b64` |
| `qqhg2-topbottom/ff1l_1.sym` | `417b3bc43774fec231ea7cf211d61768477bf4df56c6ba872a03bfdb589c9abc` |
| `qqhg2-topbottom/ff1l_2.sym` | `417b3bc43774fec231ea7cf211d61768477bf4df56c6ba872a03bfdb589c9abc` |
| `qqhg2-topbottom/ff2l_1.sym` | `161cb4fe0785da11a0b36248430987c05b81dc891aea85344a9870536e9eef90` |
| `qqhg2-topbottom/ff2l_2.sym` | `9491d26ef4c20ecae8d82fc988806c21369ba9ce114818785bbbc97da7f7fe2f` |
| `Data/Amplitude/qqhg3-top.mx` | `f49f9bb8df17e78e9d9280c03e1d1e622df829a2f79dd0490f623be1b6762d6d` |
| `qqhg3-top/ff1l_1.sym` | `200666af962e193e419e26af1dd50e95959b8bcd2fc93449fb335d738e0df451` |
| `qqhg3-top/ff1l_2.sym` | `200666af962e193e419e26af1dd50e95959b8bcd2fc93449fb335d738e0df451` |
| `qqhg3-top/ff2l_1.sym` | `cc4334d4731d618129679e81b9f17d2e74c4a3471f59f529a397026610f65384` |
| `qqhg3-top/ff2l_2.sym` | `0696bc70f424c36599dc0652b8df5d057fecfde3ddec9a25de23bf53e3134ccf` |
| `Data/Amplitude/qqhg3-topbottom.mx` | `428a1940000ab3af3f092ecc5913a4332f7ac9ec14d7d7c9c6fb4b723c53e196` |
| `qqhg3-topbottom/ff1l_1.sym` | `417b3bc43774fec231ea7cf211d61768477bf4df56c6ba872a03bfdb589c9abc` |
| `qqhg3-topbottom/ff1l_2.sym` | `417b3bc43774fec231ea7cf211d61768477bf4df56c6ba872a03bfdb589c9abc` |
| `qqhg3-topbottom/ff2l_1.sym` | `456e1fd895a5aeac6b2f5d95356e5816cdfac1eb6a3ef1b7a49d758f85aa9a75` |
| `qqhg3-topbottom/ff2l_2.sym` | `384a53bdabdbbe962f12fd7605dc21d1655caf5778bd205ed5ff582066855524` |

