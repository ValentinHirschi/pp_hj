# Reference data of the QCD one-loop tests

`one_loop_reference.json` holds the old `linlo_pp_hj` plugin's one-loop form factors at three
exact points of its QCD boundary grid, evaluated once with the plugin's own code: its final
amplitude files (`Data/Amplitude/{gghg,qqhg1,qqhg2,qqhg3}-{top,topbottom}.mx`, the one-loop
lists), its master-integral processing (`1LoopProcessing.m`, `ConvertNotationFinal` of
`ExactMode.wls`) and the grid's one-loop master integrals at those points (the
`1LCombined` records of the top and bottom normalisations of the same physical point, so no
transport was involved). The series in `eps` were taken exactly as the plugin's
`PlugNumericsIntoExpression` does and multiplied by the plugin's fudge factors.

* Points: `MH = 125`, `mt^2 = 23/12 MH^2`, `mb = 4.2`; `sqrt(s) = 999, 300, 1500` GeV with the
  grid's angle index `m = 7, 10, 18` (`t = -(s - MH^2)(0.995 - 0.99 m/21)`), `s` and `t` exact
  rationals in GeV^2.
* Keys `<set>|<file>|<part>|mu<scale>|eps<k>`: `set` = `gghg`, `qqhg1`, `qqhg2`, `qqhg3`;
  `file` = `top` or `topbottom`; `part` = `yt` (top Yukawa only) or `yb` (bottom Yukawa only),
  with the Yukawa coupling set to 1 and every switch on; `mu125` or `mu250`; `k = 0, 1, 2`.
  Values are the returned form factors (4 for `gghg`, 2 for the quark sets) as
  `[real, imaginary]` strings at 30 digits (Wolfram `*^` exponents).
* `masters`: the processed canonical one-loop masters `MS[{"O", mass}, i, perm, k]` at the
  point, keyed `<mass>_<i>_<perm>_<k>`.

`validation_point_one_loop.json` holds the old worker's one-loop form factors at the
validation point of `pphj_validation_results.txt`, which is not a grid point (so the old code
transported its one-loop masters there with DiffExp): the worker was driven through its FIFO
protocol without MadGraph, in its top+bottom mode, at two sets of masses (`mt = 173.0547`,
`mb = 4.2`, the masses of the printed numbers; and the grid's `mt = 125 sqrt(23/12)`,
`mb = 21/5`), for every subprocess (the plugin's `t` converted to `(p1 - p4)^2`), the pieces
`yt` and `yb`, `eps^0..eps^2` and `mu_R = 125/2, 125, 250`. Values are the returned form
factors (Yukawa coupling `yt`/`yb` of the entry and fudge factor included) as `[re, im]`
binary64 numbers.

`ir_node_N{1..4}_{top,bottom}{1,2}.json.gz` (`tests/qcd_ir.rs`) are the boundary grid's one-
and two-loop DiffExp vectors (`1LCombined`, `2LCombined` `DataPoints`, top and bottom
normalisations) at the four exact grid nodes of the old worker's validation campaign:
`sqrt(s) = 201, 600, 1500, 4089` GeV with the angle indices `m = 4, 11, 17, 8`
(`z = -t/(s - mH^2) = (7 + 66 m)/1400`), converted by `pp_hj_qcd_data integrals` and
truncated to 40 significant digits (no error estimates). `ir_oracle_nodes.json.gz` holds the
old worker's form factors at these nodes (driven through its FIFO protocol, top+bottom mode,
grid masses, `y = sqrt(2) m/v` with `Gf = 1.16639e-5`): per subprocess orientation the
one-loop `yt`, `yb` at `eps^0..eps^2` and the six two-loop pieces at `eps^-2..eps^0` for
`mu_R = 125`, `nf = 5`, MSbar, the variations `nf = 4` and `mu_R = 62.5, 250`, and the
on-shell schemes (`Kmos`, `Kyos`); returned values (Yukawa coupling and fudge factor
included) as `[re, im]` binary64 numbers. The `q~ g > H q~` lines carry the two-loop `eps^0`
of `ytqcd`, `ybqcd` from `qqhg2` with `FF1 <-> FF2` (the plugin's own `qqhg3` files hold one
wrong coefficient); the quark channels' `ytmb`, `ybmt` are the old worker's (He masters
normalised by the Higgs-coupled loop mass, see `data/qcd/README.md`).

`provider_nodes/` (`tests/qcd_provider.rs`, the ignored C5 test) holds the release banks'
records of the grid node `sqrt(s) = 801` GeV, `m = 19` (one- and two-loop, top and bottom),
copied unchanged with `pp_hj_cache qcd subset`; `provider_oracle_C5.json.gz` the old worker's
form factors at the campaign point C5. `provider_edge/qcd-2l-top.pphj` holds the release
bank's two-loop top record at `sqrt(s) = 450` GeV, `m = 0` (`z = 0.005`), the source of the
campaign point C4 (450.1 GeV, `z = 0.0052`) next to the grid's collinear edge (the ignored
test of the transport budget).

`oracle2_reference.json.gz` (`tests/qcd_oracle2.rs`, ignored, full grid) holds the old worker's form factors at the
points of its second campaign that it finished within 4 hours (43 points: the bulk, the collinear edges beyond the
grid's angles, 125-129 GeV, the top threshold and `MT = 173.0547`; the calibration reruns of campaign-1 points are
not repeated) and at the 16 points of its first campaign: top+bottom mode, every orientation, the one-loop `yt`,
`yb` at `eps^0..eps^2` and the six two-loop pieces at `eps^-2..eps^0` for `mu_R = 125` and the variations
`mu_R = 62.5, 250`, `nf = 4`, and the on-shell schemes' `eps^0` of `ytqcd`, `ybqcd` (the schemes change nothing
else). Values are returned form factors (Yukawa coupling and fudge factor included) as binary64 numbers, with the
`qqhg3` correction of `ir_oracle_nodes.json.gz` and the quark channels' `ytmb`, `ybmt` as returned (He
normalisation). The file also lists the points and pieces where the old code is demonstrably less precise than
`1e-13` (with the evidence) and the pieces pp_hj refuses (cells of the singular set that no transport reaches).
