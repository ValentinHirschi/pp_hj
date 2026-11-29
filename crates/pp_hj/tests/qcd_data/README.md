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
