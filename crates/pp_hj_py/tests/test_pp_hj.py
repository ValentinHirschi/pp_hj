"""The pp_hj Python module against the old code's numbers, batch shapes, helicity sums,
error paths, threads with and without a Symbolica licence, and bank management."""

import json

import numpy as np
import pytest

import pp_hj
from conftest import (
    EW2,
    EW_HEFT,
    GRID_RATIO_SHIFT,
    HEFT2,
    OLD_AEWM1,
    OLD_MASSES,
    OLD_MH,
    REPOSITORY,
    S,
    T,
    TOP2,
    run_python,
    unlicensed_environment,
)


def relative(value, reference):
    return abs(value / reference - 1.0)


def test_module_helpers():
    assert pp_hj.__version__ == pp_hj.version() == "0.1.0"
    status = pp_hj.licence_status()
    assert set(status) == {"licensed", "max_threads", "summary", "usable_here"}
    assert status["max_threads"] in (None, 1)
    assert status["usable_here"]
    assert issubclass(pp_hj.LicenceError, pp_hj.UnsupportedError)
    assert issubclass(pp_hj.LicenceError, RuntimeError)
    assert pp_hj.LicenceError.__module__ == "pp_hj"
    names = {entry["name"]: entry for entry in pp_hj.terms()}
    assert names["2Re(EW HEFT*)"]["orders"] == "GGGHEW^2==1 GGGHEFT^2==1"
    assert names["|EW|^2"]["identifier"] == "ew2"
    assert pp_hj.term_name("GGGHQCD^2==2") == "|top|^2"
    assert pp_hj.term_name("w_heft") == "2Re(W HEFT*)"
    momenta = pp_hj.check_momenta(OLD_MH)
    assert momenta.shape == (4, 4)
    assert np.allclose(momenta[2], [507.8238, 109.1886, 437.8703, -196.4304], atol=5e-5)
    # The default Higgs mass is that of Parameters(): MH = 125.
    assert abs(pp_hj.check_momenta()[2, 0] - (1.0e6 + 125.0**2) / 2000.0) < 1e-9


def test_parameters():
    # One default parameter set: the QCD grid's masses with MW = 80.385.
    default = pp_hj.Parameters()
    assert abs(default.mw - 80.385) < 1e-12
    assert default.mh == 125.0 and default.mb == 4.2 and default.ymb == 4.2
    assert abs(default.mt / (125.0 * (23.0 / 12.0) ** 0.5) - 1.0) < 3e-16
    assert default.ymt == default.mt
    assert default.top_on_qcd_grid and default.bottom_on_qcd_grid
    from fractions import Fraction

    ratio = Fraction(default.inputs()["mt"]) ** 2 / Fraction(default.inputs()["mh"]) ** 2
    assert abs(ratio / Fraction(23, 12) - 1) < Fraction(1, 10**38)
    # One keyword changes one input.
    one = pp_hj.Parameters(mt=173)
    assert one.mt == 173.0 and one.ymt == default.ymt and one.mh == 125.0 and one.mb == 4.2
    assert not one.top_on_qcd_grid and one.bottom_on_qcd_grid
    reference = pp_hj.Parameters.electroweak_reference()
    assert (reference.mh, reference.mt, reference.ymt) == (125.09, 173.0, 173.0)
    assert abs(reference.mw - 80.385) < 1e-12
    # MB = 0 and ymb = 0 are accepted (no bottom loop, no bottom Yukawa coupling).
    massless = pp_hj.Parameters(mb=0, ymb=0)
    assert massless.mb == 0.0 and massless.ymb == 0.0
    with pytest.raises(ValueError):
        pp_hj.Parameters(mb=-4.2)
    old = pp_hj.Parameters(aewm1=OLD_AEWM1, **OLD_MASSES)
    assert abs(old.mw - 80.38499404477372) < 1e-11
    assert old.inputs()["aewm1"] == "1322319/10000"
    custom = pp_hj.Parameters(mt="172.5", alpha_s=0.12, aewm1=OLD_AEWM1)
    assert custom.mt == 172.5 and custom.alpha_s == 0.12
    assert custom.inputs()["mt"] == "345/2"
    assert custom.inputs()["aewm1"] == "1322319/10000"
    with pytest.raises(ValueError):
        pp_hj.Parameters(mz=-1.0)


def test_check_sa_matrix_elements(old_card):
    # HEFT and top reproduce the old numbers; the electroweak quantities are evaluated at
    # the card's masses, the old code's at its grid's mass ratio.
    terms = ["GGGHQCD^2==2", "GGGHEW^2==2", "GGGHEW^2==1 GGGHEFT^2==1", "GGGHEFT^2==2"]
    references = [TOP2, EW2, EW_HEFT, HEFT2]
    allowed = [1e-12, GRID_RATIO_SHIFT, GRID_RATIO_SHIFT, 1e-12]
    out = old_card.evaluate(s=[S], t=[T], terms=terms, detailed=True)
    for term, reference, limit in zip(terms, references, allowed):
        value = out["values"][term][0]
        print(f"{term:<28} {value:.16e} deviation {relative(value, reference):.2e}")
        assert relative(value, reference) < limit
        assert out["relative_errors"][term][0] <= 1e-12
        assert out["met"][term][0]
    assert out["point_met"].tolist() == [True]
    assert out["names"]["GGGHEW^2==1 GGGHEFT^2==1"] == "2Re(EW HEFT*)"
    assert out["failures"] == [None]
    assert out["precision_target"] == 1e-12
    # The same from MadGraph's check momenta, as (n, 4, 4) and as (n, 16).
    momenta = pp_hj.check_momenta(OLD_MH)
    for shaped in (momenta[None], momenta.reshape(1, 16), momenta, momenta.reshape(16)):
        values = old_card.evaluate(shaped, terms=terms)
        for term, reference, limit in zip(terms, references, allowed):
            assert relative(values[term][0], reference) < limit
            assert relative(values[term][0], out["values"][term][0]) < 1e-12


def test_gg_to_h(old_card):
    cases = [
        ("heft_born", "both", "GGHEFT^2==2 QCD^2==4", 9.8921556514387915e-3),
        ("heft_virtual", "both", "GGHEFT^2==2 QCD^2==6", 7.5442032032723176e-3),
        ("ew_heft_born", "both", "GGHEFT^2==1 GGHEW^2==1 QCD^2==4", 5.1508192663885107e-4),
        ("ew_heft_virtual", "both", "GGHEFT^2==1 GGHEW^2==1 QCD^2==6", 3.6824078313995917e-4),
        ("ew_heft_born", "z", "GGHEFT^2==1 GGHEW^2==1 QCD^2==4 ZZ^2==1", 1.6048383476430626e-4),
        ("ew_heft_virtual", "w", "GGHEFT^2==1 GGHEW^2==1 QCD^2==6 WW^2==1", 2.5807066674117947e-4),
    ]
    for piece, bosons, orders, reference in cases:
        value = old_card.ggh(piece, bosons=bosons)
        assert relative(value, reference) < 1e-12, piece
        assert relative(old_card.ggh_orders(orders), value) < 1e-14, orders
    with pytest.raises(pp_hj.UnsupportedError):
        old_card.ggh("ew_heft_born", mu_r=200.0)
    with pytest.raises(ValueError):
        old_card.ggh("nonsense")


def test_gg_to_h_at_the_default_masses_detailed_and_per_helicity():
    calc = pp_hj.Calculator()
    # HEFT needs no electroweak constants: the coupling orders work at MH = 125.
    for piece, orders in [("heft_born", "GGHEFT^2==2 QCD^2==4"), ("heft_virtual", "GGHEFT^2==2 QCD^2==6")]:
        value = calc.ggh(piece)
        assert calc.ggh_orders(orders) == value, orders
        detailed = calc.ggh(piece, detailed=True)
        assert detailed["value"] == value and detailed["helicity"] == "summed"
        assert detailed["met"] and 0 < detailed["relative_error"] < 1e-13
        assert detailed["precision_target"] == calc.precision_target
        assert calc.ggh_orders(orders, detailed=True) == detailed
        parts = [calc.ggh(piece, helicity=h) for h in range(4)]
        assert parts[1] == parts[2] == 0.0 and parts[0] == parts[3] and parts[0] + parts[3] == value
        assert calc.ggh(piece, helicity="++") == calc.ggh(piece, helicity=(1, 1)) == parts[3]
        assert calc.ggh_orders(orders, helicity="--", detailed=True)["helicity"] == "--"
    with pytest.raises(pp_hj.UnsupportedError):
        calc.ggh_orders("GGHEFT^2==1 GGHEW^2==1 QCD^2==4")
    for bad in (4, "+-+", (1, 0), True):
        with pytest.raises(ValueError):
            calc.ggh("heft_born", helicity=bad)
    strict = pp_hj.Calculator(precision_target=1e-30)
    missed = strict.ggh("heft_born", detailed=True)
    assert not missed["met"] and missed["value"] == calc.ggh("heft_born")


def test_form_factors(old_card):
    old_w = [1.4975814776786e-14, 8.165537650467662e-15, -2.0295037707602994e-14,
             2.337502335716104e-14, -6.85770425950888e-14, -1.6960500322174485e-14,
             1.1779994961757748e-14, -7.28554176367769e-14]
    out = old_card.form_factors("w", s=S, t=T, tolerance=1e-13)
    assert set(out) == {"values", "relative_errors", "failures", "tolerance"}
    values = out["values"]
    assert values.shape == (1, 4) and values.dtype == np.complex128
    reference = np.array(old_w[:4]) + 1j * np.array(old_w[4:])
    # At the card's masses: within the old code's shift of the mass ratio.
    deviation = np.max(np.abs(values[0] - reference)) / np.max(np.abs(old_w))
    print(f"W form factors: largest deviation {deviation:.2e} of the largest")
    assert 1e-10 < deviation < GRID_RATIO_SHIFT
    assert out["relative_errors"][0] <= 1e-13
    heft = old_card.form_factors("heft", s=[S, 4e5], t=[T, -1e5])
    # the closed form's estimate: the bound on its binary64 rounding (and on that of the
    # u completed from s and t)
    assert all(0.0 < e < 4e-15 for e in heft["relative_errors"].tolist()), heft["relative_errors"]
    assert heft["values"].shape == (2, 4)
    assert relative(heft["values"][0, 0].real, -4.0 / T) < 1e-15


def random_points(n, seed=1, sqrt_s=(150.0, 3000.0), mh=125.0):
    """Physical invariants at the Higgs mass mh (default that of Parameters()): s
    log-uniform, cos(theta) uniform."""
    rng = np.random.default_rng(seed)
    mh2 = mh**2
    s = np.exp(rng.uniform(np.log(sqrt_s[0] ** 2), np.log(sqrt_s[1] ** 2), n))
    cos = rng.uniform(-0.98, 0.98, n)
    t = -(s - mh2) * (1.0 - cos) / 2.0
    u = -(s - mh2) * (1.0 + cos) / 2.0
    return s, t, u


def test_batch_shapes_and_alpha_s(default):
    s, t, u = random_points(500)
    terms = ["heft2", "top2", "2Re(top HEFT*)"]
    reference = default.evaluate(s=s, t=t, u=u, terms=terms)
    assert set(reference) == set(terms)
    assert all(v.shape == (500,) and v.dtype == np.float64 for v in reference.values())
    # Lists work as well as arrays, and u defaults to mH^2 - s - t.
    from_lists = default.evaluate(s=list(s), t=list(t), terms=terms)
    for term in terms:
        assert np.allclose(from_lists[term], reference[term], rtol=1e-9)
    # A scalar alpha_s and one per point: every term scales as alpha_s^3.
    doubled = default.evaluate(s=s, t=t, u=u, terms=terms, alpha_s=0.236)
    per_point = default.evaluate(s=s, t=t, u=u, terms=terms, alpha_s=np.full(500, 0.236))
    for term in terms:
        assert np.allclose(doubled[term], 8.0 * reference[term], rtol=1e-12)
        assert np.array_equal(per_point[term], doubled[term])
    # A single term as a string.
    single = default.evaluate(s=s[:3], t=t[:3], terms="heft2")
    assert list(single) == ["heft2"]


def test_helicity_sums(old_card):
    momenta = pp_hj.check_momenta(OLD_MH)[None]
    terms = ["heft2", "top2", "top_heft", "ew2", "ew_heft"]
    summed = old_card.evaluate(momenta, terms=terms)
    sums = {term: 0.0 for term in terms}
    for index in range(8):
        values = old_card.evaluate(momenta, terms=terms, helicity=index)
        for term in terms:
            sums[term] += values[term][0]
    for term in terms:
        assert relative(sums[term], summed[term][0]) < 1e-12, term
    # Tuple and pattern spellings of one configuration.
    by_index = old_card.evaluate(momenta, terms=["heft2"], helicity=5)["heft2"]
    assert by_index == old_card.evaluate(momenta, terms=["heft2"], helicity=(1, -1, 1))["heft2"]
    assert by_index == old_card.evaluate(momenta, terms=["heft2"], helicity="+-+")["heft2"]
    # Complex amplitudes: (24/256) |A|^2 per configuration.
    amplitudes = old_card.helicity_amplitudes(["heft", "top"], momenta)
    assert amplitudes.shape == (1, 8) and amplitudes.dtype == np.complex128
    coherent = old_card.evaluate(momenta, terms=["|HEFT+top|^2"])["|HEFT+top|^2"][0]
    assert relative(24.0 / 256.0 * np.sum(np.abs(amplitudes[0]) ** 2), coherent) < 1e-12
    for index in range(8):
        value = old_card.evaluate(momenta, terms=["heft_top2"], helicity=index)["heft_top2"][0]
        assert abs(24.0 / 256.0 * abs(amplitudes[0, index]) ** 2 - value) <= 1e-12 * coherent


def test_errors(default):
    with pytest.raises(ValueError):
        default.evaluate(s=[S], t=[T], terms=["|charm|^2"])
    with pytest.raises(ValueError):
        default.evaluate(s=[S], t=[T], terms=["QCD^2==4"])
    with pytest.raises(ValueError):
        default.evaluate(np.zeros((2, 3, 4)), terms=["heft2"])
    with pytest.raises(ValueError):
        default.evaluate(terms=["heft2"])
    with pytest.raises(ValueError):
        default.evaluate(s=[S, S], t=[T], terms=["heft2"])
    with pytest.raises(ValueError):
        default.evaluate(s=[S], t=[T], terms=["heft2"], alpha_s=[0.1, 0.2])
    with pytest.raises(ValueError):
        default.evaluate(s=[S], t=[T], terms=["heft2"], helicity=8)
    with pytest.raises(ValueError):
        default.evaluate(s=[S], t=[T], terms=["heft2"], helicity="++")
    with pytest.raises(pp_hj.KinematicsError, match="point 1"):
        default.evaluate(s=[S, S], t=[T, 1e3], terms=["heft2"])
    bad = pp_hj.check_momenta()
    bad[2, 1] += 1.0
    with pytest.raises(pp_hj.KinematicsError):
        default.evaluate(bad, terms=["heft2"])
    with pytest.raises(ValueError):
        default.helicity_amplitudes(["heft"], np.zeros(15))
    with pytest.raises(ValueError):
        default.form_factors("charm", s=S, t=T)
    with pytest.raises(ValueError):
        pp_hj.Calculator(threads=0)
    with pytest.raises(ValueError):
        pp_hj.Calculator(precision_target=-1.0)
    # The deterministic work budget of the electroweak points.
    with pytest.raises(ValueError, match="work budget"):
        pp_hj.Calculator(default.parameters, work_budget=0)
    with pytest.raises(OverflowError):
        pp_hj.Calculator(default.parameters, work_budget=-1)
    assert default.work_budget == 15000
    assert pp_hj.Calculator(default.parameters, work_budget=2000).work_budget == 2000
    # The electroweak quantities need a bank.
    no_bank = pp_hj.Calculator(default_banks=False)
    with pytest.raises(ValueError):
        no_bank.evaluate(s=[S], t=[T], terms=["ew2"])
    assert not no_bank.ew_ready


def test_inputs_must_be_real(default):
    momenta = pp_hj.check_momenta()
    with pytest.raises(ValueError, match="complex"):
        default.evaluate(momenta.astype(np.complex128), terms=["heft2"])
    with pytest.raises(ValueError, match="bool"):
        default.evaluate(np.ones((4, 4), dtype=bool), terms=["heft2"])
    with pytest.raises(ValueError, match="complex"):
        default.evaluate(s=np.array([S + 0j]), t=[T], terms=["heft2"])
    with pytest.raises(ValueError, match="bool"):
        default.evaluate(s=True, t=[T], terms=["heft2"])
    with pytest.raises(ValueError, match="complex"):
        default.evaluate(s=[S], t=[T], terms=["heft2"], alpha_s=[0.1 + 0j])
    with pytest.raises(ValueError, match="bool"):
        default.evaluate(s=[S], t=[T], terms=["heft2"], helicity=True)
    # Integers are fine (and helicity 1 is the configuration --+).
    by_int = default.evaluate(s=[int(S)], t=[T], terms=["heft2"], helicity=1)["heft2"]
    by_pattern = default.evaluate(s=[S], t=[T], terms=["heft2"], helicity="--+")["heft2"]
    assert by_int == by_pattern
    for mh in (1000.0, 2000.0, -1.0, float("nan"), float("inf")):
        with pytest.raises(ValueError):
            pp_hj.check_momenta(mh)
    assert np.all(np.isfinite(pp_hj.check_momenta(999.0)))


def test_lazy_electroweak_engine():
    calc = pp_hj.Calculator(threads=2)
    s, t, u = random_points(300, seed=3)
    calc.evaluate(s=s, t=t, u=u, terms=["heft2", "top2", "top_heft"])
    calc.form_factors("top", s=s[:10], t=t[:10])
    assert not calc.ew_ready and not calc.bank_ready
    calc.evaluate(s=[S], t=[T], terms=["ew2"])
    assert calc.ew_ready and calc.bank_ready


@pytest.mark.native("thread pools (the browser build takes threads=4 as 1: tests/wasm)")
def test_threads_give_identical_numbers(default):
    s, t, u = random_points(2000, seed=7)
    terms = ["heft2", "top2", "top_heft"]
    parallel = pp_hj.Calculator(default.parameters, threads=4)
    a = default.evaluate(s=s, t=t, u=u, terms=terms)
    b = parallel.evaluate(s=s, t=t, u=u, terms=terms)
    for term in terms:
        assert np.array_equal(a[term], b[term])
    status = pp_hj.licence_status()
    assert parallel.ew_threads == (4 if status["licensed"] else 1)


UNLICENSED_CHILD = r"""
import json, numpy as np, pp_hj
status = pp_hj.licence_status()
calc = pp_hj.Calculator(pp_hj.Parameters(aewm1="132.2319", mh="125.09", mt="173", ymt="173"), threads=4, precision_target=1e-10)
rng = np.random.default_rng(5)
s = np.exp(rng.uniform(np.log(150.0**2), np.log(3000.0**2), 1000))
c = rng.uniform(-0.9, 0.9, 1000)
mh2 = 125.09**2
t = -(s - mh2) * (1 - c) / 2
u = -(s - mh2) * (1 + c) / 2
heft_top = calc.evaluate(s=s, t=t, u=u, terms=["heft2", "top2"])
ew = calc.evaluate(s=[1.0e6], t=[-2.95745822106593405e5], terms=["ew2", "ew_heft"])
print("RESULT " + json.dumps({
    "licensed": status["licensed"],
    "max_threads": status["max_threads"],
    "ew_threads": calc.ew_threads,
    "threads": calc.threads,
    "warnings": calc.warnings,
    "heft_sum": float(heft_top["heft2"].sum()),
    "ew2": float(ew["ew2"][0]),
    "ew_heft": float(ew["ew_heft"][0]),
}))
"""


def child_result(result):
    lines = [l for l in result.stdout.splitlines() if l.startswith("RESULT ")]
    assert result.returncode == 0 and lines, (
        f"child failed with {result.returncode}:\n{result.stdout}\n{result.stderr}"
    )
    return json.loads(lines[-1][len("RESULT "):])


@pytest.mark.native("a child process without a Symbolica licence")
def test_threads_without_a_licence_fall_back_to_one_electroweak_thread():
    # A private lock directory: independent of this process's own Symbolica use.
    unlicensed = child_result(run_python(UNLICENSED_CHILD, unlicensed_environment()))
    print(json.dumps(unlicensed, indent=1))
    assert not unlicensed["licensed"]
    assert unlicensed["max_threads"] == 1
    assert unlicensed["threads"] == 4 and unlicensed["ew_threads"] == 1
    assert any("not licensed" in w for w in unlicensed["warnings"])
    assert relative(unlicensed["ew2"], EW2) < GRID_RATIO_SHIFT
    assert relative(unlicensed["ew_heft"], EW_HEFT) < GRID_RATIO_SHIFT


@pytest.mark.native("a child process with a Symbolica licence")
def test_threads_with_a_licence():
    import os

    if "SYMBOLICA_LICENSE" not in os.environ:
        pytest.skip("SYMBOLICA_LICENSE is not set")
    licensed = child_result(run_python(UNLICENSED_CHILD, dict(os.environ)))
    assert licensed["licensed"] and licensed["ew_threads"] == 4
    assert licensed["warnings"] == []
    assert relative(licensed["ew2"], EW2) < GRID_RATIO_SHIFT


@pytest.mark.native("growing a grid needs file locks")
def test_bank_management(tmp_path):
    # grow_bank is grow_grid under its earlier name; the grown layer is a scratch directory
    calc = pp_hj.Calculator(grow_bank=True, grown_dir=tmp_path / "grown", precision_target=1e-6)
    assert calc.grows_grid
    sources = calc.bank_sources()
    assert len(sources) >= 2
    assert {s["family"] for s in sources} == {"planar", "nonplanar"}
    stats = calc.bank_statistics()
    assert [s["family"] for s in stats] == ["planar", "nonplanar"]
    assert all(s["records"] >= 1177 for s in stats)
    assert calc.grown_records() == (0, 0)
    first = calc.evaluate(s=[3.3e5], t=[-1.1e5], terms=["ew2"])["ew2"][0]
    planar, nonplanar = calc.grown_records()
    assert planar + nonplanar > 0
    # written into the grown layer when the evaluation returned
    layer = sum(pp_hj.verify_bank(p)["live_records"] for p in (tmp_path / "grown").glob("grown_*.pphj"))
    assert layer == planar + nonplanar
    assert calc.save_grid()["electroweak"] == []
    saved = calc.save_grown(tmp_path, "job0")
    assert sum(entry["records"] for entry in saved) == planar + nonplanar
    appended = calc.append_grown(tmp_path, "shared")
    assert sum(entry["appended"] for entry in appended) == planar + nonplanar
    for entry in saved:
        report = pp_hj.verify_bank(entry["path"], deep=True)
        assert report["live_records"] == entry["records"]
    merged = pp_hj.merge_banks([str(tmp_path / "job0_planar.pphj"),
                                str(tmp_path / "shared_planar.pphj")], tmp_path, "merged")
    assert len(merged) == 1 and merged[0]["path"].endswith("merged_planar.pphj")
    # A calculator on the grown records alone serves the same point.
    reader = pp_hj.Calculator(default_banks=False, precision_target=1e-6,
                              banks=[tmp_path / "job0_planar.pphj",
                                     tmp_path / "job0_nonplanar.pphj"])
    again = reader.evaluate(s=[3.3e5], t=[-1.1e5], terms=["ew2"])["ew2"][0]
    assert relative(again, first) < 1e-5
    # Loading a bank file into a running calculator, and the shipped files verify.
    loaded = reader.load_bank(REPOSITORY / "data" / "cache" / "planar.pphj")
    assert loaded[0]["records_in_file"] >= 1177
    assert pp_hj.verify_bank(REPOSITORY / "data" / "cache" / "nonplanar.pphj")["live_records"] >= 1177
    path = tmp_path / "all_planar.pphj"
    assert calc.save_bank("planar", path)["records"] == stats[0]["records"] + planar


# The QCD plugin's validation point (pphj_validation_results.txt) and card.
QCD_MOMENTA = np.array(
    [
        [500.0, 0.0, 0.0, 500.0],
        [500.0, 0.0, 0.0, -500.0],
        [5.0781249999999989e2, 1.0919109249939791e2, 4.3788030840236956e2, -1.9643491540070883e2],
        [4.9218750000000011e2, -1.0919109249939793e2, -4.3788030840236962e2, 1.9643491540070877e2],
    ]
)


def test_qcd_one_loop_validation_numbers():
    # The printed numbers were produced with MT = ymt = 173.0547 (not the card's
    # 173.05466381079324, which moves them by -2.6e-7..-5.4e-7).
    parameters = pp_hj.Parameters(
        aewm1=OLD_AEWM1, mh="125", mt="173.0547", ymt="173.0547", mb="4.2", ymb="4.2"
    )
    calculator = pp_hj.Calculator(parameters, qcd=pp_hj.QcdOptions())
    expected = {
        "g g > h g": 1.1760899905579926e-3,
        "d d~ > h g": 7.6556204223734661e-5,
        "d g > h d": 2.9512722165391040e-4,
        "g d > h d": 4.8478304668049021e-5,
    }
    for process, value in expected.items():
        result = calculator.evaluate(QCD_MOMENTA[None], terms=["top2"], process=process)
        assert relative(result["top2"][0], value) < 1e-12, process


def test_qcd_options_defaults_and_unavailable_two_loop():
    options = pp_hj.QcdOptions(nf=4, output="laurent:1", mass_scheme="on-shell")
    assert options.nf == 4 and options.output == "laurent:1"
    assert options.mass_scheme == "on-shell" and options.yukawa_scheme == "msbar"
    assert "QcdOptions(nf=4" in repr(options)
    # the repr is valid input, also with per-quark schemes; inputs() uses the same names
    mixed = pp_hj.QcdOptions(mu_m=80.0, mass_scheme="on-shell", bottom_mass_scheme="msbar", output="remainder")
    for o in (options, mixed, pp_hj.QcdOptions()):
        again = eval(repr(o), {"QcdOptions": pp_hj.QcdOptions})
        assert repr(again) == repr(o)
    assert mixed.bottom_mass_scheme == "msbar" and mixed.bottom_yukawa_scheme == "msbar"
    echoed = pp_hj.Calculator(qcd=mixed).inputs()["qcd"]
    assert {k: echoed[k] for k in ("mass_scheme", "yukawa_scheme", "bottom_mass_scheme", "bottom_yukawa_scheme")} == {
        "mass_scheme": "on-shell", "yukawa_scheme": "msbar", "bottom_mass_scheme": "msbar", "bottom_yukawa_scheme": "msbar"}
    # every echoed key is a keyword of QcdOptions and round-trips (mu_m only when it is set,
    # mu_r only when it is one value)
    for options_in in (pp_hj.QcdOptions(), options, mixed, pp_hj.QcdOptions(mu_r=250.0, mu_m=91.0, nf=3)):
        echo = pp_hj.Calculator(qcd=options_in).inputs()["qcd"]
        again = pp_hj.QcdOptions(**echo)
        assert pp_hj.Calculator(qcd=again).inputs()["qcd"] == echo, (echo, repr(again))
    assert "mu_m" not in pp_hj.Calculator().inputs()["qcd"]
    assert pp_hj.QcdOptions(**echoed).bottom_mass_scheme == "msbar"
    with pytest.raises(ValueError):
        pp_hj.QcdOptions(output="orders:3,0")
    # QCD options do not change the masses: one default parameter set.
    calculator = pp_hj.Calculator(qcd=pp_hj.QcdOptions())
    plain = pp_hj.Calculator()
    for c in (calculator, plain):
        assert c.parameters.mh == 125.0
        assert abs(c.parameters.mt / (125.0 * (23.0 / 12.0) ** 0.5) - 1.0) < 3e-16
        inputs = c.inputs()
        assert inputs["MH"] == 125.0 and inputs["MB"] == 4.2 and inputs["qcd"]["nf"] == 5
        assert inputs["qcd"]["mu_r"] == 125.0
    s, t = np.array([1.0e6]), np.array([-3.0e5])
    for process in ("g g > h g", "d g > h d"):
        alone = plain.evaluate(s=s, t=t, terms=["top2"], process=process)["top2"]
        together = plain.evaluate(s=s, t=t, terms=["top2", "|bottom|^2"], process=process)["top2"]
        assert np.array_equal(alone, together)
        assert np.array_equal(alone, calculator.evaluate(s=s, t=t, terms=["top2"], process=process)["top2"])
    values = calculator.evaluate(s=s, t=t, terms=["|qcd1l|^2", "2Re(top HEFT*)"], process="u~ g > h u~")
    assert values["|qcd1l|^2"][0] > 0.0
    # off the nodes of the QCD banks the two-loop pieces need a transport (about a second
    # with the kernel): with transports switched off they are refused
    nodes_only = pp_hj.Calculator(qcd=pp_hj.QcdOptions(), qcd_region="nodes")
    with pytest.raises(pp_hj.UnsupportedError, match="not a stored node"):
        nodes_only.evaluate(s=s, t=t, terms=["2Re((ytqcd+ytmt) top*)"], process="d g > h d")
    plugin = calculator.qcd_form_factors("bottom", s=s, t=t, process="d d~ > h g", eps_order=2, plugin=True)
    assert plugin["values"].shape == (1, 2) and plugin["values"][0, 0] == plugin["values"][0, 1]
    assert plugin["errors"][0, 0] < 1e-10 * abs(plugin["values"][0, 0])
    gg = calculator.qcd_form_factors("top", s=s, t=t)
    assert gg["values"].shape == (1, 4)


def test_qcd_scale_per_point_massless_bottom_and_flavour_warning(tmp_path):
    s = np.array([1.0e6, 9.0e4, 2.25e6])
    t = np.array([-2.9575258459929121e5, -3.9e4, -3.3e5])
    scales = np.array([62.5, 125.0, 250.0])
    eps1 = pp_hj.QcdOptions(output="orders:1,0", nf=4)
    base = pp_hj.Calculator(qcd=eps1)
    per_point = base.evaluate(s=s, t=t, terms=["top2"], process="d d~ > h g", mu_r=scales, detailed=True)
    # a per-point scale is not one input: the echo leaves mu_r out, and is valid input
    assert "mu_r" not in per_point["inputs"]["qcd"]
    assert pp_hj.QcdOptions(**per_point["inputs"]["qcd"]).nf == 4
    for i, mu in enumerate(scales):
        fixed = pp_hj.Calculator(qcd=pp_hj.QcdOptions(output="orders:1,0", nf=4, mu_r=float(mu)))
        value = fixed.evaluate(s=s, t=t, terms=["top2"], process="d d~ > h g")["top2"][i]
        assert per_point["values"]["top2"][i] == value
    constant = base.evaluate(s=s, t=t, terms=["top2"], process="d d~ > h g", mu_r=250.0)["top2"]
    assert constant[2] == per_point["values"]["top2"][2]
    with pytest.raises(ValueError):
        base.evaluate(s=s, t=t, terms=["top2"], process="d d~ > h g", mu_r=[125.0])
    # MB = 0: the bottom loop vanishes.
    massless = pp_hj.Calculator(pp_hj.Parameters(mb=0))
    assert np.all(massless.evaluate(s=s, t=t, terms=["|bottom|^2"], process="d g > h d")["|bottom|^2"] == 0.0)
    # A bottom-mass piece at nf = 5 records one warning; at nf = 4 none.
    assert not [w for w in base.warnings if "nf = 5" in w]
    five = pp_hj.Calculator()
    five.evaluate(s=s, t=t, terms=["|top+bottom|^2"], process="d g > h d")
    five.evaluate(s=s, t=t, terms=["2Re(bottom top*)"], process="g g > h g")
    warnings = [w for w in five.warnings if "nf = 5" in w]
    assert len(warnings) == 1 and "double counting" in warnings[0]
    # A card's MU_R and PPHJ_nf.
    card = tmp_path / "param_card.dat"
    card.write_text("Block LOOP\n    1 2.5e+02 # MU_R\nBlock PPHJ\n  10010 4.00000033e+00 # PPHJ_nf\n")
    options = pp_hj.QcdOptions.from_param_card(card)
    assert options.mu_r == 250.0 and options.nf == 4
    assert pp_hj.QcdOptions.from_param_card(card, nf=5).nf == 5


def test_qcd_two_loop_at_grid_nodes_and_the_output_setting():
    banks = [str(REPOSITORY / "data" / "cache" / "qcd")]
    s = np.array([998001.0, 1005.0**2])
    t = np.array([-653280.04, -(1005.0**2 - 15625.0) * 535.0 / 1400.0])
    term = "2Re((ytqcd+ytmt) top*)"

    def evaluate(**options):
        calculator = pp_hj.Calculator(qcd=pp_hj.QcdOptions(**options), qcd_banks=banks)
        return calculator.evaluate(s=s, t=t, terms=[term], process="g d > h d")[term]

    orders = evaluate(output="orders")
    remainder = evaluate(output="remainder")
    assert np.all(np.isfinite(orders)) and np.all(np.isfinite(remainder))
    assert np.all(np.abs(orders - remainder) > 1e-6 * np.abs(orders))
    # [2Re(A2 A1*)]_0 = sum over the order pairs of the plugin's output
    laurent = evaluate(output="laurent:0")
    pairs = sum(evaluate(output=f"orders:{a},{-a}") for a in range(3))
    assert np.allclose(laurent, pairs, rtol=1e-12, atol=0.0)
    options = pp_hj.QcdOptions(mu_m=80.0, output="remainder")
    assert options.mu_m == 80.0 and "mu_m=80.0" in repr(options)
    shifted = evaluate(mu_m=80.0, output="remainder")
    assert not np.array_equal(shifted, remainder)
    calculator = pp_hj.Calculator(qcd=options, qcd_banks=banks)
    assert calculator.inputs()["qcd"]["mu_m"] == 80.0
    form_factors = calculator.qcd_form_factors("ytqcd", s=s, t=t, process="d g > h d", remainder=True, plugin=True)
    assert form_factors["values"].shape == (2, 2) and all(f is None for f in form_factors["failures"])
    with pytest.raises(pp_hj.UnsupportedError, match="not defined"):
        calculator.evaluate(s=s, t=t, terms=["|ytqcd|^2"], process="d g > h d")
    nodes_only = pp_hj.Calculator(qcd=options, qcd_banks=banks, qcd_region="nodes")
    with pytest.raises(pp_hj.UnsupportedError, match="not a stored node"):
        nodes_only.evaluate(s=[1.0e6], t=[-3.0e5], terms=[term], process="d g > h d")


def test_qcd_transport_budget_and_error_classes():
    assert issubclass(pp_hj.BudgetError, pp_hj.TransportError)
    assert issubclass(pp_hj.TransportError, pp_hj.CacheError)
    assert issubclass(pp_hj.MissingBankError, pp_hj.CacheError)
    banks = [str(REPOSITORY / "data" / "cache" / "qcd")]
    # g g > H g at one loop beyond eps^0 needs the one-loop masters: off the grid's nodes a
    # transport, which a millisecond's wall-clock cap stops for that point on the general
    # route (whose exact stages take longer than that; a one-loop kernel transport can end
    # within a millisecond)
    s = np.array([998001.0, 1.0e6])
    t = np.array([-(998001.0 - 15625.0) * 403.0 / 1400.0, -3.0e5])
    eps1 = pp_hj.QcdOptions(output="orders:1,0")
    tight = pp_hj.Calculator(qcd=eps1, qcd_banks=banks, qcd_transport="general", qcd_transport_seconds=1e-3)
    with pytest.raises(pp_hj.BudgetError, match="qcd_transport_seconds"):
        tight.evaluate(s=s, t=t, terms=["top2"], process="g g > h g")
    detailed = tight.evaluate(s=s, t=t, terms=["top2"], process="g g > h g", detailed=True)
    assert detailed["failures"][0] is None and np.isfinite(detailed["values"]["top2"][0])
    assert "budget" in detailed["failures"][1] and "sqrt(s) = 1000.000000 GeV" in detailed["failures"][1]
    # the default budget lets it through; the charts are deterministic
    default = pp_hj.Calculator(qcd=eps1, qcd_banks=banks)
    values = default.evaluate(s=s, t=t, terms=["top2"], process="g g > h g")["top2"]
    assert np.all(np.isfinite(values))
    charted = pp_hj.Calculator(qcd=eps1, qcd_banks=banks, qcd_transport_charts=20, qcd_transport_seconds=600.0)
    assert np.array_equal(charted.evaluate(s=s, t=t, terms=["top2"], process="g g > h g")["top2"], values)
    # the general route gives the same values within their estimates
    general = pp_hj.Calculator(qcd=eps1, qcd_banks=banks, qcd_transport="general")
    other = general.evaluate(s=s, t=t, terms=["top2"], process="g g > h g", detailed=True)
    mine = default.evaluate(s=s, t=t, terms=["top2"], process="g g > h g", detailed=True)
    for k in range(2):
        difference = abs(other["values"]["top2"][k] - mine["values"]["top2"][k])
        assert difference <= other["errors"]["top2"][k] + mine["errors"]["top2"][k]
    for bad in ({"qcd_transport_charts": 0}, {"qcd_transport_seconds": 0.0}, {"qcd_transport": "fast"}):
        with pytest.raises(ValueError):
            pp_hj.Calculator(**bad)
