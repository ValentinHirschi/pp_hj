//! The full chain against the old code's exact-mode cache: cached DiffExp vectors ->
//! evaluator #1 -> evaluator #2 -> the cached form factors (final amplitude files), at
//! sqrt(s) = 1000 GeV, mt = 173.0547, mb = 0, for g g > H g, q q~ > H g and q g > H q at
//! one and two loops.

mod qcd_support;

use std::collections::HashMap;

use pp_hj::qcd_amplitude::coefficients::{AmplitudeSet, CompiledAmplitude, CounterTermSettings, QcdPiece, QcdPoint};
use pp_hj::qcd_amplitude::data::DiffExpVectorRecord;
use pp_hj::qcd_amplitude::labels::MassLabel;
use pp_hj::qcd_amplitude::masters::{DiffExpVector, MasterRules, MasterValues};
use pp_hj::symbolica::domains::float::{Complex, Float, Real, RealLike, SingleFloat};
use pp_hj::symbolica::domains::rational::Rational;
use qcd_support::{old_code_he, rational, read};

#[derive(serde::Deserialize, Debug)]
struct CachedTerm {
    ff: u8,
    piece: String,
    eps: i32,
    log_mu: u32,
    nq: u32,
    kmos: u32,
    kyos: u32,
    re: f64,
    im: f64,
}

/// The masters of the cached point `hash` (top loop) in MPFR.
fn masters(hash: &str, p: &Float) -> (MasterValues<Float>, [Rational; 3]) {
    let rules = MasterRules::shared().unwrap();
    let one: DiffExpVectorRecord = read(&format!("cache_1L_{hash}.json.gz"));
    let two: DiffExpVectorRecord = read(&format!("cache_2L_{hash}.json.gz"));
    let v1 = DiffExpVector::from_record(&one, p).unwrap();
    let v2 = DiffExpVector::from_record(&two, p).unwrap();
    assert_eq!(v1.point, v2.point);
    let mut m = rules.one_loop(&v1, MassLabel::Top).unwrap();
    m.extend(rules.two_loop(&v2, MassLabel::Top).unwrap());
    (m, v1.point)
}

/// Key: (ff, piece, eps, log_mu, nq, kmos, kyos).
type Key = (u8, String, i32, u32, u32, u32, u32);

/// Our coefficients in the cache's form (powers of log(mu) with mu in GeV, linear terms in
/// nq, Kmos, Kyos).
fn ours(set: AmplitudeSet, loops: u8, point: &QcdPoint, m: &MasterValues<Float>, p: &Float) -> HashMap<Key, Complex<f64>> {
    let amp = CompiledAmplitude::shared(set, loops).unwrap();
    // our series are in L = ln(mu^2/mH^2) = l - ln(mH^2), l = ln(mu^2/GeV^2)
    let shift = -p.from_rational(&point.mh2).log();
    let pieces: &[QcdPiece] = if loops == 1 { &[QcdPiece::Top] } else { &[QcdPiece::TopQcd, QcdPiece::TopTopBubble] };
    let mut out = HashMap::new();
    for &piece in pieces {
        let name = if loops == 1 { "ytqcd" } else { piece.plugin_name() };
        let settings = [
            (0u32, 0u32, 0u32, CounterTermSettings { nf: 0, mass_on_shell: false, yukawa_on_shell: false }),
            (1, 0, 0, CounterTermSettings { nf: 1, mass_on_shell: false, yukawa_on_shell: false }),
            (0, 1, 0, CounterTermSettings { nf: 0, mass_on_shell: true, yukawa_on_shell: false }),
            (0, 0, 1, CounterTermSettings { nf: 0, mass_on_shell: false, yukawa_on_shell: true }),
        ];
        let in_l = |r: pp_hj::qcd_amplitude::coefficients::PieceFormFactors<Float>| -> Vec<_> {
            r.values.iter().map(|s| s.shift_log(&shift)).collect()
        };
        let base = in_l(amp.evaluate(piece, point, m, &settings[0].3, p).unwrap());
        for (nq, kmos, kyos, s) in &settings {
            let r = in_l(amp.evaluate(piece, point, m, s, p).unwrap());
            for (ff, series) in r.iter().enumerate() {
                for (k, row) in series.c.iter().enumerate() {
                    for (n, v) in row.iter().enumerate() {
                        let mut v = v.clone();
                        if (*nq, *kmos, *kyos) != (0, 0, 0) {
                            v = v - base[ff].c[k][n].clone();
                        }
                        // l = ln(mu^2) = 2 log(mu)
                        let scale = 2f64.powi(n as i32);
                        let z = Complex::new(v.re.to_f64() * scale, v.im.to_f64() * scale);
                        out.insert(((ff + 1) as u8, name.to_string(), series.lo + k as i32, n as u32, *nq, *kmos, *kyos), z);
                    }
                }
            }
        }
    }
    out
}

fn check(set: AmplitudeSet, loops: u8, cache_point: &str, ff_file: &str, t: &str) -> (f64, f64, usize) {
    let p = Float::new(320);
    let (m, normalised) = if cache_point == "423f-swapped" {
        // the masters of the (s, t) point relabelled for (s, u)
        let (m, n) = masters("423f", &p);
        let _ = n;
        let (_, n_u) = masters("984e", &p);
        (m.swap_tu(), n_u)
    } else {
        masters(cache_point, &p)
    };
    let mt2 = rational("299479291920899965389060000000001/10000000000000000000000000000");
    let point = QcdPoint { s: rational("1000000"), t: rational(t), mh2: rational("15625"), mt2: mt2.clone(), mb2: Rational::zero() };
    let np = point.master_point(&mt2);
    if cache_point != "423f-swapped" {
        assert_eq!(np, normalised, "the cached integrals belong to the point");
    }
    let reference: Vec<CachedTerm> = read(ff_file);
    let ours = ours(set, loops, &point, &m, &p);
    // scale per (ff, piece): largest reference coefficient
    let mut scale: HashMap<(u8, String), f64> = HashMap::new();
    for r in &reference {
        let e = scale.entry((r.ff, r.piece.clone())).or_insert(0.0);
        *e = e.max(r.re.hypot(r.im));
    }
    let mut worst_rel = 0.0f64;
    let mut worst_small = 0.0f64;
    let mut seen = std::collections::HashSet::new();
    for r in &reference {
        let key: Key = (r.ff, r.piece.clone(), r.eps, r.log_mu, r.nq, r.kmos, r.kyos);
        seen.insert(key.clone());
        let z = ours.get(&key).copied().unwrap_or(Complex::new(0.0, 0.0));
        let d = (z.re - r.re).hypot(z.im - r.im);
        let size = r.re.hypot(r.im);
        let s = scale[&(r.ff, r.piece.clone())];
        if size > 1e-12 * s {
            let rel = d / size;
            worst_rel = worst_rel.max(rel);
            if rel > 1e-12 {
                eprintln!("{set:?} {loops}L {key:?}: ours ({:e}, {:e}) cache ({:e}, {:e}) rel {rel:e}", z.re, z.im, r.re, r.im);
            }
        } else {
            // a residue of a cancellation (zero in exact arithmetic): compare on the scale
            // (the spurious eps^-3 and log^3 terms: the cache holds the old code's rounding
            // residues, up to 1e-29 absolute; ours are smaller)
            worst_small = worst_small.max(d / s);
            worst_small = worst_small.max(z.re.hypot(z.im) / s);
        }
    }
    // our coefficients absent from the cache must vanish on the scale of the form factor
    for (key, z) in &ours {
        if !seen.contains(key) {
            if let Some(s) = scale.get(&(key.0, key.1.clone())) {
                worst_small = worst_small.max(z.re.hypot(z.im) / s);
                if z.re.hypot(z.im) / s > 1e-20 {
                    eprintln!("{set:?} {loops}L extra {key:?}: ({:e}, {:e}) scale {s:e}", z.re, z.im);
                }
            }
        }
    }
    (worst_rel, worst_small, reference.len())
}

const T_VALIDATION: &str = "-14787629229964563/50000000000";
const U_VALIDATION: &str = "-68862241540070879/100000000000";

#[test]
fn chain_reproduces_the_cached_form_factors() {
    let cases = [
        (AmplitudeSet::Qqhg1, 1, "423f", "ff_1L_qqhg1_dc3a.json.gz", T_VALIDATION),
        (AmplitudeSet::Qqhg2, 1, "423f", "ff_1L_qqhg2_dc3a.json.gz", T_VALIDATION),
        (AmplitudeSet::Qqhg2, 1, "984e", "ff_1L_qqhg2_dbda.json.gz", U_VALIDATION),
        (AmplitudeSet::Gghg, 1, "423f", "ff_1L_gghg_dc3a.json.gz", T_VALIDATION),
        (AmplitudeSet::Qqhg1, 2, "423f", "ff_2L_qqhg1_dc3a.json.gz", T_VALIDATION),
        (AmplitudeSet::Qqhg2, 2, "423f", "ff_2L_qqhg2_dc3a.json.gz", T_VALIDATION),
        (AmplitudeSet::Qqhg2, 2, "984e", "ff_2L_qqhg2_dbda.json.gz", U_VALIDATION),
        (AmplitudeSet::Gghg, 2, "423f", "ff_2L_gghg_dc3a.json.gz", T_VALIDATION),
    ];
    let mut failures = Vec::new();
    for (set, loops, cache, file, t) in cases {
        let (rel, small, n) = check(set, loops, cache, file, t);
        eprintln!("{set:?} {loops}L {file}: {n} coefficients, worst relative {rel:.2e}, worst residue/scale {small:.2e}");
        if rel > 1e-13 || small > 1e-16 {
            failures.push(format!("{file}: {rel:e} {small:e}"));
        }
    }
    assert!(failures.is_empty(), "{failures:?}");
}

/// The masters of the point (s, t) relabelled with `swap_tu` serve the point (s, u): the
/// q g > H q form factors at (s, u) from the (s, t) masters reproduce the cache at (s, u).
/// (The cached u differs from mH^2 - s - t by 5e-11 GeV^2, a relative 7e-17.)
#[test]
fn relabelled_masters_serve_the_crossed_point() {
    for (loops, file) in [(1, "ff_1L_qqhg2_dbda.json.gz"), (2, "ff_2L_qqhg2_dbda.json.gz")] {
        let (rel, small, n) = check(AmplitudeSet::Qqhg2, loops, "423f-swapped", file, U_VALIDATION);
        eprintln!("relabelled {loops}L: {n} coefficients, worst relative {rel:.2e}, residue/scale {small:.2e}");
        assert!(rel < 1e-13 && small < 1e-16, "{rel} {small}");
    }
}

#[derive(serde::Deserialize)]
struct OracleProcess {
    process: String,
    amplitude: String,
    s: String,
    t: String,
    form_factors: HashMap<String, HashMap<String, HashMap<String, Vec<[f64; 2]>>>>,
}

#[derive(serde::Deserialize)]
struct OracleFixture {
    inputs: HashMap<String, String>,
    processes: Vec<OracleProcess>,
}

/// All eight pieces (one-loop yt, yb; ytqcd, ytmt, ytmb, ybqcd, ybmb, ybmt) through the full
/// chain at the validation point in top-bottom mode, against the old worker's form factors
/// (ORACLE workstream): top masters from the cache, bottom masters transported by the old
/// worker, He from one-loop products in the old code's normalisation (test-only,
/// [`old_code_he`]). Includes the crossed orientations (t <-> u).
#[test]
fn all_pieces_match_the_old_worker_at_the_validation_point() {
    let p = Float::new(320);
    let fixture: OracleFixture = read("oracle_validation_topbottom.json.gz");
    let rules = MasterRules::shared().unwrap();
    let mt = rational(&fixture.inputs["mt"]);
    let mb = rational(&fixture.inputs["mb"]);
    let (mt2, mb2) = (&mt * &mt, &mb * &mb);
    let (top, _) = masters("423f", &p);
    let one_b: DiffExpVectorRecord = read("cache_1L_2d6b.json.gz");
    let two_b: DiffExpVectorRecord = read("cache_2L_2d6b.json.gz");
    let mut bottom = rules.one_loop(&DiffExpVector::from_record(&one_b, &p).unwrap(), MassLabel::Bottom).unwrap();
    bottom.extend(rules.two_loop(&DiffExpVector::from_record(&two_b, &p).unwrap(), MassLabel::Bottom).unwrap());
    let s = rational("1000000");
    let mh2 = rational("15625");
    let t = rational(T_VALIDATION);
    assert_eq!(DiffExpVector::from_record(&one_b, &p).unwrap().point, [&s / &mb2, &t / &mb2, &mh2 / &mb2]);
    let he = MasterValues::he(&top, &bottom, &mt2, &mb2, rules.he_factors()).unwrap();
    let mut all = top.clone();
    all.extend(bottom);
    all.extend(he);
    let all = old_code_he(&all, &mt2, &mb2);
    let yt: f64 = fixture.inputs["yt"].parse().unwrap();
    let yb: f64 = fixture.inputs["yb"].parse().unwrap();
    // L = ln(mu^2/mH^2) at the fixture's mu = 125
    let l = (125f64 * 125.0 / 15625.0).ln();
    let settings = CounterTermSettings::default();
    let mut worst: HashMap<String, f64> = HashMap::new();
    for proc in &fixture.processes {
        let set = match proc.amplitude.as_str() {
            "gghg" => AmplitudeSet::Gghg,
            "qqhg1" => AmplitudeSet::Qqhg1,
            "qqhg2" => AmplitudeSet::Qqhg2,
            other => panic!("{other}"),
        };
        let fudge = if set == AmplitudeSet::Gghg { 1.0 / (2.0 * 2f64.sqrt()) } else { 1.0 / 2f64.sqrt() };
        let point = QcdPoint { s: rational(&proc.s), t: rational(&proc.t), mh2: mh2.clone(), mt2: mt2.clone(), mb2: mb2.clone() };
        let crossed = point.t != t;
        let m = if crossed { all.swap_tu() } else { all.clone() };
        for (loops, name, piece) in [
            (1u8, "yt", QcdPiece::Top),
            (1, "yb", QcdPiece::Bottom),
            (2, "ytqcd", QcdPiece::TopQcd),
            (2, "ytmt", QcdPiece::TopTopBubble),
            (2, "ytmb", QcdPiece::TopBottomBubble),
            (2, "ybqcd", QcdPiece::BottomQcd),
            (2, "ybmb", QcdPiece::BottomBottomBubble),
            (2, "ybmt", QcdPiece::BottomTopBubble),
        ] {
            let amp = CompiledAmplitude::shared(set, loops).unwrap();
            let r = amp.evaluate(piece, &point, &m, &settings, &p).unwrap();
            let y = if name.starts_with("yt") { yt } else { yb };
            let reference = &proc.form_factors[if loops == 1 { "one_loop" } else { "two_loop" }][name];
            // scale of the piece: largest form factor over the orders
            let mut scale = 0.0f64;
            for v in reference.values() {
                for z in v {
                    scale = scale.max(z[0].hypot(z[1]));
                }
            }
            for (order, values) in reference {
                let order: i32 = order.parse().unwrap();
                for (ff, z) in values.iter().enumerate() {
                    let series = &r.values[ff];
                    let mut ours = Complex::new(0.0, 0.0);
                    for n in 0..series.c[0].len() {
                        if let Some(c) = series.get(order, n) {
                            let w = l.powi(n as i32) * y * fudge;
                            ours = ours + Complex::new(c.re.to_f64() * w, c.im.to_f64() * w);
                        }
                    }
                    let d = (ours.re - z[0]).hypot(ours.im - z[1]) / scale.max(1e-300);
                    let key = format!("{} {name}", proc.process);
                    let e = worst.entry(key.clone()).or_insert(0.0);
                    *e = e.max(d);
                    if d > 1e-12 {
                        eprintln!("{key} eps^{order} FF{}: ours ({:e}, {:e}) old ({:e}, {:e}) diff/scale {d:e}", ff + 1, ours.re, ours.im, z[0], z[1]);
                    }
                }
            }
        }
    }
    let mut keys: Vec<_> = worst.keys().cloned().collect();
    keys.sort();
    let mut overall = 0.0f64;
    for k in keys {
        eprintln!("{k}: worst |difference| / scale {:.2e}", worst[&k]);
        overall = overall.max(worst[&k]);
    }
    assert!(overall < 1e-11, "{overall}");
}
