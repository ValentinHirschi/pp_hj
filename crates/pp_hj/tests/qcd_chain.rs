//! The full chain against the old code's exact-mode cache: cached DiffExp vectors ->
//! evaluator #1 -> evaluator #2 -> the cached form factors (final amplitude files), at
//! sqrt(s) = 1000 GeV, mt = 173.0547, mb = 0, for g g > H g, q q~ > H g and q g > H q at
//! one and two loops.

use std::collections::HashMap;
use std::io::Read;

use pp_hj::qcd_amplitude::coefficients::{AmplitudeSet, CompiledAmplitude, CounterTermSettings, QcdPiece, QcdPoint};
use pp_hj::qcd_amplitude::data::DiffExpVectorRecord;
use pp_hj::qcd_amplitude::labels::MassLabel;
use pp_hj::qcd_amplitude::masters::{DiffExpVector, MasterRules, MasterValues};
use pp_hj::symbolica::domains::float::{Complex, Float, RealLike};
use pp_hj::symbolica::domains::rational::Rational;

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

fn read<T: serde::de::DeserializeOwned>(name: &str) -> T {
    let path = format!("{}/tests/qcd_data/{name}", env!("CARGO_MANIFEST_DIR"));
    let bytes = std::fs::read(&path).unwrap_or_else(|e| panic!("{path}: {e}"));
    let mut text = String::new();
    flate2::read::GzDecoder::new(&bytes[..]).read_to_string(&mut text).unwrap();
    serde_json::from_str(&text).unwrap()
}

fn rational(text: &str) -> Rational {
    pp_hj::cache::parse_rational(text).unwrap()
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

/// Our coefficients in the cache's form (powers of log(mu), linear terms in nq, Kmos, Kyos).
fn ours(set: AmplitudeSet, loops: u8, point: &QcdPoint, m: &MasterValues<Float>, p: &Float) -> HashMap<Key, Complex<f64>> {
    let amp = CompiledAmplitude::shared(set, loops).unwrap();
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
        let base = amp.evaluate(piece, point, m, &settings[0].3, p).unwrap();
        for (nq, kmos, kyos, s) in &settings {
            let r = amp.evaluate(piece, point, m, s, p).unwrap();
            for (ff, series) in r.values.iter().enumerate() {
                for (k, row) in series.c.iter().enumerate() {
                    for (n, v) in row.iter().enumerate() {
                        let mut v = v.clone();
                        if (*nq, *kmos, *kyos) != (0, 0, 0) {
                            v = v - base.values[ff].c[k][n].clone();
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
