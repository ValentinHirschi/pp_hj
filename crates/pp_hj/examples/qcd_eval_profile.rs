//! Profile of the QCD evaluators: build time, size and memory of the compiled
//! coefficients, the time of evaluator #1 and #2 per arithmetic, and the precision of
//! each arithmetic against a 640-bit reference at the given points.
//!
//! ```text
//! cargo run --release --example qcd_eval_profile -- [<grid record dir>]
//! ```
//!
//! The shipped validation point and the shipped grid points above 1 TeV
//! (`tests/qcd_data/grid_<sqrt s>_<m>_*`) are always used; the optional directory holds
//! more converted boundary-grid records (`grid_{1L,2L}_{top,bottom}_<sqrt s>_<m>.json`).
//! Digits are `nan` where an arithmetic gives non-finite values.

use std::io::Read;
use std::time::Instant;

use pp_hj::qcd_amplitude::coefficients::{AmplitudeSet, CompiledAmplitude, CounterTermSettings, QcdPiece, QcdPoint};
use pp_hj::qcd_amplitude::data::DiffExpVectorRecord;
use pp_hj::qcd_amplitude::form_factors::{QcdFormFactorEvaluator, QcdRequest};
use pp_hj::qcd_amplitude::labels::MassLabel;
use pp_hj::qcd_amplitude::masters::{DiffExpVector, MasterRules, MasterValues};
use pp_hj::qcd_amplitude::numeric::{QcdReal, nan_max};
use pp_hj::symbolica::domains::float::{DoubleFloat, Float, RealLike};
use pp_hj::symbolica::domains::rational::Rational;

fn rss_mb() -> (f64, f64) {
    let status = std::fs::read_to_string("/proc/self/status").unwrap_or_default();
    let field = |name: &str| {
        status
            .lines()
            .find(|l| l.starts_with(name))
            .and_then(|l| l.split_whitespace().nth(1))
            .and_then(|v| v.parse::<f64>().ok())
            .map_or(0.0, |kb| kb / 1024.0)
    };
    (field("VmRSS:"), field("VmHWM:"))
}

fn rational(text: &str) -> Rational {
    pp_hj::cache::parse_rational(text).unwrap()
}

fn load(path: &str) -> DiffExpVectorRecord {
    let bytes = std::fs::read(path).unwrap_or_else(|e| panic!("{path}: {e}"));
    let text = if path.ends_with(".gz") {
        let mut t = String::new();
        flate2::read::GzDecoder::new(&bytes[..]).read_to_string(&mut t).unwrap();
        t
    } else {
        String::from_utf8(bytes).unwrap()
    };
    serde_json::from_str(&text).unwrap()
}

struct Case {
    name: String,
    point: QcdPoint,
    masters: MasterValues<Float>,
    has_bottom: bool,
}

fn masters_of(rules: &MasterRules, files: &[(&str, &str, MassLabel)], bits: u32) -> MasterValues<Float> {
    let p = Float::new(bits);
    let mut m = MasterValues::default();
    for (one, two, mass) in files {
        m.extend(rules.one_loop(&DiffExpVector::from_record(&load(one), &p).unwrap(), *mass).unwrap());
        m.extend(rules.two_loop(&DiffExpVector::from_record(&load(two), &p).unwrap(), *mass).unwrap());
    }
    m
}

fn main() {
    let dir = std::env::args().nth(1);
    let data = format!("{}/tests/qcd_data", env!("CARGO_MANIFEST_DIR"));

    // ---- build
    let (rss0, _) = rss_mb();
    let watch = Instant::now();
    let rules = MasterRules::new().expect("rules");
    let (rss1, _) = rss_mb();
    println!("evaluator #1: built in {:.2} s, RSS +{:.0} MB", watch.elapsed().as_secs_f64(), rss1 - rss0);
    println!("| set | loops | coefficients | instructions | roots | kernels | build (s) | RSS after (MB) |");
    println!("|---|---|---|---|---|---|---|---|");
    for set in AmplitudeSet::ALL {
        for loops in [1u8, 2] {
            let watch = Instant::now();
            let amp = CompiledAmplitude::shared(set, loops).expect("compile");
            let stats = amp.statistics();
            let (rss, _) = rss_mb();
            for (name, program) in amp.programs() {
                let (ops, operands) = program.size();
                eprintln!(
                    "  {} {loops}L {name}: {ops} operations, {operands} operands, {} constants, working stack {} values, program {:.1} MB",
                    set.name(),
                    program.constants(),
                    program.stack_size(),
                    program.bytes() as f64 / 1e6
                );
            }
            println!(
                "| {} | {loops} | {} | {} | {} | {} | {:.1} | {:.0} |",
                set.name(),
                stats.coefficients,
                stats.instructions,
                stats.roots,
                stats.kernels,
                watch.elapsed().as_secs_f64(),
                rss
            );
        }
    }

    // ---- points
    let mh2 = rational("15625");
    let mut cases = Vec::new();
    {
        let mt = rational("17305469999999999/100000000000000");
        let mb = rational("42000000000000001/10000000000000000");
        let point = QcdPoint {
            s: rational("1000000"),
            t: rational("-14787629229964563/50000000000"),
            mh2: mh2.clone(),
            mt2: &mt * &mt,
            mb2: &mb * &mb,
        };
        let top = (format!("{data}/cache_1L_423f.json.gz"), format!("{data}/cache_2L_423f.json.gz"));
        let bottom = (format!("{data}/cache_1L_2d6b.json.gz"), format!("{data}/cache_2L_2d6b.json.gz"));
        let mut m = masters_of(&rules, &[(&top.0, &top.1, MassLabel::Top), (&bottom.0, &bottom.1, MassLabel::Bottom)], 640);
        let he = MasterValues::he(&m, &m, &point.mt2, &point.mb2, rules.he_factors()).unwrap();
        m.extend(he);
        cases.push(Case { name: "validation (sqrt s = 1000, z = 0.30)".into(), point, masters: m, has_bottom: true });
    }
    for tag in ["1002_0", "1500_17", "3000_11", "30099_0", "30099_21"] {
        let path = |k: &str| format!("{data}/grid_{tag}_{k}.json.gz");
        let mt2 = rational("359375/12");
        let mb2 = rational("441/25");
        let top = load(&path("top1"));
        let x = |i: usize| rational(&top.point[i]);
        let point = QcdPoint { s: &x(0) * &mt2, t: &x(1) * &mt2, mh2: mh2.clone(), mt2: mt2.clone(), mb2: mb2.clone() };
        let (t1, t2, b1, b2) = (path("top1"), path("top2"), path("bottom1"), path("bottom2"));
        let mut m = masters_of(&rules, &[(&t1, &t2, MassLabel::Top), (&b1, &b2, MassLabel::Bottom)], 640);
        let he = MasterValues::he(&m, &m, &point.mt2, &point.mb2, rules.he_factors()).unwrap();
        m.extend(he);
        let z = -(&point.t / &(&point.s - &mh2)).to_f64();
        let rs = point.s.to_f64().sqrt();
        cases.push(Case { name: format!("grid sqrt s = {rs:.0}, z = {z:.3}"), point, masters: m, has_bottom: true });
    }
    if let Some(dir) = &dir {
        let mt2 = rational("359375/12");
        let mb2 = rational("441/25");
        for (rs, m_index) in [(300u64, 0u32), (348, 0), (348, 21), (1002, 0), (1002, 21), (30099, 0), (30099, 21)] {
            let tag = |mass: &str| format!("{mass}_{rs}_{m_index}");
            let path = |sys: &str, mass: &str| format!("{dir}/grid_{sys}_{}.json", tag(mass));
            if !std::path::Path::new(&path("2L", "top")).exists() {
                continue;
            }
            let s = Rational::from(rs * rs);
            let z = Rational::new(7 + 66 * m_index as i64, 1400);
            let t = -(&(&s - &mh2) * &z);
            let point = QcdPoint { s, t, mh2: mh2.clone(), mt2: mt2.clone(), mb2: mb2.clone() };
            let has_bottom = std::path::Path::new(&path("2L", "bottom")).exists();
            let (t1, t2, b1, b2) = (path("1L", "top"), path("2L", "top"), path("1L", "bottom"), path("2L", "bottom"));
            let mut files = vec![(t1.as_str(), t2.as_str(), MassLabel::Top)];
            if has_bottom {
                files.push((b1.as_str(), b2.as_str(), MassLabel::Bottom));
            }
            let mut m = masters_of(&rules, &files, 640);
            if has_bottom {
                let he = MasterValues::he(&m, &m, &point.mt2, &point.mb2, rules.he_factors()).unwrap();
                m.extend(he);
            }
            let z_value = (7.0 + 66.0 * f64::from(m_index)) / 1400.0;
            cases.push(Case { name: format!("grid sqrt s = {rs}, z = {z_value:.3}"), point, masters: m, has_bottom });
        }
    }

    // ---- evaluator #1 timing
    {
        let rec1 = load(&format!("{data}/cache_1L_423f.json.gz"));
        let rec2 = load(&format!("{data}/cache_2L_423f.json.gz"));
        println!("\nevaluator #1 (per point and mass):");
        macro_rules! time1 {
            ($name:expr, $p:expr) => {{
                let p = $p;
                let v1 = DiffExpVector::from_record(&rec1, &p).unwrap();
                let v2 = DiffExpVector::from_record(&rec2, &p).unwrap();
                let _ = rules.two_loop(&v2, MassLabel::Top).unwrap();
                let n = 20;
                let w = Instant::now();
                for _ in 0..n {
                    let _ = rules.one_loop(&v1, MassLabel::Top).unwrap();
                }
                let t1 = w.elapsed().as_secs_f64() / n as f64;
                let w = Instant::now();
                for _ in 0..n {
                    let _ = rules.two_loop(&v2, MassLabel::Top).unwrap();
                }
                let t2 = w.elapsed().as_secs_f64() / n as f64;
                println!("  {:<14} one loop {:.2e} s, two loops {:.2e} s", $name, t1, t2);
            }};
        }
        time1!("binary64", 0.0f64);
        time1!("double-double", DoubleFloat::from(0.0));
        time1!("MPFR 212", Float::new(212));
        time1!("MPFR 424", Float::new(424));
    }

    // ---- evaluator #2: time and digits per arithmetic
    println!("\nevaluator #2: time per evaluation (s) and digits on the form factors' scale against 640 bits");
    println!("| point | set | piece | f64 time | f64 digits | dd time | dd digits | 212 time | 212 digits | 424 digits | max cancellation digits | ladder | ladder time | error/scale | target met |");
    println!("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|");
    let settings = CounterTermSettings::default();
    for case in &cases {
        for set in AmplitudeSet::ALL {
            for piece in QcdPiece::ALL {
                if !case.has_bottom && piece != QcdPiece::Top && piece != QcdPiece::TopQcd && piece != QcdPiece::TopTopBubble {
                    continue;
                }
                let amp = CompiledAmplitude::shared(set, piece.loops()).unwrap();
                let reference = amp.evaluate(piece, &case.point, &case.masters, &settings, &Float::new(640)).unwrap();
                let flat = |r: &pp_hj::qcd_amplitude::coefficients::PieceFormFactors<Float>| -> Vec<Vec<(f64, f64)>> {
                    r.values
                        .iter()
                        .map(|s| s.c.iter().flatten().map(|z| (z.re.to_f64(), z.im.to_f64())).collect())
                        .collect()
                };
                let ref_flat = flat(&reference);
                macro_rules! run {
                    ($p:expr) => {{
                        let p = $p;
                        let m = case.masters.convert(&p);
                        let _ = amp.evaluate(piece, &case.point, &m, &settings, &p).unwrap();
                        let n = if p.bits() > 200 { 2 } else { 5 };
                        let w = Instant::now();
                        let mut r = None;
                        for _ in 0..n {
                            r = Some(amp.evaluate(piece, &case.point, &m, &settings, &p).unwrap());
                        }
                        let time = w.elapsed().as_secs_f64() / n as f64;
                        let r = r.unwrap();
                        let mut digits = f64::INFINITY;
                        for (i, series) in r.values.iter().enumerate() {
                            let ours: Vec<(f64, f64)> = series.c.iter().flatten().map(|z| (z.re.to_f64(), z.im.to_f64())).collect();
                            let scale = ref_flat[i].iter().fold(0.0f64, |a, z| nan_max(a, z.0.hypot(z.1)));
                            let diff = ours.iter().zip(&ref_flat[i]).fold(0.0f64, |a, (x, y)| nan_max(a, (x.0 - y.0).hypot(x.1 - y.1)));
                            if diff.is_nan() || !diff.is_finite() {
                                digits = f64::NAN;
                            } else if scale > 0.0 && !digits.is_nan() {
                                digits = digits.min(if diff == 0.0 { 99.0 } else { -(diff / scale).log10() });
                            }
                        }
                        (time, digits)
                    }};
                }
                let (t64, d64) = run!(0.0f64);
                let (tdd, ddd) = run!(DoubleFloat::from(0.0));
                let (t212, d212) = run!(Float::new(212));
                let (_, d424) = run!(Float::new(424));
                let w = Instant::now();
                let ladder = QcdFormFactorEvaluator
                    .evaluate(set, piece, &case.point, &case.masters, &QcdRequest::default())
                    .unwrap();
                let ladder_time = w.elapsed().as_secs_f64();
                let cancel = ladder
                    .cancellation_digits
                    .iter()
                    .flatten()
                    .flatten()
                    .copied()
                    .fold(0.0f64, nan_max);
                println!(
                    "| {} | {} | {} | {:.1e} | {:.1} | {:.1e} | {:.1} | {:.1e} | {:.1} | {:.1} | {:.1} | {:?} | {:.1e} | {:.0e} | {} |",
                    case.name,
                    set.name(),
                    piece.plugin_name(),
                    t64,
                    d64,
                    tdd,
                    ddd,
                    t212,
                    d212,
                    d424,
                    cancel,
                    ladder.arithmetic,
                    ladder_time,
                    ladder.relative_error(),
                    ladder.target_met
                );
            }
        }
    }
    let (rss, hwm) = rss_mb();
    println!("\nRSS at the end {rss:.0} MB, peak {hwm:.0} MB");
}
