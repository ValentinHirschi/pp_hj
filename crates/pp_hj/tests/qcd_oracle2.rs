//! The two-loop QCD provider ([`pp_hj::qcd::grid_provider::GridProvider`], transports with the
//! default kernel) against the old code (`linlo_pp_hj`, Mathematica) at every point of its ORACLE2
//! campaign that it finished within 4 hours, and at the 16 points of its first campaign:
//! `tests/qcd_data/oracle2_reference.json.gz` (59 points: grid nodes, points next to and between
//! the nodes, the collinear edges `z < 0.005` and `z > 0.995`, 125-129 GeV, the top threshold and
//! `MT = 173.0547` off the grid; the file's `description` gives its conventions).
//!
//! Every value of the file is compared: the one- and two-loop pieces of every subprocess and
//! orientation, every `eps` order, `mu_R = 62.5, 125, 250`, `nf = 4` and the on-shell mass and
//! Yukawa schemes. A value passes when it lies within pp_hj's own error estimate plus the old
//! code's precision, `1e-13` of the form factor's scale (the largest value of that form factor over
//! the `eps` orders of the piece, both codes, the old raw value before the He conversion below
//! included), or the larger bound the file gives for a point and piece where the old code is
//! demonstrably less precise (its own Bose symmetry, Catani's double pole or the vacuum-polarisation
//! relation of `ytmt` fail there, or pp_hj's kernel and RustFlow's general route agree where it does
//! not, or pp_hj's value is the same along independent paths and at tighter targets where it
//! differs; the file names the evidence). The pieces the file lists as refused (`pp_hj_refusals`: 14
//! point x piece pairs at 6 points, in cells of the singular set that no record shares) are served
//! since, through complex kinematics ([`pp_hj::masters::singular::complex_path`]), and compared like
//! every other value; no piece may be refused. The old code's He normalisation of the quark
//! channels' `ytmb`, `ybmt` (`data/qcd/README.md`) is converted. Needs the full QCD grid
//! (`$PP_HJ_CACHE_DIR/qcd`, `pp_hj_cache qcd fetch`) and takes about 20-35 minutes on 8 threads (at a
//! host load of 300-700):
//!
//! ```text
//! cargo test --release -p pp_hj --test qcd_oracle2 -- --ignored --nocapture
//! ```

use std::collections::{HashMap, HashSet};
use std::io::Read;
use std::path::PathBuf;

use pp_hj::Contribution;
use pp_hj::kinematics::KinematicsBatch;
use pp_hj::masters::engine::EngineOptions;
use pp_hj::qcd::grid_provider::{GridProvider, GridProviderOptions};
use pp_hj::qcd::one_loop;
use pp_hj::qcd::provider::{LaurentFormFactors, QcdFormFactorProvider, TwoLoopInputs};
use pp_hj::qcd::{Scheme, Subprocess};
use pp_hj::symbolica::domains::float::Complex;
use serde_json::Value;

const MH2: f64 = 15625.0;
const PIECES: [Contribution; 8] = [
    Contribution::TopLoop,
    Contribution::BottomLoop,
    Contribution::TopTwoLoopQcd,
    Contribution::TopTwoLoopTopBubble,
    Contribution::TopTwoLoopBottomBubble,
    Contribution::BottomTwoLoopQcd,
    Contribution::BottomTwoLoopBottomBubble,
    Contribution::BottomTwoLoopTopBubble,
];

fn exact(text: &str) -> f64 {
    let r = if text.contains('/') { pp_hj::cache::parse_rational(text) } else { pp_hj::params::decimal(text) };
    r.unwrap().to_f64()
}

fn reference() -> Value {
    let path = format!("{}/tests/qcd_data/oracle2_reference.json.gz", env!("CARGO_MANIFEST_DIR"));
    let bytes = std::fs::read(&path).unwrap();
    let mut text = String::new();
    flate2::read::GzDecoder::new(&bytes[..]).read_to_string(&mut text).unwrap();
    serde_json::from_str(&text).unwrap()
}

/// The inputs of a variant (`base`, `mu62.5`, `mu250`, `nf4`, `os_mass`, `os_yukawa`, `os_both`)
/// at the point's top mass (`grid` or an exact value), and the scale's logarithm.
fn inputs(variant: &str, mt: &str) -> (TwoLoopInputs, f64) {
    let grid = mt == "grid";
    let (nf, mass_scheme, yukawa_scheme, mu): (u8, Scheme, Scheme, f64) = match variant {
        "base" => (5, Scheme::MsBar, Scheme::MsBar, 125.0),
        "mu62.5" => (5, Scheme::MsBar, Scheme::MsBar, 62.5),
        "mu250" => (5, Scheme::MsBar, Scheme::MsBar, 250.0),
        "nf4" => (4, Scheme::MsBar, Scheme::MsBar, 125.0),
        "os_mass" => (5, Scheme::OnShell, Scheme::MsBar, 125.0),
        "os_yukawa" => (5, Scheme::MsBar, Scheme::OnShell, 125.0),
        "os_both" => (5, Scheme::OnShell, Scheme::OnShell, 125.0),
        other => panic!("variant {other}"),
    };
    let inputs = TwoLoopInputs {
        mh2: MH2,
        mt: if grid { (359375.0f64 / 12.0).sqrt() } else { exact(mt) },
        mb: 4.2,
        yt: 1.0,
        yb: 1.0,
        nf,
        mass_scheme,
        yukawa_scheme,
        top_on_grid: grid,
        bottom_on_grid: true,
    };
    (inputs, (mu * mu / MH2).ln())
}

#[derive(Default)]
struct Tally {
    compared: usize,
    worst: (f64, String),
    worst_ratio: (f64, String),
    by_category: HashMap<String, (usize, f64, f64)>,
    failures: Vec<String>,
}

#[test]
#[ignore = "needs the full QCD grid ($PP_HJ_CACHE_DIR/qcd) and about 15-20 minutes on 8 threads"]
fn the_old_codes_oracle2_points() {
    let cache = std::env::var_os("PP_HJ_CACHE_DIR").map(PathBuf::from).expect("set PP_HJ_CACHE_DIR (the full QCD grid)");
    for bank in ["qcd-2l-top.pphj", "qcd-2l-bottom.pphj", "qcd-1l-top.pphj", "qcd-1l-bottom.pphj"] {
        assert!(cache.join("qcd").join(bank).exists(), "{}: the full QCD grid is missing", cache.join("qcd").join(bank).display());
    }
    let threads = if pp_hj::symbolic_guard::is_licensed() { Some(8) } else { None };
    let provider = GridProvider::new(GridProviderOptions { engine: EngineOptions::default(), threads, ..GridProviderOptions::default() });
    let data = reference();
    let orientations: Vec<&str> = data["orientations"].as_array().unwrap().iter().map(|v| v.as_str().unwrap()).collect();
    let variants: Vec<&str> = data["variants"].as_array().unwrap().iter().map(|v| v.as_str().unwrap()).collect();
    let points = data["points"].as_array().unwrap();
    let old_default = data["old_precision_default"].as_f64().unwrap();
    let old_precision: HashMap<(String, String), f64> = data["old_precision"]
        .as_array()
        .unwrap()
        .iter()
        .map(|e| ((e[0].as_str().unwrap().to_string(), e[1].as_str().unwrap().to_string()), e[2].as_f64().unwrap()))
        .collect();
    // the pairs that were refused before paths through complex kinematics: compared now
    let formerly_refused: HashSet<(String, String)> = data["pp_hj_refusals"]
        .as_array()
        .unwrap()
        .iter()
        .map(|e| (e[0].as_str().unwrap().to_string(), e[1].as_str().unwrap().to_string()))
        .collect();
    let mut formerly = (0usize, 0.0f64, 0.0f64, String::new());
    // entries grouped by (point, orientation, piece, variant): order -> form factors
    let mut groups: HashMap<(usize, usize, usize, usize), Vec<(i8, Vec<Complex<f64>>)>> = HashMap::new();
    for e in data["entries"].as_array().unwrap() {
        let e = e.as_array().unwrap();
        let index = |k: usize| e[k].as_u64().unwrap() as usize;
        let key = (index(0), index(1), index(2), index(3));
        let flat: Vec<f64> = e[5].as_array().unwrap().iter().map(|v| v.as_f64().unwrap()).collect();
        let ff = flat.chunks(2).map(|z| Complex::new(z[0], z[1])).collect();
        groups.entry(key).or_default().push((e[4].as_i64().unwrap() as i8, ff));
    }
    let mut keys: Vec<_> = groups.keys().copied().collect();
    keys.sort();
    let mut tally = Tally::default();
    let started = std::time::Instant::now();
    let mut current = usize::MAX;
    let mut laurents: HashMap<(usize, usize, usize), Option<LaurentFormFactors>> = HashMap::new();
    for key in keys {
        let (pi, oi, ci, vi) = key;
        let point = &points[pi];
        let id = point["id"].as_str().unwrap();
        let category = point["category"].as_str().unwrap().to_string();
        let mt = point["mt"].as_str().unwrap();
        let (s, t, u) = (exact(point["s"].as_str().unwrap()), exact(point["t"].as_str().unwrap()), exact(point["u"].as_str().unwrap()));
        if pi != current {
            if current != usize::MAX {
                println!("[{:.0} s] {}", started.elapsed().as_secs_f64(), points[current]["id"].as_str().unwrap());
            }
            current = pi;
            laurents.clear();
        }
        let name = orientations[oi];
        // all three invariants rounded once from the exact rationals: u = mH^2 - s - t in binary64 would
        // lose digits of a small invariant next to the collinear edges, and the form factors follow it there
        let (subprocess, (s1, t1, u1)) = if name.contains("[t<->u]") {
            (Subprocess::GgHg, (s, u, t))
        } else {
            (Subprocess::parse(name).unwrap(), (s, t, u))
        };
        let batch = KinematicsBatch { s: vec![s1], t: vec![t1], u: vec![u1], mh2: MH2 };
        let k = batch.get(0);
        let variant = variants[vi];
        let (inputs, log) = inputs(variant, mt);
        let mut laurent_of = |c: Contribution, inputs: &TwoLoopInputs| -> Option<LaurentFormFactors> {
            let ck = PIECES.iter().position(|p| *p == c).unwrap();
            let cache_key = (oi, ck, if matches!(variant, "base" | "mu62.5" | "mu250") { 0 } else { vi });
            laurents
                .entry(cache_key)
                .or_insert_with(|| {
                    // a refused piece fails only its own evaluation, so the pieces are prepared one by one
                    let _ = provider.prepare(&[c], subprocess, &batch, inputs);
                    let result = if c.loops() == 1 {
                        provider.one_loop(c, subprocess, &batch, inputs)
                    } else {
                        provider.two_loop(c, subprocess, &batch, inputs)
                    };
                    match result.and_then(|mut r| r.remove(0)) {
                        Ok(laurent) => Some(laurent),
                        Err(e) => panic!("{id} {name} {c:?} {variant}: {e}"),
                    }
                })
                .clone()
        };
        let c = PIECES[ci];
        let piece = c.plugin_switch().unwrap();
        let y = if piece.starts_with("yb") { point["yb"].as_f64().unwrap() } else { point["yt"].as_f64().unwrap() };
        let laurent = laurent_of(c, &inputs).expect("every piece is served");
        let former = formerly_refused.contains(&(id.to_string(), piece.to_string()));
        let old_bound = old_precision.get(&(id.to_string(), piece.to_string())).copied().unwrap_or(old_default).max(old_default);
        // the old code's He normalisation of the quark channels' ytmb, ybmt at eps^0
        let he = match (piece, subprocess.has_quarks()) {
            ("ytmb", true) | ("ybmt", true) => {
                let m2 = if piece == "ytmb" { inputs.mt * inputs.mt } else { inputs.mb * inputs.mb };
                let partner = laurent_of(if piece == "ytmb" { Contribution::TopLoop } else { Contribution::BottomLoop }, &inputs).unwrap();
                let (f1, _) = partner.at(0, 0.0).unwrap();
                let f1 = one_loop::to_plugin(subprocess, &f1, k.s, k.t, k.u, y);
                let offset = 4.0 / 3.0 * m2.ln() / (16.0 * std::f64::consts::PI.powi(2));
                Some(f1.map(|z| Complex::new(offset * z.re, offset * z.im)))
            }
            _ => None,
        };
        let want = &groups[&key];
        let unit = [Complex::new(1.0, 0.0); 4];
        let factors = one_loop::to_plugin(subprocess, &unit, k.s, k.t, k.u, 1.0);
        let n = want[0].1.len();
        for i in 0..n {
            let mut got = Vec::new();
            for (order, values) in want {
                let (mine, bounds) = laurent.at(*order, log).unwrap_or_else(|| panic!("{id} {name} {piece} eps^{order}"));
                let mine = one_loop::to_plugin(subprocess, &mine, k.s, k.t, k.u, y)[i];
                let error = bounds[i] * factors[i].re.hypot(factors[i].im) * y;
                let raw = values[i];
                let mut old = raw;
                if let (Some(he), 0) = (he, *order) {
                    old = Complex::new(old.re + he[i].re, old.im + he[i].im);
                }
                got.push((*order, mine, old, error, raw.re.hypot(raw.im)));
            }
            // the form factor's scale: pp_hj's values at every order of the piece and the old values, raw ones
            // included (the old code's binary64 rounding survives the He conversion)
            let own = (laurent.leading_order..laurent.leading_order + laurent.coefficients.len() as i8)
                .map(|order| {
                    let (v, _) = laurent.at(order, log).unwrap();
                    let v = one_loop::to_plugin(subprocess, &v, k.s, k.t, k.u, y)[i];
                    v.re.hypot(v.im)
                })
                .fold(0.0, f64::max);
            let scale = got.iter().map(|(_, _, o, _, r)| o.re.hypot(o.im).max(*r)).fold(own, f64::max);
            if scale == 0.0 {
                continue;
            }
            for (order, mine, old, error, _) in got {
                let deviation = (mine.re - old.re).hypot(mine.im - old.im);
                let allowed = error + old_bound * scale;
                let where_ = format!("{id} {name} {piece} {variant} eps^{order} FF{}", i + 1);
                tally.compared += 1;
                if deviation / scale > tally.worst.0 {
                    tally.worst = (deviation / scale, where_.clone());
                }
                if deviation / allowed > tally.worst_ratio.0 {
                    tally.worst_ratio = (deviation / allowed, where_.clone());
                }
                if former {
                    formerly.0 += 1;
                    if deviation / scale > formerly.1 {
                        formerly.1 = deviation / scale;
                    }
                    if deviation / allowed > formerly.2 {
                        formerly.2 = deviation / allowed;
                        formerly.3 = where_.clone();
                    }
                }
                let entry = tally.by_category.entry(category.clone()).or_default();
                entry.0 += 1;
                entry.1 = entry.1.max(deviation / scale);
                entry.2 = entry.2.max(deviation / allowed);
                if deviation > allowed {
                    let (relative, estimate) = (deviation / scale, error / scale);
                    tally.failures.push(format!("{where_}: {mine:?} vs {old:?} ({relative:.2e} of the scale, estimate {estimate:.2e})"));
                }
            }
        }
    }
    let mut categories: Vec<_> = tally.by_category.iter().collect();
    categories.sort_by(|a, b| a.0.cmp(b.0));
    for (category, (n, worst, ratio)) in categories {
        println!("{category}: {n} values, largest deviation {worst:.2e} of the scale, largest deviation/estimate {ratio:.2}");
    }
    println!(
        "the {} formerly refused point x piece pairs (through complex kinematics): {} values, largest deviation {:.2e} of the \
         scale, largest deviation/estimate {:.2} ({})",
        formerly_refused.len(),
        formerly.0,
        formerly.1,
        formerly.2,
        formerly.3
    );
    println!(
        "{} values in {:.0} s; largest deviation {:.2e} ({}), largest deviation/estimate {:.2} ({})",
        tally.compared,
        started.elapsed().as_secs_f64(),
        tally.worst.0,
        tally.worst.1,
        tally.worst_ratio.0,
        tally.worst_ratio.1
    );
    assert!(tally.compared > 100_000, "{}", tally.compared);
    assert!(formerly.0 > 0, "the formerly refused pairs were compared");
    let examples = tally.failures[..tally.failures.len().min(20)].join("\n");
    assert!(tally.failures.is_empty(), "{} values outside the estimates, e.g.\n{examples}", tally.failures.len());
}
